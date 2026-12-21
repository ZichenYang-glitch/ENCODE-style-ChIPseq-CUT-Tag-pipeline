// Package runner controls an already authorized, local engine invocation.
package runner

import (
	"bytes"
	"context"
	"encoding/json"
	jsonv2 "encoding/json/v2"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"os/exec"
	"path"
	"regexp"
	"strconv"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

var ID = regexp.MustCompile(`^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}$`)
var SHA = regexp.MustCompile(`^[0-9a-f]{64}$`)
var ErrUnknown = errors.New("launch or drain unconfirmed")

type CleanupScope struct {
	Run, Attempt, Endpoint string
	Epoch                  int64
}
type LaunchIntent struct {
	CleanupScope
	Operation, Mode, Engine, Version, Profile, Envelope string
	Number                                              int64
	Parent, Session, Isolation                          string
}

func (i LaunchIntent) Valid() bool {
	return ID.MatchString(i.Run) && ID.MatchString(i.Attempt) && ID.MatchString(i.Endpoint) && ID.MatchString(i.Operation) && i.Epoch > 0 && i.Number > 0 && i.Mode == "local" && (i.Isolation == "subreaper_pgid" || i.Isolation == "cgroup_v2") && SHA.MatchString(i.Envelope) && SHA.MatchString(i.Profile) && i.Version != "" && (i.Engine == "nextflow" || i.Engine == "snakemake" || i.Engine == "custom")
}

type Handle struct {
	Version   int
	Scope     CleanupScope
	Operation string
}
type Observation struct {
	Status    string
	Exit      *int
	Isolation string
	Session   string
}

// Both supervisor exit files carry the same reconciliation inventory.
const maxReceiptBytes = 32 << 20

type Reconciliation struct {
	Source pack.GitSource `json:",omitzero"`
	Observation
	InventoryComplete, Drained bool
	Scope                      CleanupScope
	ObservedAt                 time.Time
	TraceSHA                   string                 `json:",omitempty"`
	IndexSHA                   string                 `json:",omitempty"`
	TraceOnly                  bool                   `json:",omitempty"` // New invocations do not consume a private engine index.
	FileStamps                 map[string]string      `json:",omitempty"`
	SnakemakeStartedAt         time.Time              `json:",omitzero"`
	Snakemake                  map[string]snakeOutput `json:",omitempty"`
	SnakemakeResume            bool                   `json:"-"`
	Containers                 []containerFact        `json:",omitempty"`
}
type Capabilities struct {
	ExecutorMode, Runtime string
	Resume                bool
}
type Driver interface {
	Capabilities() Capabilities
	Launch(context.Context, LaunchIntent) (Handle, error)
	Observe(context.Context, Handle) (Observation, error)
	Cancel(context.Context, Handle, CleanupScope) error
	Reconcile(context.Context, LaunchIntent, *Handle) (Reconciliation, error)
}

type Validator struct{ ID, Version, SHA256 string }

// Site is selected by the operator at admission. Programs, images and engine
// entrypoints are site resources, never client-supplied command fragments.
type Site struct {
	TableValidator                                              *Validator           `json:",omitempty"`
	TaskImages                                                  map[string]TaskImage `json:",omitempty"`
	ApptainerPath                                               string               `json:",omitempty"`
	IncludeNextflowConfig                                       bool                 `json:",omitzero"`
	NextflowProfile                                             NextflowProfile      `json:",omitempty"`
	Endpoint, Profile, Runtime, Program, Entry, Image, ImageSHA string
	Engine, Version                                             string
	Config                                                      proctree.Config
}
type Local struct {
	dockerCommand    func(context.Context, ...string) (string, error)
	legacySnake      bool       // read-only replay of a sealed pre-ADR-13 receipt
	selected         *Selection // only on an invocation-local copy
	Source           pack.GitSource
	DB, Work         *safefs.Root
	Site             Site
	OutputProcesses  map[string]bool // S2i publication selectors. Nil keeps the legacy Nextflow config.
	FileOutputs      bool            // custom or Snakemake with an attempt-private working directory
	PlanFiles        pack.PlanFiles
	CheckMaterialize func(context.Context, LaunchIntent) error
	Permit           func(context.Context, LaunchIntent) error
}

func (d *Local) Capabilities() Capabilities {
	resume := d.Site.Engine == "nextflow" || d.Site.Engine == "snakemake" && !d.FileOutputs
	return Capabilities{ExecutorMode: "local", Runtime: d.Site.Runtime, Resume: resume}
}
func handle(i LaunchIntent) Handle { return Handle{1, i.CleanupScope, i.Operation} }
func area(h Handle) string         { return "locks/" + h.Scope.Run + "/executions/" + h.Scope.Attempt }
func (d *Local) admissible(i LaunchIntent) bool {
	return i.Valid() && i.Endpoint == d.Site.Endpoint && i.Profile == d.Site.Profile && i.Engine == d.Site.Engine && i.Version == d.Site.Version && d.DB != nil && d.Work != nil && d.DB.Role() == safefs.Database && d.Work.Role() == safefs.Work && !d.DB.Overlaps(d.Work)
}
func (d *Local) Launch(ctx context.Context, i LaunchIntent) (Handle, error) {
	if !d.admissible(i) {
		return Handle{}, fs.ErrPermission
	}
	h := handle(i)
	if err := d.DB.EnsureDir(path.Dir(area(h))); err != nil {
		return Handle{}, err
	}
	lock, err := d.DB.Lock("locks/"+i.Run+"/work.lock", false, true)
	if err != nil {
		return Handle{}, err
	}
	defer func() { _ = lock.Close() }()
	// Exclusive, persistent admission prevents re-spawn even after a lost receipt.
	if err = d.DB.Mkdir(area(h)); err != nil {
		return Handle{}, err
	}
	data, _ := json.Marshal(h)
	if err = d.DB.Write(area(h)+"/permit", bytes.NewReader(data), false); err != nil {
		return Handle{}, err
	}
	submitted := false
	defer func() {
		if !submitted {
			_, _ = d.closeUnsubmitted(h, lock)
		}
	}()
	if d.Permit == nil {
		return Handle{}, fs.ErrPermission
	}
	if err = d.Permit(ctx, i); err != nil {
		return Handle{}, err
	}
	argv, cwd, err := d.command(i)
	if err != nil {
		return Handle{}, err
	}
	dir, err := d.Work.Directory("runs/" + i.Run + "/attempts/" + i.Attempt)
	if err != nil {
		return Handle{}, err
	}
	defer func() { _ = dir.Close() }()
	openLog := func(name string) (*os.File, error) {
		return os.OpenFile(fmt.Sprintf("/proc/self/fd/%d/%s", dir.Fd(), name), os.O_CREATE|os.O_EXCL|os.O_WRONLY, 0600)
	}
	out, err := openLog("stdout")
	if err != nil {
		return Handle{}, err
	}
	log, err := openLog("stderr")
	if err != nil {
		_ = out.Close()
		return Handle{}, err
	}
	defer func() { _ = out.Close(); _ = log.Close() }()
	if err := ctx.Err(); err != nil {
		return Handle{}, err
	}
	var input *os.File
	if d.stagesPlan() {
		if err := d.stagePlan(i); err != nil {
			return Handle{}, err
		}
	}
	if i.Engine == "custom" {
		sheet := path.Base(d.PlanFiles.ForDriver(i.Engine).SampleSheet)
		input, err = d.Work.Read("runs/" + i.Run + "/cache/config/" + sheet)
	} else {
		input, err = os.Open(os.DevNull)
	}
	if err != nil {
		return Handle{}, err
	}
	defer func() { _ = input.Close() }()
	control, err := d.DB.Directory(area(h))
	if err != nil {
		return Handle{}, err
	}
	defer func() { _ = control.Close() }()
	readEnd, controller, err := os.Pipe()
	if err != nil {
		return Handle{}, err
	}
	defer func() { _ = readEnd.Close() }()
	keep := false
	defer func() {
		if !keep {
			_ = controller.Close()
		}
	}()
	exe, err := os.Executable()
	if err != nil {
		return Handle{}, err
	}
	cfg := d.Site.Config
	if i.Isolation == "cgroup_v2" {
		cfg.AllowSubreaper = false
	}
	job := invocation{Source: d.Source, Entry: d.Site.Entry, Handle: h, Config: cfg, Runtime: d.Site.Runtime, Args: argv, WorkingRoot: cwd, Intent: i, FileOutputs: d.FileOutputs}
	if d.selected != nil {
		_, view, err := d.readSeal(i)
		if err != nil || !SHA.MatchString(view.Tree) || d.checkSources() != nil {
			return Handle{}, fs.ErrInvalid
		}
		job.ViewSHA = view.Tree
	}
	cmd := exec.Command(exe, "__engine")
	if i.Engine == "nextflow" && d.Site.Runtime == "docker" {
		job.Runtime = "nextflow-docker"
	}
	if d.stagesPlan() && d.Site.Runtime == "local" || i.Engine == "nextflow" {
		// Mount privileges exist only inside a new unprivileged user
		// namespace and are dropped before starting the engine.
		job.PlanDir = d.planDir(i)
		same := func(id int) []syscall.SysProcIDMap {
			return []syscall.SysProcIDMap{{ContainerID: id, HostID: id, Size: 1}}
		}
		cmd.SysProcAttr = &syscall.SysProcAttr{Cloneflags: unix.CLONE_NEWUSER, UidMappings: same(os.Getuid()), GidMappings: same(os.Getgid()), AmbientCaps: []uintptr{unix.CAP_SYS_ADMIN}}
	}
	spec, err := json.Marshal(job)
	if err != nil {
		return Handle{}, err
	}
	if len(spec) > maxInvocation {
		return Handle{}, fs.ErrInvalid
	}
	cmd.Stdin = bytes.NewReader(spec)
	cmd.Stdout = out
	cmd.Stderr = log
	cmd.ExtraFiles = []*os.File{control, lock, input, readEnd}
	if err = d.DB.Write(area(h)+"/submission", bytes.NewReader(data), false); err != nil {
		return Handle{}, err
	}
	if err = cmd.Start(); err != nil {
		return Handle{}, err
	}
	submitted = true
	keep = true
	go func() { _ = cmd.Wait(); _ = controller.Close() }()
	return h, nil
}
func (d *Local) proof(h Handle) (Reconciliation, error) {
	result := Reconciliation{Observation: Observation{Status: "unknown"}, Scope: h.Scope}
	if h.Version != 1 || !ID.MatchString(h.Scope.Run) || !ID.MatchString(h.Scope.Attempt) || h.Scope.Endpoint != d.Site.Endpoint {
		return result, fs.ErrPermission
	}
	raw, err := pack.Read(d.DB, area(h)+"/permit", 8192)
	if err != nil {
		return result, err
	}
	var stored Handle
	if json.Unmarshal(raw, &stored) != nil || stored != h {
		return result, fs.ErrPermission
	}
	raw, err = pack.Read(d.DB, area(h)+"/exit", maxReceiptBytes)
	if errors.Is(err, fs.ErrNotExist) {
		raw, e := pack.Read(d.DB, area(h)+"/supervisor", 4096)
		var id identity
		if e == nil && json.Unmarshal(raw, &id) == nil && id.live() {
			result.Status = "running"
		}
		return result, nil
	}
	if err != nil {
		return result, err
	}
	var receipt Reconciliation
	if err = jsonv2.Unmarshal(raw, &receipt, jsonv2.RejectUnknownMembers(true)); err != nil || receipt.Scope != h.Scope {
		return result, ErrUnknown
	}
	return receipt, nil
}
func (d *Local) Observe(_ context.Context, h Handle) (Observation, error) {
	r, e := d.proof(h)
	return r.Observation, e
}
func (d *Local) Cancel(_ context.Context, h Handle, scope CleanupScope) error {
	if h.Scope != scope {
		return fs.ErrPermission
	}
	r, err := d.proof(h)
	if err != nil || r.Drained {
		return err
	}
	err = d.DB.Write(area(h)+"/cancel", bytes.NewReader([]byte("stop")), false)
	if errors.Is(err, fs.ErrExist) {
		return nil
	}
	return err
}
func (d *Local) Reconcile(ctx context.Context, i LaunchIntent, h *Handle) (out Reconciliation, err error) {
	if !d.admissible(i) || h != nil && *h != handle(i) {
		return Reconciliation{}, fs.ErrPermission
	}
	bound := handle(i)
	result, err := d.proof(bound)
	if result.Status == "running" || err != nil && !errors.Is(err, fs.ErrNotExist) {
		return result, err
	}
	// A receipt can become visible while its writer still owns work.lock.
	// Prove physical handoff before releasing the SQL reservation.
	if e := d.DB.EnsureDir("locks/" + i.Run); e != nil {
		return result, e
	}
	lock, e := d.DB.Lock("locks/"+i.Run+"/work.lock", false, true)
	if e != nil {
		return Reconciliation{Scope: bound.Scope, Observation: Observation{Status: "unknown"}}, e
	}
	defer func() { _ = lock.Close() }()
	// Cache evidence must be durable before the SQL transition releases
	// this Attempt. A bad trace never prevents a physical drain.
	if i.Engine == "nextflow" {
		defer func() {
			if err == nil && out.Drained && out.InventoryComplete {
				// Project only verified evidence. The original drain receipt
				// retains its session and digests for independent replay.
				var traceErr error
				out.Session, traceErr = d.checkpoint(i, out)
				if traceErr != nil {
					out.TraceSHA, out.IndexSHA = "", ""
				}
			}
		}()
	} else if i.Engine == "snakemake" && !d.FileOutputs {
		// Profile-only recovery has no Pack. Require the original cache to
		// match the legacy layout before advertising --rerun-incomplete.
		// Named launches seal directory and file identities in addition.
		defer func() {
			if err == nil && out.Drained && out.InventoryComplete && (out.Exit == nil || *out.Exit != 0) {
				_, e := d.checkInputs(i)
				out.SnakemakeResume = e == nil
			}
		}()
	}
	if result.Drained {
		return result, nil
	}
	if f, e := d.DB.Read(area(bound) + "/submission"); e == nil {
		_ = f.Close()
		result, err = d.proof(bound)
		if err == nil && result.Status == "unknown" && !result.Drained && d.Site.Runtime == "docker" {
			return d.reconcileDocker(ctx, bound, result)
		}
		return result, err
	} else if !errors.Is(e, fs.ErrNotExist) {
		return result, e
	}
	if e = d.DB.EnsureDir(area(bound)); e != nil {
		return result, e
	}
	data, _ := json.Marshal(bound)
	if e = d.DB.Write(area(bound)+"/permit", bytes.NewReader(data), false); e != nil && !errors.Is(e, fs.ErrExist) {
		return result, e
	}
	proof, e := d.proof(bound)
	if e != nil || proof.Drained {
		return proof, e
	}
	return d.closeUnsubmitted(bound, lock)
}

// The immutable attempt directory already fences late launches. Either the
// failed launcher or a reconciler can finish the receipt after lock handoff.
func (d *Local) closeUnsubmitted(h Handle, lock *os.File) (Reconciliation, error) {
	if err := unix.Flock(int(lock.Fd()), unix.LOCK_UN); err != nil {
		return Reconciliation{}, err
	}
	r := Reconciliation{Scope: h.Scope, ObservedAt: time.Now().UTC(), Observation: Observation{Status: "not_submitted"}, InventoryComplete: true, Drained: true}
	data, _ := json.Marshal(r)
	err := d.DB.Write(area(h)+"/exit", bytes.NewReader(data), false)
	if errors.Is(err, fs.ErrExist) {
		return d.proof(h)
	}
	return r, err
}
func (h Handle) containerName() string {
	return "hw-" + pack.Digest([]byte(h.Scope.Run + "/" + h.Scope.Attempt + "/" + h.Scope.Endpoint + "/" + strconv.FormatInt(h.Scope.Epoch, 10)))[:32]
}
