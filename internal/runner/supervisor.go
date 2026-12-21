package runner

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

const maxInvocation = 1 << 20

type invocation struct {
	Source      pack.GitSource `json:",omitzero"`
	Entry       string
	Handle      Handle
	Config      proctree.Config
	Runtime     string
	Args        []string
	WorkingRoot string
	Intent      LaunchIntent
	PlanDir     string
	ViewSHA     string `json:",omitempty"`
	FileOutputs bool
}
type identity struct {
	Boot, Ticks string
	PID         int
}

func process(pid int) (identity, error) {
	var id identity
	boot, e := os.ReadFile("/proc/sys/kernel/random/boot_id")
	if e != nil {
		return id, e
	}
	stat, e := os.ReadFile("/proc/" + strconv.Itoa(pid) + "/stat")
	if e != nil {
		return id, e
	}
	n := bytes.LastIndexByte(stat, ')')
	if n < 0 {
		return id, ErrUnknown
	}
	fields := strings.Fields(string(stat[n+1:]))
	if len(fields) < 20 {
		return id, ErrUnknown
	}
	return identity{strings.TrimSpace(string(boot)), fields[19], pid}, nil
}
func (id identity) live() bool { got, e := process(id.PID); return e == nil && got == id }

// Keep the controller's original work tree writable for cleanup. Run the
// local engine on a private mount tree, with no writable fallback.
func (job invocation) protectPlan(mounts []string) error {
	if err := unix.Unshare(unix.CLONE_NEWNS); err != nil {
		return err
	}
	if err := unix.Mount("", "/", "", unix.MS_PRIVATE|unix.MS_REC, ""); err != nil {
		return err
	}
	paths := []string{"cache/config", job.PlanDir}
	for _, name := range mounts {
		paths = append(paths, filepath.Dir(job.PlanDir)+"/"+name)
	}
	for _, rel := range paths {
		dir := filepath.Join(job.WorkingRoot, rel)
		if err := unix.Mount(dir, dir, "", unix.MS_BIND, ""); err != nil {
			return err
		}
		if err := unix.MountSetattr(unix.AT_FDCWD, dir, 0, &unix.MountAttr{Attr_set: unix.MOUNT_ATTR_RDONLY}); err != nil {
			return err
		}
	}
	if err := unix.Prctl(unix.PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0); err != nil {
		return err
	}
	var empty [2]unix.CapUserData
	return unix.Capset(&unix.CapUserHeader{Version: unix.LINUX_CAPABILITY_VERSION_3}, &empty[0])
}

// ProbePlan runs only in the disposable user namespace of the site probe.
func ProbePlan() error {
	runtime.LockOSThread()
	return (invocation{PlanDir: "plan"}).protectPlan(nil)
}

// Supervise holds the inherited work.lock independently of the controller.
// EOF requests drain even on controller death. Only this process can publish
// exit evidence. The workload and its children inherit none of the control FDs.
func Supervise() int {
	for fd := 3; fd <= 6; fd++ {
		unix.CloseOnExec(fd)
	}
	var job invocation
	if e := json.NewDecoder(io.LimitReader(os.Stdin, maxInvocation)).Decode(&job); e != nil || job.Handle != handle(job.Intent) || !job.Intent.Valid() {
		return 2
	}
	control := os.NewFile(3, "execution receipts")
	input := os.NewFile(5, "engine input")
	controller := os.NewFile(6, "controller")
	root, e := os.OpenRoot(fmt.Sprintf("/proc/self/fd/%d", control.Fd()))
	if e != nil {
		return 2
	}
	defer func() { _ = root.Close() }()
	record := func(name string, v any) error {
		f, e := root.OpenFile(name+".pending", os.O_EXCL|os.O_CREATE|os.O_WRONLY, 0600)
		if e != nil {
			return e
		}
		e = json.NewEncoder(f).Encode(v)
		e = errors.Join(e, f.Sync(), f.Close())
		if e != nil {
			return e
		}
		if e = root.Rename(name+".pending", name); e != nil {
			return e
		}
		return control.Sync()
	}
	id, e := process(os.Getpid())
	if e != nil || record("supervisor", id) != nil {
		return 2
	}
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()
	go func() { var b [1]byte; _, _ = controller.Read(b[:]); cancel() }()
	go func() {
		tick := time.NewTicker(50 * time.Millisecond)
		defer tick.Stop()
		for {
			select {
			case <-ctx.Done():
				return
			case <-tick.C:
				if _, e := root.Stat("cancel"); !errors.Is(e, os.ErrNotExist) {
					cancel()
					return
				}
			}
		}
	}()
	// Pin the private evidence root before a worker thread unshares its
	// mount namespace. /proc/self/mountinfo describes the thread group
	// leader and can otherwise report a different mount ID.
	var report proctree.IsolationReport
	notStarted := proctree.IsolationReport{State: "drained", Level: job.Intent.Isolation, ExitCode: 125}
	d := Local{FileOutputs: job.FileOutputs}
	snake := job.Intent.Engine == "snakemake" && job.FileOutputs
	if job.Intent.Engine == "nextflow" || snake || job.ViewSHA != "" {
		d.Work, e = safefs.Open(safefs.Reference, filepath.Dir(filepath.Dir(job.WorkingRoot)), safefs.Options{})
		if e != nil {
			report = notStarted
		} else {
			defer func() { _ = d.Work.Close() }()
		}
	}
	// Revalidate after staging and the controller-to-supervisor handoff.
	if report.State == "" && job.Source != (pack.GitSource{}) && job.Source.Check(job.Entry) != nil {
		report = notStarted
	}
	// Container binds refer to the same sealed view as local mounts.
	var mounts []string
	if report.State == "" && job.ViewSHA != "" {
		mounts, e = d.checkView(job.Intent, job.ViewSHA, snake || job.Intent.Parent != "", nil)
		if e != nil {
			report = notStarted
		}
	}
	if report.State == "" && job.PlanDir != "" {
		runtime.LockOSThread()
		if err := job.protectPlan(mounts); err != nil {
			_, _ = fmt.Fprintln(os.Stderr, "protect plan:", err)
			// No workload exists. Persist a terminal failure for recovery.
			report = notStarted
		}
	}
	if snake && report.State == "" {
		if files, err := d.snakeFiles(job.Intent); err != nil || len(files) != 0 {
			report = notStarted
		}
	}
	if report.State == "" {
		report, _ = proctree.Run(ctx, job.Config, job.Args, input, os.Stdout, os.Stderr)
	}
	flushed := errors.Join(os.Stdout.Sync(), os.Stderr.Sync()) == nil
	drained := report.State == "drained" && !report.Residual
	r := Reconciliation{Source: job.Source, Scope: job.Handle.Scope, ObservedAt: time.Now().UTC(), Observation: Observation{Status: "unknown", Isolation: report.Level}, InventoryComplete: drained, Drained: drained}
	if drained && flushed && report.ExitCode >= 0 {
		r.Status = "exited"
		r.Exit = &report.ExitCode
		if d.Work != nil && snake && report.ExitCode == 0 {
			r.FileStamps, _ = d.snakeFiles(job.Intent)
		}
		if d.Work != nil && job.Intent.Engine == "nextflow" {
			r.Session = d.nextflowSession(job.Intent)
			if trace, err := d.attemptTrace(job.Intent); err == nil {
				r.TraceSHA, r.TraceOnly = pack.Digest(trace), true
			}
		}
	}
	var container string
	if (job.Runtime == "docker" || job.Runtime == "nextflow-docker") && drained {
		// Keep local accounting across a daemon outage or a supervisor restart.
		// Only a fresh terminal observation can complete the container inventory.
		r.InventoryComplete, r.Drained = false, false
		if record("docker-local-exit", r) != nil {
			return 1
		}
		if job.Runtime == "nextflow-docker" {
			r.Status, r.Exit = "unknown", nil
		}
	}
	if job.Runtime == "docker" && (drained || ctx.Err() != nil) {
		timeout, stop := context.WithTimeout(context.Background(), 20*time.Second)
		defer stop()
		if id, err := d.containerID(timeout, job.Handle); err == nil {
			if record("docker-id", id) != nil {
				return 1
			}
			if ctx.Err() != nil {
				_ = d.stopContainer(timeout, id)
			}
			if drained && confirmDocker(timeout, id, &r) {
				container = id
			}
		}
		if container == "" {
			r.Status, r.Exit = "unknown", nil
		}
	}
	if unix.Flock(4, unix.LOCK_UN) != nil || record("exit", r) != nil {
		return 1
	}
	if container != "" {
		d.removeContainers(container)
	}
	return 0
}
