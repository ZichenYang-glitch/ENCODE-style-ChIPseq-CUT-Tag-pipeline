package runner

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"maps"
	"os"
	"path/filepath"
	"regexp"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// TaskImage is private site data. Only the digest crosses into a generation.
type TaskImage struct{ Image, SHA256 string }

var selector = regexp.MustCompile(`^[A-Za-z_][A-Za-z0-9_]*(:[A-Za-z_][A-Za-z0-9_]*)*$`)
var sifPath = regexp.MustCompile(`^/[a-zA-Z0-9_./-]+\.sif$`)

// DockerPinned checks the declared image without contacting the daemon.
func (t TaskImage) DockerPinned() bool {
	return imageID.MatchString(t.Image) && strings.HasSuffix(t.Image, "@sha256:"+t.SHA256)
}

// ImageAdmission shares successful SIF measurements during one serial site load.
// Execution always starts a fresh check, even for a previously admitted Site.
type ImageAdmission struct{ sifs map[string]fileStamp }

func (s Site) CheckImages(ctx context.Context, processes map[string]bool) error {
	return new(ImageAdmission).CheckTasks(ctx, s, processes)
}

// TaskBindings verifies the exact process set and immutable image coordinates
// without probing a runtime. A catalog preview never opens images.
func (s Site) TaskBindings(processes map[string]bool) (map[string]TaskImage, error) {
	if s.Engine != "nextflow" || !ID.MatchString(s.Version) || s.Image != "" || s.ImageSHA != "" || len(processes) == 0 || len(processes) != len(s.TaskImages) {
		return nil, fs.ErrInvalid
	}
	// Reject even an equal-size substitution before opening a SIF or
	// contacting the Docker client, regardless of map iteration order.
	seen := map[string]TaskImage{}
	for name, ref := range s.TaskImages {
		if !processes[name] || !selector.MatchString(name) || !SHA.MatchString(ref.SHA256) {
			return nil, fs.ErrInvalid
		}
		if old, ok := seen[ref.Image]; ok {
			if old != ref {
				return nil, fs.ErrInvalid
			}
			continue
		}
		switch s.Runtime {
		case "docker":
			if !ref.DockerPinned() {
				return nil, fs.ErrInvalid
			}
		case "apptainer":
			if !sifPath.MatchString(ref.Image) || filepath.Clean(ref.Image) != ref.Image {
				return nil, fs.ErrInvalid
			}
		default:
			return nil, fs.ErrInvalid
		}
		seen[ref.Image] = ref
	}
	return seen, nil
}

func (a *ImageAdmission) CheckTasks(ctx context.Context, s Site, processes map[string]bool) error {
	seen, err := s.TaskBindings(processes)
	if err != nil {
		return err
	}
	for _, ref := range seen {
		switch s.Runtime {
		case "docker":
			if _, err := docker(ctx, "image", "inspect", "--format", "{{.Id}}", ref.Image); err != nil {
				return err
			}
		case "apptainer":
			root, err := safefs.Open(safefs.Reference, filepath.Dir(ref.Image), safefs.Options{})
			if err != nil {
				return err
			}
			f, err := root.Read(filepath.Base(ref.Image))
			_ = root.Close()
			if err != nil {
				return err
			}
			if err := a.checkSIF(f, ref); err != nil {
				return err
			}
		default:
			return fs.ErrInvalid
		}
	}
	return nil
}

// CheckSingleSIF preserves the single-image probe's path policy. Nextflow
// always reopens each task image through safefs before consulting the same stamps.
func (a *ImageAdmission) CheckSingleSIF(s Site) error {
	f, err := os.Open(s.Image)
	if err != nil {
		return err
	}
	return a.checkSIF(f, TaskImage{s.Image, s.ImageSHA})
}

func (a *ImageAdmission) checkSIF(f *os.File, ref TaskImage) error {
	before, err := f.Stat()
	if err != nil || !before.Mode().IsRegular() {
		_ = f.Close()
		return fs.ErrInvalid
	}
	want := fileStamp{Size: before.Size(), Identity: pack.FileStamp(before), SHA: ref.SHA256}
	if prior, ok := a.sifs[ref.Image]; ok {
		if f.Close() != nil || prior != want {
			return fs.ErrInvalid
		}
		return nil
	}
	h := sha256.New()
	n, err := io.Copy(h, io.LimitReader(f, want.Size+1))
	after, statErr := f.Stat()
	if errors.Join(err, statErr, f.Close()) != nil || n != want.Size || after.Size() != n ||
		pack.FileStamp(after) != want.Identity || fmt.Sprintf("%x", h.Sum(nil)) != want.SHA {
		return fs.ErrInvalid
	}
	if a.sifs == nil {
		a.sifs = make(map[string]fileStamp)
	}
	a.sifs[ref.Image] = want
	return nil
}

func programSHA(name string) (string, error) {
	root, err := safefs.Open(safefs.Reference, filepath.Dir(name), safefs.Options{})
	if err != nil {
		return "", err
	}
	defer func() { _ = root.Close() }()
	data, err := pack.Read(root, filepath.Base(name), 32<<20)
	return pack.Digest(data), err
}
func (s Site) LauncherSHA() (string, error) { return programSHA(s.Program) }

func (d *Local) CheckLaunch(run, digest string) error {
	if !SHA.MatchString(digest) {
		return fs.ErrInvalid
	}
	p, err := d.taskPlan(run, digest)
	if err != nil || p.Source != d.Source {
		return fs.ErrInvalid
	}
	if err = d.checkPrograms(p); err != nil {
		return err
	}
	if err = d.checkImages(p.Processes); err != nil {
		return err
	}
	return d.Site.CheckApptainerPath()
}

func (d *Local) checkPrograms(p TracePlan) error {
	if p.Source.Commit != "" {
		if p.Source.Check(d.Site.Entry) != nil {
			return fs.ErrInvalid
		}
	} else if entry, err := programSHA(d.Site.Entry); err != nil || entry != p.Entry {
		return fs.ErrInvalid
	}
	launcher, err := d.Site.LauncherSHA()
	if err != nil || launcher != p.Launcher {
		return fs.ErrInvalid
	}
	return nil
}

func (d *Local) checkImages(approved pack.ProcessInventory) error {
	processes := approved.Names()
	if approved == nil {
		// Older plans bind the exact preflight site by digest only.
		for name := range d.Site.TaskImages {
			processes[name] = true
		}
	}
	ctx, cancel := context.WithTimeout(context.Background(), 30*time.Second)
	defer cancel()
	return d.Site.CheckImages(ctx, processes)
}

func (s Site) nextflowConfig(outputs map[string]bool) []byte {
	var cfg strings.Builder
	if s.IncludeNextflowConfig && s.NextflowProfile == "" {
		cfg.WriteString("includeConfig \"${projectDir}/nextflow.config\"\n")
	}
	cfg.WriteString("process.executor='local'\nprocess.cache='standard'\ntrace.raw=true\ntrace.fields='" + traceFields + "'\n")
	if s.Runtime == "docker" {
		if s.NextflowProfile != "" {
			cfg.WriteString("apptainer.enabled=false\n")
		}
		// Leave the scoped containers available for a terminal inspection.
		// The label changes per launch without rewriting the cache config.
		fmt.Fprintf(&cfg, `docker.enabled=true
docker.remove=false
docker.runOptions="--network=none --pull=never --cap-drop=ALL --security-opt=no-new-privileges --user %d:%d --label helixweave.task=${System.getenv('HW_SCOPE')}"
`, os.Getuid(), os.Getgid())
	} else {
		if s.NextflowProfile != "" {
			cfg.WriteString("docker.enabled=false\n")
		}
		cfg.WriteString("apptainer.enabled=true\napptainer.autoMounts=true\nprocess.stageInMode='copy'\napptainer.runOptions='--containall --cleanenv --no-home --net --network none'\n")
	}
	// Nextflow emits links only for declared task outputs, including hits.
	// The per-Attempt destination is diagnostic and stays out of cache keys.
	// Internal tasks can share a tag or have arbitrary private labels.
	// Never construct a publication path from those labels.
	const publish = `    publishDir = [path: { System.getenv('HW_OUTPUTS') + '/' + task.process + '/' + (task.tag ?: '-').toString().getBytes('UTF-8').encodeHex() }, mode: 'symlink', overwrite: false, failOnError: true]
`
	cfg.WriteString("process {\n")
	if outputs == nil {
		cfg.WriteString("  withName: '.*' {\n" + publish + "  }\n")
	}
	for _, name := range slices.Sorted(maps.Keys(s.TaskImages)) {
		fmt.Fprintf(&cfg, "  withName: '%s' { container = '%s'", name, s.TaskImages[name].Image)
		if outputs[name] {
			cfg.WriteString("\n" + publish + "  }\n")
		} else {
			cfg.WriteString(" }\n")
		}
	}
	cfg.WriteString("}\n")
	return []byte(cfg.String())
}

type containerFact struct {
	Workdir, Image, ID, ImageID, ExpectedID string
	Exit                                    int
}

// Each batch has at most 8 KiB of ID text. Project only the evidence we
// need and quote strings so a work directory cannot introduce another row.
const taskBatch = 128
const taskFormat = `{"ID":{{json .Id}},"Label":{{json (index .Config.Labels "helixweave.task")}},` +
	`"Status":{{json .State.Status}},"Exit":{{json .State.ExitCode}},` +
	`"Image":{{json .Config.Image}},"Workdir":{{json .Config.WorkingDir}},"ImageID":{{json .Image}}}`

func (d *Local) inspectTasks(ctx context.Context, label string, ids []string) ([]containerFact, error) {
	if len(ids) > 4096 {
		return nil, ErrUnknown
	}
	positions := make(map[string]int, len(ids))
	for j, id := range ids {
		if _, dup := positions[id]; dup || !SHA.MatchString(id) {
			return nil, ErrUnknown
		}
		positions[id] = j
	}
	facts := make([]containerFact, len(ids))
	for start := 0; start < len(ids); start += taskBatch {
		end := min(start+taskBatch, len(ids))
		args := []string{"inspect", "--type", "container", "--format", taskFormat}
		info, err := d.docker(ctx, append(args, ids[start:end]...)...)
		if err != nil {
			return nil, ErrUnknown
		}
		rows := strings.Split(info, "\n")
		if len(rows) != end-start {
			return nil, ErrUnknown
		}
		for _, line := range rows {
			var row struct {
				ID, Label, Status, Image, ImageID string
				Workdir                           *string
				Exit                              *int
			}
			if json.Unmarshal([]byte(line), &row) != nil || row.Label != label || row.Status == "" {
				return nil, ErrUnknown
			}
			j, ok := positions[row.ID]
			if !ok || j < start || j >= end || facts[j].ID != "" {
				return nil, ErrUnknown
			}
			if row.Status != "exited" {
				_ = d.stopContainer(ctx, row.ID)
				return nil, ErrUnknown
			}
			if row.Exit == nil || *row.Exit < 0 || row.Workdir == nil || row.Image == "" || !SHA.MatchString(strings.TrimPrefix(row.ImageID, "sha256:")) {
				return nil, ErrUnknown
			}
			facts[j] = containerFact{Workdir: *row.Workdir, Image: row.Image, ID: row.ID, Exit: *row.Exit, ImageID: row.ImageID}
		}
	}
	return facts, nil
}

// The head can exit before its last container. Keep the SQL lease and retry
// on any uncertainty. No socket or controller FD is passed into a task.
func (d *Local) finishTasks(ctx context.Context, h Handle, r Reconciliation) (Reconciliation, error) {
	ctx, cancel := context.WithTimeout(ctx, 30*time.Second)
	defer cancel()
	label := h.containerName()
	list, err := d.docker(ctx, "ps", "--all", "--quiet", "--no-trunc", "--filter", "label=helixweave.task="+label)
	if err != nil {
		return r, err
	}
	ids := strings.Fields(list)
	facts, err := d.inspectTasks(ctx, label, ids)
	if err != nil {
		return r, err
	}
	resolved := map[string]string{}
	for j, f := range facts {
		if _, ok := resolved[f.Image]; !ok && imageID.MatchString(f.Image) {
			resolved[f.Image], err = d.docker(ctx, "image", "inspect", "--format", "{{.Id}}", f.Image)
			if err != nil || !SHA.MatchString(strings.TrimPrefix(resolved[f.Image], "sha256:")) {
				return r, ErrUnknown
			}
		}
		facts[j].ExpectedID = resolved[f.Image]
	}
	if ctx.Err() != nil {
		return r, ErrUnknown
	}
	complete := r
	complete.Drained, complete.InventoryComplete, complete.ObservedAt = true, true, time.Now().UTC()
	complete.Containers = facts
	raw, err := json.Marshal(complete)
	if err != nil || len(raw) > maxReceiptBytes {
		return r, ErrUnknown
	}
	if err = d.DB.Write(area(h)+"/exit", bytes.NewReader(raw), true); err != nil {
		return r, err
	}
	for batch := range slices.Chunk(ids, taskBatch) {
		d.removeContainers(batch...)
	}
	return complete, nil
}
