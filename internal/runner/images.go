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
	"strconv"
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

// The head can exit before its last container. Keep the SQL lease and retry
// on any uncertainty. No socket or controller FD is passed into a task.
func (d *Local) finishTasks(ctx context.Context, h Handle, r Reconciliation) (Reconciliation, error) {
	ctx, cancel := context.WithTimeout(ctx, 30*time.Second)
	defer cancel()
	label := h.containerName()
	ids, err := d.docker(ctx, "ps", "--all", "--quiet", "--no-trunc", "--filter", "label=helixweave.task="+label)
	if err != nil {
		return r, err
	}
	var facts []containerFact
	resolved := map[string]string{}
	for _, id := range strings.Fields(ids) {
		if !SHA.MatchString(id) || len(facts) >= 4096 {
			return r, ErrUnknown
		}
		info, err := d.docker(ctx, "inspect", "--type", "container", "--format", `{{index .Config.Labels "helixweave.task"}}{{"\t"}}{{.State.Status}}{{"\t"}}{{.State.ExitCode}}{{"\t"}}{{.Config.Image}}{{"\t"}}{{.Config.WorkingDir}}{{"\t"}}{{.Image}}`, id)
		fields := strings.Split(info, "\t")
		if err != nil || len(fields) != 6 || fields[0] != label {
			return r, ErrUnknown
		}
		if fields[1] != "exited" {
			_ = d.stopContainer(ctx, id)
			return r, ErrUnknown
		}
		code, err := strconv.Atoi(fields[2])
		if err != nil || code < 0 {
			return r, ErrUnknown
		}
		ref := fields[3]
		if _, ok := resolved[ref]; !ok && imageID.MatchString(ref) {
			resolved[ref], err = d.docker(ctx, "image", "inspect", "--format", "{{.Id}}", ref)
			if err != nil || resolved[ref] == "" {
				return r, ErrUnknown
			}
		}
		facts = append(facts, containerFact{Workdir: fields[4], Image: ref, ID: id, Exit: code, ImageID: fields[5], ExpectedID: resolved[ref]})
	}
	r.Drained, r.InventoryComplete, r.ObservedAt = true, true, time.Now().UTC()
	r.Containers = facts
	raw, err := json.Marshal(r)
	if err != nil {
		return r, err
	}
	if err = d.DB.Write(area(h)+"/exit", bytes.NewReader(raw), true); err != nil {
		return r, err
	}
	for _, f := range facts {
		d.removeContainer(f.ID)
	}
	return r, nil
}
