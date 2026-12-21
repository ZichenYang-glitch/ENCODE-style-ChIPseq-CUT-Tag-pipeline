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
	"os"
	"os/exec"
	"path"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"golang.org/x/sys/unix"
)

var sessionID = regexp.MustCompile(`^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$`)
var imageID = regexp.MustCompile(`^[a-z0-9][a-z0-9./:_-]*@sha256:[0-9a-f]{64}$`)

const enginePath = "/usr/local/bin:/usr/bin:/bin"
const defaultApptainer = "/usr/bin/apptainer"

// DockerProgram is fixed for both local Docker checks and execution.
const DockerProgram = "/usr/bin/docker"

var cacheDirs = []string{"config", "launch", "work/tmp", "out", "home", "nxf-home", "tmp", "nfmeta"}

func engineEnv(cache string) []string {
	return []string{"PATH=" + enginePath, "HOME=" + cache + "/home", "TMPDIR=" + cache + "/tmp", "NXF_HOME=" + cache + "/nxf-home", "NXF_CACHE_DIR=" + cache + "/nfmeta", "NXF_TEMP=" + cache + "/work/tmp", "NXF_OFFLINE=true", "LANG=C", "TZ=UTC"}
}

// Only omission selects the default. Nextflow accepts "standard" even
// when the project never declared a profile with that name.
type NextflowProfile string

func (p *NextflowProfile) UnmarshalJSON(raw []byte) error {
	var name string
	if json.Unmarshal(raw, &name) != nil || !ID.MatchString(name) || name == "standard" {
		return errors.New("NextflowProfile must name a single non-default profile")
	}
	*p = NextflowProfile(name)
	return nil
}

func (s Site) nextflowArgs(config string, args ...string) []string {
	if s.NextflowProfile != "" {
		// Profiles are applied after includeConfig within a file. Give
		// the site its own last layer in the same exclusive -C list.
		config = filepath.Join(filepath.Dir(s.Entry), "nextflow.config") + "," + config
		args = append(args, "-profile", string(s.NextflowProfile))
	}
	return append([]string{s.Program, "-C", config}, args...)
}

// CheckNextflowConfig runs once before sealing the plan. Replay and resume
// bind the same checked source, launcher and private Site via the trace plan.
func (d *Local) CheckNextflowConfig(ctx context.Context) error {
	s := d.Site
	if d.Source.Commit != "" && d.Source.Check(s.Entry) != nil {
		return fs.ErrInvalid
	}
	if s.NextflowProfile == "" {
		return nil
	}
	if d.Source.Commit == "" || !s.IncludeNextflowConfig || !filepath.IsAbs(s.Program) || strings.ContainsAny(s.Entry, ",:\n") {
		return fs.ErrInvalid
	}
	dir, err := os.MkdirTemp("", "helixweave-nextflow-")
	if err != nil {
		return err
	}
	defer func() { _ = os.RemoveAll(dir) }()
	if !filepath.IsAbs(dir) || strings.ContainsAny(dir, ",:\n") {
		return fs.ErrInvalid
	}
	for _, sub := range cacheDirs {
		if err := os.MkdirAll(filepath.Join(dir, sub), 0700); err != nil {
			return err
		}
	}
	config := filepath.Join(dir, "config/nextflow.config")
	if err := os.WriteFile(config, s.nextflowConfig(d.OutputProcesses), 0600); err != nil {
		return err
	}
	argv := append([]string{"/usr/bin/env", "-i", "-C", dir + "/launch"}, engineEnv(dir)...)
	argv = append(argv, s.nextflowArgs(config, "config", s.Entry, "-value", "process.executor")...)
	ctx, cancel := context.WithTimeout(ctx, 30*time.Second)
	defer cancel()
	var out bytes.Buffer
	if _, err := proctree.Run(ctx, s.Config, argv, nil, &out, io.Discard); err != nil || strings.TrimSpace(out.String()) != "local" {
		return fs.ErrInvalid
	}
	return nil
}

func executable(name string) bool {
	f, err := os.Stat(name)
	return err == nil && f.Mode().IsRegular() && unix.Access(name, unix.X_OK) == nil
}

// HostProgramReady checks execute access with the controller's real UID and GID.
func (s Site) HostProgramReady() bool { return executable(s.Program) }

// CheckApptainerPath validates only an explicit site override, independently
// of the controller's PATH.
func (s Site) CheckApptainerPath() error {
	p := s.ApptainerPath
	if s.Runtime != "apptainer" || p == "" {
		return nil
	}
	if !filepath.IsAbs(p) || filepath.Clean(p) != p || filepath.Base(p) != "apptainer" || strings.ContainsAny(p, ":\r\n") {
		return fs.ErrInvalid
	}
	dir, err := os.Lstat(filepath.Dir(p))
	if err != nil || !dir.IsDir() || dir.Mode()&0022 != 0 || !executable(p) {
		return fs.ErrPermission
	}
	return nil
}

func (s Site) ApptainerReady() bool {
	if s.ApptainerPath != "" {
		return s.CheckApptainerPath() == nil
	}
	if s.Engine != "nextflow" {
		return executable(defaultApptainer)
	}
	for _, dir := range filepath.SplitList(enginePath) {
		if executable(filepath.Join(dir, "apptainer")) {
			return true
		}
	}
	return false
}

// Materialize installs admitted bytes once. Reopening a sealed reservation
// must not even create a temporary file in the sealed configuration directory.
func (d *Local) Materialize(i LaunchIntent, inputs map[string][]byte) error {
	if !d.admissible(i) || d.CheckMaterialize == nil {
		return fs.ErrPermission
	}
	if err := d.DB.EnsureDir("locks/" + i.Run); err != nil {
		return err
	}
	lock, err := d.DB.Lock("locks/"+i.Run+"/work.lock", false, true)
	if err != nil {
		return err
	}
	defer func() { _ = lock.Close() }()
	if err := d.CheckMaterialize(context.Background(), i); err != nil {
		return err
	}
	if d.Source != (pack.GitSource{}) {
		p, err := d.taskPlan(i.Run, "")
		if err != nil || d.checkPrograms(p) != nil {
			return fs.ErrInvalid
		}
	}
	base := "runs/" + i.Run + "/cache"
	initial := i.Parent == ""
	if d.selected != nil && !d.permitsView(i) {
		return fs.ErrInvalid
	}
	if i.Engine == "nextflow" || d.selected != nil {
		if _, view, err := d.readSeal(i); err == nil {
			if (view != nil) != (d.selected != nil) {
				return fs.ErrInvalid
			}
			initial = false
		} else if !initial || !errors.Is(err, fs.ErrNotExist) {
			return err
		}
	}
	if initial {
		if err := d.createCache(i, base); err != nil {
			return err
		}
		for _, p := range cacheDirs {
			if p == "launch" && d.selected != nil && !d.FileOutputs {
				continue // exclusive creation with the selected inputs
			}
			if err := d.Work.EnsureDir(base + "/" + p); err != nil {
				return err
			}
		}
	}
	files := make(map[string][]byte, len(inputs)+1)
	for key, b := range inputs {
		if !pack.ValidPlanMember(key) {
			return fs.ErrInvalid
		}
		files[key] = b
	}
	if i.Engine == "nextflow" {
		layout := d.PlanFiles.ForDriver(i.Engine)
		if len(inputs) != 2 || inputs[filepath.Base(layout.Parameters)] == nil || inputs[filepath.Base(layout.SampleSheet)] == nil {
			return fs.ErrInvalid
		}
		files["nextflow.config"] = d.Site.nextflowConfig(d.OutputProcesses)
	}
	files["envelope"] = []byte(i.Envelope)
	for key, b := range files {
		name := base + "/config/" + key
		if initial {
			err := d.Work.Write(name, bytes.NewReader(b), false)
			if err == nil {
				continue
			}
			if !errors.Is(err, fs.ErrExist) {
				return err
			}
		}
		got, err := pack.Read(d.Work, name, int64(len(b)))
		if err != nil || !bytes.Equal(got, b) {
			return errors.New("execution cache drift")
		}
	}
	view, err := d.materializeView(i, initial)
	if err != nil {
		return err
	}
	return d.sealInputs(i, files, view, initial)
}

// CheckCommandBindings checks the command's static requirements without
// opening images or running programs. Nextflow binds images per task.
func (s Site) CheckCommandBindings() error {
	if !filepath.IsAbs(s.Program) {
		return errors.New("SiteProfile.Program must be an absolute path")
	}
	if !filepath.IsAbs(s.Entry) || strings.ContainsAny(s.Entry, ",:\n") {
		return errors.New("SiteProfile.Entry must be an absolute path without commas, colons or newlines")
	}
	if s.Engine == "nextflow" || s.Runtime == "local" {
		return nil
	}
	switch s.Runtime {
	case "docker":
		if !imageID.MatchString(s.Image) {
			return errors.New("SiteProfile.Image must pin a Docker image by SHA-256")
		}
	case "apptainer":
		if !filepath.IsAbs(s.Image) {
			return errors.New("SiteProfile.Image must be an absolute SIF path")
		}
		if !SHA.MatchString(s.ImageSHA) {
			return errors.New("SiteProfile.ImageSHA must contain the approved SIF digest")
		}
	default:
		return errors.New("SiteProfile.Runtime must be local, docker or apptainer")
	}
	return nil
}

func (d *Local) command(i LaunchIntent) ([]string, string, error) {
	inputs, err := d.checkInputs(i)
	if err != nil {
		return nil, "", err
	}
	if (inputs.View != nil) != (d.selected != nil) {
		return nil, "", fs.ErrInvalid
	}
	base := "runs/" + i.Run
	envBytes, err := pack.Read(d.Work, base+"/cache/config/envelope", 64)
	if err != nil || string(envBytes) != i.Envelope {
		return nil, "", errors.New("cache envelope mismatch")
	}
	if err = d.Work.EnsureDir(base + "/attempts"); err != nil {
		return nil, "", err
	}
	if err = d.Work.Mkdir(base + "/attempts/" + i.Attempt); err != nil {
		return nil, "", err
	}
	dir, err := d.Work.Directory(base)
	if err != nil {
		return nil, "", err
	}
	defer func() { _ = dir.Close() }()
	root, err := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	if err != nil || !filepath.IsAbs(root) || strings.ContainsAny(root, ",:\n") {
		return nil, "", fs.ErrInvalid
	}
	cache := root + "/cache"
	diag := root + "/attempts/" + i.Attempt
	launch := root + "/" + d.launchDir(i)
	site := d.Site
	if err := site.CheckCommandBindings(); err != nil {
		return nil, "", err
	}
	name := runName(i)
	if i.Parent != "" && !d.Capabilities().Resume {
		return nil, "", errors.New("engine has no resume capability")
	}
	if d.FileOutputs && inputs.View == nil {
		// With selected files, materializeView already created the exclusive Attempt directory.
		if err := d.createLaunch(i); err != nil {
			return nil, "", err
		}
	}
	engine := []string{site.Program}
	switch i.Engine {
	case "nextflow":
		engine = site.nextflowArgs(cache+"/config/nextflow.config", "-log", diag+"/engine.log", "run", site.Entry, "-offline", "-name", name, "-work-dir", cache+"/work", "-params-file", launch+"/"+d.PlanFiles.ForDriver(i.Engine).Parameters, "-with-trace", diag+"/trace.tsv", "-with-report", diag+"/report.html", "-with-timeline", diag+"/timeline.html", "-with-dag", diag+"/dag.dot")
		if i.Parent != "" {
			engine = append(engine, "-resume", i.Session)
		}
	case "snakemake":
		config := cache + "/config/params.json"
		if d.FileOutputs {
			config = launch + "/" + d.PlanFiles.ForDriver(i.Engine).Parameters
		}
		engine = append(engine, "--snakefile", site.Entry, "--directory", launch, "--configfile", config, "--cores", "1")
		if i.Parent != "" {
			f, e := d.Work.Directory(base + "/cache/launch/.snakemake/metadata")
			if e != nil {
				return nil, "", e
			}
			_ = f.Close()
			engine = append(engine, "--rerun-incomplete")
		}
	case "custom":
		engine = append(engine, site.Entry)
	default:
		return nil, "", fs.ErrInvalid
	}
	vars := engineEnv(cache)
	if i.Engine == "nextflow" {
		if err := d.CheckLaunch(i.Run, inputs.TraceSHA); err != nil {
			return nil, "", err
		}
		if i.Parent != "" {
			if _, err := d.resumeParent(i, true); err != nil {
				return nil, "", err
			}
		}
		// Nextflow resolves the bare name for every task. A private forwarder
		// keeps a missing installation from falling through to a system copy.
		if site.Runtime == "apptainer" && site.ApptainerPath != "" {
			if err := d.apptainerLauncher(base + "/attempts/" + i.Attempt + "/bin"); err != nil {
				return nil, "", err
			}
			vars[0] = "PATH=" + diag + "/bin:" + enginePath
		}
		vars = append(vars, "HW_OUTPUTS="+diag+"/outputs", "HW_SCOPE="+handle(i).containerName(), "NXF_APPTAINER_CACHEDIR="+cache+"/nxf-home")
	}
	inner := append([]string{"/usr/bin/env", "-i", "-C", launch}, vars...)
	inner = append(inner, engine...)
	if i.Engine == "nextflow" || site.Runtime == "local" {
		return inner, root, nil
	}
	var readOnly []string
	if d.selected != nil {
		// Bind each selected subtree once. Never let a filename add mount options.
		for _, top := range d.selected.mounts {
			if strings.ContainsAny(top, ",\"") || strings.TrimSpace(top) != top {
				return nil, "", fs.ErrInvalid
			}
			readOnly = append(readOnly, top)
		}
	}
	if d.stagesPlan() {
		readOnly = append(readOnly, "plan")
	}
	switch site.Runtime {
	case "docker":
		h := handle(i)
		args := dockerArgs("run", "--pull=never", "--network=none", "--read-only", "--cap-drop=ALL", "--security-opt=no-new-privileges", "--user", fmt.Sprintf("%d:%d", os.Getuid(), os.Getgid()), "--name", h.containerName(), "--label", "helixweave.scope="+h.containerName(), "--mount", "type=bind,src="+cache+",dst="+cache, "--mount", "type=bind,src="+cache+"/config,dst="+cache+"/config,readonly", "--mount", "type=bind,src="+diag+",dst="+diag, "--mount", "type=bind,src="+site.Entry+",dst="+site.Entry+",readonly", "--entrypoint", inner[0], "-i")
		for _, name := range readOnly {
			src := launch + "/" + name
			args = append(args, "--mount", "type=bind,src="+src+",dst="+src+",readonly")
		}
		args = append(args, site.Image)
		return append(args, inner[1:]...), root, nil
	case "apptainer":
		f, e := os.Open(site.Image)
		if e != nil {
			return nil, "", e
		}
		h := sha256.New()
		_, e = io.Copy(h, f)
		_ = f.Close()
		if e != nil || fmt.Sprintf("%x", h.Sum(nil)) != site.ImageSHA {
			return nil, "", errors.New("SIF digest mismatch")
		}
		binds := []string{cache, cache + "/config:" + cache + "/config:ro", diag, site.Entry + ":" + site.Entry + ":ro"}
		for _, name := range readOnly {
			src := launch + "/" + name
			binds = append(binds, src+":"+src+":ro")
		}
		if err := site.CheckApptainerPath(); err != nil {
			return nil, "", err
		}
		program := site.ApptainerPath
		if program == "" {
			program = defaultApptainer
		}
		args := []string{"/usr/bin/env", "-i", "PATH=/usr/bin:/bin", "HOME=" + cache + "/home", "TMPDIR=" + cache + "/tmp"}
		// env interprets any word containing '=' as another assignment.
		if strings.Contains(program, "=") {
			args = append(args, "/bin/sh", "-c", `exec "$@"`, "sh")
		}
		args = append(args, program, "exec", "--containall", "--net", "--network", "none", "--cleanenv", "--no-home", "--no-mount", "hostfs,bind-paths,cwd", "--bind", strings.Join(binds, ","), site.Image)
		return append(args, inner...), root, nil
	default:
		return nil, "", fs.ErrPermission
	}
}
func (d *Local) apptainerLauncher(dir string) error {
	if err := d.Work.Mkdir(dir); err != nil {
		return err
	}
	// Nextflow clears most environment variables before running a task.
	// Quote the literal path once and pass the task arguments unchanged.
	program := strings.ReplaceAll(d.Site.ApptainerPath, "'", `'"'"'`)
	script := "#!/bin/sh\nexec '" + program + "' \"$@\"\n"
	name := dir + "/apptainer"
	if err := d.Work.Write(name, strings.NewReader(script), false); err != nil {
		return err
	}
	f, err := d.Work.Read(name)
	if err != nil {
		return err
	}
	defer func() { _ = f.Close() }()
	if err := f.Chmod(0700); err != nil {
		return err
	}
	// Ask the kernel about noexec on the opened file. The proc path also
	// works on Linux 5.6/5.7 without faccessat2 and AT_EMPTY_PATH.
	return unix.Access(fmt.Sprintf("/proc/self/fd/%d", f.Fd()), unix.X_OK)
}

func dockerArgs(args ...string) []string {
	return append([]string{"/usr/bin/env", "-i", "PATH=/usr/bin:/bin", DockerProgram, "--host", "unix:///var/run/docker.sock"}, args...)
}
func docker(ctx context.Context, args ...string) (string, error) {
	argv := dockerArgs(args...)
	data, err := exec.CommandContext(ctx, argv[0], argv[1:]...).Output()
	return strings.TrimSpace(string(data)), err
}

// Bound stdout while reading it, including unexpected daemon output.
// 1 MiB fits the full ps list or 128 projected rows of up to 8 KiB each.
type dockerOutput struct{ text strings.Builder }

func (w *dockerOutput) Write(p []byte) (int, error) {
	if len(p) > 1<<20-w.text.Len() {
		return 0, ErrUnknown
	}
	return w.text.Write(p)
}

func (d *Local) docker(ctx context.Context, args ...string) (string, error) {
	if d.dockerCommand != nil {
		return d.dockerCommand(ctx, args...)
	}
	argv := dockerArgs(args...)
	cmd := exec.CommandContext(ctx, argv[0], argv[1:]...)
	var out dockerOutput
	cmd.Stdout = &out
	err := cmd.Run()
	return strings.TrimSpace(out.text.String()), err
}
func (d *Local) containerID(ctx context.Context, h Handle) (string, error) {
	data, err := docker(ctx, "inspect", "--type", "container", "--format", `{{.Id}} {{index .Config.Labels "helixweave.scope"}}`, h.containerName())
	fields := strings.Fields(data)
	if err != nil || len(fields) != 2 || !SHA.MatchString(fields[0]) || fields[1] != h.containerName() {
		return "", ErrUnknown
	}
	return fields[0], nil
}

// confirmDocker combines a local tree receipt with terminal inventory for
// the scoped container. Never promote a failed or unflushed invocation to success.
func confirmDocker(ctx context.Context, id string, r *Reconciliation) bool {
	state, err := docker(ctx, "inspect", "--format", "{{.State.Status}} {{.State.ExitCode}}", id)
	fields := strings.Fields(state)
	if err != nil || len(fields) != 2 || fields[0] != "exited" {
		return false
	}
	code, err := strconv.Atoi(fields[1])
	if err != nil || code < 0 {
		return false
	}
	if r.Exit != nil && *r.Exit != code {
		r.Exit, r.Status = nil, "unknown"
	}
	r.Drained, r.InventoryComplete = true, true
	r.ObservedAt = time.Now().UTC()
	return true
}

func (d *Local) reconcileDocker(ctx context.Context, h Handle, prior Reconciliation) (Reconciliation, error) {
	raw, err := pack.Read(d.DB, area(h)+"/docker-local-exit", maxReceiptBytes)
	if errors.Is(err, fs.ErrNotExist) {
		return prior, nil
	}
	var local Reconciliation
	if err != nil || json.Unmarshal(raw, &local) != nil || local.Scope != h.Scope {
		return prior, ErrUnknown
	}
	ctx, cancel := context.WithTimeout(ctx, 20*time.Second)
	defer cancel()
	if d.Site.Engine == "nextflow" {
		return d.finishTasks(ctx, h, local)
	}
	id, err := d.containerID(ctx, h)
	if err != nil {
		return prior, err
	}
	if err = d.bindDockerID(h, id); err != nil {
		return prior, err
	}
	if !confirmDocker(ctx, id, &local) {
		request, err := pack.Read(d.DB, area(h)+"/cancel", 4)
		if errors.Is(err, fs.ErrNotExist) {
			return prior, nil
		}
		if err != nil || string(request) != "stop" {
			return prior, ErrUnknown
		}
		err = d.stopContainer(ctx, id)
		if !confirmDocker(ctx, id, &local) {
			return prior, err
		}
	}
	raw, err = json.Marshal(local)
	if err != nil {
		return prior, err
	}
	if err = d.DB.Write(area(h)+"/exit", bytes.NewReader(raw), true); err != nil {
		return prior, err
	}
	d.removeContainers(id)
	return local, nil
}

func (d *Local) removeContainers(ids ...string) {
	ctx, cancel := context.WithTimeout(context.Background(), 12*time.Second)
	defer cancel()
	_, _ = d.docker(ctx, append([]string{"rm"}, ids...)...)
}

// Bind the first verified daemon ID for recovery, including attempts whose
// supervisor could not inspect Docker. A replacement must never receive stop.
func (d *Local) bindDockerID(h Handle, id string) error {
	name := area(h) + "/docker-id"
	raw, err := pack.Read(d.DB, name, 128)
	if errors.Is(err, fs.ErrNotExist) {
		data, _ := json.Marshal(id)
		return d.DB.Write(name, bytes.NewReader(data), false)
	}
	var stored string
	if err != nil || json.Unmarshal(raw, &stored) != nil || stored != id {
		return ErrUnknown
	}
	return d.DB.SyncDirectory(area(h))
}

func (d *Local) stopContainer(ctx context.Context, id string) error {
	// Only an independent terminal observation acknowledges the stop request.
	_, err := d.docker(ctx, "stop", "--time", "5", id)
	return err
}

// Load history once for the whole chain. Duplicate names have no usable session.
func (d *Local) sessions(run string) map[string]string {
	b, e := pack.Read(d.Work, "runs/"+run+"/cache/nfmeta/history", 8<<20)
	if e != nil {
		return nil
	}
	out := map[string]string{}
	for line := range strings.SplitSeq(string(b), "\n") {
		row := strings.Split(line, "\t")
		if len(row) != 7 {
			continue
		}
		if _, exists := out[row[2]]; exists || !sessionID.MatchString(row[5]) {
			out[row[2]] = ""
			continue
		}
		out[row[2]] = row[5]
	}
	return out
}
func runName(i LaunchIntent) string {
	return "hw-" + pack.Digest([]byte(i.Run))[:20] + "-a" + strconv.FormatInt(i.Number, 10)
}
func (d *Local) nextflowSession(i LaunchIntent) string {
	return d.sessions(i.Run)[runName(i)]
}

// NeedsPlanMount mirrors Launch. Container runtimes bind the plan themselves,
// except that the Nextflow head always runs on the host.
func (d *Local) NeedsPlanMount() bool {
	return d.Site.Engine == "nextflow" || d.Site.Runtime == "local" && d.stagesPlan()
}

func (d *Local) stagesPlan() bool {
	return d.Site.Engine == "custom" || d.Site.Engine == "nextflow" || d.FileOutputs
}

func (d *Local) launchDir(i LaunchIntent) string {
	view := "cache/launch"
	if d.FileOutputs {
		view += "/" + i.Attempt
		if i.Engine == "snakemake" && !d.legacySnake {
			view += "/work"
		}
	}
	return view
}

// A named Snakemake run owns its immediate parent as well as its
// working directory. A relative ../ lookup must not see a prior attempt.
func (d *Local) createLaunch(i LaunchIntent) error {
	base := "runs/" + i.Run + "/" + d.launchDir(i)
	if i.Engine == "snakemake" && d.FileOutputs {
		if err := d.Work.Mkdir(path.Dir(base)); err != nil {
			return err
		}
	}
	return d.Work.Mkdir(base)
}
func (d *Local) planDir(i LaunchIntent) string {
	return d.launchDir(i) + "/plan"
}

func (d *Local) stagePlan(i LaunchIntent) error {
	if i.Engine == "nextflow" && i.Parent != "" {
		return d.checkPlan(i, false)
	}
	// Never give the engine a link to the cache or its private envelope.
	view := "runs/" + i.Run + "/" + d.planDir(i)
	if err := d.Work.Mkdir(view); err != nil {
		return err
	}
	layout := d.PlanFiles.ForDriver(i.Engine)
	for _, name := range []string{layout.SampleSheet, layout.Parameters} {
		if name == "" {
			continue
		}
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || !pack.ValidPlanMember(member) {
			return fs.ErrInvalid
		}
		data, err := pack.Read(d.Work, "runs/"+i.Run+"/cache/config/"+member, 2<<20)
		if err != nil {
			return err
		}
		if err = d.Work.Write(view+"/"+member, bytes.NewReader(data), false); err != nil {
			return err
		}
	}
	return d.checkPlan(i, true)
}
