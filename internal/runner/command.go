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
	"path/filepath"
	"regexp"

	"strconv"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

var sessionID = regexp.MustCompile(`^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$`)
var imageID = regexp.MustCompile(`^[a-z0-9][a-z0-9./:_-]*@sha256:[0-9a-f]{64}$`)

// Materialize installs admitted input bytes exactly once. Resume reopens every
// input and validates its bytes without touching file mtimes.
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
	base := "runs/" + i.Run + "/cache"
	if i.Parent == "" {
		if err := d.createCache(i, base); err != nil {
			return err
		}
		for _, p := range []string{"config", "launch", "work/tmp", "out", "home", "nxf-home", "tmp", "nfmeta"} {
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
		config := ""
		if _, ok := inputs["scientific.config"]; ok {
			config = "includeConfig 'scientific.config'\n"
		}
		files["nextflow.config"] = []byte(config + "process.executor='local'\nprocess.cache='standard'\ntrace.fields='task_id,hash,process,name,attempt,status,exit,workdir,tag'\n")
	}
	files["envelope"] = []byte(i.Envelope)
	for key, b := range files {
		name := base + "/config/" + key
		if i.Parent == "" {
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
	return d.sealInputs(i, files)
}
func (d *Local) command(i LaunchIntent) ([]string, string, error) {
	if _, err := d.checkInputs(i); err != nil {
		return nil, "", err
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
	launch := cache + "/launch"
	site := d.Site
	if !filepath.IsAbs(site.Program) || !filepath.IsAbs(site.Entry) || strings.ContainsAny(site.Entry, ",:\n") {
		return nil, "", fs.ErrInvalid
	}
	name := "hw-" + pack.Digest([]byte(i.Run))[:20] + "-a" + strconv.FormatInt(i.Number, 10)
	engine := []string{site.Program}
	switch i.Engine {
	case "nextflow":
		engine = append(engine, "-C", cache+"/config/nextflow.config", "-log", diag+"/engine.log", "run", site.Entry, "-name", name, "-work-dir", cache+"/work", "-params-file", cache+"/config/params.json", "--outdir", cache+"/out", "-with-trace", diag+"/trace.tsv", "-with-report", diag+"/report.html", "-with-timeline", diag+"/timeline.html", "-with-dag", diag+"/dag.dot")
		if i.Parent != "" {
			if !sessionID.MatchString(i.Session) || !d.historyHas(i, i.Session) {
				return nil, "", errors.New("resume session unavailable")
			}
			for _, p := range []string{"nfmeta/cache/" + i.Session + "/db", "work"} {
				f, e := d.Work.Directory(base + "/cache/" + p)
				if e != nil {
					return nil, "", e
				}
				_ = f.Close()
			}
			priorName := "hw-" + pack.Digest([]byte(i.Run))[:20] + "-a" + strconv.FormatInt(i.Number-1, 10)
			index, e := d.Work.Read(base + "/cache/nfmeta/cache/" + i.Session + "/index." + priorName)
			if e != nil {
				return nil, "", e
			}
			_ = index.Close()
			engine = append(engine, "-resume", i.Session)
		}
	case "snakemake":
		engine = append(engine, "--snakefile", site.Entry, "--directory", launch, "--configfile", cache+"/config/params.json", "--cores", "1")
		if i.Parent != "" {
			f, e := d.Work.Directory(base + "/cache/launch/.snakemake/metadata")
			if e != nil {
				return nil, "", e
			}
			_ = f.Close()
			engine = append(engine, "--rerun-incomplete")
		}
	case "custom":
		if i.Parent != "" {
			return nil, "", errors.New("engine has no resume capability")
		}
		if d.FileOutputs {
			// Keep legacy stdout engines in launch/. Raw named files are
			// attempt-private and follow the ordinary work-cache lifecycle.
			if err := d.Work.Mkdir(base + "/cache/launch/" + i.Attempt); err != nil {
				return nil, "", err
			}
			launch += "/" + i.Attempt
		}
		engine = append(engine, site.Entry)
	default:
		return nil, "", fs.ErrInvalid
	}
	vars := []string{"PATH=/usr/local/bin:/usr/bin:/bin", "HOME=" + cache + "/home", "TMPDIR=" + cache + "/tmp", "NXF_HOME=" + cache + "/nxf-home", "NXF_CACHE_DIR=" + cache + "/nfmeta", "NXF_TEMP=" + cache + "/work/tmp", "NXF_OFFLINE=true", "LANG=C", "TZ=UTC"}
	inner := append([]string{"/usr/bin/env", "-i", "-C", launch}, vars...)
	inner = append(inner, engine...)
	switch site.Runtime {
	case "local":
		return inner, root, nil
	case "docker":
		if !imageID.MatchString(site.Image) {
			return nil, "", fs.ErrPermission
		}
		h := handle(i)
		args := dockerArgs("run", "--pull=never", "--network=none", "--read-only", "--cap-drop=ALL", "--security-opt=no-new-privileges", "--user", fmt.Sprintf("%d:%d", os.Getuid(), os.Getgid()), "--name", h.containerName(), "--label", "helixweave.scope="+h.containerName(), "--mount", "type=bind,src="+cache+",dst="+cache, "--mount", "type=bind,src="+cache+"/config,dst="+cache+"/config,readonly", "--mount", "type=bind,src="+diag+",dst="+diag, "--mount", "type=bind,src="+site.Entry+",dst="+site.Entry+",readonly", "--entrypoint", inner[0], "-i")
		if i.Engine == "custom" {
			args = append(args, "--mount", "type=bind,src="+launch+"/plan,dst="+launch+"/plan,readonly")
		}
		args = append(args, site.Image)
		return append(args, inner[1:]...), root, nil
	case "apptainer":
		if !filepath.IsAbs(site.Image) || !SHA.MatchString(site.ImageSHA) {
			return nil, "", fs.ErrPermission
		}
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
		binds := cache + "," + cache + "/config:" + cache + "/config:ro," + diag + "," + site.Entry + ":" + site.Entry + ":ro"
		if i.Engine == "custom" {
			binds += "," + launch + "/plan:" + launch + "/plan:ro"
		}
		args := []string{"/usr/bin/env", "-i", "PATH=/usr/bin:/bin", "HOME=" + cache + "/home", "TMPDIR=" + cache + "/tmp", "/usr/bin/apptainer", "exec", "--containall", "--net", "--network", "none", "--cleanenv", "--no-home", "--no-mount", "hostfs,bind-paths,cwd", "--bind", binds, site.Image}
		return append(args, inner...), root, nil
	default:
		return nil, "", fs.ErrPermission
	}
}
func dockerArgs(args ...string) []string {
	return append([]string{"/usr/bin/env", "-i", "PATH=/usr/bin:/bin", "/usr/bin/docker", "--host", "unix:///var/run/docker.sock"}, args...)
}
func docker(ctx context.Context, args ...string) (string, error) {
	argv := dockerArgs(args...)
	data, err := exec.CommandContext(ctx, argv[0], argv[1:]...).Output()
	return strings.TrimSpace(string(data)), err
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
	raw, err := pack.Read(d.DB, area(h)+"/docker-local-exit", 8192)
	if errors.Is(err, fs.ErrNotExist) {
		return prior, nil
	}
	var local Reconciliation
	if err != nil || json.Unmarshal(raw, &local) != nil || local.Scope != h.Scope {
		return prior, ErrUnknown
	}
	ctx, cancel := context.WithTimeout(ctx, 20*time.Second)
	defer cancel()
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
		err = stopContainer(ctx, id)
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
	removeContainer(id)
	return local, nil
}

func removeContainer(id string) {
	ctx, cancel := context.WithTimeout(context.Background(), 12*time.Second)
	defer cancel()
	_, _ = docker(ctx, "rm", id)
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

func stopContainer(ctx context.Context, id string) error {
	// Only an independent terminal observation acknowledges the stop request.
	_, err := docker(ctx, "stop", "--time", "5", id)
	return err
}
func (d *Local) history(i LaunchIntent) [][]string {
	// history records the run name and session UUID as separate tab fields.
	b, e := pack.Read(d.Work, "runs/"+i.Run+"/cache/nfmeta/history", 8<<20)
	if e != nil {
		return nil
	}
	var rows [][]string
	for _, line := range strings.Split(string(b), "\n") {
		rows = append(rows, strings.Split(line, "\t"))
	}
	return rows
}
func (d *Local) historyHas(i LaunchIntent, session string) bool {
	prior := i
	prior.Number--
	return d.nextflowSession(prior) == session
}
func (d *Local) nextflowSession(i LaunchIntent) string {
	name := "hw-" + pack.Digest([]byte(i.Run))[:20] + "-a" + strconv.FormatInt(i.Number, 10)
	var found string
	for _, row := range d.history(i) {
		if len(row) != 7 || row[2] != name {
			continue
		}
		if found != "" || !sessionID.MatchString(row[5]) {
			return ""
		}
		found = row[5]
	}
	return found
}

func (d *Local) planDir(i LaunchIntent) string {
	view := "cache/launch"
	if d.FileOutputs {
		view += "/" + i.Attempt
	}
	return view + "/plan"
}

func (d *Local) stagePlan(i LaunchIntent) error {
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
