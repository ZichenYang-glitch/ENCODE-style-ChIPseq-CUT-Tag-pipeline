package runner

import (
	"bytes"
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func setup(t *testing.T, engine, rt string) (*Local, LaunchIntent, string) {
	t.Helper()
	dbdir := t.TempDir()
	workdir := t.TempDir()
	db, e := safefs.Open(safefs.Database, dbdir, safefs.Options{TemporaryCI: true})
	if e != nil {
		t.Fatal(e)
	}
	t.Cleanup(func() { _ = db.Close() })
	work, e := safefs.Open(safefs.Work, workdir, safefs.Options{TemporaryCI: true})
	if e != nil {
		t.Fatal(e)
	}
	t.Cleanup(func() { _ = work.Close() })
	i := LaunchIntent{CleanupScope: CleanupScope{"run", "a1", "site", 1}, Operation: "initial", Mode: "local", Isolation: "subreaper_pgid", Engine: engine, Version: "test", Profile: strings.Repeat("a", 64), Envelope: strings.Repeat("b", 64), Number: 1}
	site := Site{Runtime: rt, Program: "/bin/engine", Entry: "/admitted/main", Endpoint: i.Endpoint, Profile: i.Profile, Engine: engine, Version: i.Version}
	return &Local{DB: db, Work: work, Site: site, CheckMaterialize: func(context.Context, LaunchIntent) error { return nil }}, i, workdir
}

func TestNextflowConfigOptIn(t *testing.T) {
	d, i, _ := setup(t, "nextflow", "apptainer")
	traceInputs(t, d)
	legacy := d.Site.nextflowConfig(nil)
	raw, err := json.Marshal(d.Site)
	traceOK(t, err)
	if bytes.Contains(raw, []byte("IncludeNextflowConfig")) || bytes.Contains(raw, []byte("NextflowProfile")) || bytes.Contains(legacy, []byte("includeConfig")) {
		t.Fatal("changed legacy site identity or config")
	}
	d.Site.IncludeNextflowConfig = true
	rest, ok := bytes.CutPrefix(d.Site.nextflowConfig(nil), []byte("includeConfig \"${projectDir}/nextflow.config\"\n"))
	if !ok || !bytes.Equal(rest, legacy) {
		t.Fatal("project config must precede the same site rules")
	}
	if _, err := d.taskPlan(i.Run, ""); err == nil {
		t.Fatal("changed site accepted a legacy plan")
	}
	d.Site.IncludeNextflowConfig = false
	_, err = d.taskPlan(i.Run, "")
	traceOK(t, err)
}

func TestNextflowProfileResume(t *testing.T) {
	d, i, root := setup(t, "nextflow", "apptainer")
	d.Site.IncludeNextflowConfig, d.Site.NextflowProfile = true, "example"
	inputs := traceInputs(t, d)
	traceOK(t, d.Materialize(i, inputs))
	cold, _, err := d.command(i)
	traceOK(t, err)
	traceOK(t, d.stagePlan(i))
	checkTraceSession(t, d, i, traceFixture(t, d, i, root, 1, "COMPLETED", nil))
	for _, other := range []NextflowProfile{"", "alternate"} {
		d.Site.NextflowProfile = other
		if d.CheckResume(i, session) == nil {
			t.Fatal("reused a different configuration", other)
		}
	}
	d.Site.NextflowProfile = "example"
	traceOK(t, d.CheckResume(i, session))
	i.Parent, i.Session, i.Attempt = i.Attempt, session, "a2"
	i.Number++
	i.Epoch++
	traceOK(t, d.Materialize(i, inputs))
	resume, _, err := d.command(i)
	traceOK(t, err)
	for _, argv := range [][]string{cold, resume} {
		cfg := filepath.Join(filepath.Dir(d.Site.Entry), "nextflow.config") + "," + root + "/runs/run/cache/config/nextflow.config"
		n, p := slices.Index(argv, d.Site.Program), slices.Index(argv, "-profile")
		if n < 0 || n+2 >= len(argv) || argv[n+1] != "-C" || argv[n+2] != cfg || !slices.Contains(argv, "-offline") ||
			p < 0 || p+1 >= len(argv) || argv[p+1] != "example" || slices.Contains(argv[p+2:], "-profile") {
			t.Fatal(argv)
		}
	}
	if !slices.Equal(resume[len(resume)-2:], []string{"-resume", session}) {
		t.Fatal(resume)
	}
}

func TestResumeArgumentsAndCacheIdentity(t *testing.T) {
	for _, engine := range []string{"nextflow", "snakemake"} {
		t.Run(engine, func(t *testing.T) {
			d, i, root := setup(t, engine, "local")
			inputs := map[string][]byte{"params.json": []byte("{}")}
			if engine == "nextflow" {
				inputs = traceInputs(t, d)
			}
			if e := d.Materialize(i, inputs); e != nil {
				t.Fatal(e)
			}
			first, _, e := d.command(i)
			if e != nil {
				t.Fatal(e)
			}
			if slices.Contains(first, "-resume") || slices.Contains(first, "--rerun-incomplete") {
				t.Fatal(first)
			}
			prior := "hw-" + pack.Digest([]byte(i.Run))[:20] + "-a1"
			if engine == "nextflow" && !slices.Contains(first, prior) {
				t.Fatal(first)
			}
			base := filepath.Join(root, "runs", i.Run, "cache")
			uuid := "10b1aeb9-1a4a-4dec-b9e6-ce1a87d40006"
			mkdir := func(p string) {
				t.Helper()
				if e := os.MkdirAll(filepath.Join(base, p), 0700); e != nil {
					t.Fatal(e)
				}
			}
			write := func(p, s string) {
				t.Helper()
				if e := os.WriteFile(filepath.Join(base, p), []byte(s), 0600); e != nil {
					t.Fatal(e)
				}
			}
			mkdir("launch/.snakemake/metadata")
			mkdir("nfmeta/cache/" + uuid + "/db")
			write("nfmeta/cache/"+uuid+"/index."+prior, "index")
			write("nfmeta/history", "date\t1s\t"+prior+"\tERR\t-\t"+uuid+"\tcmd\n")
			if engine == "nextflow" {
				traceOK(t, d.stagePlan(i))
				r := traceFixture(t, d, i, root, 1, "COMPLETED", nil)
				checkTraceSession(t, d, i, r)
			}
			i.Parent = i.Attempt
			i.Attempt = "a2"
			i.Epoch++
			i.Number++
			i.Session = uuid
			if e := d.Materialize(i, inputs); e != nil {
				t.Fatal(e)
			}
			argv, _, e := d.command(i)
			if e != nil {
				t.Fatal(e)
			}
			if engine == "snakemake" && !slices.Contains(argv, "--rerun-incomplete") || engine == "nextflow" && (!slices.Contains(argv, "-resume") || !slices.Contains(argv, uuid) || slices.Contains(argv, prior)) {
				t.Fatal(argv)
			}
			changed := time.Now().Add(-time.Hour)
			if e = os.Chtimes(filepath.Join(base, "config/params.json"), changed, changed); e != nil {
				t.Fatal(e)
			}
			if e = d.Materialize(i, inputs); e == nil {
				t.Fatal("changed mtime admitted")
			}
		})
	}
}
func TestApptainerOfflineBinding(t *testing.T) {
	d, i, _ := setup(t, "custom", "apptainer")
	image := filepath.Join(t.TempDir(), "local.sif")
	if e := os.WriteFile(image, []byte("approved SIF fixture"), 0600); e != nil {
		t.Fatal(e)
	}
	d.Site.Image = image
	d.Site.ImageSHA = pack.Digest([]byte("approved SIF fixture"))
	if e := d.Materialize(i, map[string][]byte{}); e != nil {
		t.Fatal(e)
	}
	argv, _, e := d.command(i)
	if e != nil {
		t.Fatal(e)
	}
	for _, arg := range []string{"/usr/bin/apptainer", "--containall", "--cleanenv", "--no-home", "--net", "none", image} {
		if !slices.Contains(argv, arg) {
			t.Fatal(arg, argv)
		}
	}
	if e = os.WriteFile(image, []byte("changed SIF"), 0600); e != nil {
		t.Fatal(e)
	}
	i.Attempt = "a2"
	if _, _, e = d.command(i); e == nil {
		t.Fatal("unapproved SIF")
	}
}

func TestApptainerSelection(t *testing.T) {
	install := func(name string) string {
		t.Helper()
		dir := filepath.Join(t.TempDir(), name)
		traceOK(t, os.Mkdir(dir, 0700))
		p := filepath.Join(dir, "apptainer")
		traceOK(t, os.WriteFile(p, []byte("#!/bin/sh\necho \"$0\"\n"), 0700))
		return p
	}
	other := install("Other")
	t.Setenv("PATH", filepath.Dir(other))
	const controlled = "/usr/local/bin:/usr/bin:/bin"
	for _, engine := range []string{"custom", "snakemake", "nextflow"} {
		t.Run(engine, func(t *testing.T) {
			d, i, root := setup(t, engine, "apptainer")
			name := "User's Tools $HOME"
			if engine == "custom" {
				name += "=1"
			}
			tool := install(name)
			d.Site.ApptainerPath = tool
			var inputs map[string][]byte
			if engine == "nextflow" {
				inputs = traceInputs(t, d)
			} else {
				d.Site.Image = filepath.Join(t.TempDir(), "local.sif")
				traceOK(t, os.WriteFile(d.Site.Image, []byte("fixture"), 0600))
				d.Site.ImageSHA = pack.Digest([]byte("fixture"))
			}
			traceOK(t, d.Materialize(i, inputs))
			argv, _, err := d.command(i)
			traceOK(t, err)
			if engine == "nextflow" {
				if argv[4] != "PATH="+filepath.Join(root, "runs", i.Run, "attempts", i.Attempt, "bin")+":"+controlled {
					t.Fatal(argv)
				}
				// Let the shell resolve the same bare name as Nextflow.
				argv = append(argv[:slices.Index(argv, d.Site.Program)], "/bin/sh", "-c", "apptainer")
				traceOK(t, d.stagePlan(i))
				checkTraceSession(t, d, i, traceFixture(t, d, i, root, 42, "COMPLETED", nil))
				traceOK(t, d.CheckResume(i, session))
				d.Site.ApptainerPath = other
				if d.CheckResume(i, session) == nil {
					t.Fatal("changed installation reused a sealed session")
				}
				d.Site.ApptainerPath = tool
				traceOK(t, d.CheckResume(i, session))
			} else {
				pos := 5
				if engine == "custom" {
					pos += 4 // env passes the path containing '=' as a positional argument.
				}
				if argv[pos] != tool || argv[pos+1] != "exec" || argv[2] != "PATH=/usr/bin:/bin" || !slices.Contains(argv, "PATH="+controlled) {
					t.Fatal(argv)
				}
			}
			out, err := exec.CommandContext(t.Context(), argv[0], argv[1:]...).Output()
			traceOK(t, err)
			if string(out) != tool+"\n" {
				t.Fatalf("selected %q", out)
			}
			traceOK(t, os.Chmod(tool, 0600))
			if engine == "nextflow" {
				// Repeat the original lookup with a second installation available.
				argv[4] = strings.TrimSuffix(argv[4], controlled) + filepath.Dir(other) + ":" + controlled
				if err := exec.CommandContext(t.Context(), argv[0], argv[1:]...).Run(); err == nil {
					t.Fatal("running attempt fell back to a different installation")
				}
			}
			i.Attempt = "a2"
			if _, _, err := d.command(i); err == nil || d.Site.ApptainerReady() {
				t.Fatal("fell back from an unavailable installation")
			}
			traceOK(t, os.Chmod(tool, 0700))
		})
	}
}

func TestApptainerPathAdmission(t *testing.T) {
	dir := t.TempDir()
	p := filepath.Join(dir, "apptainer")
	traceOK(t, os.WriteFile(p, []byte("fixture"), 0700))
	traceOK(t, os.WriteFile(p+"-alias", nil, 0700))
	for _, bad := range []string{"apptainer", "./apptainer", dir + "/./apptainer", p + "-alias", p + " --debug", dir + ":" + p, dir + "\n" + p, dir + "/missing/apptainer"} {
		if (Site{Runtime: "apptainer", ApptainerPath: bad}).CheckApptainerPath() == nil {
			t.Fatal("admitted", bad)
		}
	}
	s := Site{Runtime: "apptainer", ApptainerPath: p}
	traceOK(t, s.CheckApptainerPath())
	traceOK(t, os.Chmod(dir, 0777))
	if s.CheckApptainerPath() == nil {
		t.Fatal("admitted a writable search directory")
	}
	traceOK(t, os.Chmod(dir, 0700))
	traceOK(t, os.Remove(p))
	traceOK(t, os.Mkdir(p, 0700))
	if s.CheckApptainerPath() == nil {
		t.Fatal("admitted a directory as executable")
	}
}

func TestApptainerDefaultsAndDocker(t *testing.T) {
	d, i, _ := setup(t, "nextflow", "apptainer")
	raw, err := json.Marshal(d.Site)
	traceOK(t, err)
	if bytes.Contains(raw, []byte("ApptainerPath")) {
		t.Fatal("empty override changed legacy site identity")
	}
	traceOK(t, d.Materialize(i, traceInputs(t, d)))
	args, _, err := d.command(i)
	traceOK(t, err)
	if args[4] != "PATH=/usr/local/bin:/usr/bin:/bin" {
		t.Fatal(args)
	}
	d, i, _ = setup(t, "custom", "docker")
	d.Site.Image = "site/image@sha256:" + strings.Repeat("a", 64)
	d.Site.ApptainerPath = "/missing/apptainer"
	traceOK(t, d.Site.CheckApptainerPath())
	traceOK(t, d.Materialize(i, nil))
	args, _, err = d.command(i)
	traceOK(t, err)
	if args[3] != "/usr/bin/docker" || strings.Contains(strings.Join(args, " "), "/missing") || !slices.Contains(args, "PATH=/usr/local/bin:/usr/bin:/bin") {
		t.Fatal(args)
	}
}

func TestUnsubmittedReceiptRequiresWorkLockHandoff(t *testing.T) {
	d, i, _ := setup(t, "snakemake", "local")
	h := handle(i)
	if err := d.DB.EnsureDir(area(h)); err != nil {
		t.Fatal(err)
	}
	lock, err := d.DB.Lock("locks/"+i.Run+"/work.lock", false, true)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = lock.Close() }()
	receipt := Reconciliation{Scope: i.CleanupScope, Drained: true, InventoryComplete: true, Observation: Observation{Status: "not_submitted"}}
	for name, v := range map[string]any{"permit": h, "exit": receipt} {
		raw, err := json.Marshal(v)
		if err != nil {
			t.Fatal(err)
		}
		if err := d.DB.Write(area(h)+"/"+name, bytes.NewReader(raw), false); err != nil {
			t.Fatal(err)
		}
	}
	if r, _ := d.Reconcile(t.Context(), i, nil); r.Drained || r.InventoryComplete {
		t.Fatal("accepted receipt while old writer still holds work.lock")
	}
	if err := lock.Close(); err != nil {
		t.Fatal(err)
	}
	if r, err := d.Reconcile(t.Context(), i, nil); err != nil || !r.Drained || !r.InventoryComplete {
		t.Fatalf("after handoff: %+v, %v", r, err)
	}
}

// A supervisor can leave local drain evidence while its Docker container is
// still running. Recovery needs both a cancellation request and the bound ID.
func TestDockerRecoveryRetriesScopedStop(t *testing.T) {
	image := os.Getenv("HELIXWEAVE_TEST_DOCKER_IMAGE")
	if image == "" {
		t.Skip("requires a local Python image digest")
	}
	d, i, _ := setup(t, "custom", "docker")
	i.Attempt = rand.Text()
	h := handle(i)
	name := h.containerName()
	ctx := t.Context()
	id, err := docker(ctx, "run", "--detach", "--pull=never", "--network=none", "--read-only", "--cap-drop=ALL", "--name", name, "--label", "helixweave.scope="+name, "--entrypoint", "/usr/local/bin/python3", image, "-c", "import time; time.sleep(120)")
	if err != nil || !SHA.MatchString(id) {
		t.Fatalf("start test container: %v", err)
	}
	t.Cleanup(func() {
		timeout, cancel := context.WithTimeout(context.Background(), 12*time.Second)
		defer cancel()
		_, _ = docker(timeout, "rm", "-f", id)
	})
	if err := d.DB.EnsureDir(area(h)); err != nil {
		t.Fatal(err)
	}
	write := func(name string, data []byte) {
		t.Helper()
		if err := d.DB.Write(area(h)+"/"+name, bytes.NewReader(data), true); err != nil {
			t.Fatal(err)
		}
	}
	unknown := Reconciliation{Scope: h.Scope, Observation: Observation{Status: "unknown"}}
	// A pending inventory can exceed the old 8 KiB reader limit.
	local := unknown
	local.FileStamps = map[string]string{}
	for n := range 128 {
		local.FileStamps["sample-"+strconv.Itoa(n)+"/report.txt"] = strings.Repeat("1", 64)
	}
	raw, _ := json.Marshal(local)
	write("docker-local-exit", raw)
	checkRunning := func() {
		t.Helper()
		status, err := docker(ctx, "inspect", "--format", "{{.State.Status}}", id)
		if err != nil || status != "running" {
			t.Fatalf("container status %q: %v", status, err)
		}
	}
	if r, err := d.reconcileDocker(ctx, h, unknown); err != nil || r.Drained {
		t.Fatalf("without a cancel request: %+v, %v", r, err)
	}
	checkRunning()
	write("cancel", []byte("stop"))
	wrong, _ := json.Marshal(strings.Repeat("0", 64))
	write("docker-id", wrong)
	if r, err := d.reconcileDocker(ctx, h, unknown); !errors.Is(err, ErrUnknown) || r.Drained {
		t.Fatalf("different container ID: %+v, %v", r, err)
	}
	checkRunning()
	bound, _ := json.Marshal(id)
	write("docker-id", bound)
	if r, err := d.reconcileDocker(ctx, h, unknown); err != nil || !r.Drained || !r.InventoryComplete {
		t.Fatalf("cancel on bound container: %+v, %v", r, err)
	}
}

// The fixture deliberately conflicts with the site. Text order inside
// a single config file does not establish effective Nextflow precedence.
func TestNextflowProfileResolution(t *testing.T) {
	program := os.Getenv("HELIXWEAVE_TEST_NEXTFLOW")
	if program == "" {
		t.Skip("set HELIXWEAVE_TEST_NEXTFLOW to a local offline launcher for native resolution")
	}
	project, cache := t.TempDir(), t.TempDir()
	for _, sub := range cacheDirs {
		traceOK(t, os.MkdirAll(filepath.Join(cache, sub), 0700))
	}
	launch := filepath.Join(cache, "launch")
	entry := filepath.Join(project, "main.nf")
	traceOK(t, os.WriteFile(entry, []byte("workflow {}"), 0600))
	traceOK(t, os.WriteFile(filepath.Join(project, "nextflow.config"), []byte(`
params.marker = 'default'
profiles {
  example {
    params.marker = 'selected'
    docker.enabled = true
    apptainer.enabled = true
    docker.runOptions = 'upstream'
    apptainer.runOptions = 'upstream'
    trace.raw = false
    process {
      executor = 'queue'
      cache = false
      withName: 'COUNT' { container = 'upstream' }
    }
  }
}
`), 0600))
	resolve := func(argv ...string) string {
		t.Helper()
		cmd := exec.CommandContext(t.Context(), argv[0], argv[1:]...)
		cmd.Dir = launch
		cmd.Env = append(engineEnv(cache), "HW_SCOPE=fixture")
		out, err := cmd.CombinedOutput()
		if err != nil {
			t.Fatalf("config: %v: %s", err, out)
		}
		return string(out)
	}
	check := func(out string, values ...string) {
		t.Helper()
		for _, value := range values {
			if !strings.Contains(out, value) {
				t.Fatalf("missing %q in %s", value, out)
			}
		}
	}
	for _, profile := range []NextflowProfile{"", "example"} {
		marker := "params.marker = 'default'"
		args := []string{program, "config", entry, "-o", "flat"}
		if profile != "" {
			args = append(args, "-profile", string(profile))
			marker = "params.marker = 'selected'"
		}
		check(resolve(args...), marker)
		for _, backend := range []string{"docker", "apptainer"} {
			s := Site{Entry: entry, Program: program, Runtime: backend, IncludeNextflowConfig: true, NextflowProfile: profile, TaskImages: map[string]TaskImage{"COUNT": {Image: "pinned"}}}
			file := filepath.Join(launch, "site.config")
			traceOK(t, os.WriteFile(file, s.nextflowConfig(nil), 0600))
			out := resolve(s.nextflowArgs(file, "config", entry, "-o", "flat")...)
			check(out, marker, "process.executor = 'local'", "process.cache = 'standard'", "trace.raw = true", "process.'withName:COUNT'.container = 'pinned'", "process.'withName:.*'.publishDir", backend+".enabled = true")
			if backend == "docker" {
				check(out, "--network=none --pull=never --cap-drop=ALL --security-opt=no-new-privileges", "--label helixweave.task=fixture")
			} else {
				check(out, "process.stageInMode = 'copy'", "--containall --cleanenv --no-home --net --network none")
			}
			if strings.Contains(out, "docker.enabled = true") && strings.Contains(out, "apptainer.enabled = true") {
				t.Fatal(out)
			}
			t.Logf("profile=%q %s %s", profile, backend, marker)
		}
	}
}

func TestDockerOutputBound(t *testing.T) {
	var out dockerOutput
	_, err := out.Write(make([]byte, 1<<20))
	traceOK(t, err)
	if n, err := out.Write([]byte("extra")); n != 0 || !errors.Is(err, ErrUnknown) {
		t.Fatal("accepted partial Docker output")
	}
}
