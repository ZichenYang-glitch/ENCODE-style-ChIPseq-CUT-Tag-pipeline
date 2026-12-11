package runner

import (
	"bytes"
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"slices"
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
func TestResumeArgumentsAndCacheIdentity(t *testing.T) {
	for _, engine := range []string{"nextflow", "snakemake"} {
		t.Run(engine, func(t *testing.T) {
			d, i, root := setup(t, engine, "local")
			inputs := map[string][]byte{"params.json": []byte("{}")}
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
func TestTraceIdentifiesThisAttemptsTaskBytes(t *testing.T) {
	d, i, root := setup(t, "nextflow", "local")
	h := handle(i)
	dir := "aa/" + strings.Repeat("3", 30)
	base := "runs/" + i.Run + "/cache/work/" + dir
	for _, p := range []string{base, "runs/" + i.Run + "/attempts/" + i.Attempt, "runs/" + i.Run + "/cache/out"} {
		if e := d.Work.EnsureDir(p); e != nil {
			t.Fatal(e)
		}
	}
	if e := d.DB.EnsureDir(area(h)); e != nil {
		t.Fatal(e)
	}
	zero := 0
	receipt := Reconciliation{Observation: Observation{Exit: &zero, Status: "exited", Session: "s"}, Scope: i.CleanupScope, Drained: true, InventoryComplete: true}
	for name, v := range map[string]any{"permit": h, "exit": receipt} {
		raw, _ := json.Marshal(v)
		if e := d.DB.Write(area(h)+"/"+name, strings.NewReader(string(raw)), false); e != nil {
			t.Fatal(e)
		}
	}
	write := func(name, b string) {
		t.Helper()
		if e := d.Work.Write(name, strings.NewReader(b), true); e != nil {
			t.Fatal(e)
		}
	}
	write(base+"/output", "task result")
	write("runs/run/cache/out/output", "stale")
	trace := "task_id\thash\tprocess\tname\tattempt\tstatus\texit\tworkdir\ttag\n1\taa/333333\tCOUNT\tCOUNT (S)\t1\tCACHED\t0\t" + filepath.Join(root, base) + "\tS\n"
	write("runs/run/attempts/a1/trace.tsv", trace)
	out := TraceOutput{TaskID: "1", Process: "COUNT", Tag: "S", Member: "output", Evidence: pack.EvidenceSource{Sample: "S"}}
	results, e := d.Trace(i, []TraceOutput{out})
	if e != nil || len(results) != 1 || results[0].SHA != pack.Digest([]byte("task result")) {
		t.Fatal(results, e)
	}
	out.Tag = "X"
	if _, e = d.Trace(i, []TraceOutput{out}); e == nil {
		t.Fatal("wrong sample accepted")
	}
	i.Mode = "scheduler-native"
	if _, e = d.Launch(context.Background(), i); e == nil {
		t.Fatal("remote launch accepted")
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
	raw, _ := json.Marshal(unknown)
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
