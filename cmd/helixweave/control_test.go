package main

import (
	"context"
	"encoding/json"
	"errors"
	"io"
	"os"
	"path"
	"path/filepath"
	"strings"
	"syscall"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

func requireOK(t *testing.T, e error) {
	t.Helper()
	if e != nil {
		t.Fatal(e)
	}
}

type controlFixture struct {
	files  map[string][]byte
	db     *sqlite.Store
	driver *runner.Local
	svc    lifecycle.Service
	disk   lifecycle.Disk
	p      lifecycle.Principal
	runID  string
	plan   lifecycle.Start
	roots  map[safefs.Role]*safefs.Root
}

func setupControl(t *testing.T) *controlFixture {
	t.Helper()
	paths := map[safefs.Role]string{}
	for _, r := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		paths[r] = t.TempDir()
	}
	roots, e := safefs.OpenVolumes(paths, safefs.Options{TemporaryCI: true})
	requireOK(t, e)
	t.Cleanup(func() {
		for _, r := range roots {
			_ = r.Close()
		}
	})
	dir, e := roots[safefs.Database].Directory(".")
	requireOK(t, e)
	db, e := sqlite.Open(t.Context(), dir)
	requireOK(t, e)
	_ = dir.Close()
	t.Cleanup(func() { _ = db.Close() })
	ctx := t.Context()
	requireOK(t, db.PutUser(ctx, "u", "user", "test", "owner"))
	now := time.Now()
	cred, e := auth.NewSession("u", now, now.Add(time.Hour))
	requireOK(t, e)
	requireOK(t, db.PutSession(ctx, cred.Record))
	p := lifecycle.Principal{User: "u", Session: cred.Record.SessionID, Scopes: 7}
	hash := strings.Repeat("b", 64)
	packPath, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	pkg, e := safefs.Open(safefs.Reference, packPath, safefs.Options{})
	requireOK(t, e)
	defer func() { _ = pkg.Close() }()
	ast, e := pack.Compile(pkg)
	requireOK(t, e)
	var lock struct {
		Contract string `json:"contract_sha256"`
	}
	requireOK(t, json.Unmarshal(ast.Lock(), &lock))
	draft := sqlite.DraftInput{PackLock: ast.LockDigest(), Workflow: ast.ID(), Contract: lock.Contract, Payload: json.RawMessage(`{"config":{},"options":{},"samples":[{"sample":"A","fragments":7},{"sample":"B","fragments":4}]}`)}
	saved, e := db.SaveDraft(ctx, p, draft)
	requireOK(t, e)
	draft.Revision = saved.Revision
	snap, e := db.IssueSnapshot(ctx, p, lifecycle.SnapshotRequest{DraftInput: draft, DraftID: saved.SnapshotID, DraftDigest: saved.Digest}, json.RawMessage("[]"), now.Add(time.Hour))
	requireOK(t, e)
	r, e := db.CreateRun(ctx, p, lifecycle.CreateRequest{PackLock: ast.LockDigest(), Key: "create", SnapshotID: snap.SnapshotID, Workflow: draft.Workflow, Contract: snap.Contract, Digest: snap.Digest})
	requireOK(t, e)
	entry, e := filepath.Abs("../../packs/sample-count/upstream/count.py")
	requireOK(t, e)
	site := runner.Site{Endpoint: "site", Profile: hash, Runtime: "local", Engine: "custom", Version: "1", Program: "/usr/bin/python3", Entry: entry, Config: proctree.Config{AllowSubreaper: true}}
	driver := &runner.Local{DB: roots[safefs.Database], Work: roots[safefs.Work], Site: site}
	svc := lifecycle.Service{Store: db, Driver: driver, CacheTTL: time.Millisecond}
	driver.Permit = svc.CheckPermit
	driver.CheckMaterialize = svc.CheckMaterialize
	db.CacheAbsent = driver.CacheAbsent
	hooks, e := fixtureSite(ast)
	requireOK(t, e)
	prepared, e := svc.PlanSnapshot(ctx, db, p, r.RunID, r.Revision, ast, hooks, hook.Call{Argv: []string{"python3", ast.Entrypoint()}, PlanFiles: pack.PlanFiles{SampleSheet: "plan/samples.tsv"}})
	requireOK(t, e)
	plan := lifecycle.Start{Run: r.RunID, Key: "start", Mode: "local", Isolation: "subreaper_pgid", Engine: "custom", Version: "1", Endpoint: "site", Profile: hash, Envelope: hash, Revision: 3}
	return &controlFixture{prepared.Inputs, db, driver, svc, lifecycle.Disk{Control: driver.DB, Work: driver.Work, Results: roots[safefs.Bundle], Verify: verifyAt}, p, r.RunID, plan, roots}
}
func (f *controlFixture) state(t *testing.T) (r lifecycle.State) {
	t.Helper()
	requireOK(t, f.db.Edit(t.Context(), f.runID, nil, func(_ lifecycle.Tx, s lifecycle.State) error { r = s; return nil }))
	return
}
func (f *controlFixture) execute(t *testing.T) runner.LaunchIntent {
	t.Helper()
	ctx := t.Context()
	i, e := f.svc.Reserve(ctx, f.p, f.plan)
	requireOK(t, e)
	again, e := f.svc.Reserve(ctx, f.p, f.plan)
	requireOK(t, e)
	if i != again {
		t.Fatal("reservation replay drift")
	}
	requireOK(t, f.driver.Materialize(i, f.files))
	requireOK(t, f.svc.ClaimAttempt(ctx, i, "worker", time.Now().Add(time.Minute)))
	requireOK(t, f.svc.Launch(ctx, i, "worker"))
	deadline := time.Now().Add(15 * time.Second)
	for time.Now().Before(deadline) {
		requireOK(t, f.svc.Reconcile(ctx, i.Run))
		s := f.state(t)
		if s.Phase == "verifying" {
			return i
		}
		if s.Active == "" {
			t.Fatalf("unexpected terminal attempt %+v", s)
		}
		time.Sleep(15 * time.Millisecond)
	}
	t.Fatalf("timeout: %+v", f.state(t))
	return i
}
func (f *controlFixture) freeze(t *testing.T, i runner.LaunchIntent) lifecycle.Publication {
	t.Helper()
	return f.freezeID(t, i, "g1")
}
func (f *controlFixture) freezeID(t *testing.T, i runner.LaunchIntent, id string) lifecycle.Publication {
	t.Helper()
	out, e := pack.Read(f.driver.Work, "runs/"+i.Run+"/attempts/"+i.Attempt+"/stdout", 256)
	requireOK(t, e)
	if string(out) != "fragments\n11\n" {
		t.Fatalf("unexpected count %q", out)
	}
	packPath, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	root, e := safefs.Open(safefs.Reference, packPath, safefs.Options{})
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	ast, e := pack.Compile(root)
	requireOK(t, e)
	site, e := fixtureSite(ast)
	requireOK(t, e)
	v := lifecycle.VerificationInput{Pack: ast, Hooks: site, Outputs: []runner.TraceOutput{{Evidence: pack.EvidenceSource{ID: "counts", Role: "counts", Path: "counts.tsv"}}}, Anchors: []string{"counts.tsv"}, Samples: json.RawMessage(`{"samples":["A","B"]}`), Tier: "qualified"}
	p, e := f.svc.VerifyAndFreeze(t.Context(), f.disk, f.driver, lifecycle.Publication{Run: i.Run, Attempt: i.Attempt, Epoch: i.Epoch, ID: id, Revision: f.state(t).Revision}, v)
	requireOK(t, e)
	return p
}

type partialStage struct{ lifecycle.Volume }

func (v partialStage) Write(name string, data io.Reader, replace bool) error {
	if strings.Contains(name, "/.staging/") {
		// The copy died after its temporary file reached disk.
		if err := v.Volume.Write(path.Dir(name)+"/.tmp-partial", strings.NewReader("partial"), false); err != nil {
			return err
		}
		return io.ErrUnexpectedEOF
	}
	return v.Volume.Write(name, data, replace)
}

type failedManifestSync struct {
	lifecycle.Volume
	stage string
}

func (v failedManifestSync) Write(name string, data io.Reader, replace bool) error {
	err := v.Volume.Write(name, data, replace)
	if err == nil && name == v.stage+"/manifest.json" {
		// The rename is visible even when the subsequent directory sync fails.
		return syscall.EIO
	}
	return err
}
func (v failedManifestSync) SyncDirectory(name string) error {
	if name == v.stage {
		return syscall.EIO
	}
	return v.Volume.SyncDirectory(name)
}

type failPointer struct{ lifecycle.Volume }

func (v failPointer) SyncDirectory(name string) error {
	if strings.HasSuffix(name, "/generations") {
		return errors.New("interrupted before CURRENT")
	}
	return v.Volume.SyncDirectory(name)
}
func TestQuarantinedPublicationRecovery(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	p := f.freeze(t, f.execute(t))
	disk := f.disk
	disk.Results = failPointer{f.disk.Results}
	if err := f.svc.Publish(ctx, disk, p); err == nil {
		t.Fatal("expected interruption")
	}
	root := f.roots[safefs.Bundle]
	requireOK(t, root.Write("runs/"+p.Run+"/generations/"+p.ID+"/unlisted", strings.NewReader("unexpected"), false))
	resume := func(report func(*lifecycle.PublicationQuarantined)) error {
		return reconcile(ctx, f.db, f.driver, f.svc, f.disk, root, report)
	}
	var reported []*lifecycle.PublicationQuarantined
	requireOK(t, resume(func(q *lifecycle.PublicationQuarantined) { reported = append(reported, q) }))
	if len(reported) != 1 || reported[0].Run != p.Run || reported[0].Generation != p.ID {
		t.Fatal(reported)
	}
	if q, ok := errors.AsType[*lifecycle.PublicationQuarantined](resume(nil)); !ok || *q != *reported[0] {
		t.Fatal("missing recovery diagnostic", q)
	}
	if st := f.state(t); st.Generation != "" || st.Attempt.Failure != "publish_integrity" {
		t.Fatal(st)
	}
}

func TestPublishedGenerationCAS(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	i := f.execute(t)
	first, second := f.freeze(t, i), f.freezeID(t, i, "g2")
	results := make(chan error, 2)
	for _, p := range []lifecycle.Publication{first, second} {
		go func() { results <- f.svc.Publish(ctx, f.disk, p) }()
	}
	a, b := <-results, <-results
	if (a == nil) == (b == nil) {
		t.Fatal("expected a single winner", a, b)
	}
	winner := f.state(t).Generation
	if winner == first.ID {
		first, second = second, first
	}
	if winner != second.ID || f.svc.Publish(ctx, f.disk, first) == nil {
		t.Fatal("replayed a stale publication", winner)
	}
	requireOK(t, f.svc.Publish(ctx, f.disk, second))
}

func TestPublicationRecoveryAndCleanup(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	i := f.execute(t)
	p := f.freeze(t, i)
	disk := f.disk
	disk.Results = partialStage{f.disk.Results}
	if e := f.svc.Publish(ctx, disk, p); !errors.Is(e, io.ErrUnexpectedEOF) {
		t.Fatalf("interrupt first staging write: %v", e)
	}
	disk.Results = failedManifestSync{f.disk.Results, "runs/" + i.Run + "/.staging/" + p.ID}
	for range 2 {
		if err := f.svc.Publish(ctx, disk, p); !errors.Is(err, syscall.EIO) {
			t.Fatalf("manifest directory sync: %v", err)
		}
		if s := f.state(t); s.Phase != "publishing" || s.Generation != "" {
			t.Fatal(s)
		}
		if head, err := disk.Results.Read("runs/" + i.Run + "/CURRENT"); !errors.Is(err, os.ErrNotExist) {
			if head != nil {
				_ = head.Close()
			}
			t.Fatalf("CURRENT after failed manifest sync: %v", err)
		}
	}
	disk.Results = failPointer{f.disk.Results}
	if e := f.svc.Publish(ctx, disk, p); e == nil {
		t.Fatal("expected interruption")
	}
	stage := "runs/" + i.Run + "/.staging"
	requireOK(t, f.disk.Results.Rename(stage, stage+"-held"))
	if err := f.svc.Publish(ctx, f.disk, p); err == nil || f.state(t).Generation != "" {
		t.Fatal("advanced without staging parent", err)
	}
	requireOK(t, f.disk.Results.Rename(stage+"-held", stage))
	if e := f.svc.Cancel(ctx, f.p, i.Run, 1, "stop"); !errors.Is(e, lifecycle.ErrPublish) {
		t.Fatal(e)
	}
	for range 2 {
		requireOK(t, f.svc.Recover(ctx, func(ctx context.Context, id string) error {
			intent, e := f.db.Pending(ctx, id)
			if e != nil {
				return e
			}
			return f.svc.Publish(ctx, f.disk, intent)
		}))
	}
	requireOK(t, f.svc.Publish(ctx, f.disk, p))
	s := f.state(t)
	if s.Active != "" || s.Generation != "g1" || s.Phase != "succeeded" {
		t.Fatalf("%+v", s)
	}
	b, e := bundle.New(f.driver.DB, f.roots[safefs.Bundle], i.Run)
	requireOK(t, e)
	purge := func(id string, load bundle.LoadState) error { return b.PurgeWork(f.driver.Work, id, load) }
	collect := func(c lifecycle.Cleanup, p *lifecycle.Principal) error {
		return lifecycle.Collect(ctx, f.db, b, purge, nil, nil, p, c)
	}
	time.Sleep(2 * time.Millisecond)
	work := lifecycle.Cleanup{Run: i.Run, Operation: "expire", Mode: "work", Revision: s.Revision}
	requireOK(t, collect(work, nil))
	requireOK(t, collect(work, nil))
	if _, e = f.driver.Work.Directory("runs/" + i.Run + "/cache"); !errors.Is(e, os.ErrNotExist) {
		t.Fatal(e)
	}
	s = f.state(t)
	gc := lifecycle.Cleanup{Run: i.Run, Operation: "delete", Mode: "generation", Generation: p.ID, Digest: p.Digest, Revision: s.Revision}
	if e = collect(gc, nil); e == nil {
		t.Fatal("automatic CURRENT deletion")
	}
	gc.Manual = true
	pin := lifecycle.Pin{Run: i.Run, Generation: p.ID, ID: "reader", Kind: "reader", Holder: "download"}
	requireOK(t, f.db.PinGeneration(ctx, f.p, pin))
	if e = collect(gc, &f.p); !errors.Is(e, lifecycle.ErrConflict) {
		t.Fatal(e)
	}
	requireOK(t, f.db.ReleasePin(ctx, pin.ID, pin.Holder))
	requireOK(t, collect(gc, &f.p))
	requireOK(t, collect(gc, &f.p))
	for _, old := range []bool{false, true} {
		if old {
			requireOK(t, f.roots[safefs.Database].Remove("locks/"+i.Run+"/published-head", false))
		}
		for _, id := range []string{p.ID, "fresh"} {
			replay := p
			replay.ID = id
			if err := f.svc.Publish(ctx, f.disk, replay); err == nil {
				t.Fatal("resurrected a withdrawn publication", id)
			}
		}
		if head, err := f.disk.Results.Read("runs/" + i.Run + "/CURRENT"); !errors.Is(err, os.ErrNotExist) {
			if head != nil {
				_ = head.Close()
			}
			t.Fatal("restored withdrawn head", err)
		}
	}
	if e = f.db.PinGeneration(ctx, f.p, pin); !errors.Is(e, lifecycle.ErrGone) {
		t.Fatal(e)
	}
}
func TestWorkGCBeforeLaunch(t *testing.T) {
	for _, condition := range []string{"never-created", "materialized", "missing-after-materialization"} {
		t.Run(condition, func(t *testing.T) {
			f := setupControl(t)
			ctx := t.Context()
			f.svc.CacheTTL = time.Nanosecond
			i, err := f.svc.Reserve(ctx, f.p, f.plan)
			requireOK(t, err)
			cache := "runs/" + i.Run + "/cache"
			if condition != "never-created" {
				requireOK(t, f.driver.Materialize(i, f.files))
			}
			if condition == "missing-after-materialization" {
				requireOK(t, f.driver.Work.Rename(cache, cache+"-saved"))
			}
			requireOK(t, f.svc.Cancel(ctx, f.p, i.Run, f.state(t).Revision, "stop"))
			items, err := f.db.Due(ctx)
			requireOK(t, err)
			if len(items) != 1 {
				t.Fatal(items)
			}
			b, err := bundle.New(f.driver.DB, f.roots[safefs.Bundle], i.Run)
			requireOK(t, err)
			purge := func(id string, load bundle.LoadState) error { return b.PurgeWork(f.driver.Work, id, load) }
			err = lifecycle.Collect(ctx, f.db, b, purge, nil, nil, nil, items[0])
			if condition == "missing-after-materialization" {
				if err == nil || f.state(t).Cache != "ready" {
					t.Fatalf("claimed missing cache: %v", err)
				}
			} else {
				requireOK(t, err)
				requireOK(t, lifecycle.ResumeCleanup(ctx, f.db, b, purge, nil, items[0]))
				if f.state(t).Cache != "purged" {
					t.Fatal(f.state(t))
				}
				if err := f.driver.Materialize(i, f.files); !errors.Is(err, lifecycle.ErrDenied) {
					t.Fatal(err)
				}
				if dir, err := f.driver.Work.Directory(cache); !errors.Is(err, os.ErrNotExist) {
					if dir != nil {
						_ = dir.Close()
					}
					t.Fatalf("cache recreated: %v", err)
				}
			}
			pending, err := f.db.Cleanups(ctx)
			requireOK(t, err)
			if len(pending) != 0 {
				t.Fatal(pending)
			}
		})
	}
}

func TestControlRejectsStaleAndRemote(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	for _, mode := range []string{"scheduler-single-allocation", "scheduler-native"} {
		v := f.plan
		v.Mode = mode
		if _, e := f.svc.Reserve(ctx, f.p, v); e == nil {
			t.Fatal(mode)
		}
	}
	ch := make(chan error, 2)
	for _, key := range []string{"a", "b"} {
		go func() { v := f.plan; v.Key = key; _, e := f.svc.Reserve(ctx, f.p, v); ch <- e }()
	}
	a, b := <-ch, <-ch
	if (a == nil) == (b == nil) {
		t.Fatalf("concurrent outcomes %v %v", a, b)
	}
	s := f.state(t)
	requireOK(t, f.svc.Cancel(ctx, f.p, s.ID, s.Revision, "first"))
	if e := f.svc.ClaimAttempt(ctx, s.Attempt.Intent, "late", time.Now().Add(time.Hour)); !errors.Is(e, lifecycle.ErrConflict) {
		t.Fatal(e)
	}
}
func TestSiteExecution(t *testing.T) {
	f := setupControl(t)
	f.driver.Site.Runtime = "docker"
	f.driver.Site.Program = "/usr/local/bin/python3"
	image := os.Getenv("HELIXWEAVE_TEST_DOCKER_IMAGE")
	if image == "" {
		f.driver.Site.Image = "mutable:latest"
		i, e := f.svc.Reserve(t.Context(), f.p, f.plan)
		requireOK(t, e)
		requireOK(t, f.driver.Materialize(i, f.files))
		requireOK(t, f.svc.ClaimAttempt(t.Context(), i, "worker", time.Now().Add(time.Minute)))
		if e = f.svc.Launch(t.Context(), i, "worker"); e == nil || f.state(t).Phase != "failed" {
			t.Fatalf("mutable image admitted or unclosed: %v", e)
		}
		return
	}
	f.driver.Site.Image = image
	i := f.execute(t)
	p := f.freeze(t, i)
	requireOK(t, f.svc.Publish(t.Context(), f.disk, p))
	requireOK(t, verifyAt(f.disk.Results, "runs/"+i.Run+"/generations/"+p.ID))

}

func TestResumeAfterReopen(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	f.svc.CacheTTL = time.Hour
	exe := filepath.Join(t.TempDir(), "snakemake")
	requireOK(t, os.WriteFile(exe, []byte(`#!/usr/bin/python3
import pathlib, sys, time
pathlib.Path(".snakemake/metadata").mkdir(parents=True,exist_ok=True)
print("resume" if "--rerun-incomplete" in sys.argv else "initial")
if "--rerun-incomplete" in sys.argv:
    sys.stderr.write("x" * 131072)
    sys.stderr.flush()
    time.sleep(1.1)
    print("final diagnostic", file=sys.stderr)
sys.exit(0 if "--rerun-incomplete" in sys.argv else 7)
`), 0700))
	f.plan.Engine = "snakemake"
	f.driver.Site.Engine = "snakemake"
	f.driver.Site.Program = exe
	launch := func(i runner.LaunchIntent) {
		t.Helper()
		requireOK(t, f.driver.Materialize(i, map[string][]byte{"params.json": []byte("{}")}))
		requireOK(t, f.svc.ClaimAttempt(ctx, i, "owner", time.Now().Add(time.Minute)))
		requireOK(t, f.svc.Launch(ctx, i, "owner"))
	}
	wait := func(phase string) {
		t.Helper()
		until := time.Now().Add(20 * time.Second)
		for time.Now().Before(until) {
			requireOK(t, f.svc.Reconcile(ctx, f.runID))
			if f.state(t).Phase == phase {
				return
			}
			time.Sleep(15 * time.Millisecond)
		}
		t.Fatalf("wanted %s, got %+v", phase, f.state(t))
	}
	first, e := f.svc.Reserve(ctx, f.p, f.plan)
	requireOK(t, e)
	launch(first)
	wait("retryable")
	s := f.state(t)
	if s.Attempt.Exit == nil || *s.Attempt.Exit != 7 || !s.Attempt.Drained {
		t.Fatal(s)
	}
	requireOK(t, f.db.Close())
	dir, e := f.driver.DB.Directory(".")
	requireOK(t, e)
	db, e := sqlite.Open(ctx, dir)
	requireOK(t, e)
	_ = dir.Close()
	defer func() { _ = db.Close() }()
	f.db = db
	f.svc.Store = db
	f.driver.Permit = f.svc.CheckPermit
	f.driver.CheckMaterialize = f.svc.CheckMaterialize
	db.CacheAbsent = f.driver.CacheAbsent
	x := lifecycle.Executor{Local: f.driver, Store: db, Service: f.svc, Disk: f.disk}
	oldProfile := f.driver.Site.Profile
	f.driver.Site.Profile = strings.Repeat("c", 64)
	for _, legacy := range []bool{false, true} {
		if legacy {
			raw, e := json.Marshal(f.plan)
			requireOK(t, e)
			fixtureSQL(t, f).exec("UPDATE run_attempts SET request_sha256=? WHERE attempt_id=?", pack.Digest(raw), first.Attempt)
		}
		replay, e := x.Start(ctx, f.p, f.runID, f.plan.Key, "", "", f.plan.Revision)
		requireOK(t, e)
		if replay != first {
			t.Fatal("changed replay after reopen", replay)
		}
		if _, e = x.Start(ctx, f.p, f.runID, f.plan.Key, "", "", f.plan.Revision+1); !errors.Is(e, lifecycle.ErrKey) {
			t.Fatal("reused key", e)
		}
	}
	f.driver.Site.Profile = oldProfile
	v := f.plan
	v.Key = "resume"
	v.Parent = first.Attempt
	v.Revision = s.Revision
	wrong := v
	wrong.Envelope = strings.Repeat("f", 64)
	if _, e = f.svc.Reserve(ctx, f.p, wrong); !errors.Is(e, lifecycle.ErrConflict) {
		t.Fatal(e)
	}
	next, e := f.svc.Reserve(ctx, f.p, v)
	requireOK(t, e)
	if e = f.svc.Cancel(ctx, f.p, f.runID, s.Revision, "late"); !errors.Is(e, lifecycle.ErrConflict) {
		t.Fatal(e)
	}
	if next.Number != 2 || next.Epoch != first.Epoch+1 || next.Parent != first.Attempt {
		t.Fatal(next)
	}
	launch(next)
	wait("verifying")
	b, e := pack.Read(f.driver.Work, "runs/"+next.Run+"/attempts/"+next.Attempt+"/stdout", 64)
	requireOK(t, e)
	diagnostic, e := pack.Read(f.driver.Work, "runs/"+next.Run+"/attempts/"+next.Attempt+"/stderr", 132000)
	requireOK(t, e)
	if !strings.HasSuffix(string(diagnostic), "final diagnostic\n") {
		t.Fatal("late diagnostic missing")
	}
	if string(b) != "resume\n" {
		t.Fatal(string(b))
	}
}

// Mutate the controller copy after the publication decision. Even a direct
// handoff must check the bytes while writing the new generation.
type changedAtStage struct {
	lifecycle.Volume
	mutate func() error
}

func (v changedAtStage) Mkdir(name string) error {
	if strings.Contains(name, "/.staging/") {
		if err := v.mutate(); err != nil {
			return err
		}
	}
	return v.Volume.Mkdir(name)
}

func TestPublicationRejectsSameSizeChangeDuringInstall(t *testing.T) {
	f := setupControl(t)
	p := f.freeze(t, f.execute(t))
	disk := f.disk
	changed := false
	disk.Results = changedAtStage{disk.Results, func() error {
		file := "runs/" + p.Run + "/frozen/" + p.Attempt + "/" + p.ID + "/results/counts.tsv"
		raw, err := pack.Read(f.roots[safefs.Work], file, 1<<20)
		if err != nil {
			return err
		}
		raw[len(raw)-2] ^= 1
		changed = true
		return disk.Work.Write(file, strings.NewReader(string(raw)), true)
	}}
	err := f.svc.Publish(t.Context(), disk, p)
	if _, ok := errors.AsType[*lifecycle.PublicationQuarantined](err); !changed || !ok || f.state(t).Generation != "" {
		t.Fatal("expected quarantine", changed, err)
	}
	if _, err := f.disk.Results.Read("runs/" + p.Run + "/CURRENT"); !errors.Is(err, os.ErrNotExist) {
		t.Fatal("unexpected CURRENT", err)
	}
}
