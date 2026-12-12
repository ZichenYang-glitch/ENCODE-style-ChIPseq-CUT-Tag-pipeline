//go:build faultinject

package fault_test

import (
	"bytes"
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "__engine":
			os.Exit(runner.Supervise())
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__hook_filter":
			os.Exit(hook.FilterExec(os.Args[2:]))
		case "__hook_collect":
			os.Exit(hook.Collect(os.Args[2:]))
		}
	}
	os.Exit(m.Run())
}

func TestFaultMatrix(t *testing.T) {
	t.Run("C1", claimAndLaunch)
	t.Run("C2", cancelAndResume)
	t.Run("C3", publication)
	t.Run("C4", workGC)
	t.Run("C5", pinnedGeneration)
	t.Run("C6", projectionsAndAdmission)
}

func must(t *testing.T, err error) {
	t.Helper()
	if err != nil {
		t.Fatal(err)
	}
}

type object = map[string]any

func encoded(t *testing.T, v any) []byte {
	t.Helper()
	b, err := json.Marshal(v)
	must(t, err)
	return b
}

type fixture struct {
	root           string
	volumes        map[safefs.Role]*safefs.Root
	db             *sqlite.Store
	sql            *sql.DB
	svc            run.Service
	worker         *run.Executor
	disk           run.Disk
	local          *runner.Local
	ast            *pack.AST
	user           run.Principal
	browser, token auth.Credentials
	start          run.Start
}

func volumes(t *testing.T, root string) map[safefs.Role]*safefs.Root {
	t.Helper()
	paths := map[safefs.Role]string{}
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		paths[role] = filepath.Join(root, string(role))
		must(t, os.MkdirAll(paths[role], 0700))
	}
	roots, err := safefs.OpenVolumes(paths, safefs.Options{TemporaryCI: true})
	must(t, err)
	t.Cleanup(func() {
		for _, r := range roots {
			_ = r.Close()
		}
	})
	return roots
}

func verifyAt(v run.Volume, name string) error {
	dir, err := v.Directory(name)
	if err != nil {
		return err
	}
	defer dir.Close()
	actual, err := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	if err != nil {
		return err
	}
	r, err := safefs.Open(safefs.Reference, actual, safefs.Options{})
	if err != nil {
		return err
	}
	defer r.Close()
	if report := bundle.Verify(r); !report.OK {
		return fmt.Errorf("verify: %v", report.Issues)
	}
	return nil
}

func openFixture(t *testing.T, path string) *fixture {
	t.Helper()
	roots := volumes(t, path)
	f := &fixture{root: path, volumes: roots}
	f.disk = run.Disk{Control: roots[safefs.Database], Work: roots[safefs.Work], Results: roots[safefs.Bundle], Verify: verifyAt}
	packDir, err := filepath.Abs("../../packs/sample-count")
	must(t, err)
	src, err := safefs.Open(safefs.Reference, packDir, safefs.Options{})
	must(t, err)
	defer src.Close()
	lock, err := pack.Read(src, "pack.lock.json", 1<<20)
	must(t, err)
	f.ast, err = pack.Load(src, pack.Digest(lock))
	must(t, err)
	f.local = &runner.Local{DB: roots[safefs.Database], Work: roots[safefs.Work], Site: runner.Site{
		Engine: "custom", Runtime: "local", Endpoint: "fixture", Version: "1", Profile: pack.Digest(lock),
		Program: "/usr/bin/python3", Entry: filepath.Join(packDir, f.ast.Entrypoint()), Config: proctree.Config{AllowSubreaper: true},
	}}
	f.openDB(t)
	t.Cleanup(func() {
		if f.db != nil {
			_ = f.db.Close()
		}
	})
	f.sql, err = sql.Open("sqlite", filepath.Join(path, string(safefs.Database), "control.sqlite")+"?_pragma=foreign_keys(1)&_pragma=busy_timeout(5000)")
	must(t, err)
	t.Cleanup(func() { _ = f.sql.Close() })
	return f
}

func (f *fixture) openDB(t *testing.T) {
	t.Helper()
	dir, err := f.volumes[safefs.Database].Directory(".")
	must(t, err)
	defer dir.Close()
	f.db, err = sqlite.Open(t.Context(), dir)
	must(t, err)
	f.db.CacheAbsent = f.local.CacheAbsent
	f.db.ProjectDraft = f.ast.ProjectStoredDraft
	f.svc = run.Service{Store: f.db, Driver: f.local}
	f.local.CheckMaterialize, f.local.Permit = f.svc.CheckMaterialize, f.svc.CheckPermit
}

func newFixture(t *testing.T) *fixture {
	t.Helper()
	f := openFixture(t, t.TempDir())
	ctx, now := t.Context(), time.Now()
	must(t, f.db.PutUser(ctx, "owner", "tester", "unused", "owner"))
	var err error
	f.browser, err = auth.NewSession("owner", now, now.Add(time.Hour))
	must(t, err)
	f.token, err = auth.NewToken("owner", auth.Read|auth.Draft|auth.Execute, now, now.Add(time.Hour))
	must(t, err)
	for _, c := range []auth.Credentials{f.browser, f.token} {
		must(t, f.db.PutSession(ctx, c.Record))
	}
	f.user = run.Principal{User: "owner", Session: f.browser.Record.SessionID, Scopes: run.Read | run.Draft | run.Execute}
	return f
}

// Seed only a planned Run. Each test owns the decision or physical operation it exercises.
func (f *fixture) planned(t *testing.T) {
	t.Helper()
	f.planCount(t, 1)
}

func (f *fixture) planCount(t *testing.T, count int) {
	t.Helper()
	ctx := t.Context()
	payload := fmt.Sprintf(`{"config":{},"options":{},"samples":[{"sample":"A","fragments":%d}]}`, count)
	input := run.DraftInput{Workflow: f.ast.ID(), Contract: pack.Digest(f.ast.Projection()), Payload: json.RawMessage(payload)}
	saved, err := f.db.SaveDraft(ctx, f.user, input)
	must(t, err)
	input.Revision = saved.Revision
	snap, err := f.db.IssueSnapshot(ctx, f.user, run.SnapshotRequest{DraftInput: input, DraftID: saved.SnapshotID, DraftDigest: saved.Digest}, json.RawMessage("[]"), time.Now().Add(time.Hour))
	must(t, err)
	rec, err := f.db.CreateRun(ctx, f.user, run.CreateRequest{Key: "create", SnapshotID: snap.SnapshotID, Workflow: input.Workflow, Contract: snap.Contract, Digest: snap.Digest})
	must(t, err)
	if f.ast.FileOutputs() {
		must(t, f.worker.Preflight(ctx, f.user, rec.RunID, rec.Revision))
	} else {
		must(t, f.svc.Preflight(ctx, f.user, rec.RunID, rec.Revision, "validating"))
		must(t, f.svc.Preflight(ctx, f.user, rec.RunID, rec.Revision+1, "planned"))
	}
	f.start = run.Start{Run: rec.RunID, Key: "start", Revision: rec.Revision + 2, Mode: "local", Engine: f.local.Site.Engine,
		Isolation: "subreaper_pgid", Version: "1", Endpoint: "fixture", Profile: f.local.Site.Profile, Envelope: snap.Digest}
}

func (f *fixture) state(t *testing.T) (state run.State) {
	t.Helper()
	must(t, f.db.Edit(t.Context(), f.start.Run, nil, func(_ run.Tx, s run.State) error { state = s; return nil }))
	return state
}

func (f *fixture) reserve(t *testing.T) run.Intent {
	t.Helper()
	i, err := f.svc.Reserve(t.Context(), f.user, f.start)
	must(t, err)
	return i
}

func (f *fixture) count(t *testing.T, query string, args ...any) int {
	t.Helper()
	var n int
	must(t, f.sql.QueryRowContext(t.Context(), query, args...).Scan(&n))
	return n
}

func (f *fixture) exec(t *testing.T, query string, args ...any) {
	t.Helper()
	_, err := f.sql.ExecContext(t.Context(), query, args...)
	must(t, err)
}

func (f *fixture) bundles(id string) (*bundle.Store, error) {
	return bundle.New(f.volumes[safefs.Database], f.volumes[safefs.Bundle], id)
}
func (f *fixture) collect(ctx context.Context, p *run.Principal, op run.Cleanup) error {
	b, err := f.bundles(op.Run)
	if err != nil {
		return err
	}
	purge := func(id string, load bundle.LoadState) error { return b.PurgeWork(f.local.Work, id, load) }
	del := func(manual bool, load bundle.LoadState) error { return b.DeleteRun(f.local.Work, manual, load) }
	return run.Collect(ctx, f.db, b, purge, del, []string{"counts"}, p, op)
}

func (f *fixture) handler(t *testing.T, slot *httpapi.Relay) http.Handler {
	t.Helper()
	interpreter, err := filepath.EvalSymlinks("/usr/bin/python3")
	must(t, err)
	exe, err := os.ReadFile(interpreter)
	must(t, err)
	hooks := hook.Site{Processes: f.local.Site.Config, Interpreters: map[string]hook.Interpreter{"python": {Path: interpreter, SHA256: pack.Digest(exe)}}}
	worker := &run.Executor{Store: f.db, Service: f.svc, Disk: f.disk, Local: f.local, Workflow: f.ast, Hooks: hooks}
	f.worker = worker
	config := httpapi.Config{Origin: "http://localhost", Store: f.db, Runs: f.svc, Workflow: f.ast, Executor: worker, Hooks: hooks, Bundle: f.bundles, Slot: slot}
	config.Manifest = func(id, g string) (m bundle.Manifest, digest string, err error) {
		raw, err := pack.Read(f.volumes[safefs.Bundle], "runs/"+id+"/generations/"+g+"/manifest.json", 1<<20)
		if err != nil {
			return m, "", err
		}
		err = json.Unmarshal(raw, &m)
		return m, pack.Digest(raw), err
	}
	h, err := httpapi.New(config)
	must(t, err)
	return h
}

func (f *fixture) request(ctx context.Context, method, path string, data []byte) *http.Request {
	r := httptest.NewRequestWithContext(ctx, method, "http://localhost/api/v1/"+path, bytes.NewReader(data))
	r.Header.Set("Content-Type", "application/json")
	r.Header.Set("Origin", "http://localhost")
	r.Header.Set("X-CSRF-Token", f.browser.CSRF)
	for _, c := range (auth.Validator{}).Cookies(f.browser) {
		r.AddCookie(c)
	}
	return r
}

func response(h http.Handler, r *http.Request) *httptest.ResponseRecorder {
	w := httptest.NewRecorder()
	h.ServeHTTP(w, r)
	return w
}
func checkResponse(t *testing.T, w *httptest.ResponseRecorder, status int, code string) {
	t.Helper()
	if w.Code != status {
		t.Fatalf("wanted %d, got %d: %.500s", status, w.Code, w.Body.String())
	}
	if code != "" {
		var problem struct{ Code string }
		must(t, json.Unmarshal(w.Body.Bytes(), &problem))
		if problem.Code != code {
			t.Fatalf("wanted %s, got %s", code, problem.Code)
		}
	}
}

func (f *fixture) pointer(t *testing.T) string {
	t.Helper()
	b, err := os.ReadFile(filepath.Join(f.root, string(safefs.Bundle), "runs", f.start.Run, "CURRENT"))
	if os.IsNotExist(err) {
		return ""
	}
	must(t, err)
	return strings.TrimSuffix(string(b), "\n")
}
