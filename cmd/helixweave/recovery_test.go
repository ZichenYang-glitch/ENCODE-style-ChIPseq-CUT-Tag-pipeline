package main

import (
	"bytes"
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"fmt"
	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"net/http/httptest"
	"path/filepath"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

type pausedWrite struct {
	*httptest.ResponseRecorder
	writing, resume chan struct{}
	once            sync.Once
}

func (w *pausedWrite) Write(p []byte) (int, error) {
	w.once.Do(func() { close(w.writing); <-w.resume })
	return w.ResponseRecorder.Write(p)
}

type controlSQL struct {
	*sql.DB
	t *testing.T
}

func fixtureSQL(t *testing.T, f *controlFixture) controlSQL {
	t.Helper()
	dir, e := f.driver.DB.Directory(".")
	requireOK(t, e)
	db, e := sql.Open("sqlite", fmt.Sprintf("file:/proc/self/fd/%d/control.sqlite?_pragma=foreign_keys(1)&_pragma=busy_timeout(30000)", dir.Fd()))
	requireOK(t, e)
	t.Cleanup(func() { _ = db.Close(); _ = dir.Close() })
	return controlSQL{db, t}
}
func (d controlSQL) exec(q string, args ...any) {
	d.t.Helper()
	_, e := d.Exec(q, args...)
	requireOK(d.t, e)
}
func (d controlSQL) count(q string, args ...any) int {
	d.t.Helper()
	var n int
	requireOK(d.t, d.QueryRow(q, args...).Scan(&n))
	return n
}

type cleanupDisconnect struct {
	*sqlite.Store
	cancel     context.CancelFunc
	loseCommit bool
}

func (s cleanupDisconnect) BeginCleanup(ctx context.Context, p *lifecycle.Principal, c lifecycle.Cleanup, check lifecycle.CheckHead) (lifecycle.LifecycleState, bool, error) {
	state, done, err := s.Store.BeginCleanup(ctx, p, c, check)
	if err == nil {
		s.cancel()
	}
	return state, done, err
}
func (s cleanupDisconnect) EndCleanup(ctx context.Context, c lifecycle.Cleanup) error {
	if s.loseCommit {
		return errInterrupted
	}
	return s.Store.EndCleanup(ctx, c)
}

var errInterrupted = errors.New("interrupted before final database commit")

func TestClaimedArtifactCompletion(t *testing.T) {
	for _, lost := range []bool{false, true} {
		t.Run(fmt.Sprintf("lost-commit-%t", lost), func(t *testing.T) {
			f := setupControl(t)
			pub := f.freeze(t, f.execute(t))
			ctx := t.Context()
			requireOK(t, f.svc.Publish(ctx, f.disk, pub))
			b, e := bundle.New(f.driver.DB, f.roots[safefs.Bundle], f.runID)
			requireOK(t, e)
			purge, del := cleanupFiles(f.driver, b)
			c := lifecycle.Cleanup{Run: f.runID, Mode: "artifacts", Manual: true, Generation: pub.ID, Digest: pub.Digest, Operation: "prune", Revision: f.state(t).Revision, Roles: []string{"counts"}}
			db := fixtureSQL(t, f)
			addSibling := func() {
				db.exec("INSERT INTO run_artifacts(run_id,generation,artifact_id,relative_path,role,size_bytes,sha256) SELECT run_id,generation,'other','other.tsv',role,size_bytes,sha256 FROM run_artifacts WHERE artifact_id='counts'")
			}
			addSibling()
			if err := lifecycle.Collect(ctx, f.db, b, purge, del, []string{"counts"}, &f.p, c); !errors.Is(err, lifecycle.ErrSelection) {
				t.Fatalf("seal/index mismatch: %v", err)
			}
			if db.count("SELECT count(*) FROM security_audit_events WHERE operation_id=?", c.Operation) != 0 {
				t.Fatal("claimed mismatched selector")
			}
			db.exec("DELETE FROM run_artifacts WHERE artifact_id='other'")
			req, cancel := context.WithCancel(ctx)
			defer cancel()
			err := lifecycle.Collect(req, cleanupDisconnect{f.db, cancel, lost}, b, purge, del, []string{"counts"}, &f.p, c)
			if lost {
				if !errors.Is(err, errInterrupted) {
					t.Fatal(err)
				}
				addSibling()
				db.exec("DELETE FROM run_qc_metrics WHERE source_artifact_id='counts'")
				db.exec("DELETE FROM run_artifacts WHERE artifact_id='counts'")
				for range 2 {
					requireOK(t, recoverCleanups(ctx, f.db, f.driver, f.roots[safefs.Bundle]))
				}
				if db.count("SELECT count(*) FROM run_artifacts WHERE artifact_id='other' AND availability='present'") != 1 {
					t.Fatal("recovery added an unclaimed target")
				}
			} else {
				requireOK(t, err)
			}
			requireOK(t, lifecycle.Collect(ctx, f.db, b, purge, del, []string{"counts"}, &f.p, c))
			if db.count("SELECT count(*) FROM run_artifacts WHERE artifact_id='counts' AND availability='pruned' AND pruned_at IS NOT NULL") != 1 || db.count("SELECT count(*) FROM security_audit_events WHERE operation_id=? AND detail_code='complete'", c.Operation) != 1 {
				t.Fatal("incomplete retirement")
			}
			raw, e := pack.Read(f.roots[safefs.Bundle], "runs/"+f.runID+"/generations/g1/manifest.json", 1<<20)
			requireOK(t, e)
			if pack.Digest(raw) != pub.Digest {
				t.Fatal("manifest changed")
			}
		})
	}
}

type planDisconnect struct {
	lifecycle.Store
	calls  int
	atPlan func() error
}

func (s *planDisconnect) Edit(ctx context.Context, id string, p *lifecycle.Principal, fn func(lifecycle.Tx, lifecycle.State) error) error {
	s.calls++
	if s.calls == 2 {
		if err := s.atPlan(); err != nil {
			return err
		}
	}
	return s.Store.Edit(ctx, id, p, fn)
}
func TestPreflightCompletionAfterDisconnect(t *testing.T) {
	for _, tc := range []string{"lost-commit-false", "lost-commit-true", "changed-sheet", "wrong-owner"} {
		t.Run(tc, func(t *testing.T) {
			lost := tc != "lost-commit-false"
			f := setupControl(t)
			ctx := t.Context()
			db := fixtureSQL(t, f)
			db.exec("UPDATE runs SET state='created' WHERE run_id=?", f.runID)
			dir, e := filepath.Abs("../../packs/sample-count")
			requireOK(t, e)
			root, e := openReference(dir)
			requireOK(t, e)
			defer func() { _ = root.Close() }()
			ast, e := pack.Compile(root)
			requireOK(t, e)
			hooks, e := fixtureSite(ast)
			requireOK(t, e)
			x := &lifecycle.Executor{Local: f.driver, Disk: f.disk, Service: f.svc, Store: f.db, Workflow: ast, Hooks: hooks}
			req, cancel := context.WithCancel(ctx)
			defer cancel()
			restore := func() {
				plans, e := f.db.InterruptedPlans(ctx)
				requireOK(t, e)
				requireOK(t, x.RestorePlans(ctx, plans))
			}
			x.Service.Store = &planDisconnect{Store: f.db, atPlan: func() error {
				cancel()
				restore()
				if f.state(t).Phase != "validating" {
					t.Fatal("resident recovery raced active preflight")
				}
				if lost {
					return errInterrupted
				}
				return nil
			}}
			e = x.Preflight(req, f.p, f.runID, f.state(t).Revision)
			want := "planned"
			if lost {
				if !errors.Is(e, errInterrupted) {
					t.Fatal(e)
				}
				switch tc {
				case "wrong-owner":
					requireOK(t, f.db.PutUser(ctx, "other", "other", "test", "owner"))
					db.exec("UPDATE input_snapshots SET owner_id='other' WHERE kind='snapshot'")
					want = "failed"
				case "changed-sheet":
					// A self-consistent file and checksum still have to match the saved inputs.
					root, path := f.roots[safefs.Database], "locks/"+f.runID+"/plan."
					raw, err := pack.Read(root, path+"json", 16<<20)
					requireOK(t, err)
					var plan lifecycle.Plan
					requireOK(t, json.Unmarshal(raw, &plan))
					sheet := plan.Inputs["samples.tsv"]
					if !bytes.Contains(sheet, []byte("A\t7")) {
						t.Fatal("fixture did not contain expected sample")
					}
					plan.Inputs["samples.tsv"] = bytes.Replace(sheet, []byte("A\t7"), []byte("Z\t7"), 1)
					raw, err = json.Marshal(plan)
					requireOK(t, err)
					requireOK(t, root.Write(path+"json", bytes.NewReader(raw), true))
					requireOK(t, root.Write(path+"sha256", strings.NewReader(pack.Digest(raw)), true))
					want = "failed"
				}
				restore()
			} else {
				requireOK(t, e)
			}
			if got := f.state(t).Phase; got != want {
				t.Fatal(got)
			}
		})
	}
}

// Simulate a broken foreign key in an isolated fixture. State transitions
// require the original snapshot, so this run must stay out of recovery.
func TestMissingSnapshotDoesNotBlockRecovery(t *testing.T) {
	f := setupControl(t)
	db := fixtureSQL(t, f)
	db.exec("UPDATE runs SET state='validating' WHERE run_id=?", f.runID)
	db.exec("PRAGMA foreign_keys=OFF; DELETE FROM input_snapshots WHERE kind='snapshot'; PRAGMA foreign_keys=ON")
	plans, err := f.db.InterruptedPlans(t.Context())
	requireOK(t, err)
	if len(plans) != 0 || db.count("SELECT count(*) FROM runs WHERE state='validating'") != 1 {
		t.Fatal("orphaned run entered recovery")
	}
}

func TestPruneIDLength(t *testing.T) {
	c := lifecycle.Cleanup{Run: "r", Operation: "op", Revision: 1, Mode: "artifacts", Manual: true, Generation: "g", Digest: strings.Repeat("a", 64)}
	for _, n := range []int{97, 128, 129} {
		c.IDs = []string{strings.Repeat("a", n)}
		if c.Valid() != pack.ValidArtifactID(c.IDs[0]) {
			t.Fatal(n)
		}
	}
}

type startAfterRunRead struct {
	*sqlite.Store
	start func() error
}

func (s *startAfterRunRead) Page(ctx context.Context, p lifecycle.Principal, kind, id string, after int64, limit int) (map[string]any, error) {
	view, e := s.Store.Page(ctx, p, kind, id, after, limit)
	if e == nil && kind == "run" && s.start != nil {
		e = s.start()
		s.start = nil
	}
	return view, e
}
func TestGetRunSnapshotAcrossStart(t *testing.T) {
	f := setupControl(t)
	dir, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	ast, e := pack.Compile(root)
	requireOK(t, e)
	token, e := auth.NewToken("u", auth.Read, time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(t.Context(), token.Record))
	store := &startAfterRunRead{Store: f.db, start: func() error { _, e := f.svc.Reserve(t.Context(), f.p, f.plan); return e }}
	h, e := httpapi.New(httpapi.Config{Store: store, Workflow: ast, Origin: "http://localhost"})
	requireOK(t, e)
	for count, phase := range []string{"planned", "queued"} {
		r := httptest.NewRequest("GET", "http://localhost/api/v1/runs/"+f.runID, nil)
		r.Header.Set("Authorization", "Bearer "+token.Value)
		w := httptest.NewRecorder()
		h.ServeHTTP(w, r)
		var view struct {
			Run struct {
				State string
				Last  string `json:"last_attempt_id"`
			}
			Attempts []struct {
				ID string `json:"attempt_id"`
			}
		}
		requireOK(t, json.Unmarshal(w.Body.Bytes(), &view))
		if w.Code != 200 || view.Run.State != phase || len(view.Attempts) != count || count == 0 && view.Run.Last != "" || count == 1 && view.Attempts[0].ID != view.Run.Last {
			t.Fatal(w.Code, w.Body.String())
		}
	}
}
func TestRecoverReaderOwners(t *testing.T) {
	f := setupControl(t)
	pub := f.freeze(t, f.execute(t))
	requireOK(t, f.svc.Publish(t.Context(), f.disk, pub))
	holder := f.db.ReaderHolder()
	parts := strings.Split(holder, "/")
	parts[4] = "0"
	for id, owner := range map[string]string{"live": holder, "reused": strings.Join(parts, "/"), "legacy": "download"} {
		requireOK(t, f.db.PinGeneration(t.Context(), f.p, lifecycle.Pin{ID: id, Run: f.runID, Generation: pub.ID, Kind: "reader", Holder: owner}))
	}
	requireOK(t, f.db.Close())
	dir, e := f.driver.DB.Directory(".")
	requireOK(t, e)
	defer func() { _ = dir.Close() }()
	reopened, e := sqlite.Open(t.Context(), dir)
	requireOK(t, e)
	defer func() { _ = reopened.Close() }()
	d := fixtureSQL(t, f)
	if reopened.ReaderHolder() == holder || d.count("SELECT count(*) FROM generation_pins WHERE pin_id IN ('live','legacy')") != 2 || d.count("SELECT count(*) FROM generation_pins WHERE pin_id='reused'") != 0 {
		t.Fatal("incorrect reader owner recovery")
	}
}
func TestNextflowResumeProjection(t *testing.T) {
	f := setupControl(t)
	f.plan.Engine = "nextflow"
	ctx := t.Context()
	first, e := f.svc.Reserve(ctx, f.p, f.plan)
	requireOK(t, e)
	db := fixtureSQL(t, f)
	session := "12345678-1234-1234-1234-123456789abc"
	db.exec("UPDATE run_attempts SET finished_at=created_at, state='failed', cleanup_state='drained',jobs_inventory_complete=1,engine_session_id=? WHERE attempt_id=?", session, first.Attempt)
	db.exec("UPDATE runs SET state='retryable',active_attempt_id=NULL,cache_state='ready',cache_expires_at='2099-01-01T00:00:00.000000Z',revision=revision+1 WHERE run_id=?", f.runID)
	page, e := f.db.Page(ctx, f.p, "run", f.runID, 0, 1)
	requireOK(t, e)
	row := page["run"].(map[string]any)
	if row["resume_eligible"] != true || row["parent_attempt_id"] != first.Attempt {
		t.Fatal(row)
	}
	next := f.plan
	next.Revision = row["revision"].(int64)
	next.Parent = first.Attempt
	next.Key = "next"
	second, e := f.svc.Reserve(ctx, f.p, next)
	requireOK(t, e)
	if second.Session != session || second.Parent != first.Attempt {
		t.Fatal(second)
	}
}
