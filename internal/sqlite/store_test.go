package sqlite

import (
	"context"
	"database/sql"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func must(t *testing.T, e error) {
	t.Helper()
	if e != nil {
		t.Fatal(e)
	}
}
func TestDatabaseAdmission(t *testing.T) {
	ctx := t.Context()
	name := t.TempDir()
	dir, e := os.Open(name)
	must(t, e)
	defer func() { _ = dir.Close() }()
	s, e := Open(ctx, dir)
	must(t, e)
	var n int
	must(t, s.reader.QueryRow("SELECT count(*) FROM sqlite_schema WHERE type='table'").Scan(&n))
	if n != 12 {
		t.Fatalf("table count %d", n)
	}
	if _, e = s.reader.Exec("UPDATE users SET role='user'"); e == nil {
		t.Fatal("reader writable")
	}
	if _, e = Open(ctx, dir); e == nil {
		t.Fatal("second controller admitted")
	}
	must(t, s.Close())
	s, e = Open(ctx, dir)
	must(t, e)
	must(t, s.Close())
	db, e := sql.Open("sqlite", filepath.Join(name, "control.sqlite"))
	must(t, e)
	_, e = db.Exec("DROP INDEX one_open_attempt")
	must(t, e)
	must(t, db.Close())
	if _, e = Open(ctx, dir); e == nil {
		t.Fatal("altered schema accepted")
	}
}
func TestSnapshotBindsLatestDraftAndSession(t *testing.T) {
	ctx := t.Context()
	dir, e := os.Open(t.TempDir())
	must(t, e)
	defer func() { _ = dir.Close() }()
	s, e := Open(ctx, dir)
	must(t, e)
	defer func() { _ = s.Close() }()
	must(t, s.PutUser(ctx, "u", "u", "hash", "user"))
	now := time.Now()
	cred, e := auth.NewToken("u", auth.Read|auth.Draft|auth.Execute, now, now.Add(time.Hour))
	must(t, e)
	must(t, s.PutSession(ctx, cred.Record))
	p := run.Principal{User: "u", Session: cred.Record.SessionID, Scopes: 7}
	d := DraftInput{Workflow: "one", Payload: []byte(`{"n":1}`), Contract: strings.Repeat("a", 64)}
	saved, e := s.SaveDraft(ctx, p, d)
	must(t, e)
	if saved.Revision != 1 {
		t.Fatal(saved)
	}
	d.Revision = 1
	d.Payload = []byte(`{"config":{},"options":{},"samples":[]}`)
	snap, e := s.IssueSnapshot(ctx, p, run.SnapshotRequest{DraftInput: d, DraftID: saved.SnapshotID, DraftDigest: saved.Digest}, []byte("[]"), now.Add(time.Minute))
	must(t, e)
	replies := make(chan error, 2)
	for range 2 {
		go func() { _, e := s.SaveDraft(ctx, p, d); replies <- e }()
	}
	first, second := <-replies, <-replies
	if (first == nil) == (second == nil) {
		t.Fatalf("draft CAS %v %v", first, second)
	}
	if _, e = s.CreateRun(ctx, p, run.CreateRequest{Key: "key", SnapshotID: snap.SnapshotID, Workflow: d.Workflow, Contract: snap.Contract, Digest: snap.Digest}); !errors.Is(e, run.ErrStale) {
		t.Fatal(e)
	}
	must(t, s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(context.Background(), "UPDATE users SET disabled_at=?", stamp(now))
		return e
	}))
	if _, e = s.SaveDraft(ctx, p, d); !errors.Is(e, run.ErrDenied) {
		t.Fatal(e)
	}
}
func TestClockCodec(t *testing.T) {
	at := time.Date(2026, 1, 2, 3, 4, 5, 123456789, time.FixedZone("east", 8*3600))
	raw := stamp(at)
	parsed, e := parse(raw)
	must(t, e)
	if raw != "2026-01-01T19:04:05.123456Z" || len(raw) != 27 || !parsed.Equal(at.Truncate(time.Microsecond)) {
		t.Fatal(raw)
	}
	for _, bad := range []string{"2026-02-30T00:00:00.000000Z", "2026-01-01T00:00:00Z"} {
		if _, e = parse(bad); e == nil {
			t.Fatal(bad)
		}
	}
}

func TestReservedSchedulerReadOnly(t *testing.T) {
	ctx := t.Context()
	dir, e := os.Open(t.TempDir())
	must(t, e)
	defer func() { _ = dir.Close() }()
	s, e := Open(ctx, dir)
	must(t, e)
	defer func() { _ = s.Close() }()
	now := time.Now()
	must(t, s.PutUser(ctx, "owner", "owner", "hash", "user"))
	cred, e := auth.NewSession("owner", now, now.Add(time.Hour))
	must(t, e)
	must(t, s.PutSession(ctx, cred.Record))
	p := run.Principal{User: "owner", Session: cred.Record.SessionID, Scopes: 7}
	hash := strings.Repeat("3", 64)
	v := DraftInput{Workflow: "wf", Contract: hash, Payload: []byte("{}")}
	draft, e := s.SaveDraft(ctx, p, v)
	must(t, e)
	v.Revision = draft.Revision
	v.Payload = []byte(`{"config":{},"options":{},"samples":[]}`)
	snap, e := s.IssueSnapshot(ctx, p, run.SnapshotRequest{DraftInput: v, DraftID: draft.SnapshotID, DraftDigest: draft.Digest}, []byte("[]"), now.Add(time.Minute))
	must(t, e)
	r, e := s.CreateRun(ctx, p, run.CreateRequest{Key: "create", SnapshotID: snap.SnapshotID, Workflow: v.Workflow, Contract: snap.Contract, Digest: snap.Digest})
	must(t, e)
	svc := run.Service{Store: s}
	must(t, svc.Preflight(ctx, p, r.RunID, 1, "validating"))
	must(t, svc.Preflight(ctx, p, r.RunID, 2, "planned"))
	i, e := svc.Reserve(ctx, p, run.Start{Run: r.RunID, Revision: 3, Key: "one", Mode: "local", Isolation: "subreaper_pgid", Endpoint: "site", Envelope: hash, Profile: hash, Engine: "snakemake", Version: "8.30.0"})
	must(t, e)
	for _, tc := range []struct{ scheduler, native string }{{"pbs", "123[7].server"}, {"slurm", "123_7.batch"}} {
		must(t, s.write(ctx, func(q *Queries) error {
			if _, e := q.db.ExecContext(ctx, "UPDATE run_attempts SET executor_mode='scheduler-native',engine_executor=?,scheduler_kind=?,cluster='station' WHERE attempt_id=?", tc.scheduler, tc.scheduler, i.Attempt); e != nil {
				return e
			}
			_, e := q.db.ExecContext(ctx, `INSERT INTO attempt_jobs(ref_id,attempt_id,submission_key,role,ownership,scheduler,cluster_or_server,native_id) VALUES(?,?,?,'task','owned',?,'station',?)`, tc.scheduler, i.Attempt, tc.scheduler, tc.scheduler, tc.native)
			return e
		}))
		ev, e := s.Execution(ctx, p, r.RunID, i.Attempt)
		must(t, e)
		found := false
		for _, j := range ev.Jobs {
			if j.Scheduler == tc.scheduler && j.NativeID != nil && *j.NativeID == tc.native && j.ExitCode == nil {
				found = true
			}
		}
		if ev.Mode != "scheduler-native" || !found || ev.InventoryComplete {
			t.Fatal(ev)
		}
		imported := i
		imported.Mode = ev.Mode
		if e = svc.ClaimAttempt(ctx, imported, "worker", now.Add(time.Hour)); !errors.Is(e, run.ErrDenied) {
			t.Fatal(e)
		}
		if e = svc.Launch(ctx, imported, "worker"); !errors.Is(e, run.ErrDenied) {
			t.Fatal(e)
		}
		must(t, s.Edit(ctx, r.RunID, nil, func(_ run.Tx, state run.State) error {
			if state.Revision != 4 || state.Attempt.Worker != "" || !state.Attempt.Permitted.IsZero() {
				t.Fatal(state)
			}
			return nil
		}))
		if e = svc.Reconcile(ctx, r.RunID); !errors.Is(e, run.ErrDenied) {
			t.Fatal(e)
		}
		if e = svc.Cancel(ctx, p, r.RunID, 4, "stop"); !errors.Is(e, run.ErrDenied) {
			t.Fatal(e)
		}
	}
}

func TestProjectionAndCreateKeyAreAtomic(t *testing.T) {
	dir, e := os.Open(t.TempDir())
	must(t, e)
	defer func() { _ = dir.Close() }()
	ctx := t.Context()
	s, e := Open(ctx, dir)
	must(t, e)
	defer func() { _ = s.Close() }()
	must(t, s.Bootstrap(ctx, "admin", "fixture-password"))
	c, e := s.Login(ctx, "admin", "fixture-password")
	must(t, e)
	p := run.Principal{User: c.Record.UserID, Session: c.Record.SessionID, Scopes: 7}
	d := DraftInput{Workflow: "wf", Contract: strings.Repeat("a", 64), Payload: []byte(`{"config":{},"options":{},"sample_rows":[]}`)}
	saved, e := s.SaveDraft(ctx, p, d)
	must(t, e)
	d.Payload = []byte(`{"config":{},"options":{},"samples":[]}`)
	d.Revision = saved.Revision
	sign := run.SnapshotRequest{DraftInput: d, DraftID: saved.SnapshotID, DraftDigest: "wrong"}
	if _, e = s.IssueSnapshot(ctx, p, sign, []byte("[]"), time.Now().Add(time.Hour)); !errors.Is(e, run.ErrStale) {
		t.Fatal(e)
	}
	sign.DraftDigest = saved.Digest
	snap, e := s.IssueSnapshot(ctx, p, sign, []byte("[]"), time.Now().Add(time.Hour))
	must(t, e)
	req := run.CreateRequest{Key: "once", Workflow: "wf", Contract: d.Contract, SnapshotID: snap.SnapshotID, Digest: snap.Digest}
	override := func(field string) run.CreateRequest {
		r := req
		switch field {
		case "workflow":
			r.Workflow = "other"
		case "contract":
			r.Contract = "other"
		case "snapshot":
			r.SnapshotID = "other"
		case "digest":
			r.Digest = "other"
		}
		return r
	}
	fields := []string{"workflow", "contract", "snapshot", "digest"}
	for _, field := range fields {
		if _, e = s.CreateRun(ctx, p, override(field)); !errors.Is(e, run.ErrStale) {
			t.Fatal(field, e)
		}
	}
	type result struct {
		r run.RunReceipt
		e error
	}
	res := make(chan result, 8)
	for range cap(res) {
		go func() { r, e := s.CreateRun(ctx, p, req); res <- result{r, e} }()
	}
	first := <-res
	must(t, first.e)
	for range cap(res) - 1 {
		next := <-res
		must(t, next.e)
		if next.r != first.r {
			t.Fatal("duplicate Run")
		}
	}
	for _, field := range fields {
		if _, e = s.CreateRun(ctx, p, override(field)); !errors.Is(e, run.ErrKey) {
			t.Fatal(field, e)
		}
	}
	_, e = s.SaveDraft(ctx, p, d)
	must(t, e)
	replay, e := s.CreateRun(ctx, p, req)
	must(t, e)
	if replay != first.r {
		t.Fatal(replay)
	}
	var runs, attempts int
	must(t, s.reader.QueryRowContext(ctx, "SELECT (SELECT count(*) FROM runs),(SELECT count(*) FROM run_attempts)").Scan(&runs, &attempts))
	if runs != 1 || attempts != 0 {
		t.Fatal(runs, attempts)
	}
	account, e := s.Accounts(ctx, p, "create_member_account", "", "member", "member-password", false)
	must(t, e)
	uid := account["account"].(map[string]any)["user_id"].(string)
	member, e := s.Login(ctx, "member", "member-password")
	must(t, e)
	mp := run.Principal{User: uid, Session: member.Record.SessionID, Scopes: 7}
	for _, op := range []string{"list_accounts", "create_member_account", "set_account_status", "reset_account_password", "revoke_account_sessions"} {
		_, e = s.Accounts(ctx, mp, op, uid, "bad", "bad-password", false)
		if !errors.Is(e, run.ErrDenied) {
			t.Fatal(op, e)
		}
	}
	_, e = s.Accounts(ctx, p, "reset_account_password", uid, "", "changed-password", true)
	must(t, e)
	if _, e = s.Identity(ctx, mp); !errors.Is(e, run.ErrDenied) {
		t.Fatal("old session after password reset", e)
	}
	member, e = s.Login(ctx, "member", "changed-password")
	must(t, e)
	mp.Session = member.Record.SessionID
	_, e = s.Accounts(ctx, p, "set_account_status", uid, "", "", false)
	must(t, e)
	if _, e = s.Identity(ctx, mp); !errors.Is(e, run.ErrDenied) {
		t.Fatal("old session after disable", e)
	}
}

func TestArtifactSelectionNeverExpandsARequestedID(t *testing.T) {
	db, e := sql.Open("sqlite", ":memory:")
	must(t, e)
	defer func() { _ = db.Close() }()
	_, e = db.Exec(`CREATE TABLE run_artifacts(run_id, generation, artifact_id, role, availability);
	INSERT INTO run_artifacts VALUES ('r','g','a','alignments','present'),('r','g','b','alignments','present'),('r','g','c','logs','present')`)
	must(t, e)
	store := &Store{reader: db}
	for _, tc := range []struct {
		ids     []string
		allowed bool
	}{
		{[]string{"a"}, false}, {[]string{"missing"}, false}, {[]string{"a", "b"}, true}, {[]string{"c"}, true},
	} {
		roles, e := store.PruneRoles(t.Context(), run.Cleanup{Run: "r", Generation: "g", IDs: tc.ids})
		if tc.allowed && (e != nil || len(roles) != 1) || !tc.allowed && !errors.Is(e, run.ErrSelection) {
			t.Fatal(tc, roles, e)
		}
	}
}
