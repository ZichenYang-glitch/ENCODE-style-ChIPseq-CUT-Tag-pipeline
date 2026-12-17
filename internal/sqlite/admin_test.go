package sqlite

import (
	"errors"
	"os"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func adminFixture(t *testing.T) *Store {
	t.Helper()
	dir, err := os.Open(t.TempDir())
	must(t, err)
	defer func() { _ = dir.Close() }()
	s, err := Open(t.Context(), dir)
	must(t, err)
	t.Cleanup(func() { must(t, s.Close()) })
	return s
}

func TestAdminSuccession(t *testing.T) {
	s, ctx := adminFixture(t), t.Context()
	const uid = 1203
	login := func(name, password string) run.Principal {
		t.Helper()
		c, err := s.Login(ctx, name, password)
		must(t, err)
		return run.Principal{User: c.Record.UserID, Session: c.Record.SessionID, Scopes: 7}
	}
	token := func(user string) run.Principal {
		t.Helper()
		now := time.Now()
		c, err := auth.NewToken(user, auth.Read, now, now.Add(time.Hour))
		must(t, err)
		must(t, s.PutSession(ctx, c.Record))
		return run.Principal{User: user, Session: c.Record.SessionID, Scopes: 1}
	}
	revoked := func(ps ...run.Principal) {
		t.Helper()
		for _, p := range ps {
			rec, err := s.Session(ctx, p.Session)
			must(t, err)
			if !rec.Revoked {
				t.Fatal("pre-change session survived")
			}
		}
	}
	must(t, s.Bootstrap(ctx, "first", "first-secret"))
	a := login("first", "first-secret")
	at := token(a.User)
	_, err := s.Accounts(ctx, a, "create_member_account", "", "second", "member-secret", false)
	must(t, err)
	b := login("second", "member-secret")
	bt := token(b.User)

	// Keep a real private Run across both changes. An administrator does not
	// acquire the former administrator's Runs.
	d := DraftInput{Workflow: "wf", Contract: strings.Repeat("a", 64), Payload: []byte(`{"config":{},"options":{},"samples":[]}`)}
	saved, err := s.SaveDraft(ctx, a, d)
	must(t, err)
	d.Revision = saved.Revision
	snap, err := s.IssueSnapshot(ctx, a, run.SnapshotRequest{DraftInput: d, DraftID: saved.SnapshotID, DraftDigest: saved.Digest}, []byte("[]"), time.Now().Add(time.Hour))
	must(t, err)
	rec, err := s.CreateRun(ctx, a, run.CreateRequest{Key: "once", Workflow: "wf", Contract: d.Contract, SnapshotID: snap.SnapshotID, Digest: snap.Digest})
	must(t, err)
	checkOwner := func() {
		t.Helper()
		owner, err := s.Allowed(ctx, a.User, rec.RunID, auth.Read)
		must(t, err)
		other, err := s.Allowed(ctx, b.User, rec.RunID, auth.Read)
		must(t, err)
		if !owner || other {
			t.Fatal("run access changed")
		}
	}
	checkOwner()
	if err := s.AppointAdmin(ctx, uid, "second", "member-secret", false); err == nil {
		t.Fatal("member password reused")
	}
	must(t, s.AppointAdmin(ctx, uid, "second", "second-secret", false))
	revoked(b, bt)
	if _, err := s.Login(ctx, "second", "member-secret"); !errors.Is(err, auth.ErrUnauthorized) {
		t.Fatal("old member password accepted", err)
	}
	_ = token(b.User)
	if s.DismissAdmin(ctx, uid, "first") == nil {
		t.Fatal("member login or token accepted as administrator login")
	}
	second := login("second", "second-secret")
	if second.User != b.User {
		t.Fatal("changed identity")
	}
	for _, p := range []run.Principal{a, second} {
		for _, target := range []string{a.User, second.User} {
			for _, op := range []string{"set_account_status", "reset_account_password", "revoke_account_sessions"} {
				if _, err := s.Accounts(ctx, p, op, target, "", "new-password", false); !errors.Is(err, run.ErrDenied) {
					t.Fatalf("allowed admin target %s: %v", op, err)
				}
			}
		}
	}
	// Failure at the final audit insert must also roll back session and role writes.
	_, err = s.writer.ExecContext(ctx, `CREATE TEMP TRIGGER fail_audit BEFORE INSERT ON security_audit_events
		WHEN NEW.detail_code='dismiss_admin' BEGIN SELECT RAISE(ABORT,'audit unavailable'); END`)
	must(t, err)
	if err := s.DismissAdmin(ctx, uid, "first"); err == nil || !strings.Contains(err.Error(), "audit unavailable") {
		t.Fatal(err)
	}
	_, err = s.Accounts(ctx, a, "list_accounts", "", "", "", false)
	must(t, err)
	_, err = s.writer.ExecContext(ctx, "DROP TRIGGER fail_audit")
	must(t, err)
	must(t, s.DismissAdmin(ctx, uid, "first"))
	revoked(a, at)
	first := login("first", "first-secret")
	if first.User != a.User {
		t.Fatal("dismissal replaced user")
	}
	if _, err := s.Accounts(ctx, first, "list_accounts", "", "", "", false); !errors.Is(err, run.ErrDenied) {
		t.Fatal("dismissal retained admin access", err)
	}
	checkOwner()
	if s.DismissAdmin(ctx, uid, "second") == nil {
		t.Fatal("last admin dismissed")
	}
	_, err = s.Accounts(ctx, second, "set_account_status", a.User, "", "", false)
	must(t, err)
	revoked(first)
	if s.AppointAdmin(ctx, uid, "first", "disabled-new", false) == nil {
		t.Fatal("promoted disabled user")
	}
	var n int
	must(t, s.reader.QueryRowContext(ctx, `SELECT count(*) FROM security_audit_events WHERE kind='account'
		AND actor_id IS NULL AND json_extract(lifecycle_payload,'$.uid')=?
		AND ((detail_code='appoint_admin' AND json_extract(lifecycle_payload,'$.user_id')=?)
		OR (detail_code='dismiss_admin' AND json_extract(lifecycle_payload,'$.user_id')=?))`, uid, b.User, a.User).Scan(&n))
	if n != 2 {
		t.Fatal("incorrect role audit", n)
	}
}

func TestAdminAbsent(t *testing.T) {
	s, ctx := adminFixture(t), t.Context()
	create := func(name string) error { return s.AppointAdmin(ctx, 1203, name, "new-secret", true) }
	if create("first") == nil {
		t.Fatal("created first user via maintenance")
	}
	must(t, s.Bootstrap(ctx, "absent", "original-secret"))
	if create("absent") == nil || s.Bootstrap(ctx, "other", "another-secret") == nil {
		t.Fatal("account replaced or bootstrapped twice")
	}
	must(t, create("successor"))
	if s.DismissAdmin(ctx, 1203, "absent") == nil {
		t.Fatal("unconfirmed successor")
	}
	_, err := s.Login(ctx, "successor", "new-secret")
	must(t, err)
	must(t, s.DismissAdmin(ctx, 1203, "absent"))
	// Even an old disabled administrator with prior logins cannot serve as fallback.
	must(t, s.AppointAdmin(ctx, 1203, "absent", "updated-secret", false))
	_, err = s.Login(ctx, "absent", "updated-secret")
	must(t, err)
	_, err = s.writer.ExecContext(ctx, "UPDATE users SET disabled_at=? WHERE login_name='absent'", stamp(time.Now()))
	must(t, err)
	if s.DismissAdmin(ctx, 1203, "successor") == nil {
		t.Fatal("counted disabled administrator")
	}
	must(t, s.DismissAdmin(ctx, 1203, "absent"))
	if _, err = s.Login(ctx, "absent", "updated-secret"); !errors.Is(err, auth.ErrUnauthorized) {
		t.Fatal("dismissal re-enabled disabled user", err)
	}
}
