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
	snap, e := s.IssueSnapshot(ctx, p, d, []byte("[]"), now.Add(time.Minute))
	must(t, e)
	replies := make(chan error, 2)
	for range 2 {
		go func() { _, e := s.SaveDraft(ctx, p, d); replies <- e }()
	}
	first, second := <-replies, <-replies
	if (first == nil) == (second == nil) {
		t.Fatalf("draft CAS %v %v", first, second)
	}
	if _, e = s.CreateRun(ctx, p, "key", snap.SnapshotID); !errors.Is(e, run.ErrStale) {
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
