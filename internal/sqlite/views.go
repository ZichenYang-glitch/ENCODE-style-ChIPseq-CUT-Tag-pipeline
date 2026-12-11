package sqlite

import (
	"context"
	"database/sql"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"strconv"
	"time"
)

func (s *Store) Page(ctx context.Context, p run.Principal, kind, id string, after int64, limit int) (out map[string]any, err error) {
	tx, e := s.reader.BeginTx(ctx, &sql.TxOptions{ReadOnly: true})
	if e != nil {
		return nil, e
	}
	defer func() { _ = tx.Rollback() }()
	q := New(tx)
	resource := id
	if kind == "profiles" {
		resource = ""
	}
	if e = authorize(ctx, q, p, resource, run.Read); e != nil {
		return nil, e
	}
	if after < 0 || limit < 1 || limit > 200 {
		return nil, run.ErrConflict
	}
	var query string
	var args []any
	out = map[string]any{}
	switch kind {
	case "runs":
		query = `SELECT r.rowid AS cursor,r.run_id,r.state,r.revision,r.active_attempt_id,r.projected_generation AS current_generation_id,s.workflow_id,r.created_at
 FROM runs r JOIN input_snapshots s ON s.snapshot_id=r.snapshot_id
 WHERE r.rowid>? AND r.deletion_state='active' AND (r.owner_id=? OR EXISTS(SELECT 1 FROM json_each(r.acl_json) WHERE key=? AND type='integer' AND value BETWEEN 0 AND 7 AND (value & 1)=1))
 ORDER BY r.rowid LIMIT ?`
		args = []any{after, p.User, p.User, limit + 1}
	case "generations":
		query = "SELECT rowid AS cursor,generation AS generation_id,attempt_id,manifest_sha256,state,published_at FROM run_generations WHERE run_id=? AND rowid>? ORDER BY rowid LIMIT ?"
		var current sql.NullString
		if e = q.db.QueryRowContext(ctx, "SELECT projected_generation FROM runs WHERE run_id=?", id).Scan(&current); e != nil {
			return nil, e
		}
		out["current_generation_id"], _ = current.Value()
	case "events":
		query = "SELECT seq AS cursor,seq,kind,detail_code,attempt_id,revision,generation,occurred_at FROM security_audit_events WHERE run_id=? AND seq>? ORDER BY seq LIMIT ?"
	case "attempts":
		query = "SELECT attempt_no AS cursor,attempt_no,attempt_id,state,created_at,finished_at,resumed_from_attempt_id,cache_envelope_sha256 FROM run_attempts WHERE run_id=? AND attempt_no>? ORDER BY attempt_no LIMIT ?"
	case "profiles":
		query = "SELECT rowid AS cursor,profile_id,revision_id,manifest_sha256 FROM reference_revisions WHERE profile_id=? AND is_current=1 AND rowid>? ORDER BY rowid LIMIT ?"
		args = []any{id, after, limit + 1}
	default:
		return nil, run.ErrDenied
	}
	if args == nil {
		args = []any{id, after, limit + 1}
	}
	items, e := projection(ctx, q, query, args...)
	if e != nil {
		return nil, e
	}
	out["complete"] = len(items) <= limit
	out["next_cursor"] = nil
	if len(items) > limit {
		items = items[:limit]
		out["next_cursor"] = strconv.FormatInt(items[limit-1]["cursor"].(int64), 10)
	}
	for _, item := range items {
		delete(item, "cursor")
	}
	out[kind] = items
	return out, nil
}
func (s *Store) Attempt(ctx context.Context, p run.Principal, id, attempt string) (i run.Attempt, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, id, run.Read); e != nil {
			return e
		}
		var row RunAttempt
		var e error
		if attempt == "" {
			row, e = q.LastAttempt(ctx, id)
		} else {
			row, e = q.ReadAttempt(ctx, ReadAttemptParams{id, attempt})
		}
		if e != nil {
			return e
		}
		i = run.Attempt{Intent: intent(row), Phase: row.State}
		if row.ExitCode.Valid {
			n := int(row.ExitCode.Int64)
			i.Exit = &n
		}
		return times(map[*time.Time]sql.NullString{&i.Claimed: row.ClaimedAt, &i.Finished: row.FinishedAt})
	})
	return
}

func (s *Store) InstallReference(ctx context.Context, name, revision, digest string) error {
	return s.write(ctx, func(q *Queries) error {
		if _, e := q.db.ExecContext(ctx, "UPDATE reference_revisions SET is_current=0 WHERE profile_id=?", name); e != nil {
			return e
		}
		r, e := q.db.ExecContext(ctx, `INSERT INTO reference_revisions(profile_id,revision_id,root_ref,manifest_sha256,is_current) VALUES(?,?,'reference_root',?,1)
 ON CONFLICT(profile_id,revision_id) DO UPDATE SET is_current=1 WHERE manifest_sha256=excluded.manifest_sha256`, name, revision, digest)
		if e != nil {
			return e
		}
		return one(r.RowsAffected())
	})
}

func (s *Store) InterruptedPlans(ctx context.Context) (map[string]string, error) {
	rows, e := New(s.reader).InterruptedValidations(ctx)
	if e != nil {
		return nil, e
	}
	out := map[string]string{}
	for _, r := range rows {
		out[r.RunID] = r.PayloadSha256
	}
	return out, nil
}
