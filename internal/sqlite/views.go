package sqlite

import (
	"context"
	"database/sql"
	"encoding/json"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"strconv"
	"time"
)

const runView = `SELECT r.rowid AS cursor,r.run_id,s.workflow_id,r.revision,r.state,r.active_attempt_id,r.projected_generation AS current_generation_id,r.cache_state,r.created_at,
 COALESCE((SELECT occurred_at FROM security_audit_events WHERE run_id=r.run_id ORDER BY seq DESC LIMIT 1),r.created_at) AS updated_at,
 a.attempt_id AS last_attempt_id,CASE WHEN r.state='retryable' THEN a.attempt_id ELSE a.resumed_from_attempt_id END AS parent_attempt_id,a.cache_envelope_sha256,
 COALESCE(a.isolation_level,'unavailable') AS isolation_level,COALESCE(a.cleanup_scope,'none') AS cleanup_scope,
 a.cleanup_state,a.jobs_inventory_complete,a.engine_kind,a.executor_mode,a.engine_session_id,r.cache_expires_at
 FROM runs r JOIN input_snapshots s ON s.snapshot_id=r.snapshot_id
 LEFT JOIN run_attempts a ON a.attempt_id=(SELECT attempt_id FROM run_attempts WHERE run_id=r.run_id ORDER BY attempt_no DESC LIMIT 1)`

func projectRun(row map[string]any) {
	expiry, _ := row["cache_expires_at"].(string)
	reasons := []string{}
	switch {
	case row["state"] != "retryable":
		reasons = append(reasons, "RUN_NOT_RETRYABLE")
	case row["cache_state"] != "ready" || expiry <= stamp(time.Now()):
		reasons = append(reasons, "CACHE_UNAVAILABLE")
	case row["cleanup_state"] != "drained" || row["jobs_inventory_complete"] != int64(1):
		reasons = append(reasons, "ATTEMPT_NOT_DRAINED")
	case row["executor_mode"] != "local" || row["engine_kind"] == "custom" || row["engine_kind"] == "nextflow" && (row["engine_session_id"] == nil || row["engine_session_id"] == ""):
		reasons = append(reasons, "ENGINE_RESUME_UNAVAILABLE")
	}
	row["resume_reasons"], row["resume_eligible"] = reasons, len(reasons) == 0
	for _, k := range []string{"cleanup_state", "jobs_inventory_complete", "engine_kind", "executor_mode", "engine_session_id", "cache_expires_at"} {
		delete(row, k)
	}
}

// read keeps authorization and the requested data in one WAL snapshot.
func (s *Store) read(ctx context.Context, fn func(*Queries) error) error {
	tx, err := s.reader.BeginTx(ctx, &sql.TxOptions{ReadOnly: true})
	if err != nil {
		return err
	}
	defer func() { _ = tx.Rollback() }()
	if err := fn(New(tx)); err != nil {
		return err
	}
	return ctx.Err()
}

const draftSummaryView = `SELECT workflow_id,
 CASE WHEN json_valid(canonical_payload) THEN CASE WHEN json_type(canonical_payload,'$.sample_rows')='array'
  THEN canonical_payload->'sample_rows' ELSE canonical_payload->'samples' END END,
 CASE WHEN json_valid(canonical_payload) THEN json_type(canonical_payload,'$.sample_rows') IS NOT 'array' ELSE 0 END,
 COALESCE(CASE WHEN json_valid(canonical_payload) THEN CASE WHEN json_type(canonical_payload,'$.updated_at')='text'
  THEN NULLIF(json_extract(canonical_payload,'$.updated_at'),'') END END, created_at)
 FROM input_snapshots
 WHERE owner_id=? AND kind='draft' AND workflow_id IN (SELECT value FROM json_each(?))`

func (s *Store) DraftSummaries(ctx context.Context, p run.Principal, workflows []string) (map[string]map[string]any, error) {
	tx, err := s.reader.BeginTx(ctx, &sql.TxOptions{ReadOnly: true})
	if err != nil {
		return nil, err
	}
	defer func() { _ = tx.Rollback() }()
	q := New(tx)
	if err = authorize(ctx, q, p, "", run.Read); err != nil {
		return nil, err
	}
	out := map[string]map[string]any{}
	if len(workflows) == 0 {
		return out, nil
	}
	ids, err := json.Marshal(workflows)
	if err != nil {
		return nil, err
	}
	rows, err := q.db.QueryContext(ctx, draftSummaryView, p.User, string(ids))
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	for rows.Next() {
		var workflow, updated string
		var data sql.RawBytes
		var legacy bool
		if err = rows.Scan(&workflow, &data, &legacy, &updated); err != nil {
			return nil, err
		}
		count, err := run.DraftRowCount(data, legacy)
		if err != nil {
			return nil, err
		}
		out[workflow] = map[string]any{"sample_count": count, "updated_at": updated}
	}
	if err = rows.Err(); err != nil {
		return nil, err
	}
	return out, nil
}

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
	scope := run.Read
	if kind == "executed_run" {
		scope = run.Execute
	}
	if e = authorize(ctx, q, p, resource, scope); e != nil {
		return nil, e
	}
	if after < 0 || limit < 1 || limit > 200 {
		return nil, run.ErrConflict
	}
	return readPage(ctx, q, p, kind, id, after, limit)
}
func readPage(ctx context.Context, q *Queries, p run.Principal, kind, id string, after int64, limit int) (map[string]any, error) {
	var query string
	var args []any
	out := map[string]any{}
	switch kind {
	case "runs":
		query = runView + ` WHERE r.rowid>? AND r.deletion_state='active' AND (r.owner_id=? OR EXISTS(SELECT 1 FROM json_each(r.acl_json) WHERE key=? AND type='integer' AND value BETWEEN 0 AND 7 AND (value & 1)=1))
 ORDER BY r.rowid LIMIT ?`
		args = []any{after, p.User, p.User, limit + 1}
	case "run", "executed_run":
		query = runView + " WHERE r.run_id=?"
		args = []any{id}
	case "generations":
		out["run_id"] = id
		query = "SELECT rowid AS cursor,generation AS generation_id,attempt_id,manifest_sha256,state,published_at,retention_policy FROM run_generations WHERE run_id=? AND rowid>? ORDER BY rowid LIMIT ?"
		var current sql.NullString
		if e := q.db.QueryRowContext(ctx, "SELECT projected_generation FROM runs WHERE run_id=?", id).Scan(&current); e != nil {
			return nil, e
		}
		out["current_generation_id"], _ = current.Value()
	case "events":
		query = "SELECT seq AS cursor,event_key AS event_id,occurred_at AS timestamp,detail_code AS message,seq,kind,detail_code,attempt_id,revision,generation,occurred_at FROM security_audit_events WHERE run_id=? AND seq>? ORDER BY seq LIMIT ?"
	case "attempts":
		query = "SELECT attempt_no AS cursor,attempt_no,attempt_id,state,created_at,finished_at,resumed_from_attempt_id,cache_envelope_sha256 FROM run_attempts WHERE run_id=? AND attempt_no>? ORDER BY attempt_no LIMIT ?"
	case "profiles":
		query = "SELECT rowid AS cursor,profile_id,profile_id AS name,revision_id,revision_id AS reference_profile_revision_id,manifest_sha256 FROM reference_revisions WHERE (revision_id,profile_id) IN (SELECT key,value FROM json_each(?)) AND rowid>? ORDER BY rowid LIMIT ?"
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
		switch kind {
		case "run", "executed_run", "runs":
			projectRun(item)
		case "profiles":
			item["ready"] = true
		case "generations":
			item["current"] = item["generation_id"] == out["current_generation_id"]
		}
	}
	if kind == "run" || kind == "executed_run" {
		if len(items) != 1 {
			return nil, sql.ErrNoRows
		}
		if kind == "executed_run" {
			return map[string]any{"run": items[0]}, nil
		}
		page, e := readPage(ctx, q, p, "attempts", id, after, limit)
		if e != nil {
			return nil, e
		}
		page["run"] = items[0]
		return page, nil
	}
	out[kind] = items
	return out, nil
}
func (s *Store) Attempt(ctx context.Context, p run.Principal, id, attempt string) (i run.Attempt, err error) {
	err = s.read(ctx, func(q *Queries) error {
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

func (s *Store) InterruptedPlans(ctx context.Context) (map[string]run.Snapshot, error) {
	rows, e := New(s.reader).InterruptedValidations(ctx)
	if e != nil {
		return nil, e
	}
	out := make(map[string]run.Snapshot, len(rows))
	for _, r := range rows {
		// A draft or a foreign snapshot supplies no payload, so replay fails.
		out[r.RunID] = run.Snapshot{Workflow: r.WorkflowID, Digest: r.PayloadSha256, Payload: []byte(r.CanonicalPayload)}
	}
	return out, nil
}
