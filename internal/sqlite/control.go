package sqlite

import (
	"context"
	"database/sql"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func str(s string) sql.NullString { return sql.NullString{String: s, Valid: s != ""} }
func instant(t time.Time) sql.NullString {
	if t.IsZero() {
		return sql.NullString{}
	}
	return str(stamp(t))
}
func times(cols map[*time.Time]sql.NullString) error {
	for p, col := range cols {
		if col.Valid {
			v, e := parse(col.String)
			if e != nil {
				return e
			}
			*p = v
		}
	}
	return nil
}
func one(n int64, e error) error {
	if e != nil {
		return e
	}
	if n != 1 {
		return run.ErrConflict
	}
	return nil
}
func session(ctx context.Context, q *Queries, id string) (r auth.Record, err error) {
	row, e := q.SessionUser(ctx, id)
	if e != nil {
		return r, e
	}
	b, e := hex.DecodeString(row.TokenHash)
	if e != nil || len(b) != 32 {
		return r, auth.ErrUnauthorized
	}
	copy(r.TokenHash[:], b)
	r.SessionID = id
	r.UserID = row.UserID
	r.Disabled = row.DisabledAt.Valid
	r.Revoked = row.RevokedAt.Valid
	r.IssuedAt, e = parse(row.IssuedAt)
	if e != nil {
		return r, e
	}
	r.ExpiresAt, e = parse(row.ExpiresAt)
	return r, e
}
func (s *Store) Session(ctx context.Context, id string) (auth.Record, error) {
	return session(ctx, New(s.reader), id)
}
func allowed(ctx context.Context, q *Queries, user, id string, scope auth.Scope) (bool, error) {
	row, e := q.Permission(ctx, id)
	if e != nil {
		return false, e
	}
	owner := row.OwnerID == user
	var acl map[string]auth.Scope
	if e = json.Unmarshal([]byte(row.AclJson), &acl); e != nil {
		return false, e
	}
	ok := owner || acl[user]&scope == scope
	if ok && row.DeletionState != "active" {
		return false, auth.ErrGone
	}
	return ok, nil
}
func (s *Store) Allowed(ctx context.Context, user, id string, scope auth.Scope) (bool, error) {
	return allowed(ctx, New(s.reader), user, id, scope)
}
func authorize(ctx context.Context, q *Queries, p run.Principal, id string, scope uint8) error {
	rec, e := session(ctx, q, p.Session)
	now := time.Now()
	if e != nil || p.User != rec.UserID || rec.Disabled || rec.Revoked || p.Scopes&scope != scope || now.Before(rec.IssuedAt) || !now.Before(rec.ExpiresAt) {
		return run.ErrDenied
	}
	if id != "" {
		ok, e := allowed(ctx, q, p.User, id, auth.Scope(scope))
		if errors.Is(e, auth.ErrGone) {
			return e
		}
		if e != nil || !ok {
			return run.ErrDenied
		}
	}
	return nil
}
func (s *Store) PutUser(ctx context.Context, id, login, hash, role string) error {
	return s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(ctx, `INSERT INTO users(user_id,login_name,password_hash,role) VALUES (?,?,?,?)`, id, login, hash, role)
		return e
	})
}
func (s *Store) PutSession(ctx context.Context, r auth.Record) error {
	return s.write(ctx, func(q *Queries) error { return putSession(ctx, q, r) })
}
func putSession(ctx context.Context, q *Queries, r auth.Record) error {
	_, e := q.db.ExecContext(ctx, `INSERT INTO auth_sessions(session_id,user_id,token_hash,issued_at,expires_at) VALUES(?,?,?,?,?)`, r.SessionID, r.UserID, hex.EncodeToString(r.TokenHash[:]), stamp(r.IssuedAt), stamp(r.ExpiresAt))
	return e
}
func intent(a RunAttempt) (i run.Intent) {
	i.Isolation = a.RequestedIsolation
	i.Run = a.RunID
	i.Attempt = a.AttemptID
	i.Epoch = a.OwnerEpoch
	i.Number = a.AttemptNo
	i.Endpoint = a.CleanupEndpointID
	i.Mode = a.ExecutorMode
	i.Operation = a.OperationKey
	i.Engine = a.EngineKind
	i.Version = a.EngineVersion
	i.Profile = a.SiteProfileSha256
	i.Envelope = a.CacheEnvelopeSha256
	i.Parent = a.ResumedFromAttemptID.String
	i.Session = a.ResumeSession.String
	return
}
func state(ctx context.Context, q *Queries, row Run) (r run.State, err error) {
	r = run.State{ID: row.RunID, Phase: row.State, Active: row.ActiveAttemptID.String, Generation: row.ProjectedGeneration.String, Cache: row.CacheState, GC: row.CacheGcID.String, Revision: row.Revision, Epoch: row.OwnerEpoch, CancelReason: row.CancelReason.String}
	if err = q.db.QueryRowContext(ctx, "SELECT pack_contract_sha256 FROM input_snapshots WHERE snapshot_id=?", row.SnapshotID).Scan(&r.Contract); err != nil {
		return r, err
	}
	if err = times(map[*time.Time]sql.NullString{&r.CancelAt: row.CancelRequestedAt, &r.CacheUntil: row.CacheExpiresAt}); err != nil {
		return r, err
	}
	a, e := q.LastAttempt(ctx, row.RunID)
	if errors.Is(e, sql.ErrNoRows) && r.Active == "" {
		return r, nil
	}
	if e != nil {
		return r, e
	}
	if r.Active != "" && (r.Active != a.AttemptID || r.Epoch != a.OwnerEpoch) {
		return r, errors.New("active attempt identity mismatch")
	}
	t := run.Attempt{Intent: intent(a), Isolation: a.IsolationLevel, Phase: a.State, Worker: a.LeaseOwner.String, Cleanup: a.CleanupState, Failure: a.FailurePhase.String, Drained: a.CleanupState == "drained" && a.JobsInventoryComplete == 1, ResumeSession: a.EngineSessionID.String}
	if a.ExitCode.Valid {
		v := int(a.ExitCode.Int64)
		t.Exit = &v
	}
	if a.HandleJson.Valid {
		if a.HandleVersion.Int64 == 1 {
			t.Handle = &run.Handle{}
			if e = json.Unmarshal([]byte(a.HandleJson.String), t.Handle); e != nil {
				return r, e
			}
		} else {
			t.Handle = &run.Handle{Version: int(a.HandleVersion.Int64)}
		}
	}
	e = times(map[*time.Time]sql.NullString{&t.Claimed: a.ClaimedAt, &t.Lease: a.LeaseUntil, &t.Permitted: a.LaunchPermittedAt, &t.Finished: a.FinishedAt, &t.CancelAt: a.CancelRequestedAt, &t.Ack: a.CancelAckAt})
	r.Attempt = t
	return r, e
}

type edit struct {
	ctx           context.Context
	q             *Queries
	r             run.State
	digest, actor string
}

func (s *Store) Edit(ctx context.Context, id string, p *run.Principal, fn func(run.Tx, run.State) error) error {
	return s.write(ctx, func(q *Queries) error {
		actor := ""
		if p != nil {
			if e := authorize(ctx, q, *p, id, run.Execute); e != nil {
				return e
			}
			actor = p.User
		}
		row, e := q.ReadRun(ctx, id)
		if e != nil {
			return e
		}
		if row.DeletionState != "active" {
			return run.ErrGone
		}
		r, e := state(ctx, q, row)
		if e != nil {
			return e
		}
		return fn(&edit{ctx: ctx, q: q, r: r, actor: actor}, r)
	})
}
func (s *Store) Recoverable(ctx context.Context) ([]string, error) {
	return New(s.reader).ActiveRuns(ctx)
}
func (t *edit) Replay(req run.Start) (run.Intent, bool, error) {
	t.digest = req.RequestDigest()
	a, e := t.q.FindOperation(t.ctx, FindOperationParams{RunID: t.r.ID, OperationKey: req.Key})
	if errors.Is(e, sql.ErrNoRows) {
		return run.Intent{}, false, nil
	}
	if e != nil {
		return run.Intent{}, false, e
	}
	if a.RequestSha256 != t.digest {
		// Receipts created before client-only digests included the original site.
		req.Isolation, req.Mode, req.Engine, req.Version = a.RequestedIsolation, a.ExecutorMode, a.EngineKind, a.EngineVersion
		req.Endpoint, req.Profile, req.Envelope = a.CleanupEndpointID, a.SiteProfileSha256, a.CacheEnvelopeSha256
		raw, _ := json.Marshal(req)
		if a.RequestSha256 != digest(raw) {
			return run.Intent{}, false, run.ErrKey
		}
	}
	return intent(a), true, nil
}
func (t *edit) Save(c run.Change, event string) error {
	ctx, q := t.ctx, t.q
	r := c.State
	a := r.Attempt
	i := a.Intent
	now := stamp(time.Now())
	if c.NewAttempt {
		if !i.Valid() || t.digest == "" {
			return run.ErrDenied
		}
		cache := "runs/" + r.ID + "/cache/"
		e := q.InsertAttempt(ctx, InsertAttemptParams{RunID: r.ID, AttemptID: i.Attempt, AttemptNo: i.Number, OperationKey: i.Operation, RequestSha256: t.digest, ResumedFromAttemptID: str(i.Parent), ResumeSession: str(i.Session), RequestedIsolation: i.Isolation, OwnerEpoch: i.Epoch, CreatedAt: now, DispatchedAt: str(now), EngineKind: i.Engine, EngineVersion: i.Version, CacheKey: r.ID, CacheEnvelopeSha256: i.Envelope, LaunchRootRef: cache + "launch", WorkRootRef: cache + "work", SiteID: i.Endpoint, SiteProfileSha256: i.Profile, ResourceRequest: `{"version":1}`, IsolationLevel: i.Isolation, CleanupScope: "local_controller", CleanupScopeID: i.Attempt, CleanupEndpointID: i.Endpoint})
		if e != nil {
			return e
		}
	} else if t.r.Active != "" {
		v := UpdateAttemptParams{IsolationLevel: a.Isolation, RunID: r.ID, AttemptID: i.Attempt, OwnerEpoch: i.Epoch, State: a.Phase, LeaseOwner: str(a.Worker), LeaseUntil: instant(a.Lease), ClaimedAt: instant(a.Claimed), LaunchPermittedAt: instant(a.Permitted), FinishedAt: instant(a.Finished), FailurePhase: str(a.Failure), CancelRequestedAt: instant(a.CancelAt), CancelReason: str(r.CancelReason), CancelAckAt: instant(a.Ack), CleanupState: a.Cleanup, EngineSessionID: str(a.ResumeSession)}
		if a.Exit != nil {
			v.ExitCode = sql.NullInt64{Valid: true, Int64: int64(*a.Exit)}
		}
		if a.Drained {
			v.JobsInventoryComplete = 1
		}
		if a.Handle != nil {
			b, e := json.Marshal(a.Handle)
			if e != nil {
				return e
			}
			v.HandleJson = str(string(b))
			v.HandleVersion = sql.NullInt64{Valid: true, Int64: int64(a.Handle.Version)}
		}
		if e := one(q.UpdateAttempt(ctx, v)); e != nil {
			return e
		}
	}
	if c.Begin != nil {
		g := c.Begin
		_, e := q.db.ExecContext(ctx, `INSERT INTO run_generations(run_id,generation,prev_g,attempt_id,owner_epoch,manifest_sha256,state,retention_policy,retention_expires_at) SELECT run_id,?,?,?,?,?,'publishing',retention_policy,retention_expires_at FROM runs WHERE run_id=?`, g.ID, str(g.Previous), i.Attempt, i.Epoch, g.Digest, r.ID)
		if e != nil {
			return e
		}
	}
	if c.Project != nil {
		if e := t.project(*c.Project, now); e != nil {
			return e
		}
	}
	if e := one(q.SaveState(ctx, SaveStateParams{RunID: r.ID, Revision: t.r.Revision, State: r.Phase, OwnerEpoch: r.Epoch, ActiveAttemptID: str(r.Active), CancelRequestedAt: instant(r.CancelAt), CancelReason: str(r.CancelReason), CacheState: r.Cache, CacheGcID: str(r.GC), CacheExpiresAt: instant(r.CacheUntil), ProjectedGeneration: str(r.Generation)})); e != nil {
		return e
	}
	key := fmt.Sprintf("run/%s/%d", r.ID, r.Revision+1)
	if c.Project != nil {
		key = "published/" + r.ID + "/" + r.Generation
	}
	_, e := q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,actor_id,run_id,attempt_id,revision,occurred_at,detail_code) VALUES(?,?,?,?,?,?,?,?)`, key, "transition", str(t.actor), r.ID, str(i.Attempt), r.Revision+1, now, event)
	return e
}
func (t *edit) project(g run.Generation, now string) error {
	q, ctx := t.q, t.ctx
	res, e := q.db.ExecContext(ctx, `UPDATE run_generations SET state='retained',published_at=? WHERE run_id=? AND generation=? AND manifest_sha256=? AND attempt_id=? AND owner_epoch=? AND state='publishing'`, now, t.r.ID, g.ID, g.Digest, t.r.Active, t.r.Epoch)
	if e != nil {
		return e
	}
	if e = one(res.RowsAffected()); e != nil {
		return e
	}
	return insertProjection(ctx, q, t.r.ID, g)
}
func insertProjection(ctx context.Context, q *Queries, id string, g run.Generation) error {
	for _, a := range g.Artifacts {
		_, e := q.db.ExecContext(ctx, `INSERT INTO run_artifacts(run_id,generation,artifact_id,relative_path,role,size_bytes,sha256) VALUES(?,?,?,?,?,?,?)`, id, g.ID, a.ID, a.Path, a.Role, a.Size, a.SHA)
		if e != nil {
			return e
		}
	}
	for _, m := range g.Metrics {
		_, e := q.db.ExecContext(ctx, `INSERT INTO run_qc_metrics(run_id,generation,metric_id,source_artifact_id,value_text,unit) VALUES(?,?,?,?,?,?)`, id, g.ID, m.ID, m.Source, m.Value, m.Unit)
		if e != nil {
			return e
		}
	}
	return nil
}

func (t *edit) CheckIntent(p run.Publication) error {
	g, e := t.q.PendingGeneration(t.ctx, p.Run)
	if e != nil {
		return e
	}
	if g.Generation != p.ID || g.PrevG.String != p.Previous || g.ManifestSha256 != p.Digest || g.AttemptID != p.Attempt || g.OwnerEpoch != p.Epoch {
		return run.ErrConflict
	}
	return nil
}
func (s *Store) Pending(ctx context.Context, id string) (run.Publication, error) {
	s.mu.Lock()
	defer s.mu.Unlock()
	g, e := New(s.writer).PendingGeneration(ctx, id)
	return run.Publication{Run: g.RunID, Attempt: g.AttemptID, ID: g.Generation, Previous: g.PrevG.String, Digest: g.ManifestSha256, Epoch: g.OwnerEpoch}, e
}

func nullable[T any](v T, valid bool) *T {
	if !valid {
		return nil
	}
	return &v
}
func (s *Store) Execution(ctx context.Context, p run.Principal, id, attempt string) (evidence run.ExecutionEvidence, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, id, run.Read); e != nil {
			return e
		}
		a, e := q.ReadAttempt(ctx, ReadAttemptParams{id, attempt})
		if e != nil {
			return e
		}
		evidence = run.ExecutionEvidence{Mode: a.ExecutorMode, Executor: a.EngineExecutor, Site: a.SiteID, Isolation: a.IsolationLevel, CleanupScope: a.CleanupScope, CleanupState: a.CleanupState, Scheduler: nullable(a.SchedulerKind.String, a.SchedulerKind.Valid), Cluster: nullable(a.Cluster.String, a.Cluster.Valid), InventoryComplete: a.JobsInventoryComplete == 1, Jobs: []run.Job{}}
		jobs, e := q.ReadJobs(ctx, attempt)
		if e != nil {
			return e
		}
		for _, j := range jobs {
			evidence.Jobs = append(evidence.Jobs, run.Job{Role: j.Role, Ownership: j.Ownership, Scheduler: j.Scheduler, Cluster: j.ClusterOrServer, NativeID: nullable(j.NativeID.String, j.NativeID.Valid), SubmitTime: nullable(j.SchedulerSubmitTime.String, j.SchedulerSubmitTime.Valid), Epoch: nullable(j.NativeEpoch.String, j.NativeEpoch.Valid), State: nullable(j.RawState.String, j.RawState.Valid), TerminalAt: nullable(j.TerminalAt.String, j.TerminalAt.Valid), ExitCode: nullable(j.ExitCode.Int64, j.ExitCode.Valid), ExitSignal: nullable(j.ExitSignal.Int64, j.ExitSignal.Valid)})
		}
		return nil
	})
	return
}
