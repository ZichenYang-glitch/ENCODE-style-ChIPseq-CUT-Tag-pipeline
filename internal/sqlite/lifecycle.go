package sqlite

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"slices"

	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func terminal(phase string) bool {
	return phase == "succeeded" || phase == "cancelled" || phase == "failed" || phase == "retryable"
}
func retention(name string, expires sql.NullString) (r run.Retention, err error) {
	switch name {
	case "ephemeral":
		r.Policy = "ephemeral"
	case "standard":
		r.Policy = "standard"
	case "pinned":
		r.Policy = "pinned"
	default:
		return r, run.ErrDenied
	}
	if expires.Valid {
		r.Expires, err = parse(expires.String)
	}
	return
}
func (s *Store) BeginCleanup(ctx context.Context, p *run.Principal, c run.Cleanup, check run.CheckHead) (st run.LifecycleState, complete bool, err error) {
	return s.beginCleanup(ctx, p, c, check, false)
}
func (s *Store) ContinueCleanup(ctx context.Context, c run.Cleanup, check run.CheckHead) (run.LifecycleState, bool, error) {
	return s.beginCleanup(ctx, nil, c, check, true)
}
func (s *Store) beginCleanup(ctx context.Context, p *run.Principal, c run.Cleanup, check run.CheckHead, recovering bool) (st run.LifecycleState, complete bool, err error) {
	if check == nil || !c.Valid() || !recovering && c.Manual != (p != nil) {
		return st, false, run.ErrDenied
	}
	var absent bool
	var probeErr error
	if c.Mode == "work" {
		if s.CacheAbsent == nil {
			probeErr = errors.New("work cache probe required")
		} else {
			absent, probeErr = s.CacheAbsent(c.Run, c.Operation)
		}
	}
	err = s.write(ctx, func(q *Queries) error {
		r, e := q.ReadRun(ctx, c.Run)
		if e != nil {
			return e
		}
		actor := ""
		if p != nil {
			if e = ownerAccess(ctx, q, *p, r); e != nil {
				return run.ErrDenied
			}
			actor = p.User
		}
		replay, finished, e := cleanupReplay(ctx, q, c, actor, recovering)
		if e != nil || finished {
			complete = finished
			return e
		}
		if !replay && (recovering || r.Revision != c.Revision || r.DeletionState != "active") {
			return run.ErrConflict
		}
		var other bool
		if e = q.db.QueryRowContext(ctx, `SELECT EXISTS(SELECT 1 FROM security_audit_events i WHERE i.run_id=? AND i.kind='lifecycle_intent' AND i.operation_id<>? AND NOT EXISTS(SELECT 1 FROM security_audit_events f WHERE f.run_id=i.run_id AND f.operation_id=i.operation_id AND f.kind='lifecycle_target' AND f.detail_code='complete'))`, c.Run, c.Operation).Scan(&other); e != nil || other {
			if e != nil {
				return e
			}
			return run.ErrConflict
		}
		a, e := q.LastAttempt(ctx, c.Run)
		if e == nil && a.ExecutorMode != "local" {
			return run.ErrDenied
		}
		st.Drained = errors.Is(e, sql.ErrNoRows) || e == nil && a.FinishedAt.Valid && a.CleanupState == "drained" && a.JobsInventoryComplete == 1
		if e != nil && !errors.Is(e, sql.ErrNoRows) {
			return e
		}
		st.Idle = !r.ActiveAttemptID.Valid
		st.Current = r.ProjectedGeneration.String
		st.Terminal = terminal(r.State)
		st.CacheDue = r.CacheExpiresAt.Valid && r.CacheExpiresAt.String <= stamp(time.Now())
		if !st.Idle || !st.Terminal || !st.Drained {
			return run.ErrConflict
		}
		st.Run, e = retention(r.RetentionPolicy, r.RetentionExpiresAt)
		if e != nil {
			return e
		}
		gens, e := q.Targets(ctx, c.Run)
		if e != nil {
			return e
		}
		st.Generations = map[string]run.Retention{}
		for _, g := range gens {
			policy, e := retention(g.RetentionPolicy, g.RetentionExpiresAt)
			if e != nil {
				return e
			}
			st.Generations[g.Generation] = policy
			if c.Mode == "work" || c.Mode != "run" && c.Generation != g.Generation {
				continue
			}
			if g.State == "deleted" && c.Mode == "run" {
				continue
			}
			if !replay && g.State != "retained" || g.Generation == c.Generation && g.ManifestSha256 != c.Digest {
				return run.ErrConflict
			}
			n, e := q.PinCount(ctx, PinCountParams{c.Run, g.Generation})
			if e != nil {
				return e
			}
			if n != 0 {
				return run.ErrConflict
			}
			for _, v := range []run.Retention{st.Run, policy} {
				if v.Policy == "pinned" {
					return run.ErrPinned
				}
				if !c.Manual && (v.Policy != "ephemeral" || v.Expires.IsZero() || time.Now().Before(v.Expires) || g.Generation == st.Current) {
					return run.ErrDenied
				}
			}
		}
		if c.Generation != "" {
			if _, ok := st.Generations[c.Generation]; !ok {
				return run.ErrGone
			}
		}
		recoveringCache := replay && r.CacheGcID.String == c.Operation
		if c.Mode == "work" && (!st.CacheDue || !a.FinishedAt.Valid || r.CacheState != "ready" && !recoveringCache) {
			return run.ErrConflict
		}
		if c.Mode == "run" && st.Run.Policy == "pinned" {
			return run.ErrPinned
		}
		if probeErr != nil {
			return probeErr
		}
		if absent && (a.AttemptNo != 1 || a.HandleJson.Valid || a.ExitCode.Valid) {
			return errors.New("executed attempt has no work cache or retirement receipt")
		}
		if e := check(st.Current); e != nil {
			return e
		}
		if !replay {
			data, e := json.Marshal(c)
			if e != nil {
				return e
			}
			_, e = q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,actor_id,run_id,operation_id,operation_key,request_sha256,lifecycle_payload,revision,occurred_at,detail_code) VALUES(?,'lifecycle_intent',?,?,?,?,?,?,?,?,?)`, lifeKey(c, "intent"), str(actor), c.Run, c.Operation, c.Operation, c.Hash(), string(data), r.Revision+1, stamp(time.Now()), c.Mode)
			if e != nil {
				return e
			}
		}
		if absent {
			_, e = q.db.ExecContext(ctx, "UPDATE runs SET cache_state='purged',cache_gc_id=NULL,revision=revision+1 WHERE run_id=?", c.Run)
			if e != nil {
				return e
			}
			complete = true
			return target(ctx, q, c, "complete")
		}
		if replay {
			if c.Mode == "artifacts" {
				ids, err := claimedIDs(ctx, q, c)
				if err != nil {
					return err
				}
				if len(ids) != len(c.Targets) {
					return run.ErrConflict
				}
				for _, t := range c.Targets {
					if !ids[t.ID] {
						return run.ErrConflict
					}
				}
			}
			return nil
		}
		switch c.Mode {
		case "work":
			_, e = q.db.ExecContext(ctx, "UPDATE runs SET cache_state='evicting',cache_gc_id=? WHERE run_id=?", c.Operation, c.Run)
		case "run":
			_, e = q.db.ExecContext(ctx, "UPDATE runs SET deletion_state='deleting' WHERE run_id=?", c.Run)
		case "generation":
			phase := "retiring"
			if c.Manual {
				phase = "deleting"
			}
			_, e = q.db.ExecContext(ctx, "UPDATE run_generations SET state=?,gc_id=? WHERE run_id=? AND generation=?", phase, c.Operation, c.Run, c.Generation)
		case "artifacts":
			_, e = q.db.ExecContext(ctx, "UPDATE run_generations SET state='pruning',prune_id=? WHERE run_id=? AND generation=?", c.Operation, c.Run, c.Generation)
		}
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, "UPDATE runs SET revision=revision+1 WHERE run_id=?", c.Run)
		if e != nil {
			return e
		}
		if c.Mode == "artifacts" {
			if err := claimArtifacts(ctx, q, c); err != nil {
				return err
			}
		}
		if c.Mode == "run" {
			for _, g := range gens {
				_, e = q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,run_id,generation,operation_id,request_sha256,occurred_at,detail_code) VALUES(?,'lifecycle_target',?,?,?,?,?,'generation_claimed')`, lifeKey(c, "generation/"+g.Generation), c.Run, g.Generation, c.Operation, g.ManifestSha256, stamp(time.Now()))
				if e != nil {
					return e
				}
			}
		}
		return target(ctx, q, c, "claimed")
	})
	return
}
func lifeKey(c run.Cleanup, stage string) string {
	return fmt.Sprintf("cleanup/%s/%s/%s", c.Run, c.Operation, stage)
}
func target(ctx context.Context, q *Queries, c run.Cleanup, stage string) error {
	_, e := q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,run_id,generation,operation_id,occurred_at,detail_code) VALUES(?,'lifecycle_target',?,?,?,?,?) ON CONFLICT(event_key) DO NOTHING`, lifeKey(c, stage), c.Run, str(c.Generation), c.Operation, stamp(time.Now()), stage)
	return e
}
func (s *Store) EndCleanup(ctx context.Context, c run.Cleanup) error {
	return s.write(ctx, func(q *Queries) error {
		var hash string
		if e := q.db.QueryRowContext(ctx, "SELECT request_sha256 FROM security_audit_events WHERE event_key=?", lifeKey(c, "intent")).Scan(&hash); e != nil {
			return e
		}
		if hash != c.Hash() {
			return run.ErrKey
		}
		var done bool
		if e := q.db.QueryRowContext(ctx, "SELECT EXISTS(SELECT 1 FROM security_audit_events WHERE event_key=?)", lifeKey(c, "complete")).Scan(&done); e != nil || done {
			return e
		}
		now := stamp(time.Now())
		var e error
		switch c.Mode {
		case "work":
			_, e = q.db.ExecContext(ctx, "UPDATE runs SET cache_state='purged',cache_gc_id=NULL WHERE run_id=? AND cache_gc_id=?", c.Run, c.Operation)
		case "artifacts":
			ids, err := claimedIDs(ctx, q, c)
			if err != nil {
				return err
			}
			if len(ids) == 0 || len(c.Targets) != len(ids) {
				return run.ErrConflict
			}
			for _, t := range c.Targets {
				if !ids[t.ID] {
					return run.ErrConflict
				}
				delete(ids, t.ID)
				if _, err = q.db.ExecContext(ctx, `INSERT INTO run_artifacts(run_id,generation,artifact_id,relative_path,role,size_bytes,sha256,availability,pruned_at) VALUES(?,?,?,?,?,?,?,'pruned',?) ON CONFLICT(run_id,generation,artifact_id) DO UPDATE SET availability='pruned',pruned_at=excluded.pruned_at,relative_path=excluded.relative_path,role=excluded.role,size_bytes=excluded.size_bytes,sha256=excluded.sha256`, c.Run, c.Generation, t.ID, t.Path, t.Role, t.Size, t.SHA256, now); err != nil {
					return err
				}
			}
			if len(ids) != 0 {
				return run.ErrConflict
			}
			_, e = q.db.ExecContext(ctx, "UPDATE run_generations SET state='retained',prune_id=NULL WHERE run_id=? AND generation=? AND prune_id=?", c.Run, c.Generation, c.Operation)
		case "run", "generation":
			for _, table := range []string{"run_qc_metrics", "run_artifacts"} {
				_, e = q.db.ExecContext(ctx, "DELETE FROM "+table+" WHERE run_id=? AND (?='run' OR generation=?)", c.Run, c.Mode, c.Generation)
				if e != nil {
					return e
				}
			}
			_, e = q.db.ExecContext(ctx, "UPDATE run_generations SET state='deleted',deleted_at=? WHERE run_id=? AND (?='run' OR generation=?)", now, c.Run, c.Mode, c.Generation)
			if c.Mode == "run" && e == nil {
				_, e = q.db.ExecContext(ctx, "UPDATE runs SET deletion_state='deleted',deleted_at=? WHERE run_id=?", now, c.Run)
			}
		default:
			return run.ErrDenied
		}
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, "UPDATE runs SET revision=revision+1 WHERE run_id=?", c.Run)
		if e != nil {
			return e
		}
		return target(ctx, q, c, "complete")
	})
}
func (s *Store) PinGeneration(ctx context.Context, p run.Principal, v run.Pin) error {
	return s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, v.Run, run.Read); e != nil {
			return e
		}
		g, e := q.ReadGeneration(ctx, ReadGenerationParams{v.Run, v.Generation})
		if e != nil {
			return e
		}
		switch g.State {
		case "retained":
		case "pruning":
			return run.ErrPruning
		case "publishing":
			return run.ErrConflict
		default:
			return run.ErrGone
		}
		if v.ID == "" || v.Holder == "" || v.Kind == "session" && !v.Until.After(time.Now()) {
			return run.ErrDenied
		}
		if v.Artifact != "" {
			var status string
			e = q.db.QueryRowContext(ctx, "SELECT availability FROM run_artifacts WHERE run_id=? AND generation=? AND artifact_id=?", v.Run, v.Generation, v.Artifact).Scan(&status)
			if e != nil {
				return e
			}
			// A reader must pin even a projected removal to reconcile the
			// signed member, completed claim and tombstone before reporting 410.
			if status != "present" && (v.Kind != "reader" || !v.ReconcilePruned) {
				return run.ErrPruned
			}
		}
		_, e = q.db.ExecContext(ctx, `INSERT INTO generation_pins(pin_id,run_id,generation,kind,holder_ref,artifact_revision,acquired_at,expires_at) VALUES(?,?,?,?,?,?,?,?) ON CONFLICT(pin_id) DO UPDATE SET expires_at=excluded.expires_at WHERE generation_pins.holder_ref=excluded.holder_ref AND generation_pins.kind='session' AND generation_pins.run_id=excluded.run_id AND generation_pins.generation=excluded.generation`, v.ID, v.Run, v.Generation, v.Kind, v.Holder, str(v.Artifact), stamp(time.Now()), instant(v.Until))
		return e
	})
}
func (s *Store) ReleasePin(ctx context.Context, id, holder string) error {
	err := s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(ctx, "DELETE FROM generation_pins WHERE pin_id=? AND holder_ref=?", id, holder)
		return e
	})
	if err != nil && holder == s.readerHolder {
		s.closedReaders.Store(id, struct{}{})
	}
	return err
}

func (s *Store) Cleanups(ctx context.Context) ([]run.Cleanup, error) {
	rows, e := s.reader.QueryContext(ctx, `SELECT i.lifecycle_payload FROM security_audit_events i WHERE i.kind='lifecycle_intent' AND NOT EXISTS(SELECT 1 FROM security_audit_events f WHERE f.run_id=i.run_id AND f.operation_id=i.operation_id AND f.kind='lifecycle_target' AND f.detail_code='complete') ORDER BY i.seq`)
	if e != nil {
		return nil, e
	}
	defer func() { _ = rows.Close() }()
	var result []run.Cleanup
	for rows.Next() {
		var data string
		var c run.Cleanup
		if e = rows.Scan(&data); e != nil {
			return nil, e
		}
		if e = json.Unmarshal([]byte(data), &c); e != nil {
			return nil, e
		}
		result = append(result, c)
	}
	return result, rows.Err()
}

// Due returns bounded candidates. Collect repeats every eligibility check when
// it claims the physical target. Expired sessions never release an in-flight reader.
func (s *Store) Due(ctx context.Context) (items []run.Cleanup, err error) {
	// Only closed streams enter this set. Keep their IDs queued until COMMIT.
	var closed []string
	s.closedReaders.Range(func(key, _ any) bool {
		closed = append(closed, key.(string))
		return true
	})
	err = s.write(ctx, func(q *Queries) error {
		for _, id := range closed {
			if _, e := q.db.ExecContext(ctx, "DELETE FROM generation_pins WHERE kind='reader' AND holder_ref=? AND pin_id=?", s.readerHolder, id); e != nil {
				return e
			}
		}
		at := str(stamp(time.Now()))
		if _, e := q.db.ExecContext(ctx, "DELETE FROM generation_pins WHERE kind='session' AND expires_at<=?", at); e != nil {
			return e
		}
		caches, e := q.DueCaches(ctx, at)
		if e != nil {
			return e
		}
		for _, r := range caches {
			items = append(items, run.Cleanup{Run: r.RunID, Mode: "work", Revision: r.Revision, Operation: fmt.Sprintf("ttl-work-%d", r.Revision)})
		}
		gens, e := q.DueGenerations(ctx, at)
		if e != nil {
			return e
		}
		for _, g := range gens {
			items = append(items, run.Cleanup{Run: g.RunID, Mode: "generation", Revision: g.Revision, Generation: g.Generation, Digest: g.ManifestSha256, Operation: fmt.Sprintf("ttl-generation-%d-%s", g.Revision, digest([]byte(g.Generation))[:16])})
		}
		return nil
	})
	if err == nil {
		for _, id := range closed {
			s.closedReaders.Delete(id)
		}
	}
	return
}

// SetRetention changes protection separately from ordinary Run edits. A worker
// that already claimed a target finishes against its original protection set.
func (s *Store) SetRetention(ctx context.Context, p run.Principal, id, generation string, revision int64, policy run.Retention) error {
	if policy.Policy != "standard" && policy.Policy != "pinned" && policy.Policy != "ephemeral" || policy.Policy == "ephemeral" && policy.Expires.IsZero() {
		return run.ErrDenied
	}
	return s.write(ctx, func(q *Queries) error {
		r, e := q.ReadRun(ctx, id)
		if e != nil {
			return e
		}
		if e = ownerAccess(ctx, q, p, r); e != nil {
			return e
		}
		if r.Revision != revision || r.DeletionState != "active" || r.State == "publishing" || r.CacheState == "evicting" {
			return run.ErrConflict
		}
		gens, e := q.Targets(ctx, id)
		if e != nil {
			return e
		}
		for _, g := range gens {
			if g.State != "retained" && g.State != "deleted" {
				return run.ErrConflict
			}
		}
		if generation == "" {
			_, e = q.db.ExecContext(ctx, "UPDATE runs SET retention_policy=?,retention_expires_at=? WHERE run_id=?", policy.Policy, instant(policy.Expires), id)
		} else {
			res, err := q.db.ExecContext(ctx, "UPDATE run_generations SET retention_policy=?,retention_expires_at=? WHERE run_id=? AND generation=? AND state='retained'", policy.Policy, instant(policy.Expires), id, generation)
			if err != nil {
				return err
			}
			e = one(res.RowsAffected())
		}
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, "UPDATE runs SET revision=revision+1 WHERE run_id=?", id)
		if e != nil {
			return e
		}
		data, e := json.Marshal(policy)
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,actor_id,run_id,generation,revision,occurred_at,lifecycle_payload,detail_code) VALUES(?,'retention',?,?,?,?,?,?,'retention_changed')`, fmt.Sprintf("run/%s/%d", id, revision+1), p.User, id, str(generation), revision+1, stamp(time.Now()), string(data))
		return e
	})
}
func ownerAccess(ctx context.Context, q *Queries, p run.Principal, r Run) error {
	if e := authorize(ctx, q, p, "", run.Execute); e != nil {
		return e
	}
	if r.OwnerID == p.User {
		return nil
	}
	return requireAdmin(ctx, q, p.User)
}

func requireAdmin(ctx context.Context, q *Queries, user string) error {
	var role string
	if e := q.db.QueryRowContext(ctx, "SELECT role FROM users WHERE user_id=?", user).Scan(&role); e != nil || role != "admin" {
		return run.ErrDenied
	}
	return nil
}

func (s *Store) CleanupAccess(ctx context.Context, p *run.Principal, c run.Cleanup) (done bool, err error) {
	if p == nil {
		return false, nil
	}
	err = s.write(ctx, func(q *Queries) error {
		r, e := q.ReadRun(ctx, c.Run)
		if e != nil {
			return e
		}
		if e = ownerAccess(ctx, q, *p, r); e != nil {
			return e
		}
		_, done, e = cleanupReplay(ctx, q, c, p.User, false)
		return e
	})
	return
}
func claimArtifacts(ctx context.Context, q *Queries, c run.Cleanup) error {
	roles, _ := json.Marshal(c.Roles)
	ids, _ := json.Marshal(c.IDs)
	rows, err := projection(ctx, q, `SELECT artifact_id,relative_path,role,size_bytes,sha256 FROM run_artifacts WHERE run_id=? AND generation=? AND availability='present' AND (role=? OR role IN (SELECT value FROM json_each(?)) OR artifact_id IN (SELECT value FROM json_each(?)))`, c.Run, c.Generation, c.Role, string(roles), string(ids))
	if err != nil {
		return err
	}
	if len(c.Targets) == 0 || len(rows) != len(c.Targets) || len(c.IDs) > 0 && len(c.IDs) != len(c.Targets) {
		return run.ErrSelection
	}
	index := map[string]map[string]any{}
	for _, r := range rows {
		index[r["artifact_id"].(string)] = r
	}
	for _, t := range c.Targets {
		r := index[t.ID]
		if r["role"] != t.Role || r["relative_path"] != t.Path || r["size_bytes"] != t.Size || r["sha256"] != t.SHA256 {
			return run.ErrSelection
		}
		_, err = q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,run_id,generation,artifact_id,operation_id,request_sha256,occurred_at,detail_code) VALUES(?,'lifecycle_target',?,?,?,?,?,?,'artifact_claimed')`, lifeKey(c, "artifact/"+t.ID), c.Run, c.Generation, t.ID, c.Operation, c.Digest, stamp(time.Now()))
		if err != nil {
			return err
		}
	}
	return nil
}
func claimedIDs(ctx context.Context, q *Queries, c run.Cleanup) (map[string]bool, error) {
	rows, err := projection(ctx, q, "SELECT artifact_id FROM security_audit_events WHERE kind='lifecycle_target' AND detail_code='artifact_claimed' AND run_id=? AND generation=? AND operation_id=? AND request_sha256=?", c.Run, c.Generation, c.Operation, c.Digest)
	if err != nil {
		return nil, err
	}
	ids := map[string]bool{}
	for _, row := range rows {
		ids[row["artifact_id"].(string)] = true
	}
	return ids, nil
}
func (s *Store) ClaimedIDs(ctx context.Context, c run.Cleanup) ([]string, error) {
	ids, err := claimedIDs(ctx, New(s.reader), c)
	return slices.Sorted(maps.Keys(ids)), err
}

func cleanupReplay(ctx context.Context, q *Queries, c run.Cleanup, actor string, recovering bool) (bool, bool, error) {
	var hash string
	var owner sql.NullString
	err := q.db.QueryRowContext(ctx, "SELECT request_sha256,actor_id FROM security_audit_events WHERE run_id=? AND operation_key=? AND kind='lifecycle_intent'", c.Run, c.Operation).Scan(&hash, &owner)
	if errors.Is(err, sql.ErrNoRows) {
		return false, false, nil
	}
	if err != nil {
		return false, false, err
	}
	if hash != c.Hash() || !recovering && owner.String != actor {
		return false, false, run.ErrKey
	}
	var done bool
	err = q.db.QueryRowContext(ctx, "SELECT EXISTS(SELECT 1 FROM security_audit_events WHERE event_key=?)", lifeKey(c, "complete")).Scan(&done)
	return true, done, err
}
