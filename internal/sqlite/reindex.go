package sqlite

import (
	"context"
	"errors"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

// Reindex replaces exactly one retained generation's result indexes in a
// transaction. No control identity, permission, pin or publication is created.
func (s *Store) Reindex(ctx context.Context, id, g string, inspect func(run.Publication, map[string]string) (run.Generation, error)) error {
	return s.write(ctx, func(q *Queries) error {
		var p run.Publication
		err := q.db.QueryRowContext(ctx, `SELECT g.run_id,g.generation,coalesce(g.prev_g,''),g.attempt_id,g.owner_epoch,g.manifest_sha256
            FROM run_generations g JOIN runs r USING(run_id)
            JOIN run_attempts a ON a.run_id=g.run_id AND a.attempt_id=g.attempt_id AND a.owner_epoch=g.owner_epoch
            JOIN security_audit_events e ON e.event_key='published/' || g.run_id || '/' || g.generation
              AND e.kind='transition' AND e.detail_code='published' AND e.run_id=g.run_id AND e.attempt_id=g.attempt_id
            WHERE g.run_id=? AND g.generation=? AND r.deletion_state='active' AND g.state='retained' AND a.state='succeeded'`, id, g).Scan(&p.Run, &p.ID, &p.Previous, &p.Attempt, &p.Epoch, &p.Digest)
		if err != nil {
			return err
		}
		pruned, err := prunedClaims(ctx, q, id, g, p.Digest)
		if err != nil {
			return err
		}
		sealed, err := inspect(p, pruned)
		if err != nil {
			return err
		}
		if sealed.ID != g || sealed.Digest != p.Digest || sealed.Previous != p.Previous {
			return run.ErrConflict
		}
		for _, table := range []string{"run_qc_metrics", "run_artifacts"} {
			if _, err = q.db.ExecContext(ctx, "DELETE FROM "+table+" WHERE run_id=? AND generation=?", id, g); err != nil {
				return err
			}
		}
		if err := insertProjection(ctx, q, id, sealed); err != nil {
			return err
		}
		for artifact, at := range pruned {
			result, err := q.db.ExecContext(ctx, "UPDATE run_artifacts SET availability='pruned',pruned_at=? WHERE run_id=? AND generation=? AND artifact_id=?", at, id, g, artifact)
			if err != nil {
				return err
			}
			if err = one(result.RowsAffected()); err != nil {
				return err
			}
		}
		return nil
	})
}

// Pruned reads completed operations under a reader pin. For direct reads
// also require the selected projections to agree with the sealed catalog
// and the audit. Reindex uses only prunedClaims to rebuild the projections.
func (s *Store) Pruned(ctx context.Context, p run.Principal, id, g, digest string, selected ...run.Artifact) (map[string]string, error) {
	q := New(s.reader)
	if err := authorize(ctx, q, p, id, run.Read); err != nil {
		return nil, err
	}
	claims, err := prunedClaims(ctx, q, id, g, digest)
	if err != nil {
		return nil, err
	}
	for _, a := range selected {
		var matches bool
		_, pruned := claims[a.ID]
		err := q.db.QueryRowContext(ctx, `SELECT EXISTS (
			SELECT 1 FROM run_artifacts a JOIN run_generations g USING(run_id,generation)
			WHERE a.run_id=? AND a.generation=? AND g.manifest_sha256=? AND a.artifact_id=?
			AND a.relative_path=? AND a.role=? AND a.size_bytes=? AND a.sha256=?
			AND (a.availability='pruned')=? AND (a.pruned_at IS NOT NULL)=?)`,
			id, g, digest, a.ID, a.Path, a.Role, a.Size, a.SHA, pruned, pruned).Scan(&matches)
		if err != nil {
			return nil, err
		}
		if !matches {
			return nil, errors.New("artifact projection differs from sealed member or prune audit")
		}
	}
	return claims, nil
}

func prunedClaims(ctx context.Context, q *Queries, id, g, digest string) (map[string]string, error) {
	rows, err := projection(ctx, q, `SELECT c.artifact_id, f.occurred_at FROM security_audit_events c
            JOIN security_audit_events f USING(run_id,generation,operation_id)
            WHERE c.kind='lifecycle_target' AND c.detail_code='artifact_claimed' AND c.run_id=? AND c.generation=? AND c.request_sha256=?
              AND f.kind='lifecycle_target' AND f.detail_code='complete'`, id, g, digest)
	if err != nil {
		return nil, err
	}
	pruned := map[string]string{}
	for _, row := range rows {
		artifact, _ := row["artifact_id"].(string)
		at, _ := row["occurred_at"].(string)
		if artifact == "" || at == "" || pruned[artifact] != "" {
			return nil, run.ErrConflict
		}
		pruned[artifact] = at
	}
	return pruned, nil
}
