package sqlite

import (
	"context"
	"database/sql"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

// VisitSampleRuns streams immutable inputs in one read transaction. A grant
// to view somebody else's results does not grant access to their inputs.
func (s *Store) VisitSampleRuns(ctx context.Context, p run.Principal, workflow, id string, through int64, visit func(run.SampleRun) bool) error {
	tx, err := s.reader.BeginTx(ctx, &sql.TxOptions{ReadOnly: true})
	if err != nil {
		return err
	}
	defer func() { _ = tx.Rollback() }()
	if err = authorize(ctx, New(tx), p, "", run.Read); err != nil {
		return err
	}
	query := `SELECT r.rowid,r.run_id,r.created_at,i.pack_contract_sha256,i.canonical_payload,i.payload_sha256
 FROM runs r JOIN input_snapshots i ON r.snapshot_id=i.snapshot_id AND r.owner_id=i.owner_id
 WHERE r.owner_id=? AND i.workflow_id=? AND i.kind='snapshot' AND r.deletion_state='active'`
	args := []any{p.User, workflow}
	if through > 0 {
		query += " AND r.rowid<=?"
		args = append(args, through)
	}
	if id != "" {
		query += " AND r.run_id=?"
		args = append(args, id)
	}
	rows, err := tx.QueryContext(ctx, query+" ORDER BY r.rowid DESC", args...)
	if err != nil {
		return err
	}
	defer func() { _ = rows.Close() }()
	for rows.Next() {
		var item run.SampleRun
		var sha string
		if err = rows.Scan(&item.Position, &item.ID, &item.Created, &item.Contract, &item.Payload, &sha); err != nil {
			return err
		}
		if digest(item.Payload) != sha {
			return run.ErrStale
		}
		if !visit(item) {
			break
		}
	}
	return rows.Err()
}
