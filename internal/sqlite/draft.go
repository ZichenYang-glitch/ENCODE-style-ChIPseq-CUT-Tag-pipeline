package sqlite

import (
	"context"
	"crypto/rand"
	"crypto/sha256"
	"database/sql"
	"encoding/json"
	"errors"
	"fmt"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/gowebpki/jcs"
)

type DraftInput = run.DraftInput

var _ run.DraftStore = (*Store)(nil)

func snapshot(v InputSnapshot, e error) (run.Snapshot, error) {
	return run.Snapshot{SnapshotID: v.SnapshotID, Contract: v.PackContractSha256, Digest: v.PayloadSha256, Revision: v.Revision, Payload: json.RawMessage(v.CanonicalPayload)}, e
}
func (s *Store) GetDraft(ctx context.Context, p run.Principal, wf string) (out run.Snapshot, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Read); e != nil {
			return e
		}
		var e error
		out, e = snapshot(q.ReadDraft(ctx, ReadDraftParams{p.User, wf}))
		return e
	})
	return
}

func digest(raw []byte) string { return fmt.Sprintf("%x", sha256.Sum256(raw)) }
func validDigest(s string) bool {
	if len(s) != 64 {
		return false
	}
	for _, c := range s {
		if (c < '0' || c > '9') && (c < 'a' || c > 'f') {
			return false
		}
	}
	return true
}
func (s *Store) SaveDraft(ctx context.Context, p run.Principal, v DraftInput) (out run.Snapshot, err error) {
	raw, e := jcs.Transform(v.Payload)
	if e != nil || len(raw) == 0 || raw[0] != '{' || !validDigest(v.Contract) || v.Workflow == "" {
		return out, run.ErrConflict
	}
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Draft); e != nil {
			return e
		}
		args := ReadDraftParams{p.User, v.Workflow}
		prior, e := q.ReadDraft(ctx, args)
		now := stamp(time.Now())
		if errors.Is(e, sql.ErrNoRows) && v.Revision == 0 {
			_, e = q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at) VALUES(?,?,?,1,'draft',?,?,?,'[]',?,?)`, rand.Text(), p.User, v.Workflow, string(raw), digest(raw), v.Contract, now, "9999-12-31T23:59:59.999999Z")
		} else if e == nil && prior.Revision == v.Revision && prior.PackContractSha256 == v.Contract {
			_, e = q.db.ExecContext(ctx, `UPDATE input_snapshots SET canonical_payload=?,payload_sha256=?,revision=revision+1 WHERE snapshot_id=? AND revision=?`, string(raw), digest(raw), prior.SnapshotID, v.Revision)
		} else if e == nil || errors.Is(e, sql.ErrNoRows) {
			return run.ErrConflict
		}
		if e != nil {
			return e
		}
		out, e = snapshot(q.ReadDraft(ctx, args))
		return e
	})
	return
}

// IssueSnapshot consumes the result of validation for this exact draft revision.
func (s *Store) IssueSnapshot(ctx context.Context, p run.Principal, v DraftInput, references json.RawMessage, expiry time.Time) (out run.Snapshot, err error) {
	data, e := jcs.Transform(v.Payload)
	if e != nil {
		return out, e
	}
	refs, e := jcs.Transform(references)
	if e != nil {
		return out, e
	}
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Draft); e != nil {
			return e
		}
		d, e := q.ReadDraft(ctx, ReadDraftParams{p.User, v.Workflow})
		if e != nil {
			return e
		}
		if d.Revision != v.Revision || v.Contract != d.PackContractSha256 || d.PayloadSha256 != digest(data) || !expiry.After(time.Now()) {
			return run.ErrStale
		}
		payload, e := json.Marshal(map[string]any{"schema_version": 1, "source_draft_id": d.SnapshotID, "source_draft_revision": d.Revision, "contract_sha256": v.Contract, "inputs": json.RawMessage(data), "references": json.RawMessage(refs)})
		if e != nil {
			return e
		}
		payload, e = jcs.Transform(payload)
		if e != nil {
			return e
		}
		id := rand.Text()
		_, e = q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,source_draft_id,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at) VALUES(?,?,?,?,'snapshot',?,?,?,?,?,?,?)`, id, p.User, v.Workflow, d.Revision, d.SnapshotID, string(payload), digest(payload), v.Contract, string(refs), stamp(time.Now()), stamp(expiry))
		if e != nil {
			return e
		}
		out, e = snapshot(q.ReadSnapshot(ctx, ReadSnapshotParams{id, p.User}))
		return e
	})
	return
}
func (s *Store) CreateRun(ctx context.Context, p run.Principal, key, snapshot string) (out run.RunReceipt, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Execute); e != nil {
			return e
		}
		if key == "" {
			return run.ErrKey
		}
		prior, e := q.RunByKey(ctx, RunByKeyParams{p.User, key})
		if e == nil {
			if prior.SnapshotID != snapshot {
				return run.ErrKey
			}
			out = run.RunReceipt{RunID: prior.RunID, State: prior.State, Revision: prior.Revision}
			return nil
		}
		if !errors.Is(e, sql.ErrNoRows) {
			return e
		}
		in, e := q.ReadSnapshot(ctx, ReadSnapshotParams{snapshot, p.User})
		if e != nil {
			return e
		}
		d, e := q.ReadDraft(ctx, ReadDraftParams{p.User, in.WorkflowID})
		if e != nil {
			return e
		}
		if d.SnapshotID != in.SourceDraftID.String || d.Revision != in.Revision || d.PackContractSha256 != in.PackContractSha256 || in.ExpiresAt <= stamp(time.Now()) {
			return run.ErrStale
		}
		id := rand.Text()
		now := stamp(time.Now())
		_, e = q.db.ExecContext(ctx, `INSERT INTO runs(run_id,owner_id,acl_json,create_key,snapshot_id,state,revision,owner_epoch,cache_state,created_at) VALUES(?,?,'{}',?,?,'created',1,0,'ready',?)`, id, p.User, key, snapshot, now)
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, `INSERT INTO security_audit_events(event_key,kind,actor_id,run_id,revision,occurred_at,detail_code) VALUES(?,'transition',?,?,1,?,'created')`, "run/"+id+"/1", p.User, id, now)
		if e != nil {
			return e
		}
		out = run.RunReceipt{RunID: id, State: "created", Revision: 1}
		return e
	})
	return
}
func (s *Store) SnapshotForRun(ctx context.Context, p run.Principal, id string) (out run.Snapshot, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, id, run.Execute); e != nil {
			return e
		}
		r, e := q.ReadRun(ctx, id)
		if e != nil {
			return e
		}
		out, e = snapshot(q.ReadSnapshot(ctx, ReadSnapshotParams{r.SnapshotID, r.OwnerID}))
		return e
	})
	return
}
