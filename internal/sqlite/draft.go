package sqlite

import (
	"bytes"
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
	return run.Snapshot{SnapshotID: v.SnapshotID, Workflow: v.WorkflowID, Created: v.CreatedAt, Contract: v.PackContractSha256, Digest: v.PayloadSha256, Revision: v.Revision, Payload: json.RawMessage(v.CanonicalPayload)}, e
}
func (s *Store) GetDraft(ctx context.Context, p run.Principal, wf string, scope uint8) (out run.Snapshot, err error) {
	err = s.read(ctx, func(q *Queries) error {
		if scope != run.Read && scope != run.Draft {
			return run.ErrDenied
		}
		if e := authorize(ctx, q, p, "", scope); e != nil {
			return e
		}
		var e error
		out, e = snapshot(q.ReadDraft(ctx, ReadDraftParams{p.User, wf}))
		return e
	})
	return
}

func (s *Store) GetDraftIdentity(ctx context.Context, p run.Principal, wf string) (out run.DraftIdentity, err error) {
	err = s.read(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Read); e != nil {
			return e
		}
		v, e := q.ReadDraftIdentity(ctx, ReadDraftIdentityParams{p.User, wf})
		out = run.DraftIdentity{ID: v.SnapshotID, Revision: v.Revision, Contract: v.PackContractSha256, PackLock: v.PackLock}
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
	if e != nil {
		return out, fmt.Errorf("%w: %w", run.ErrInvalidDraft, e)
	}
	if len(raw) == 0 || raw[0] != '{' || v.Revision < 0 {
		return out, run.ErrInvalidDraft
	}
	if !validDigest(v.Contract) || v.Workflow == "" {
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
			_, e = q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at) VALUES(?,?,?,1,'draft',?,?,?,'[]',?,?)`, run.DraftID(p.User, v.Workflow, v.PackLock, v.ReferenceID), p.User, v.Workflow, string(raw), digest(raw), v.Contract, now, "9999-12-31T23:59:59.999999Z")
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
func (s *Store) IssueSnapshot(ctx context.Context, p run.Principal, v run.SnapshotRequest, references json.RawMessage, expiry time.Time) (out run.Snapshot, err error) {
	data, e := jcs.Transform(v.Payload)
	if e != nil {
		return out, e
	}
	var inputs map[string]json.RawMessage
	if json.Unmarshal(data, &inputs) != nil || len(inputs) != 3 || len(inputs["config"]) == 0 || inputs["config"][0] != '{' || len(inputs["options"]) == 0 || inputs["options"][0] != '{' || len(inputs["samples"]) == 0 || inputs["samples"][0] != '[' {
		return out, run.ErrStale
	}
	refs, e := jcs.Transform(references)
	if e != nil {
		return out, e
	}
	if len(refs) == 0 || refs[0] != '[' {
		return out, run.ErrStale
	}
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Draft); e != nil {
			return e
		}
		d, e := q.ReadDraft(ctx, ReadDraftParams{p.User, v.Workflow})
		if errors.Is(e, sql.ErrNoRows) {
			return run.ErrStale
		}
		if e != nil {
			return e
		}
		if d.Revision != v.Revision || v.Contract != d.PackContractSha256 || d.SnapshotID != v.DraftID || d.PayloadSha256 != v.DraftDigest || !expiry.After(time.Now()) {
			return run.ErrStale
		}
		// Stage 3 drafts already store normalized inputs. Workbench drafts
		// retain editing rows and must be projected from the stored bytes.
		projected := []byte(d.CanonicalPayload)
		var shape map[string]json.RawMessage
		if json.Unmarshal(projected, &shape) != nil {
			return run.ErrStale
		}
		var annotations []byte
		if _, editing := shape["sample_rows"]; editing {
			if s.ProjectDraft == nil {
				return run.ErrStale
			}
			projected, annotations, e = s.ProjectDraft(v.Workflow, v.Contract, projected)
			if e != nil {
				return run.ErrStale
			}
		}
		if !bytes.Equal(projected, data) {
			return run.ErrStale
		}
		envelope := map[string]any{"schema_version": 1, "pack_lock_sha256": v.PackLock, "source_draft_id": d.SnapshotID, "source_draft_revision": d.Revision, "source_draft_sha256": d.PayloadSha256, "contract_sha256": v.Contract, "inputs": json.RawMessage(data), "references": json.RawMessage(refs)}
		if annotations != nil {
			envelope["sample_annotations"] = json.RawMessage(annotations)
		}
		if v.Admission != "" {
			if !validDigest(v.Admission) || shape["sample_rows"] == nil {
				return run.ErrStale
			}
			envelope["schema_version"] = 2
			envelope["admission_sha256"] = v.Admission
			envelope["bindings"] = shape["bindings"]
		}
		payload, e := json.Marshal(envelope)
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
func (s *Store) CreateRun(ctx context.Context, p run.Principal, req run.CreateRequest) (out run.RunReceipt, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Execute); e != nil {
			return e
		}
		key, snapshot := req.Key, req.SnapshotID
		if key == "" {
			return run.ErrKey
		}
		prior, e := q.RunByKey(ctx, RunByKeyParams{p.User, key})
		if e == nil {
			bound, err := q.ReadSnapshot(ctx, ReadSnapshotParams{prior.SnapshotID, p.User})
			if err != nil {
				return err
			}
			if prior.SnapshotID != snapshot || bound.WorkflowID != req.Workflow || bound.PayloadSha256 != req.Digest {
				return run.ErrKey
			}
			out = run.RunReceipt{RunID: prior.RunID, State: prior.State, Revision: prior.Revision}
			return nil
		}
		if !errors.Is(e, sql.ErrNoRows) {
			return e
		}
		// The active contract and lock are deployment state, not fields of
		// the client's idempotency key. Require them only on the creation path.
		if req.Contract == "" {
			return run.ErrStale
		}
		in, e := q.ReadSnapshot(ctx, ReadSnapshotParams{snapshot, p.User})
		if errors.Is(e, sql.ErrNoRows) {
			return run.ErrStale
		}
		if e != nil {
			return e
		}
		if digest([]byte(in.CanonicalPayload)) != in.PayloadSha256 || in.WorkflowID != req.Workflow || in.PackContractSha256 != req.Contract || in.PayloadSha256 != req.Digest {
			return run.ErrStale
		}
		d, e := q.ReadDraft(ctx, ReadDraftParams{p.User, in.WorkflowID})
		if e != nil {
			return e
		}
		var binding struct {
			PackLock    string          `json:"pack_lock_sha256"`
			DraftDigest string          `json:"source_draft_sha256"`
			Inputs      json.RawMessage `json:"inputs"`
		}
		if json.Unmarshal([]byte(in.CanonicalPayload), &binding) != nil || binding.PackLock != req.PackLock {
			return run.ErrStale
		}
		if binding.DraftDigest == "" {
			binding.DraftDigest = digest(binding.Inputs)
		} // v1 normalized drafts
		if binding.DraftDigest != d.PayloadSha256 || d.SnapshotID != in.SourceDraftID.String || d.Revision != in.Revision || d.PackContractSha256 != in.PackContractSha256 || in.ExpiresAt <= stamp(time.Now()) {
			return run.ErrStale
		}
		var used bool
		if e = q.db.QueryRowContext(ctx, "SELECT EXISTS(SELECT 1 FROM runs WHERE snapshot_id=?)", snapshot).Scan(&used); e != nil {
			return e
		}
		if used {
			return run.ErrKey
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

// DraftWorkflow is used for routes carrying a draft ID instead of a workflow path.
func (s *Store) DraftWorkflow(ctx context.Context, owner, id string) (string, error) {
	var workflow string
	err := s.reader.QueryRowContext(ctx, "SELECT workflow_id FROM input_snapshots WHERE snapshot_id=? AND owner_id=? AND kind='draft'", id, owner).Scan(&workflow)
	return workflow, err
}

// RunBinding reads a frozen snapshot for the controller, never a current draft.
func (s *Store) RunBinding(ctx context.Context, id string) (v run.Snapshot, err error) {
	var payload string
	err = s.reader.QueryRowContext(ctx, `SELECT i.workflow_id, i.payload_sha256, i.canonical_payload
 FROM runs r JOIN input_snapshots i ON r.snapshot_id=i.snapshot_id
 WHERE r.run_id=? AND i.owner_id=r.owner_id AND i.kind='snapshot'`, id).Scan(&v.Workflow, &v.Digest, &payload)
	if errors.Is(err, sql.ErrNoRows) {
		err = run.ErrStale
	}
	v.Payload = []byte(payload)
	return
}
