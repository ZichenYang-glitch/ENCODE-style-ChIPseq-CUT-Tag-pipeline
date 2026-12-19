package run

import (
	"context"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"time"
)

var ErrInvalidDraft = errors.New("invalid draft input")

type DraftInput struct {
	Deadline                     time.Time
	Workflow, Contract, PackLock string
	ReferenceID                  *string
	Revision                     int64
	Payload                      json.RawMessage
}

type SnapshotRequest struct {
	DraftInput
	DraftID, DraftDigest, Admission string
}

type CreateRequest struct{ Key, SnapshotID, Workflow, Contract, Digest, PackLock string }

type Snapshot struct {
	SnapshotID, Workflow, Contract, Digest, Created string
	Revision                                        int64
	Payload                                         json.RawMessage
}
type RunReceipt struct {
	RunID, State string
	Revision     int64
}
type SampleRun struct {
	ID, Created, Contract string
	Payload               []byte
}

type DraftStore interface {
	VisitSampleRuns(context.Context, Principal, string, string, func(SampleRun) bool) error
	GetDraft(context.Context, Principal, string, uint8) (Snapshot, error)
	SaveDraft(context.Context, Principal, DraftInput) (Snapshot, error)
	IssueSnapshot(context.Context, Principal, SnapshotRequest, json.RawMessage, time.Time) (Snapshot, error)
	CreateRun(context.Context, Principal, CreateRequest) (RunReceipt, error)
}

// SnapshotForRun returns the immutable snapshot consumed by this Run.
type Inputs interface {
	SnapshotForRun(context.Context, Principal, string) (Snapshot, error)
}

// DraftID scopes the first write to the Pack and fixed reference seen on open.
// Once saved, the stored ID survives explicit version changes.
func DraftID(user, workflow, lock string, referenceID *string) string {
	if referenceID != nil {
		lock += "\x00" + *referenceID
	}
	return "draft-" + pack.Digest([]byte(user+"\x00"+workflow+"\x00"+lock))
}
