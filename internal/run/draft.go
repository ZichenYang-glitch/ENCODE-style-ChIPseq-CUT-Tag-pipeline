package run

import (
	"context"
	"encoding/json"
	jsonv2 "encoding/json/v2"
	"errors"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

var ErrInvalidDraft = errors.New("invalid draft input")

// DraftRowCount checks only the projected rows. It never reconstructs editor
// state, file bindings, configuration or options from a catalog request.
func DraftRowCount(data []byte, legacy bool) (int64, error) {
	var rows []map[string]any
	if jsonv2.Unmarshal(data, &rows) != nil || rows == nil || (!legacy && len(rows) > pack.MaxDraftRows) {
		return 0, ErrInvalidDraft
	}
	for _, row := range rows {
		if !legacy {
			if !pack.ValidDraftRow(row) {
				return 0, ErrInvalidDraft
			}
			continue
		}
		if row == nil {
			return 0, ErrInvalidDraft
		}
		for _, v := range row {
			switch v.(type) {
			case string, float64:
			default:
				return 0, ErrInvalidDraft
			}
		}
	}
	return int64(len(rows)), nil
}

type DraftInput struct {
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
	Position              int64
	ID, Created, Contract string
	Payload               []byte
}

// DraftIdentity pins a continuation to the current saved revision without loading editor state.
type DraftIdentity struct {
	ID, Contract, PackLock string
	Revision               int64
}

type DraftStore interface {
	GetDraftIdentity(context.Context, Principal, string) (DraftIdentity, error)
	VisitSampleRuns(context.Context, Principal, string, string, int64, func(SampleRun) bool) error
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
