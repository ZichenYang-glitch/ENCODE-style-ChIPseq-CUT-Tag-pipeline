package run

import (
	"context"
	"encoding/json"
	"time"
)

type DraftInput struct {
	Workflow, Contract string
	Revision           int64
	Payload            json.RawMessage
}

type Snapshot struct {
	SnapshotID, Contract, Digest string
	Revision                     int64
	Payload                      json.RawMessage
}
type RunReceipt struct {
	RunID, State string
	Revision     int64
}
type DraftStore interface {
	GetDraft(context.Context, Principal, string) (Snapshot, error)
	SaveDraft(context.Context, Principal, DraftInput) (Snapshot, error)
	IssueSnapshot(context.Context, Principal, DraftInput, json.RawMessage, time.Time) (Snapshot, error)
	CreateRun(context.Context, Principal, string, string) (RunReceipt, error)
}

// SnapshotForRun returns the immutable snapshot consumed by this Run.
type Inputs interface {
	SnapshotForRun(context.Context, Principal, string) (Snapshot, error)
}
