package run

import (
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

type Retention = bundle.Retention
type LifecycleState = bundle.State
type Cleanup struct {
	Run, Operation, Mode, Generation, Digest, Role string
	Revision                                       int64
	Manual                                         bool
}

func (c Cleanup) Valid() bool {
	if !runner.ID.MatchString(c.Run) || !runner.ID.MatchString(c.Operation) || c.Revision < 1 {
		return false
	}
	switch c.Mode {
	case "run":
		return c.Manual && c.Generation == "" && c.Digest == "" && c.Role == ""
	case "work":
		return c.Generation == "" && c.Digest == "" && c.Role == ""
	case "generation", "artifacts":
		return runner.ID.MatchString(c.Generation) && runner.SHA.MatchString(c.Digest) && (c.Mode == "generation" && c.Role == "" || c.Mode == "artifacts" && c.Manual && runner.ID.MatchString(c.Role))
	default:
		return false
	}
}
func (c Cleanup) Hash() string { raw, _ := json.Marshal(c); return pack.Digest(raw) }

type LifecycleStore interface {
	BeginCleanup(context.Context, *Principal, Cleanup) (LifecycleState, bool, error)
	ContinueCleanup(context.Context, Cleanup) (LifecycleState, bool, error)
	EndCleanup(context.Context, Cleanup) error
}
type WorkPurge func(string, bundle.LoadState) error
type RunDelete func(bool, bundle.LoadState) error

// Collect claims the durable operation inside the physical lock acquired by
// the corresponding bundle primitive. Its non-readable state survives crashes.
func Collect(ctx context.Context, db LifecycleStore, store *bundle.Store, purge WorkPurge, del RunDelete, heavy []string, p *Principal, c Cleanup) error {
	if !c.Valid() || c.Manual != (p != nil) {
		return fs.ErrPermission
	}
	return perform(ctx, db, store, purge, del, heavy, c, func() (LifecycleState, bool, error) { return db.BeginCleanup(ctx, p, c) })
}
func ResumeCleanup(ctx context.Context, db LifecycleStore, store *bundle.Store, purge WorkPurge, del RunDelete, c Cleanup) error {
	if !c.Valid() {
		return fs.ErrPermission
	}
	return perform(ctx, db, store, purge, del, []string{c.Role}, c, func() (LifecycleState, bool, error) { return db.ContinueCleanup(ctx, c) })
}
func perform(ctx context.Context, db LifecycleStore, store *bundle.Store, purge WorkPurge, del RunDelete, heavy []string, c Cleanup, claim func() (LifecycleState, bool, error)) error {
	done := errors.New("operation already complete")
	load := func() (bundle.State, error) {
		st, complete, e := claim()
		if e == nil && complete {
			e = done
		}
		return st, e
	}
	var e error
	switch c.Mode {
	case "work":
		e = purge(c.Operation, load)
	case "run":
		e = del(c.Manual, load)
	case "generation":
		e = store.DeleteGeneration(c.Generation, c.Manual, load)
	case "artifacts":
		e = store.PruneRole(c.Generation, c.Role, heavy, c.Manual, load)
	}
	if errors.Is(e, done) {
		return nil
	}
	if e != nil {
		return e
	}
	return db.EndCleanup(ctx, c)
}

type Pin struct {
	Run, Generation, ID, Kind, Holder, Artifact string
	Until                                       time.Time
}
