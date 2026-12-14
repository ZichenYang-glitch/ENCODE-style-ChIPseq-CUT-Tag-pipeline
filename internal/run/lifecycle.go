package run

import (
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"slices"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

type Retention = bundle.Retention
type LifecycleState = bundle.State
type CheckHead = bundle.CheckHead

var ErrSelection = errors.New("artifact selection contains ineligible targets")

type Cleanup struct {
	Targets                                        []bundle.PruneTarget `json:"-"`
	Roles                                          []string             `json:",omitempty"`
	IDs                                            []string             `json:",omitempty"`
	Run, Operation, Mode, Generation, Digest, Role string
	Revision                                       int64
	Manual                                         bool
}

func (c Cleanup) Valid() bool {
	if !runner.ID.MatchString(c.Run) || !runner.ID.MatchString(c.Operation) || c.Revision < 1 {
		return false
	}
	if len(c.Roles)+len(c.IDs) > 0 {
		names := slices.Concat(c.Roles, c.IDs)
		if c.Mode != "artifacts" || c.Role != "" || len(c.Roles) > 0 && len(c.IDs) > 0 || !slices.IsSorted(names) {
			return false
		}
		for i, n := range names {
			if (len(c.IDs) > 0 && !pack.ValidArtifactID(n) || len(c.IDs) == 0 && !runner.ID.MatchString(n)) || i > 0 && n == names[i-1] {
				return false
			}
		}
		return c.Manual && runner.ID.MatchString(c.Generation) && runner.SHA.MatchString(c.Digest)
	}
	switch c.Mode {
	case "run", "work":
		return (c.Mode == "work" || c.Manual) && c.Generation == "" && c.Digest == "" && c.Role == ""
	case "generation", "artifacts":
		return runner.ID.MatchString(c.Generation) && runner.SHA.MatchString(c.Digest) && (c.Mode == "generation" && c.Role == "" || c.Mode == "artifacts" && c.Manual && runner.ID.MatchString(c.Role))
	default:
		return false
	}
}
func (c Cleanup) Hash() string { raw, _ := json.Marshal(c); return pack.Digest(raw) }

type LifecycleStore interface {
	CleanupAccess(context.Context, *Principal, Cleanup) (bool, error)
	ClaimedIDs(context.Context, Cleanup) ([]string, error)
	BeginCleanup(context.Context, *Principal, Cleanup, CheckHead) (LifecycleState, bool, error)
	ContinueCleanup(context.Context, Cleanup, CheckHead) (LifecycleState, bool, error)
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
	if complete, e := db.CleanupAccess(ctx, p, c); complete || e != nil {
		return e
	}
	return perform(ctx, db, store, purge, del, heavy, false, c, func(c Cleanup, check CheckHead) (LifecycleState, bool, error) {
		return db.BeginCleanup(ctx, p, c, check)
	})
}
func ResumeCleanup(ctx context.Context, db LifecycleStore, store *bundle.Store, purge WorkPurge, del RunDelete, c Cleanup) error {
	if !c.Valid() {
		return fs.ErrPermission
	}
	return perform(ctx, db, store, purge, del, nil, true, c, func(c Cleanup, check CheckHead) (LifecycleState, bool, error) {
		return db.ContinueCleanup(ctx, c, check)
	})
}
func perform(ctx context.Context, db LifecycleStore, store *bundle.Store, purge WorkPurge, del RunDelete, heavy []string, recovering bool, c Cleanup, claim func(Cleanup, CheckHead) (LifecycleState, bool, error)) error {
	done := errors.New("operation already complete")
	load := func(check CheckHead) (bundle.State, error) {
		st, complete, e := claim(c, check)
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
		claimed, err := db.ClaimedIDs(ctx, c)
		if err != nil {
			return err
		}
		if recovering && len(claimed) == 0 {
			return ErrConflict
		}
		ids, roles := c.IDs, c.Roles
		if c.Role != "" {
			roles = []string{c.Role}
		}
		replay := len(claimed) > 0
		if replay {
			ids, roles = claimed, nil
		}
		e = store.PruneSelection(c.Generation, c.Digest, roles, ids, heavy, c.Manual, replay, func(targets []bundle.PruneTarget, check CheckHead) (bundle.State, error) {
			c.Targets = targets
			return load(check)
		})
		if errors.Is(e, fs.ErrNotExist) && !replay {
			return ErrSelection
		}
	}
	if errors.Is(e, bundle.ErrHeadMismatch) || errors.Is(e, bundle.ErrManifestChanged) || errors.Is(e, syscall.EWOULDBLOCK) {
		return ErrConflict
	}
	if errors.Is(e, done) {
		return nil
	}
	if e != nil {
		return e
	}
	finish, cancel := context.WithTimeout(context.WithoutCancel(ctx), 30*time.Second)
	defer cancel()
	return db.EndCleanup(finish, c)
}

type Pin struct {
	Run, Generation, ID, Kind, Holder, Artifact string
	Until                                       time.Time
	// Only for a reader reconciling the projected removal before serving.
	ReconcilePruned bool
}
