package run

import (
	"context"
	"encoding/json"
	"errors"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

var (
	ErrPackUnavailable      = errors.New("PACK_VERSION_UNAVAILABLE")
	ErrReferenceUnavailable = errors.New("REFERENCE_UNAVAILABLE")
)

// Both conditions pause recovery without changing the interrupted Run.
func executorUnavailable(err error) bool {
	return errors.Is(err, ErrPackUnavailable) || errors.Is(err, ErrReferenceUnavailable)
}

// Versions is frozen for the lifetime of serve. A read-only catalog entry
// never grants execution rights. Only Poll owns the active Run cache.
type Versions struct {
	ByLock  map[string]*Executor
	Control Volume
	Load    func(context.Context, string) (Snapshot, error)
	active  map[string]*Executor
}

func (v *Versions) match(id string, snap Snapshot) (*Executor, error) {
	var key struct {
		Lock string `json:"pack_lock_sha256"`
	}
	if snap.Workflow == "" || pack.Digest(snap.Payload) != snap.Digest || json.Unmarshal(snap.Payload, &key) != nil {
		return nil, ErrStale
	}
	if key.Lock == "" {
		// Before snapshots carried the lock, only a sealed plan bound to
		// these exact bytes can identify the installed version.
		p, err := sealedPlan(v.Control, id)
		if err != nil || p.Digest != snap.Digest {
			return nil, ErrStale
		}
		key.Lock = p.PackLock
	}
	if !runner.SHA.MatchString(key.Lock) {
		return nil, ErrStale
	}
	x := v.ByLock[key.Lock]
	if x == nil {
		return nil, ErrPackUnavailable
	}
	if x.Workflow.ID() != snap.Workflow {
		return nil, ErrStale
	}
	if !x.Workflow.ReferenceReady(x.Sources) {
		return nil, ErrReferenceUnavailable
	}
	return x, nil
}

func (v *Versions) resolve(ctx context.Context, id string) (*Executor, error) {
	snap, err := v.Load(ctx, id)
	if err != nil {
		return nil, err
	}
	return v.match(id, snap)
}

// Select on the already authorized snapshot for preflight and start. The
// controller uses the same match when recovering interrupted preflights.
func (x *Executor) version(id string, snap Snapshot) (*Executor, error) {
	if x.Versions != nil {
		return x.Versions.match(id, snap)
	}
	return x, nil
}
