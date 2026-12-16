// Package run owns lifecycle decisions. Store serializes each decision and its
// audit event in one short transaction. Drivers and files never run inside it.
package run

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"fmt"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

var (
	ErrConflict = errors.New("REVISION_CONFLICT")
	ErrKey      = errors.New("IDEMPOTENCY_CONFLICT")
	ErrPublish  = errors.New("PUBLISH_IN_PROGRESS")
	ErrStale    = errors.New("SNAPSHOT_STALE")
	ErrDenied   = errors.New("PERMISSION_DENIED")
	ErrPinned   = errors.New("RETENTION_PINNED")
	ErrPruning  = errors.New("ARTIFACT_PRUNE_IN_PROGRESS")
	ErrPruned   = errors.New("ARTIFACT_PRUNED")
	ErrGone     = errors.New("GENERATION_DELETED")
)

type Principal struct {
	User, Session string
	Scopes        uint8
}

const (
	Read    uint8 = 1
	Draft   uint8 = 2
	Execute uint8 = 4
)

type State struct {
	Contract                                               string
	ID, Phase, Active, Generation, Cache, GC, CancelReason string
	Revision, Epoch                                        int64
	CancelAt, CacheUntil                                   time.Time
	Attempt                                                Attempt
}
type Attempt struct {
	Isolation                                          string
	Intent                                             runner.LaunchIntent
	Phase, Worker, Cleanup, Failure, ResumeSession     string
	Claimed, Lease, Permitted, Finished, CancelAt, Ack time.Time
	Handle                                             *runner.Handle
	Exit                                               *int
	Drained                                            bool
}
type Generation struct {
	ID, Previous, Digest string
	Artifacts            []Artifact
	Metrics              []Metric
}
type Artifact struct {
	ID, Path, Role, SHA string
	Size                int64
}
type Metric struct{ ID, Source, Value, Unit string }
type Change struct {
	State
	NewAttempt     bool
	Begin, Project *Generation
}
type Tx interface {
	CheckIntent(Publication) error
	Replay(Start) (runner.LaunchIntent, bool, error)
	Save(change Change, event string) error
}
type Store interface {
	// A nil principal is reserved for trusted control callbacks.
	Edit(context.Context, string, *Principal, func(Tx, State) error) error
	Recoverable(context.Context) ([]string, error)
}
type Service struct {
	Versions *Versions
	Store    Store
	Driver   runner.Driver
	CacheTTL time.Duration
}

func (s Service) ttl() time.Duration {
	if s.CacheTTL > 0 {
		return s.CacheTTL
	}
	return 24 * time.Hour
}

type Start struct {
	Confirmed                                                            string `json:",omitempty"`
	Isolation                                                            string
	Run, Key, Parent, Mode, Engine, Version, Endpoint, Profile, Envelope string
	Revision                                                             int64
}

// RequestDigest binds only the authenticated client's start envelope. Site
// admission and the resolved cache envelope are properties of the receipt.
func (v Start) RequestDigest() string {
	raw, _ := json.Marshal([]any{"run-start-v1", v.Run, v.Key, v.Parent, v.Confirmed, v.Revision})
	return pack.Digest(raw)
}
func (s Service) Reserve(ctx context.Context, p Principal, v Start) (runner.LaunchIntent, error) {
	var out runner.LaunchIntent
	err := s.Store.Edit(ctx, v.Run, &p, func(tx Tx, r State) error {
		old, ok, e := tx.Replay(v)
		if e != nil {
			return e
		}
		if ok {
			out = old
			return nil
		}
		if v.Confirmed != "" && v.Envelope != v.Confirmed {
			return ErrConflict
		}
		if v.Revision != r.Revision || r.Active != "" || r.Cache != "ready" || r.Generation != "" || !r.CancelAt.IsZero() {
			return ErrConflict
		}
		prior := r.Attempt
		if prior.Intent.Mode != "" && prior.Intent.Mode != "local" {
			return ErrDenied
		}
		if v.Parent == "" {
			if r.Phase != "planned" || prior.Intent.Attempt != "" {
				return ErrConflict
			}
		} else if r.Phase != "retryable" || prior.Intent.Attempt != v.Parent || !prior.Drained || r.CacheUntil.IsZero() || !time.Now().Before(r.CacheUntil) || prior.Intent.Engine == "custom" || prior.Intent.Engine != v.Engine || prior.Intent.Version != v.Version || prior.Intent.Envelope != v.Envelope || prior.Intent.Profile != v.Profile || prior.Intent.Endpoint != v.Endpoint {
			return ErrConflict
		}
		r.Epoch++
		out = runner.LaunchIntent{CleanupScope: runner.CleanupScope{Run: r.ID, Attempt: rand.Text(), Endpoint: v.Endpoint, Epoch: r.Epoch}, Operation: v.Key, Mode: v.Mode, Engine: v.Engine, Version: v.Version, Profile: v.Profile, Envelope: v.Envelope, Number: prior.Intent.Number + 1, Parent: v.Parent, Isolation: v.Isolation, Session: prior.ResumeSession}
		if !out.Valid() || out.Engine == "nextflow" && v.Parent != "" && out.Session == "" {
			return ErrDenied
		}
		r.Phase, r.Active, r.Cache = "queued", out.Attempt, "held"
		r.CacheUntil = time.Time{}
		r.Attempt = Attempt{Intent: out, Phase: "reserved", Isolation: v.Isolation, Cleanup: "not_started"}
		return tx.Save(Change{State: r, NewAttempt: true}, "reserved")
	})
	return out, err
}
func (s Service) Preflight(ctx context.Context, p Principal, id string, revision int64, next string) error {
	return s.Store.Edit(ctx, id, &p, func(tx Tx, r State) error {
		if r.Revision != revision {
			return ErrConflict
		}
		valid := r.Phase == "created" && next == "validating" || r.Phase == "validating" && (next == "planned" || next == "failed")
		if !valid {
			return ErrConflict
		}
		r.Phase = next
		return tx.Save(Change{State: r}, next)
	})
}
func (s Service) claim(ctx context.Context, i runner.LaunchIntent, worker string, until time.Time, permit bool) error {
	return s.Store.Edit(ctx, i.Run, nil, func(tx Tx, r State) error {
		a := &r.Attempt
		if a.Intent.Mode != "local" {
			return ErrDenied
		}
		now := time.Now()
		if r.Active != i.Attempt || a.Intent != i || a.Phase != "reserved" || r.Phase != "queued" || !r.CancelAt.IsZero() || !runner.ID.MatchString(worker) {
			return ErrConflict
		}
		if permit {
			if a.Worker != worker || !now.Before(a.Lease) {
				return ErrConflict
			}
			a.Permitted = now
			a.Phase = "launching"
			a.Cleanup = "unconfirmed"
		} else {
			if !until.After(now) || a.Worker != "" && a.Worker != worker && now.Before(a.Lease) {
				return ErrConflict
			}
			if a.Claimed.IsZero() {
				a.Claimed = now
			}
			a.Lease = until
			a.Worker = worker
		}
		return tx.Save(Change{State: r}, a.Phase)
	})
}
func (s Service) ClaimAttempt(ctx context.Context, i runner.LaunchIntent, worker string, until time.Time) error {
	return s.claim(ctx, i, worker, until, false)
}
func (s Service) Launch(ctx context.Context, i runner.LaunchIntent, worker string) error {
	if err := s.claim(ctx, i, worker, time.Time{}, true); err != nil {
		return err
	}
	h, launchErr := s.Driver.Launch(ctx, i)
	err := s.Store.Edit(ctx, i.Run, nil, func(tx Tx, r State) error {
		if r.Attempt.Intent == i && r.Attempt.Drained {
			return nil
		}
		if r.Active != i.Attempt || r.Attempt.Intent != i {
			return ErrConflict
		}
		if launchErr != nil {
			r.Phase = "reconciling"
		} else {
			r.Attempt.Handle = &h
			r.Phase = "running"
		}
		if !r.CancelAt.IsZero() {
			r.Phase = "cancelling"
		}
		r.Attempt.Phase = r.Phase
		return tx.Save(Change{State: r}, r.Phase)
	})
	if err != nil {
		return errors.Join(launchErr, err)
	}
	return errors.Join(launchErr, s.Reconcile(ctx, i.Run))
}
func (s Service) finish(r *State, attempt, phase string, now time.Time) {
	r.Attempt.Finished = now
	r.Attempt.Phase = attempt
	r.Phase = phase
	r.Active = ""
	r.Cache = "ready"
	r.CacheUntil = now.Add(s.ttl())
}
func (s Service) Cancel(ctx context.Context, p Principal, id string, rev int64, reason string) error {
	var stop bool
	err := s.Store.Edit(ctx, id, &p, func(tx Tx, r State) error {
		if r.Attempt.Intent.Mode != "" && r.Attempt.Intent.Mode != "local" {
			return ErrDenied
		}
		if r.Phase == "publishing" {
			return ErrPublish
		}
		if !r.CancelAt.IsZero() || r.Phase == "succeeded" || r.Phase == "failed" || r.Phase == "cancelled" {
			stop = r.Active != ""
			return nil
		}
		if r.Revision != rev || reason == "" {
			return ErrConflict
		}
		now := time.Now()
		r.CancelAt = now
		r.CancelReason = reason
		if r.Active == "" {
			r.Phase = "cancelled"
		} else {
			r.Attempt.CancelAt = now
			if r.Attempt.Permitted.IsZero() || r.Attempt.Drained {
				r.Attempt.Ack = now
				r.Attempt.Drained = true
				r.Attempt.Cleanup = "drained"
				s.finish(&r, "cancelled", "cancelled", now)
			} else {
				r.Phase = "cancelling"
				r.Attempt.Phase = r.Phase
				stop = true
			}
		}
		return tx.Save(Change{State: r}, "cancel_requested")
	})
	if err != nil || !stop {
		return err
	}
	return s.Reconcile(ctx, id)
}
func (s Service) Reconcile(ctx context.Context, id string) error {
	var snap State
	if e := s.Store.Edit(ctx, id, nil, func(_ Tx, r State) error { snap = r; return nil }); e != nil {
		return e
	}
	a := snap.Attempt
	if a.Intent.Mode != "" && a.Intent.Mode != "local" || a.Handle != nil && a.Handle.Version != 1 {
		return ErrDenied
	}
	if snap.Active == "" || a.Permitted.IsZero() || a.Drained || a.Phase == "publishing" {
		return nil
	}
	if a.Phase == "launching" && snap.CancelAt.IsZero() && time.Now().Before(a.Lease) {
		return nil
	}
	offline := false
	if s.Versions != nil {
		x, err := s.Versions.resolve(ctx, id)
		switch {
		case err == nil:
			s.Driver = x.Local
		case errors.Is(err, ErrPackUnavailable):
			offline = true
		case errors.Is(err, ErrStale):
			return nil
		default:
			return err
		}
	}
	// The local stop marker is bound to the exact persisted permit. Only
	// the original driver may report completion and release the reservation.
	if !snap.CancelAt.IsZero() {
		h := runner.Handle{Version: 1, Scope: a.Intent.CleanupScope, Operation: a.Intent.Operation}
		_ = s.Driver.Cancel(ctx, h, h.Scope)
	}
	if offline {
		return nil
	}
	proof, e := s.Driver.Reconcile(ctx, a.Intent, a.Handle)
	return s.Store.Edit(ctx, id, nil, func(tx Tx, r State) error {
		if r.Revision != snap.Revision {
			return ErrConflict
		}
		before := r.Phase
		switch {
		case e != nil || proof.Scope != a.Intent.CleanupScope:
			r.Phase = "reconciling"
		case proof.Drained && proof.InventoryComplete:
			now := time.Now()
			r.Attempt.Drained = true
			r.Attempt.Isolation = proof.Isolation
			r.Attempt.Cleanup = "drained"
			r.Attempt.Exit = proof.Exit
			r.Attempt.ResumeSession = proof.Session
			switch {
			case !r.CancelAt.IsZero():
				r.Attempt.Ack = now
				s.finish(&r, "cancelled", "cancelled", now)
			case proof.Exit != nil && *proof.Exit == 0:
				r.Phase = "verifying"
				r.Attempt.Phase = r.Phase
			default:
				phase := "failed"
				if a.Intent.Engine == "snakemake" && proof.SnakemakeResume || a.Intent.Engine == "nextflow" && proof.Session != "" {
					phase = "retryable"
				} else if a.Intent.Engine == "nextflow" && proof.Exit != nil && proof.TraceSHA == "" {
					r.Attempt.Failure = "trace"
				}
				outcome := "failed"
				if proof.Exit == nil {
					outcome = "interrupted"
				}
				s.finish(&r, outcome, phase, now)
			}
		case proof.Status == "running" && r.CancelAt.IsZero():
			r.Phase = "running"
		case proof.Status == "running":
			r.Phase = "cancelling"
		default:
			r.Phase = "reconciling"
		}
		if r.Active != "" {
			r.Attempt.Phase = r.Phase
		}
		if r.Phase == before {
			return nil
		}
		return tx.Save(Change{State: r}, r.Phase)
	})
}
func (s Service) Verification(ctx context.Context, i runner.LaunchIntent, rev int64, phase string) error {
	return s.Store.Edit(ctx, i.Run, nil, func(tx Tx, r State) error {
		if r.Revision != rev || r.Active != i.Attempt || r.Epoch != i.Epoch || !r.Attempt.Drained {
			return ErrConflict
		}
		switch {
		case r.Phase == "verifying" && (phase == "trace" || phase == "extract" || phase == "qc" || phase == "freeze"):
			r.Phase = "verification_failed"
			r.Attempt.Failure = phase
		case r.Phase == "verification_failed" && phase == "retry":
			r.Phase = "verifying"
			r.Attempt.Failure = ""
		default:
			return ErrConflict
		}
		r.Attempt.Phase = r.Phase
		if phase == "freeze" {
			return tx.Save(Change{State: r}, "freeze_quarantined")
		}
		return tx.Save(Change{State: r}, r.Phase)
	})
}
func (s Service) Recover(ctx context.Context, resumePublish func(context.Context, string) error) error {
	ids, e := s.Store.Recoverable(ctx)
	if e != nil {
		return e
	}
	var errs []error
	for _, id := range ids {
		var phase string
		e = s.Store.Edit(ctx, id, nil, func(_ Tx, r State) error { phase = r.Phase; return nil })
		if e == nil {
			if phase == "publishing" {
				if resumePublish == nil {
					e = errors.New("frozen generation required")
				} else {
					e = resumePublish(ctx, id)
				}
			} else {
				e = s.Reconcile(ctx, id)
			}
		}
		if e != nil {
			errs = append(errs, fmt.Errorf("recover %s: %w", id, e))
		}
	}
	return errors.Join(errs...)
}

// Aliases let store adapters bind a driver identity without importing a driver.
type Intent = runner.LaunchIntent
type Handle = runner.Handle

// CheckMaterialize runs while the caller owns work.lock, before any cache writes.
func (s Service) CheckMaterialize(ctx context.Context, i Intent) error {
	return s.checkActive(ctx, i, "reserved")
}
func (s Service) CheckPermit(ctx context.Context, i Intent) error {
	return s.checkActive(ctx, i, "launching")
}
func (s Service) checkActive(ctx context.Context, i Intent, phase string) error {
	return s.Store.Edit(ctx, i.Run, nil, func(_ Tx, r State) error {
		if i.Mode != "local" || r.Active != i.Attempt || r.Epoch != i.Epoch || r.Attempt.Intent != i || r.Attempt.Phase != phase || !r.CancelAt.IsZero() || r.Cache != "held" {
			return ErrDenied
		}
		return nil
	})
}

// ExecutionEvidence is safe to project for a local or a reserved scheduler
// topology. Missing accounting evidence stays nullable.
type ExecutionEvidence struct {
	Mode, Executor, Site, Isolation, CleanupScope, CleanupState string
	Scheduler, Cluster                                          *string
	InventoryComplete                                           bool
	Jobs                                                        []Job
}
type Job struct {
	Role, Ownership, Scheduler, Cluster            string
	NativeID, SubmitTime, Epoch, State, TerminalAt *string
	ExitCode, ExitSignal                           *int64
}
