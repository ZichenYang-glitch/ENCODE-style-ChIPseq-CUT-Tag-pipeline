package run

import (
	"context"
	"encoding/json"
	"errors"
	"path/filepath"
	"sync"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

type ExecutionStore interface {
	Store
	Inputs
	Pending(context.Context, string) (Publication, error)
}

// Executor is polled by the single controller that owns the DB volume lock.
type Executor struct {
	Versions *Versions
	planning sync.Map // run IDs currently owned by a preflight or recovery pass
	Sources  pack.InputSources
	Service  Service
	Store    ExecutionStore
	Disk     Disk
	Local    *runner.Local
	Workflow *pack.AST
	Hooks    hook.Site
	Outputs  []runner.TraceOutput
}

func (x *Executor) planCall() hook.Call {
	site := x.Local.Site
	layout := x.Local.PlanFiles.ForDriver(site.Engine)
	return hook.Call{Argv: []string{filepath.Base(site.Program), x.Workflow.Entrypoint()}, PlanFiles: layout, Engine: x.Sources.Engine}
}

// Bind the private launch details too. Two programs may share a basename,
// even when both sites provide an identical public command.
func (x *Executor) siteDigest() (string, error) {
	b, err := json.Marshal([]any{x.Local.Site, x.Local.PlanFiles.ForDriver(x.Local.Site.Engine), x.Sources.Engine})
	return pack.Digest(b), err
}

// Use the same conversion after replaying the confirmed snapshot. A
// self-consistent local seal cannot authorize a different task assignment.
func (x *Executor) tracePlan(frozen bundle.OutputPlan) ([]byte, error) {
	raw, err := json.Marshal(x.Local.Site)
	if err != nil {
		return nil, err
	}
	launcher, err := x.Local.Site.LauncherSHA()
	if err != nil {
		return nil, ErrConflict
	}
	source := x.Workflow.GitSource()
	// Replay binds the expected identity. CheckLaunch and Materialize
	// remeasure the tree before reservation and under work.lock respectively.
	if x.Local.Site.Engine != "nextflow" || source != x.Local.Source {
		return nil, ErrStale
	}
	trace := TaskPlan(source, frozen)
	trace.Site, trace.Entry, trace.Launcher = pack.Digest(raw), x.Workflow.EntrySHA256(), launcher
	return json.Marshal(trace)
}

// TaskPlan keeps the complete inventory separate from the active output rules
// for both launch and offline conformance.
func TaskPlan(source pack.GitSource, frozen bundle.OutputPlan) runner.TracePlan {
	plan := runner.TracePlan{Source: source, Processes: frozen.Processes, InternalImages: frozen.InternalImages}
	plan.AuxiliaryTags, plan.AuxiliaryOwners = frozen.AuxiliaryTags, frozen.AuxiliaryOwners
	for _, rule := range frozen.Tasks {
		plan.Rules = append(plan.Rules, runner.TraceRule{Process: rule.Process, Tag: rule.Tag, Role: rule.Role, Pattern: rule.Pattern, TaskPath: rule.TaskPath, PublishedDirectory: rule.PublishedDirectory, Kind: rule.Scope.Kind, Owner: rule.Scope.ID, Cardinality: rule.Cardinality})
	}
	return plan
}

func (x *Executor) Preflight(ctx context.Context, p Principal, id string, rev int64) error {
	snap, e := x.Store.SnapshotForRun(ctx, p, id)
	if e != nil {
		return e
	}
	x, e = x.version(id, snap)
	if e != nil {
		return e
	}
	if _, busy := x.planning.LoadOrStore(id, struct{}{}); busy {
		return ErrConflict
	}
	defer x.planning.Delete(id)
	site := x.Local.Site
	if site.Engine != x.Workflow.Driver() {
		return ErrDenied
	}
	call := x.planCall()
	_, e = x.Service.plan(ctx, snap, p, id, rev, x.Workflow, x.Hooks, call, x.Sources, func(plan Plan, frozen bundle.OutputPlan) error {
		dir := "locks/" + id
		if e := x.Disk.Control.EnsureDir(dir); e != nil {
			return e
		}
		site, e := x.siteDigest()
		if e != nil {
			return e
		}
		if x.Workflow.Driver() == "nextflow" {
			if len(x.Outputs) > 0 || len(frozen.Tasks) == 0 || x.Local.Site.CheckImages(ctx, x.Workflow.Processes()) != nil {
				return ErrConflict
			}
			raw, err := x.tracePlan(frozen)
			if err != nil || len(raw) > 16<<20 {
				return ErrConflict
			}
			if x.Local.CheckNextflowConfig(ctx) != nil {
				return ErrConflict
			}
			plan.TraceSHA = pack.Digest(raw)
			if err = writeOnce(x.Disk.Control, dir+"/trace-plan.json", raw); err != nil {
				return err
			}
		}
		plan.SiteSHA = site
		raw, e := json.Marshal(plan)
		if e != nil {
			return e
		}
		if len(raw) > 16<<20 {
			return ErrConflict
		}
		if e = writeOnce(x.Disk.Control, dir+"/plan.sha256", []byte(pack.Digest(raw))); e != nil {
			return e
		}
		return writeOnce(x.Disk.Control, dir+"/plan.json", raw)
	})
	return e
}
func sealedPlan(control Volume, id string) (plan Plan, err error) {
	raw, e := bytesAt(control, "locks/"+id+"/plan.json", 16<<20)
	if e != nil {
		return plan, e
	}
	seal, e := bytesAt(control, "locks/"+id+"/plan.sha256", 64)
	if e != nil || string(seal) != pack.Digest(raw) {
		return plan, ErrStale
	}
	return runner.DecodePlan(raw)
}

func (x *Executor) plan(id string) (plan Plan, err error) {
	plan, err = sealedPlan(x.Disk.Control, id)
	if err != nil {
		return plan, err
	}
	if x.Workflow.Driver() == "nextflow" {
		trace, err := bytesAt(x.Disk.Control, "locks/"+id+"/trace-plan.json", 16<<20)
		if err != nil || pack.Digest(trace) != plan.TraceSHA {
			return plan, ErrStale
		}
	}
	site, e := x.siteDigest()
	if e != nil || site != plan.SiteSHA || plan.PackLock != x.Workflow.LockDigest() {
		err = ErrStale
	}
	return
}
func (x *Executor) Start(ctx context.Context, p Principal, id, key, parent, confirmed string, rev int64) (Intent, error) {
	request := Start{Run: id, Key: key, Parent: parent, Confirmed: confirmed, Revision: rev}
	var receipt Intent
	var prior Attempt
	var replay bool
	err := x.Store.Edit(ctx, id, &p, func(tx Tx, st State) error {
		prior = st.Attempt
		var err error
		receipt, replay, err = tx.Replay(request)
		return err
	})
	if replay || err != nil {
		return receipt, err
	}
	snap, err := x.Store.SnapshotForRun(ctx, p, id)
	if err != nil {
		return Intent{}, err
	}
	x, err = x.version(id, snap)
	if err != nil {
		return Intent{}, err
	}
	plan, e := x.plan(id)
	if e != nil {
		if errors.Is(e, ErrStale) {
			return Intent{}, ErrStale
		}
		return Intent{}, ErrConflict
	}
	selected, ok := x.matchPlan(plan, snap, false)
	if !ok {
		return Intent{}, ErrStale
	}
	if parent != "" && !x.Local.Capabilities().Resume {
		return Intent{}, ErrConflict
	}
	site := x.Local.Site
	envelope, e := x.envelope(plan)
	if e != nil {
		return Intent{}, e
	}
	if site.Engine == "nextflow" {
		if x.Local.CheckLaunch(id, plan.TraceSHA) != nil {
			return Intent{}, ErrStale
		}
		if parent != "" && (prior.Intent.Attempt != parent || prior.Intent.Envelope != envelope || prior.Phase == "succeeded" || !prior.Drained || x.Local.WithFiles(selected).CheckResume(prior.Intent, prior.ResumeSession) != nil) {
			return Intent{}, ErrConflict
		}
	}
	isolation := "cgroup_v2"
	if site.Config.CgroupParent == "" && site.Config.AllowSubreaper {
		isolation = "subreaper_pgid"
	}
	request.Envelope, request.Endpoint, request.Profile = envelope, site.Endpoint, site.Profile
	request.Mode, request.Isolation, request.Engine, request.Version = "local", isolation, site.Engine, site.Version
	return x.Service.Reserve(ctx, p, request)
}
func (x *Executor) envelope(plan Plan) (string, error) {
	site := x.Local.Site
	return plan.Envelope(site.Engine+"/"+site.Version, site.Profile, x.Workflow.EntrySHA256(), x.Workflow.GitSource(), x.Workflow.FileOutputs() || x.Workflow.Controlled())
}

func (x *Executor) boundPlan(i Intent) (Plan, error) {
	p, e := x.plan(i.Run)
	if e == nil {
		if digest, err := x.envelope(p); err != nil || digest != i.Envelope {
			return p, ErrStale
		}
	}
	return p, e
}

func (x *Executor) Step(ctx context.Context, id string) error {
	var st State
	if e := x.Store.Edit(ctx, id, nil, func(_ Tx, r State) error { st = r; return nil }); e != nil {
		return e
	}
	i := st.Attempt.Intent
	if st.Active == "" || i.Mode != "local" {
		return nil
	}
	switch st.Attempt.Phase {
	case "reserved":
		plan, e := x.boundPlan(i)
		local, svc := x.Local, x.Service
		if e == nil && x.Workflow.Controlled() {
			selected, ok := x.matchPlan(plan, Snapshot{Digest: plan.Digest, Payload: plan.Bound}, true)
			if !ok {
				e = ErrStale
			} else if selected != nil {
				local = local.WithFiles(selected)
				svc.Driver = local
			}
		}
		if e == nil {
			e = local.Materialize(i, plan.Inputs)
		}
		if e != nil {
			return errors.Join(e, x.Store.Edit(ctx, id, nil, func(tx Tx, r State) error {
				if r.Active != i.Attempt || r.Attempt.Phase != "reserved" {
					return ErrConflict
				}
				r.Attempt.Cleanup = "drained"
				r.Attempt.Drained = true
				r.Attempt.Failure = "materialize"
				x.Service.finish(&r, "failed", "failed", time.Now())
				return tx.Save(Change{State: r}, "materialize_failed")
			}))
		}
		if e = x.Service.ClaimAttempt(ctx, i, "controller", time.Now().Add(30*time.Second)); e != nil {
			return e
		}
		return svc.Launch(ctx, i, "controller")
	case "verifying":
		plan, e := x.boundPlan(i)
		if e != nil {
			return errors.Join(e, x.Service.Verification(ctx, i, st.Revision, "extract"))
		}
		outputs := x.Outputs
		if len(outputs) == 0 && !x.Workflow.FileOutputs() {
			for _, anchor := range plan.Anchors {
				if source, ok := x.Workflow.DefaultSource(anchor); ok {
					outputs = append(outputs, runner.TraceOutput{Evidence: source})
				}
			}
		}
		var ref map[string]any
		var refs []pack.Reference
		if e = json.Unmarshal(plan.References, &refs); e != nil {
			return e
		}
		if len(refs) == 1 {
			v := refs[0]
			ref = map[string]any{"name": v.Name, "version": v.Version, "assembly": v.Assembly, "closure_sha256": v.ClosureSHA256, "source_artifact_id": nil}
		}
		pub, e := x.Service.VerifyAndFreeze(ctx, x.Disk, x.Local, Publication{Run: id, Attempt: i.Attempt, Epoch: i.Epoch, Revision: st.Revision, ID: "g-" + i.Attempt}, VerificationInput{Pack: x.Workflow, Hooks: x.Hooks, Outputs: outputs, Anchors: plan.Anchors, Samples: plan.Samples, Tier: x.Workflow.Tier(), Reference: ref})
		if e != nil {
			return e
		}
		return x.Service.publish(ctx, x.Disk, pub, true)
	case "publishing":
		if st.Attempt.Failure == publishFailure {
			return nil
		}
		pub, e := x.Store.Pending(ctx, id)
		if e != nil {
			return e
		}
		return x.Service.Publish(ctx, x.Disk, pub)
	case "verification_failed":
		return nil
	default:
		return x.Service.Reconcile(ctx, id)
	}
}
func (x *Executor) Poll(ctx context.Context) error {
	ids, e := x.Store.Recoverable(ctx)
	if e != nil {
		return e
	}
	v := x.Versions
	var active map[string]*Executor
	if v != nil && len(ids) > 0 {
		active = make(map[string]*Executor, len(ids))
	}
	for _, id := range ids {
		if ctx.Err() != nil {
			return ctx.Err()
		}
		target := x
		if v != nil {
			// A snapshot and its lock cannot change for an active Run.
			// Retain no entries for finished jobs, or across restarts.
			var seen bool
			target, seen = v.active[id]
			if !seen {
				var err error
				target, err = v.resolve(ctx, id)
				if err != nil && !executorUnavailable(err) {
					e = errors.Join(e, err)
					continue
				}
			}
			active[id] = target
			if target == nil {
				continue
			}
		}
		err := target.Step(ctx, id)
		if err != ErrConflict {
			e = errors.Join(e, err)
		}
	}
	if v != nil {
		v.active = active
	}
	return e
}

// RestorePlans resolves a preflight interrupted between its two SQL transitions.
// An active request owns its plan until the hooks and final transition return.
func (x *Executor) RestorePlans(ctx context.Context, interrupted map[string]Snapshot) error {
	var errs []error
	for id, snap := range interrupted {
		target, err := x.version(id, snap)
		if executorUnavailable(err) {
			continue
		}
		phase := "failed"
		if err == nil {
			if _, busy := target.planning.LoadOrStore(id, struct{}{}); busy {
				continue
			}
			plan, readErr := target.plan(id)
			if readErr == nil && snap.Workflow == target.Workflow.ID() {
				if _, ok := target.matchPlan(plan, snap, false); ok {
					phase = "planned"
				}
			}
		}
		err = x.Store.Edit(ctx, id, nil, func(tx Tx, r State) error {
			if r.Phase != "validating" {
				return ErrConflict
			}
			r.Phase = phase
			return tx.Save(Change{State: r}, "preflight_recovered")
		})
		if target != nil {
			target.planning.Delete(id)
		}
		if err != nil && !errors.Is(err, ErrConflict) {
			errs = append(errs, err)
		}
	}
	return errors.Join(errs...)
}
