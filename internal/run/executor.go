package run

import (
	"context"
	"encoding/json"
	"errors"
	"path/filepath"
	"time"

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
	Reference      *pack.Reference
	ReferenceSlots map[string]string
	Service        Service
	Store          ExecutionStore
	Disk           Disk
	Local          *runner.Local
	Workflow       *pack.AST
	Hooks          hook.Site
	PlanFiles      pack.PlanFiles
	Outputs        []runner.TraceOutput
}

func (x *Executor) Preflight(ctx context.Context, p Principal, id string, rev int64) error {
	site := x.Local.Site
	layout := x.PlanFiles
	if layout == (pack.PlanFiles{}) {
		layout.SampleSheet = "plan/samples.tsv"
		if site.Engine != "custom" {
			layout.Parameters = "plan/params.json"
		}
	}
	if site.Engine != x.Workflow.Driver() {
		return ErrDenied
	}
	call := hook.Call{Argv: []string{filepath.Base(site.Program), x.Workflow.Entrypoint()}, PlanFiles: layout, Reference: x.ReferenceSlots}
	_, e := x.Service.plan(ctx, x.Store, p, id, rev, x.Workflow, x.Hooks, call, func(plan Plan) error {
		var refs []*pack.Reference
		if e := json.Unmarshal(plan.References, &refs); e != nil {
			return ErrStale
		}
		if x.Reference == nil && len(refs) != 0 || x.Reference != nil && (len(refs) != 1 || refs[0] == nil || refs[0].ClosureSHA256 != x.Reference.ClosureSHA256) {
			return ErrStale
		}
		dir := "locks/" + id
		if e := x.Disk.Control.EnsureDir(dir); e != nil {
			return e
		}
		raw, e := json.Marshal(plan)
		if e != nil {
			return e
		}
		return writeOnce(x.Disk.Control, dir+"/plan.json", raw)
	})
	return e
}
func (x *Executor) plan(id string) (plan Plan, err error) {
	raw, e := bytesAt(x.Disk.Control, "locks/"+id+"/plan.json", 16<<20)
	if e != nil {
		return plan, e
	}
	err = json.Unmarshal(raw, &plan)
	if err == nil && plan.PackLock != pack.Digest(x.Workflow.Lock()) {
		err = ErrStale
	}
	return
}
func (x *Executor) Start(ctx context.Context, p Principal, id, key, parent, confirmed string, rev int64) (Intent, error) {
	plan, e := x.plan(id)
	if e != nil {
		return Intent{}, ErrConflict
	}
	site := x.Local.Site
	frozen, e := json.Marshal(plan.Inputs)
	if e != nil {
		return Intent{}, e
	}
	envelope, e := (runner.Envelope{Version: 1, Pack: pack.Digest(x.Workflow.Lock()), Upstream: x.Workflow.Revision(), Inputs: plan.Digest, Engine: site.Engine + "/" + site.Version, Site: site.Profile, References: pack.Digest(plan.References), Configuration: pack.Digest(frozen)}).Digest()
	if e != nil {
		return Intent{}, e
	}
	isolation := "cgroup_v2"
	if site.Config.CgroupParent == "" && site.Config.AllowSubreaper {
		isolation = "subreaper_pgid"
	}
	return x.Service.Reserve(ctx, p, Start{Run: id, Key: key, Parent: parent, Confirmed: confirmed, Envelope: envelope, Revision: rev, Endpoint: site.Endpoint, Profile: site.Profile, Mode: "local", Isolation: isolation, Engine: site.Engine, Version: site.Version})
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
		plan, e := x.plan(id)
		if e == nil {
			e = x.Local.Materialize(i, plan.Inputs)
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
		return x.Service.Launch(ctx, i, "controller")
	case "verifying":
		plan, e := x.plan(id)
		if e != nil {
			return e
		}
		outputs := x.Outputs
		if len(outputs) == 0 {
			for _, anchor := range plan.Anchors {
				for _, rule := range x.Workflow.Rules() {
					if rule.Scope == "run" && x.Workflow.Matches(rule.Role, anchor, "") {
						outputs = append(outputs, runner.TraceOutput{Evidence: pack.EvidenceSource{Role: rule.Role, ID: rule.Role, Path: anchor}})
					}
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
		return x.Service.Publish(ctx, x.Disk, pub)
	case "publishing":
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
	for _, id := range ids {
		if ctx.Err() != nil {
			return ctx.Err()
		}
		err := x.Step(ctx, id)
		if !errors.Is(err, ErrConflict) {
			e = errors.Join(e, err)
		}
	}
	return e
}

// RestorePlans resolves a preflight interrupted between its two SQL transitions.
// The exclusive controller lock is held and no HTTP request has started yet.
func (x *Executor) RestorePlans(ctx context.Context, interrupted map[string]string) error {
	for id, sha := range interrupted {
		plan, err := x.plan(id)
		phase := "failed"
		if err == nil && plan.Digest == sha {
			phase = "planned"
		}
		if err := x.Store.Edit(ctx, id, nil, func(tx Tx, r State) error {
			if r.Phase != "validating" {
				return ErrConflict
			}
			r.Phase = phase
			return tx.Save(Change{State: r}, "preflight_recovered")
		}); err != nil {
			return err
		}
	}
	return nil
}

func (x *Executor) SampleIDs(id string) map[string]bool {
	plan, e := x.plan(id)
	if e != nil {
		return nil
	}
	var d struct{ Samples []string }
	if json.Unmarshal(plan.Samples, &d) != nil {
		return nil
	}
	ids := map[string]bool{}
	for _, s := range d.Samples {
		ids[s] = true
	}
	return ids
}
