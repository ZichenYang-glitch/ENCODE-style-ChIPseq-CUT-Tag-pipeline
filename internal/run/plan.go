package run

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"path"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

type Plan = runner.Plan

type snapshotInputs struct {
	PackLock   string                      `json:"pack_lock_sha256"`
	Version    int                         `json:"schema_version"`
	Admission  string                      `json:"admission_sha256"`
	Bindings   map[string]pack.ScanBinding `json:"bindings"`
	Inputs     json.RawMessage             `json:"inputs"`
	References json.RawMessage             `json:"references"`
}

// Resolve exclusively from the immutable snapshot, never the user's
// current draft. A changed registry or a legacy unbound record fails closed.
func (env snapshotInputs) replay(a *pack.AST, sources pack.InputSources, call *hook.Call, reserved bool) (*runner.Selection, error) {
	inputs, e := pack.JSON(env.Inputs)
	if e != nil {
		return nil, ErrStale
	}
	if !a.Controlled() {
		if env.Version != 1 || env.Admission != "" || len(env.Bindings) > 0 || string(env.References) != "[]" {
			return nil, ErrStale
		}
		call.Inputs = inputs
		return nil, a.ValidateInputs(inputs)
	}
	if env.Version != 2 || env.Admission == "" {
		return nil, ErrStale
	}
	stageFiles := a.Driver() == "nextflow" || a.Driver() == "snakemake" && a.FileOutputs()
	admit := a.Admit
	if reserved && stageFiles {
		admit = a.ReopenReserved
	}
	c, e := admit(sources, inputs, env.Bindings)
	if e != nil || c.Digest != env.Admission || !bytes.Equal(c.References, env.References) {
		return nil, ErrStale
	}
	if c.Slots == nil || a.CheckPlanLayout(call.PlanFiles, call.Engine) != nil {
		return nil, ErrConflict
	}
	call.Inputs, call.Reference = c.Inputs, c.Slots
	if stageFiles {
		files, err := runner.SelectFiles(a.Driver(), c.Files)
		if err != nil {
			return nil, ErrConflict
		}
		return files, nil
	}
	return nil, nil
}

// Recheck the persisted plan under the same site permissions as preflight.
// Never sign a new file into the Attempt just because the snapshot still matches.
func (x *Executor) matchPlan(p Plan, snap Snapshot, reserved bool) (*runner.Selection, bool) {
	a, call, sources := x.Workflow, x.planCall(), x.Sources
	var env snapshotInputs
	if snap.Digest != p.Digest || pack.Digest(snap.Payload) != snap.Digest || json.Unmarshal(snap.Payload, &env) != nil || env.PackLock != "" && env.PackLock != p.PackLock || !bytes.Equal(p.References, env.References) {
		return nil, false
	}
	if !slices.Equal(p.Argv, call.Argv) || a.Controlled() && !bytes.Equal(p.Bound, snap.Payload) || !a.Controlled() && p.Bound != nil {
		return nil, false
	}
	selected, err := env.replay(a, sources, &call, reserved)
	if err != nil {
		return nil, false
	}
	files := make(map[string][]byte, len(p.Inputs))
	for name, b := range p.Inputs {
		if strings.Contains(name, "/") {
			return nil, false
		}
		files["plan/"+name] = b
	}
	if a.CheckPlanFiles(call.PlanFiles, call.Inputs, call.Reference, call.Engine, files) != nil || !slices.Equal(a.Anchors(), p.Anchors) {
		return nil, false
	}
	var saved struct{ Selection struct{ Members any } }
	if json.Unmarshal(p.Samples, &saved) != nil {
		return nil, false
	}
	doc, err := a.PlanDocument(call.Inputs, env.References, saved.Selection.Members)
	if err != nil || !bytes.Equal(doc, p.Samples) {
		return nil, false
	}
	frozen, err := bundle.Plan(a.ResultContract(), doc)
	if err != nil {
		return nil, false
	}
	if a.Driver() == "snakemake" && a.FileOutputs() {
		return selected, p.TraceSHA == "" && slices.Equal(p.SnakeDirs, snakeDirs(frozen))
	}
	if a.Driver() != "nextflow" {
		return nil, p.TraceSHA == ""
	}
	want, err := x.tracePlan(frozen)
	return selected, err == nil && pack.Digest(want) == p.TraceSHA
}

// Pre-arm the declared result parents before even a very short job can
// publish its output. Do not give the engine a copy of the owner table.
func snakeDirs(plan bundle.OutputPlan) []string {
	var dirs []string
	for _, member := range plan.Members {
		dirs = append(dirs, path.Dir("results/"+member.Path))
	}
	slices.Sort(dirs)
	return slices.Compact(dirs)
}

// PlanSnapshot binds the hook input to the consumed revision. The caller
// supplies only the site's plan-file layout, admitted engine argv and reference
// slots. Both hooks run after committing validating and before committing planned.
func (s Service) PlanSnapshot(ctx context.Context, db Inputs, p Principal, id string, rev int64, ast *pack.AST, site hook.Site, call hook.Call) (out Plan, err error) {
	snap, e := db.SnapshotForRun(ctx, p, id)
	if e != nil {
		return out, e
	}
	return s.plan(ctx, snap, p, id, rev, ast, site, call, pack.InputSources{}, nil)
}
func (s Service) plan(ctx context.Context, snap Snapshot, p Principal, id string, rev int64, ast *pack.AST, site hook.Site, call hook.Call, sources pack.InputSources, save func(Plan, bundle.OutputPlan) error) (out Plan, err error) {
	// The same form can be shared by distinct Packs.
	if ast == nil || snap.Workflow != ast.ID() {
		return out, ErrStale
	}
	lockBytes := ast.Lock()
	var envelope snapshotInputs
	var lock struct {
		Contract string `json:"contract_sha256"`
	}
	if json.Unmarshal(lockBytes, &lock) != nil || lock.Contract != snap.Contract || pack.Digest(snap.Payload) != snap.Digest || json.Unmarshal(snap.Payload, &envelope) != nil || envelope.PackLock != ast.LockDigest() {
		return out, ErrStale
	}
	if e := s.Preflight(ctx, p, id, rev, "validating"); e != nil {
		return out, e
	}
	ctx, finish := context.WithTimeout(context.WithoutCancel(ctx), 5*time.Minute)
	defer finish()
	fail := func(e error) (Plan, error) {
		cleanup, cancel := context.WithTimeout(context.WithoutCancel(ctx), 5*time.Second)
		defer cancel()
		return out, errors.Join(e, s.Preflight(cleanup, p, id, rev+1, "failed"))
	}
	if _, e := envelope.replay(ast, sources, &call, false); e != nil {
		return fail(e)
	}
	if ast.Controlled() {
		out.Bound = snap.Payload
	}
	if _, _, ok := ast.Hook("validate"); ok {
		call.Verb = "validate"
		if _, e := site.Run(ctx, ast, call); e != nil {
			return fail(e)
		}
	}
	if ast.Driver() == "custom" && call.PlanFiles.SampleSheet == "" {
		return fail(ErrConflict)
	}
	result, e := site.Plan(ctx, ast, call)
	if e != nil {
		return fail(errors.Join(ErrConflict, e))
	}
	out.Argv, out.Anchors = call.Argv, ast.Anchors()
	out.Inputs = map[string][]byte{}
	for name, b := range result.Files {
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || strings.Contains(member, "/") {
			return fail(fs.ErrInvalid)
		}
		out.Inputs[member] = b
	}
	out.PackLock = ast.LockDigest()
	out.Digest = snap.Digest
	out.References = envelope.References
	out.Samples, e = ast.PlanDocument(call.Inputs, out.References, result.Object["members"])
	if e != nil {
		return fail(errors.Join(ErrConflict, e))
	}
	frozen, e := bundle.Plan(ast.ResultContract(), out.Samples)
	if e != nil {
		return fail(errors.Join(ErrConflict, e))
	}
	if ast.Driver() == "snakemake" && ast.FileOutputs() {
		out.SnakeDirs = snakeDirs(frozen)
	}
	if save != nil {
		if e = save(out, frozen); e != nil {
			return fail(e)
		}
	}
	return out, s.Preflight(ctx, p, id, rev+1, "planned")
}
