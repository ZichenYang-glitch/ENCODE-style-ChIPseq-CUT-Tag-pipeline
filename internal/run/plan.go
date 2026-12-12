package run

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

type Plan struct {
	PackLock   string
	Inputs     map[string][]byte
	Anchors    []string
	Digest     string
	Samples    json.RawMessage
	References json.RawMessage
}

type snapshotInputs struct {
	Inputs     json.RawMessage `json:"inputs"`
	References json.RawMessage `json:"references"`
}

// Recheck the persisted plan under the same site permissions as preflight.
// Never sign a new file into the Attempt just because the snapshot still matches.
func (p Plan) matches(a *pack.AST, snap Snapshot, call hook.Call) bool {
	var env snapshotInputs
	if snap.Digest != p.Digest || pack.Digest(snap.Payload) != snap.Digest || json.Unmarshal(snap.Payload, &env) != nil || !bytes.Equal(p.References, env.References) {
		return false
	}
	inputs, err := pack.JSON(env.Inputs)
	if err != nil {
		return false
	}
	files := make(map[string][]byte, len(p.Inputs))
	for name, b := range p.Inputs {
		if strings.Contains(name, "/") {
			return false
		}
		files["plan/"+name] = b
	}
	if a.CheckPlanFiles(call.PlanFiles, inputs, call.Reference, call.Engine, files) != nil || !a.AllAnchors(len(p.Anchors)) {
		return false
	}
	seen := map[string]bool{}
	for _, name := range p.Anchors {
		if seen[name] || !a.Anchored(name) {
			return false
		}
		seen[name] = true
	}
	doc, err := a.SampleDocument(inputs)
	return err == nil && bytes.Equal(doc, p.Samples)
}

// PlanSnapshot binds the hook input to the consumed revision. The caller
// supplies only the site's plan-file layout, admitted engine argv and reference
// slots. Both hooks run after committing validating and before committing planned.
func (s Service) PlanSnapshot(ctx context.Context, db Inputs, p Principal, id string, rev int64, ast *pack.AST, site hook.Site, call hook.Call) (out Plan, err error) {
	return s.plan(ctx, db, p, id, rev, ast, site, call, nil)
}
func (s Service) plan(ctx context.Context, db Inputs, p Principal, id string, rev int64, ast *pack.AST, site hook.Site, call hook.Call, save func(Plan) error) (out Plan, err error) {
	snap, e := db.SnapshotForRun(ctx, p, id)
	if e != nil {
		return out, e
	}
	var envelope snapshotInputs
	var lock struct {
		Contract string `json:"contract_sha256"`
	}
	if ast == nil || json.Unmarshal(ast.Lock(), &lock) != nil || lock.Contract != snap.Contract || pack.Digest(snap.Payload) != snap.Digest || json.Unmarshal(snap.Payload, &envelope) != nil {
		return out, ErrStale
	}
	call.Inputs, e = pack.JSON(envelope.Inputs)
	if e != nil {
		return out, e
	}
	if e = s.Preflight(ctx, p, id, rev, "validating"); e != nil {
		return out, e
	}
	ctx, finish := context.WithTimeout(context.WithoutCancel(ctx), 5*time.Minute)
	defer finish()
	fail := func(e error) (Plan, error) {
		cleanup, cancel := context.WithTimeout(context.WithoutCancel(ctx), 5*time.Second)
		defer cancel()
		return out, errors.Join(e, s.Preflight(cleanup, p, id, rev+1, "failed"))
	}
	if e = ast.ValidateInputs(call.Inputs); e != nil {
		return fail(e)
	}
	if _, _, ok := ast.Hook("validate"); ok {
		call.Verb = "validate"
		if _, e = site.Run(ctx, ast, call); e != nil {
			return fail(e)
		}
	}
	var files map[string][]byte
	if _, _, ok := ast.Hook("plan"); ok {
		call.Verb = "plan"
		result, err := site.Run(ctx, ast, call)
		if err != nil {
			return fail(err)
		}
		files = result.Files
		for _, name := range result.Object["expected_outputs"].([]any) {
			out.Anchors = append(out.Anchors, name.(string))
		}
	} else {
		files, out.Anchors, e = ast.RenderPlan(call.PlanFiles, call.Inputs, call.Reference, call.Engine)
		if e != nil {
			return fail(e)
		}
	}
	out.Inputs = map[string][]byte{}
	for name, b := range files {
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || strings.Contains(member, "/") {
			return fail(fs.ErrInvalid)
		}
		out.Inputs[member] = b
	}
	out.PackLock = pack.Digest(ast.Lock())
	out.Digest = snap.Digest
	out.References = envelope.References
	out.Samples, e = ast.SampleDocument(call.Inputs)
	if e != nil {
		return fail(e)
	}
	if _, e = bundle.Plan(ast.ResultContract(), out.Samples); e != nil {
		return fail(e)
	}
	if save != nil {
		if e = save(out); e != nil {
			return fail(e)
		}
	}
	return out, s.Preflight(ctx, p, id, rev+1, "planned")
}
