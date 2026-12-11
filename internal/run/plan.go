package run

import (
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

type Plan struct {
	Inputs  map[string][]byte
	Anchors []string
	Digest  string
}

// PlanSnapshot binds the hook input to the consumed revision. The caller
// supplies only the site's plan-file layout, admitted engine argv and reference
// slots. Both hooks run after committing validating and before committing planned.
func (s Service) PlanSnapshot(ctx context.Context, db Inputs, p Principal, id string, rev int64, ast *pack.AST, site hook.Site, call hook.Call) (out Plan, err error) {
	snap, e := db.SnapshotForRun(ctx, p, id)
	if e != nil {
		return out, e
	}
	var envelope struct {
		Inputs json.RawMessage `json:"inputs"`
	}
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
	fail := func(e error) (Plan, error) { return out, errors.Join(e, s.Preflight(ctx, p, id, rev+1, "failed")) }
	call.Verb = "validate"
	if _, e = site.Run(ctx, ast, call); e != nil {
		return fail(e)
	}
	call.Verb = "plan"
	result, e := site.Run(ctx, ast, call)
	if e != nil {
		return fail(e)
	}
	out.Inputs = map[string][]byte{}
	for name, b := range result.Files {
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || strings.Contains(member, "/") {
			return fail(fs.ErrInvalid)
		}
		out.Inputs[member] = b
	}
	for _, name := range result.Object["expected_outputs"].([]any) {
		out.Anchors = append(out.Anchors, name.(string))
	}
	out.Digest = snap.Digest
	return out, s.Preflight(ctx, p, id, rev+1, "planned")
}
