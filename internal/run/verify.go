package run

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io"
	"io/fs"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// VerificationInput carries the site's admitted Pack, validated plan anchors,
// sample identities and generation-specific handoff profiles.
type VerificationInput struct {
	Pack      *pack.AST
	Hooks     hook.Site
	Outputs   []runner.TraceOutput
	Anchors   []string
	Samples   json.RawMessage
	Tier      string
	Reference map[string]any
	Handoffs  []pack.Profile
}

// VerifyAndFreeze runs both scientific hooks over an attempt-private view.
// Retrying verification keeps the same attempt, even after a hook failure.
func (s Service) VerifyAndFreeze(ctx context.Context, disk Disk, driver *runner.Local, p Publication, v VerificationInput) (Publication, error) {
	var r State
	e := s.Store.Edit(ctx, p.Run, nil, func(_ Tx, state State) error { r = state; return nil })
	if e != nil {
		return p, e
	}
	if r.Active != p.Attempt || r.Epoch != p.Epoch || r.Phase != "verifying" || r.Revision != p.Revision || !r.Attempt.Drained {
		return p, ErrConflict
	}
	fail := func(phase string, e error) (Publication, error) {
		return p, errors.Join(e, s.Verification(ctx, r.Attempt.Intent, p.Revision, phase))
	}
	call, e := driver.Evidence(r.Attempt.Intent, v.Pack, v.Outputs, v.Anchors)
	if e != nil {
		return fail("extract", e)
	}
	defer func() { _ = call.Root.Close() }()
	call.Verb = "extract"
	result, e := v.Hooks.Run(ctx, v.Pack, call)
	if e != nil {
		return fail("extract", e)
	}
	if len(result.Object["artifacts"].([]any)) != len(call.Sources) {
		return fail("extract", errors.New("incomplete artifact inventory"))
	}
	call.Verb = "qc"
	qc, e := v.Hooks.Run(ctx, v.Pack, call)
	if e != nil {
		return fail("qc", e)
	}
	sources := map[string]bundle.Source{}
	add := func(name string, data []byte) pack.FileDigest {
		size, sha := int64(len(data)), pack.Digest(data)
		sources[name] = bundle.Source{Content: bytes.NewReader(data), Expected: bundle.File{Size: size, SHA256: sha}}
		return pack.FileDigest{Size: size, SHA: sha}
	}
	docs := map[string]pack.FileDigest{}
	ids := map[string]bool{}
	var artifacts []map[string]any
	var opened []io.Closer
	defer func() {
		for _, f := range opened {
			_ = f.Close()
		}
	}()
	for _, proof := range call.Sources {
		name := "data/" + proof.Path
		f, e := call.Root.Read(proof.Path)
		if e != nil {
			return fail("extract", e)
		}
		opened = append(opened, f)
		sources[name] = bundle.Source{Content: f, Expected: bundle.File{Size: proof.Size, SHA256: proof.SHA}}
		ids[proof.ID] = true
		rule, _ := v.Pack.Rule(proof.Role)
		format := v.Pack.Format(rule.Profile)
		artifacts = append(artifacts, map[string]any{"entity_level": format.Entity, "unit": format.Unit, "scaling": format.Scaling, "format_profile": rule.Profile, "id": proof.ID, "role": proof.Role, "path": name, "size_bytes": proof.Size, "sha256": proof.SHA, "sample_id": proof.Sample, "experiment_id": proof.Experiment})
	}
	raw, e := json.Marshal(map[string]any{"artifacts": artifacts})
	if e != nil {
		return p, e
	}
	docs["artifacts.json"] = add("artifacts.json", raw)
	for _, m := range qc.Object["metrics"].([]any) {
		metric := m.(map[string]any)
		parts := []string{metric["name"].(string)}
		for _, scope := range []string{"sample_id", "experiment_id"} {
			if id, ok := metric[scope].(string); ok {
				parts = append(parts, id)
			}
		}
		metric["id"] = strings.Join(parts, "/")
	}
	raw, e = json.Marshal(qc.Object)
	if e != nil {
		return p, e
	}
	docs["qc.json"] = add("qc.json", raw)
	if _, e = pack.JSON(v.Samples); e != nil {
		return p, e
	}
	docs["samples.json"] = add("samples.json", v.Samples)
	var lock struct {
		Contract   string `json:"contract_sha256"`
		Dictionary string `json:"result_contract_sha256"`
	}
	if json.Unmarshal(v.Pack.Lock(), &lock) != nil || lock.Contract != r.Contract || lock.Dictionary != pack.Digest(v.Pack.ResultContract()) {
		return p, fs.ErrInvalid
	}
	docs["result-contract.json"] = add("result-contract.json", v.Pack.ResultContract())
	h := pack.BundleHandoff{Kind: "BundleHandoff", Version: "1.0", Run: p.Run, Attempt: p.Attempt, Generation: p.ID, Pack: pack.HandoffPack{ID: v.Pack.ID(), Version: v.Pack.Version(), Tier: v.Tier, Contract: lock.Contract, Lock: pack.Digest(v.Pack.Lock())}, Reference: v.Reference, Documents: docs, Handoffs: v.Handoffs}
	if h.Handoffs == nil {
		h.Handoffs = []pack.Profile{}
	}
	raw, e = json.Marshal(h)
	if e != nil {
		return p, e
	}
	if _, e = pack.ParseHandoff(raw, ids); e != nil {
		return p, e
	}
	add("bundle.json", raw)
	i := r.Attempt.Intent
	raw, e = json.Marshal(map[string]any{"schema_version": 1, "run_id": p.Run, "attempt_id": p.Attempt, "generation": p.ID, "execution": map[string]any{"engine_kind": i.Engine, "engine_version": i.Version, "engine_session_id": r.Attempt.ResumeSession, "executor_mode": i.Mode, "engine_executor": "local", "site_id": i.Endpoint, "site_profile_sha256": i.Profile, "isolation_level": r.Attempt.Isolation, "cleanup_scope": "local_controller", "cleanup_state": r.Attempt.Cleanup, "jobs_inventory_complete": true, "external_jobs": []any{}, "cache": map[string]any{"envelope_sha256": i.Envelope, "resumed_from_attempt_id": i.Parent}}})
	if e != nil {
		return p, e
	}
	add("lock.json", raw)
	return disk.Freeze(p, sources)
}
