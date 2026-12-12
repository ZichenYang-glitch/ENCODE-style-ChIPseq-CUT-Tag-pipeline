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

type Observation struct {
	Extract, QC map[string]any
	Artifacts   []bundle.Artifact
	Metrics     []bundle.Measurement
	Phase       string
}

// Observe binds both verbs to the same admitted files, independently of any
// fixture expectations. A declared Hook can reject but cannot replace a cell.
func Observe(ctx context.Context, a *pack.AST, site hook.Site, call hook.Call, samples []string) (o Observation, err error) {
	o.Phase = "extract"
	o.Extract, err = a.Extract(call.Sources)
	if err != nil {
		return o, err
	}
	if _, _, ok := a.Hook("extract"); ok {
		call.Verb = "extract"
		res, e := site.Run(ctx, a, call)
		if e != nil {
			return o, e
		}
		o.Extract = res.Object
	}
	for _, s := range call.Sources {
		r, _ := a.Rule(s.Role)
		f := a.Format(r.Profile)
		if s.Experiment != "" {
			return o, fs.ErrInvalid
		}
		target := bundle.PruneTarget{ID: s.ID, Role: s.Role, Path: "results/" + s.Path, File: bundle.File{Size: s.Size, SHA256: s.SHA}}
		o.Artifacts = append(o.Artifacts, bundle.Artifact{PruneTarget: target, Scope: bundle.Scope{Kind: r.Scope, ID: s.Sample}, Profile: r.Profile, Entity: f.Entity, Unit: f.Unit, Scaling: f.Scaling, Media: f.Media, Encoding: f.Encoding})
	}
	o.Metrics, err = bundle.Measure(call.Root, a.ResultContract(), o.Artifacts, samples)
	if errors.Is(err, bundle.ErrInventory) {
		return o, err
	}
	o.Phase = "qc"
	if err != nil {
		return o, err
	}
	values := []any{}
	expected := map[[2]string]*bundle.Measurement{}
	for i, m := range o.Metrics {
		if m.Status != "measured" {
			continue
		}
		expected[[2]string{m.Key, m.Sources[0]}] = &o.Metrics[i]
		v := map[string]any{"name": m.Key, "display_name": strings.ToUpper(m.Key[:1]) + m.Key[1:], "scope": m.Scope.Kind, "unit": m.Unit, "source_artifact_id": m.Sources[0], "value": m.Value}
		if m.Scope.ID != "" {
			v["sample_id"] = m.Scope.ID
		}
		values = append(values, v)
	}
	o.QC = map[string]any{"metrics": values}
	if _, _, ok := a.Hook("qc"); ok {
		call.Verb = "qc"
		res, e := site.Run(ctx, a, call)
		if e != nil {
			return o, e
		}
		o.QC = res.Object
		for _, raw := range o.QC["metrics"].([]any) {
			v := raw.(map[string]any)
			k := [2]string{v["name"].(string), v["source_artifact_id"].(string)}
			m := expected[k]
			if m == nil || v["value"] != m.Value {
				return o, errors.New("metric differs from source")
			}
			if flag, ok := v["flag"].(string); ok {
				m.Flag = flag
			}
			delete(expected, k)
		}
		if len(expected) > 0 {
			return o, errors.New("incomplete QC result")
		}
	}
	return o, nil
}

// VerifyAndFreeze verifies the attempt-private view before arbitration.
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
	var samples struct{ Samples []string }
	if json.Unmarshal(v.Samples, &samples) != nil {
		return fail("extract", fs.ErrInvalid)
	}
	obs, e := Observe(ctx, v.Pack, v.Hooks, call, samples.Samples)
	if e != nil {
		return fail(obs.Phase, e)
	}
	sources := map[string]bundle.Source{}
	add := func(name string, data []byte) pack.FileDigest {
		size, sha := int64(len(data)), pack.Digest(data)
		sources[name] = bundle.Source{Content: bytes.NewReader(data), Expected: bundle.File{Size: size, SHA256: sha}}
		return pack.FileDigest{Size: size, SHA: sha}
	}
	docs := map[string]pack.FileDigest{}
	ids := map[string]bool{}
	var opened []io.Closer
	defer func() {
		for _, f := range opened {
			_ = f.Close()
		}
	}()
	for i, proof := range call.Sources {
		name := obs.Artifacts[i].Path
		f, e := call.Root.Read(proof.Path)
		if e != nil {
			return fail("extract", e)
		}
		opened = append(opened, f)
		sources[name] = bundle.Source{Content: f, Expected: bundle.File{Size: proof.Size, SHA256: proof.SHA}}
		ids[proof.ID] = true
	}
	for name, doc := range map[string]any{
		"artifacts.json": map[string]any{"artifacts": obs.Artifacts},
		"qc.json":        map[string]any{"kind": "QC", "schema_version": "1.0", "metrics": obs.Metrics},
	} {
		raw, e := json.Marshal(doc)
		if e != nil {
			return p, e
		}
		docs[name] = add(name, raw)
	}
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
	raw, e := json.Marshal(h)
	if e != nil {
		return p, e
	}
	if _, e = pack.ParseHandoff(raw, ids); e != nil {
		return p, e
	}
	add("bundle.json", raw)
	i := r.Attempt.Intent
	raw, e = json.Marshal(map[string]any{"schema_version": 1, "run_id": p.Run, "attempt_id": p.Attempt, "generation": p.ID, "result_contract_sha256": lock.Dictionary, "execution": map[string]any{"engine_kind": i.Engine, "engine_version": i.Version, "engine_session_id": r.Attempt.ResumeSession, "executor_mode": i.Mode, "engine_executor": "local", "site_id": i.Endpoint, "site_profile_sha256": i.Profile, "isolation_level": r.Attempt.Isolation, "cleanup_scope": "local_controller", "cleanup_state": r.Attempt.Cleanup, "jobs_inventory_complete": true, "external_jobs": []any{}, "cache": map[string]any{"envelope_sha256": i.Envelope, "resumed_from_attempt_id": i.Parent}}})
	if e != nil {
		return p, e
	}
	add("lock.json", raw)
	return disk.Freeze(p, sources, json.RawMessage("[]"))
}
