package run

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"maps"
	"os"
	"slices"
	"strings"
	"sync"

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
	Membership  []bundle.Membership
	Handoffs    []bundle.Handoff
	Tracks      []bundle.TrackInput
	Phase       string
	Proofs      bundle.Evidence
}

// ExpectedSources is shared by conformance and the live runner.
func ExpectedSources(plan bundle.OutputPlan, names []string) ([]pack.EvidenceSource, error) {
	members, err := plan.Select(names)
	if err != nil || len(members) == 0 {
		return nil, bundle.ErrInventory
	}
	var out []pack.EvidenceSource
	for _, m := range members {
		s := pack.EvidenceSource{Role: m.Role, Path: m.Path, ID: m.ID}
		switch m.Kind {
		case "sample":
			s.Sample, s.Token = m.Owner, m.Token
		case "experiment":
			s.Experiment = m.Owner
		}
		out = append(out, s)
	}
	return out, nil
}

var validatorDigest = sync.OnceValues(func() (string, error) {
	f, err := os.Open("/proc/self/exe")
	if err != nil {
		return "", err
	}
	defer func() { _ = f.Close() }()
	h := sha256.New()
	_, err = io.Copy(h, f)
	return fmt.Sprintf("%x", h.Sum(nil)), err
})

// AdmitValidator checks the operator's site pin. The executable is never
// selected by an input, a Pack, the engine or a Hook.
func AdmitValidator(a *pack.AST, site runner.Site) error {
	if a.Tables() {
		digest, err := validatorDigest()
		if err != nil || site.TableValidator == nil || *site.TableValidator != (runner.Validator{ID: bundle.TableValidator, Version: bundle.TableVersion, SHA256: digest}) {
			return errors.New("table validator not admitted")
		}
	} else if !a.Delivery() {
		return nil
	}
	return bundle.CheckContract(a.ResultContract())
}

// Observe binds both verbs to the same admitted files, independently of any
// fixture expectations. A declared Hook can reject but cannot replace a cell.
func Observe(ctx context.Context, a *pack.AST, site hook.Site, call hook.Call, plan bundle.OutputPlan, p Publication, control Volume) (o Observation, err error) {
	o.Phase = "extract"
	o.Extract, err = a.Extract(call.Sources)
	if err != nil {
		return o, err
	}
	for _, s := range call.Sources {
		r, _ := a.Rule(s.Role)
		f := a.Format(r.Profile)
		id := s.Sample
		if s.Experiment != "" {
			if s.Sample != "" || r.Scope != "experiment" {
				return o, fs.ErrInvalid
			}
			id = s.Experiment
		}
		target := bundle.PruneTarget{ID: s.ID, Role: s.Role, Path: "results/" + s.Path, File: bundle.File{Size: s.Size, SHA256: s.SHA}}
		o.Artifacts = append(o.Artifacts, bundle.Artifact{PruneTarget: target, Scope: bundle.Scope{Kind: r.Scope, ID: id}, Profile: r.Profile, Entity: f.Entity, Unit: f.Unit, Scaling: f.Scaling, Media: f.Media, Encoding: f.Encoding})
	}
	if a.FileOutputs() {
		validator, e := validatorDigest()
		if e != nil {
			return o, e
		}
		var analysis bundle.Analysis
		if a.Tables() {
			analysis, e = bundle.Analyze(call.Root, a.ResultContract(), o.Artifacts, plan)
			o.Metrics, o.Membership = analysis.Metrics, analysis.Membership
			o.Handoffs, o.Tracks = analysis.Handoffs, analysis.Tracks
			if e != nil {
				o.Phase = "qc"
				return o, e
			}
		}
		o.Proofs, e = analysis.Bind(p.Run, p.Attempt, call.Receipt, validator, plan, o.Artifacts)
		if e != nil {
			return o, e
		}
		// A real Attempt must see the same source receipt, checker and
		// members after a failed Hook or a restart. Fixtures have no DB.
		if control != nil || a.Tables() {
			raw, err := json.Marshal(o.Proofs)
			if err != nil {
				return o, err
			}
			if len(raw) > 16<<20 {
				return o, errors.New("proof set exceeds budget")
			}
			if control != nil {
				if err := writeOnce(control, "locks/"+p.Run+"/evidence-"+p.Attempt, []byte(pack.Digest(raw))); err != nil {
					return o, err
				}
			}
		}
		call.Plan, e = json.Marshal(plan)
		if e != nil {
			return o, e
		}
		call.Proofs, e = json.Marshal(o.Proofs.Proofs)
		if e != nil {
			return o, e
		}
	}
	if _, ok := a.Hook("extract"); ok {
		call.Verb = "extract"
		res, e := site.Run(ctx, a, call)
		if e != nil {
			return o, e
		}
		o.Extract = res.Object
	}
	if !a.Tables() {
		o.Metrics, err = bundle.Measure(call.Root, a.ResultContract(), o.Artifacts, plan)
	}
	if errors.Is(err, bundle.ErrInventory) {
		return o, err
	}
	o.Phase = "qc"
	if err != nil {
		return o, err
	}
	values := []any{}
	expected := map[[3]string]*bundle.Measurement{}
	for i, m := range o.Metrics {
		if len(m.Sources) > 1 || m.Status == "measured" && len(m.Sources) != 1 {
			return o, errors.New("ambiguous metric source")
		}
		if m.Status != "measured" {
			continue
		}
		expected[[3]string{m.Key, m.Sources[0], m.Scope.ID}] = &o.Metrics[i]
		v := map[string]any{"name": m.Key, "display_name": strings.ToUpper(m.Key[:1]) + m.Key[1:], "scope": m.Scope.Kind, "unit": m.Unit, "source_artifact_id": m.Sources[0], "value": m.Value}
		if m.Scope.ID != "" {
			v[m.Scope.Kind+"_id"] = m.Scope.ID
		}
		values = append(values, v)
	}
	o.QC = map[string]any{"metrics": values}
	if _, ok := a.Hook("qc"); ok {
		call.Verb = "qc"
		res, e := site.Run(ctx, a, call)
		if e != nil {
			return o, e
		}
		o.QC = res.Object
		for _, raw := range o.QC["metrics"].([]any) {
			v := raw.(map[string]any)
			id, _ := v[v["scope"].(string)+"_id"].(string)
			k := [3]string{v["name"].(string), v["source_artifact_id"].(string), id}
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
func (s Service) VerifyAndFreeze(ctx context.Context, disk Disk, driver *runner.Local, p Publication, v VerificationInput) (out Publication, err error) {
	if !runner.ID.MatchString(p.Run) {
		return p, fs.ErrInvalid
	}
	// Exclude work cleanup and other materializers while checking ownership
	// and writing the private frozen inventory. No SQL transaction spans I/O.
	lockFile, e := disk.Control.Lock("locks/"+p.Run+"/work.lock", false, true)
	if e != nil {
		return p, e
	}
	defer func() { _ = lockFile.Close() }()
	var r State
	e = s.Store.Edit(ctx, p.Run, nil, func(_ Tx, state State) error { r = state; return nil })
	if e != nil {
		return p, e
	}
	if r.Active != p.Attempt || r.Epoch != p.Epoch || r.Phase != "verifying" || r.Revision != p.Revision || !r.Attempt.Drained {
		return p, ErrConflict
	}
	// Leave all evidence in place on failure, including any unlisted files
	// left by an interrupted writer. Only an explicit retry may re-enter.
	phase := "extract"
	defer func() {
		if err != nil {
			out.Digest = ""
			err = errors.Join(err, s.Verification(ctx, r.Attempt.Intent, p.Revision, phase))
		}
	}()
	if e := AdmitValidator(v.Pack, driver.Site); e != nil {
		return p, e
	}
	resultContract := v.Pack.ResultContract()
	plan, e := bundle.Plan(resultContract, v.Samples)
	if e != nil {
		return p, e
	}
	var report runner.TraceReport
	if r.Attempt.Intent.Engine == "nextflow" {
		phase = "trace"
		if len(v.Outputs) > 0 || len(plan.Tasks) == 0 {
			return p, fs.ErrInvalid
		}
		report, e = driver.Trace(r.Attempt.Intent)
		if e != nil || report.Session != r.Attempt.ResumeSession || report.Source != v.Pack.GitSource() {
			return p, runner.ErrUnknown
		}
		files := report.Sources()
		sources, err := ExpectedSources(plan, slices.Collect(maps.Keys(files)))
		if err != nil {
			return p, err
		}
		for _, s := range sources {
			t := files[s.Path]
			if t.Evidence.Role != s.Role {
				return p, fs.ErrInvalid
			}
			t.Evidence = s
			v.Outputs = append(v.Outputs, t)
		}
	} else if v.Pack.FileOutputs() {
		names, err := driver.OutputNames(r.Attempt.Intent)
		if err != nil {
			return p, err
		}
		sources, err := ExpectedSources(plan, names)
		if err != nil {
			return p, err
		}
		var outputs []runner.TraceOutput
		for _, s := range sources {
			outputs = append(outputs, runner.TraceOutput{Evidence: s})
		}
		if len(v.Outputs) != 0 && !slices.Equal(outputs, v.Outputs) {
			return p, fs.ErrInvalid
		}
		v.Outputs = outputs
	}
	call, e := driver.Evidence(r.Attempt.Intent, v.Pack, v.Outputs, v.Anchors, p.ID)
	if e != nil {
		return p, e
	}
	defer func() { _ = call.Root.Close() }()
	// Use the same admitted bytes for the receipt, inventory and handoff.
	sources := map[string]bundle.Source{}
	add := func(name string, data []byte) pack.FileDigest {
		size, sha := int64(len(data)), pack.Digest(data)
		sources[name] = bundle.Source{Content: bytes.NewReader(data), Expected: bundle.File{Size: size, SHA256: sha}}
		return pack.FileDigest{Size: size, SHA: sha}
	}
	docs := map[string]pack.FileDigest{}
	docs["result-contract.json"] = add("result-contract.json", resultContract)
	lockBytes := v.Pack.Lock()
	lockSHA := v.Pack.LockDigest()
	var traced bundle.TraceLock
	if r.Attempt.Intent.Engine == "nextflow" || v.Pack.Tables() {
		if r.Attempt.Intent.Engine == "custom" {
			report.Receipt = call.Receipt
		}
		traced = traceLock(p.ID, v.Pack, plan, r.Attempt, driver.Site, call.Sources, report)
		traced.Pack, traced.Dictionary = lockSHA, docs["result-contract.json"].SHA
		call.Receipt = traced.Receipt()
	}
	phase = "extract"
	obs, e := Observe(ctx, v.Pack, v.Hooks, call, plan, p, disk.Control)
	if e != nil {
		phase = obs.Phase
		return p, e
	}
	phase = "freeze"
	ids := map[string]bool{}
	for _, proof := range call.Sources {
		ids[proof.ID] = true
	}
	catalog := map[string]any{"artifacts": obs.Artifacts}
	if v.Pack.Tables() {
		catalog["matrix_membership"] = obs.Membership
	}
	for name, doc := range map[string]any{
		"artifacts.json": catalog,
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
	if json.Unmarshal(lockBytes, &lock) != nil || lock.Contract != r.Contract || lock.Dictionary != docs["result-contract.json"].SHA {
		return p, fs.ErrInvalid
	}
	h := pack.BundleHandoff{Kind: "BundleHandoff", Version: "1.0", Run: p.Run, Attempt: p.Attempt, Generation: p.ID, Pack: pack.HandoffPack{ID: v.Pack.ID(), Version: v.Pack.Version(), Tier: v.Tier, Contract: lock.Contract, Lock: lockSHA}, Reference: v.Reference, Documents: docs, Handoffs: v.Handoffs}
	if v.Pack.Delivery() {
		if len(v.Handoffs) != 0 {
			return p, bundle.ErrInventory
		}
		for _, profile := range obs.Handoffs {
			h.Handoffs = append(h.Handoffs, pack.Profile(profile))
		}
	}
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
	handoff := add("bundle.json", raw)
	tracks := json.RawMessage("[]")
	if len(obs.Tracks) > 0 {
		if disk.PrepareTracks == nil {
			return p, bundle.ErrInventory
		}
		var parts map[string]bundle.Source
		tracks, parts, e = disk.PrepareTracks(ctx, p.ID, obs.Tracks, call.Root.Read)
		if e != nil {
			return p, e
		}
		maps.Copy(sources, parts)
	}
	if v.Pack.Delivery() && v.Pack.Tables() {
		traced.Delivery = traced.DeliveryDigest(handoff.SHA, tracks)
	}
	i := r.Attempt.Intent
	if i.Engine == "nextflow" || v.Pack.Tables() {
		traced.Evidence = obs.Proofs
		if v.Pack.Tables() {
			if _, script, ok := v.Pack.HookScript("qc"); ok {
				traced.QCResult = traced.HookResult(pack.Digest(script), docs["qc.json"].SHA)
			}
		}
		raw, e = json.Marshal(traced)
	} else {
		execution := map[string]any{"schema_version": 1, "run_id": p.Run, "attempt_id": p.Attempt, "generation": p.ID, "result_contract_sha256": lock.Dictionary, "execution": map[string]any{"engine_kind": i.Engine, "engine_version": i.Version, "engine_session_id": r.Attempt.ResumeSession, "executor_mode": i.Mode, "engine_executor": "local", "site_id": i.Endpoint, "site_profile_sha256": i.Profile, "isolation_level": r.Attempt.Isolation, "cleanup_scope": "local_controller", "cleanup_state": r.Attempt.Cleanup, "jobs_inventory_complete": true, "external_jobs": []any{}, "cache": map[string]any{"envelope_sha256": i.Envelope, "resumed_from_attempt_id": i.Parent}}}
		if v.Pack.FileOutputs() {
			execution["evidence"] = obs.Proofs
		}
		raw, e = json.Marshal(execution)
	}
	if e != nil {
		return p, e
	}
	add("lock.json", raw)
	return disk.freeze(p, sources, tracks, obs.Artifacts)
}

// This is the only conversion from private task facts to portable evidence.
func traceLock(generation string, ast *pack.AST, plan bundle.OutputPlan, a Attempt, site runner.Site, sources []pack.EvidenceSource, report runner.TraceReport) bundle.TraceLock {
	i := a.Intent
	l := bundle.TraceLock{Version: 2, Run: i.Run, Attempt: i.Attempt, Generation: generation}
	l.Trace.Drain = report.Receipt
	e := &l.Execution
	e.Engine, e.Version, e.Session = i.Engine, i.Version, pack.Digest([]byte(report.Session))
	e.Mode, e.Executor, e.Site, e.Profile = i.Mode, "local", i.Endpoint, i.Profile
	e.Isolation, e.Scope, e.Cleanup, e.Complete, e.Jobs = a.Isolation, "local_controller", a.Cleanup, a.Drained, []string{}
	e.Cache.Envelope, e.Cache.Parent, e.Cache.Trace, e.Cache.Keys = i.Envelope, i.Parent, report.ParentSHA, []string{}
	l.Trace.SHA, l.Trace.Index, l.Trace.Runtime = report.SHA, report.Index, site.Runtime
	if ast.Tables() {
		l.Version = 3
		if ast.Delivery() {
			l.Version = 4
		}
		l.Validator, _ = json.Marshal(site.TableValidator.SHA256)
		if i.Engine == "custom" {
			e.Session = ""
			return l
		}
	}
	if i.Engine == "nextflow" && report.Index == "" {
		l.Trace.IndexSource = "trace"
	}
	if src := report.Source; src.Commit != "" {
		l.Version = 5
		e.Source = &bundle.SourceIdentity{Commit: src.Commit, Entry: src.EntrySHA256}
	}
	if len(plan.InternalImages) > 0 {
		l.Version = 7
	} else if plan.Processes != nil {
		l.Version = 6
	}
	for _, name := range slices.Sorted(maps.Keys(site.TaskImages)) {
		l.Trace.Images = append(l.Trace.Images, bundle.ProcessImage{Process: name, Image: site.TaskImages[name].SHA256})
	}
	ids := map[string]string{}
	for _, s := range sources {
		ids[s.Path] = s.ID
	}
	project := func(t runner.TaskEvidence) (bundle.Task, map[string]bundle.File) {
		// Apply the same projection to this attempt and its reused parent
		// rows before computing either task-source or reuse digests.
		if l.Version == 7 && plan.Processes[t.Process] != "output" {
			t.Tag = "-"
		}
		files := map[string]bundle.File{}
		for name, f := range t.Files {
			files[ids[name]] = bundle.File{SHA256: f.SHA, Size: f.Size}
		}
		keys := slices.Sorted(maps.Keys(files))
		if keys == nil {
			keys = []string{}
		}
		return bundle.Task{ProcessImage: bundle.ProcessImage{Process: t.Process, Image: t.Image}, ID: t.ID, Tag: t.Tag, Hash: t.Hash, Status: t.Status, Attempt: t.Attempt, Exit: &t.Exit, Origin: t.Origin, Sources: keys}, files
	}
	for _, row := range report.Tasks {
		t, _ := project(row)
		t.Source = l.TaskSource(t)
		l.Trace.Tasks = append(l.Trace.Tasks, t)
	}
	for _, old := range report.Reused {
		e.Cache.Keys = append(e.Cache.Keys, l.ReuseKey(project(old)))
	}
	return l
}
