package main

import (
	"encoding/json"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const processInventory = "{COUNT: output, JOIN: output, INACTIVE: output, PREP: auxiliary, UNUSED: auxiliary, VERIFY: image_only}"

func TestNextflowProcessInventory(t *testing.T) {
	bin := buildService(t)
	s, inputs, _, src := gitService(t, bin, "inventory")
	defer s.stop()
	id, st := startTrace(t, s, inputs, "inventory", "", "succeeded")
	attempt := st["last_attempt_id"].(string)
	path := "runs/" + id
	gen := filepath.Join(s.volumes[safefs.Bundle], path, "generations", st["current_generation_id"].(string))
	var l bundle.TraceLock
	raw := readFixture(t, gen, "lock.json")
	requireOK(t, json.Unmarshal([]byte(raw), &l))
	if l.Version != 6 || l.Execution.Source == nil || l.Execution.Source.Commit != src.Commit || strings.Contains(raw, ".sif") ||
		len(l.Trace.Images) != 6 || len(l.Trace.Tasks) != 4 || len(l.Evidence.Proofs) != 3 {
		t.Fatal("unexpected source, process, task or file inventory")
	}
	var frozen bundle.OutputPlan
	requireOK(t, json.Unmarshal(l.Evidence.Frozen, &frozen))
	inventory, err := json.Marshal(pack.ProcessInventory{
		"COUNT": "output", "INACTIVE": "output", "JOIN": "output",
		"PREP": "auxiliary", "UNUSED": "auxiliary", "VERIFY": "image_only",
	})
	requireOK(t, err)
	if frozen.ProcessesSHA != pack.Digest(inventory) {
		t.Fatal("process modes not bound by the frozen plan")
	}
	count, join := pack.Digest([]byte("COUNT")), pack.Digest([]byte("JOIN"))
	want := map[string]string{"COUNT": count, "PREP": count, "INACTIVE": count, "JOIN": join, "UNUSED": join, "VERIFY": count}
	for _, ref := range l.Trace.Images {
		if ref.Image != want[ref.Process] {
			t.Fatal("image mapping", ref.Process)
		}
		delete(want, ref.Process)
	}
	owners := map[string]string{"COUNT/s000001": "item.s000001", "COUNT/s000002": "item.s000002", "PREP/-": "", "JOIN/-": "counts"}
	for _, row := range l.Trace.Tasks {
		key := row.Process + "/" + row.Tag
		file, ok := owners[key]
		if !ok || row.Sources == nil || strings.Join(row.Sources, ",") != file || row.Origin != attempt || row.Status != "COMPLETED" {
			t.Fatal("task ownership", key)
		}
		delete(owners, key)
		t.Logf("%s %s source IDs %v", key, row.Status, row.Sources)
	}
	if len(want)+len(owners) != 0 || readFixture(t, gen, "results/counts.tsv") != "fragments\n17\n" {
		t.Fatal("incomplete inventory")
	}
	checkTraceCopy(t, bin, gen, nil)
	checkInventoryCopies(t, bin, gen, raw)

	history := func() string {
		t.Helper()
		result := s.request("GET", path+"/task-evidence?attempt_id="+attempt, nil, false, 200)
		items := result["items"].([]any)
		if result["complete"] != true || len(items) != 4 {
			t.Fatal("incomplete task history")
		}
		seen := false
		for _, item := range items {
			task := item.(record)
			if task["process"] == "PREP" {
				seen = true
				if task["sample_id"] != nil || task["sample_attribution"] != "UNASSIGNED" || task["image_sha256"] != count || task["produced_by_attempt_id"] != attempt {
					t.Fatal("wrong auxiliary task attribution")
				}
			}
		}
		if !seen {
			t.Fatal("auxiliary omitted")
		}
		b, err := json.Marshal(items)
		requireOK(t, err)
		return string(b)
	}
	before := history()
	s.stop()
	ex := filepath.Join(s.volumes[safefs.Database], "locks", id, "executions", attempt)
	var report runner.TraceReport
	original := readFixture(t, ex, "tasks.json")
	requireOK(t, json.Unmarshal([]byte(original), &report))
	for i, row := range report.Tasks {
		if row.Process == "PREP" {
			report.Tasks[i].Files = report.Tasks[0].Files
		}
	}
	resealTasks(t, ex, report)
	s.restart()
	unavailableTasks(t, s, id)
	s.stop()
	writeFixture(t, ex, "tasks.json", original)

	// The same site admits a newer Pack which uses PREP for a disabled
	// output. The old row still belongs to the original auxiliary process.
	var cfg deployment
	requireOK(t, loadConfig(s.cfg, &cfg))
	decl := strings.NewReplacer("PREP: auxiliary", "PREP: output", "INACTIVE: output", "INACTIVE: auxiliary", "process: INACTIVE", "process: PREP").Replace(readFixture(t, cfg.PackDir, "workflow.yaml"))
	writeFixture(t, cfg.PackDir, "workflow.yaml", decl)
	cfg.PackLockSHA256 = pack.Digest(lockInputPack(t, cfg.PackDir).Lock())
	writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), cfg)
	requireOK(t, os.Rename(filepath.Join(s.volumes[safefs.Work], path, "cache"), filepath.Join(s.volumes[safefs.Work], "retired")))
	s.restart()
	if history() != before {
		t.Fatal("Pack upgrade changed the original Attempt")
	}
}

func checkInventoryCopies(t *testing.T, bin, gen, raw string) {
	t.Helper()
	for _, change := range []string{
		"missing-image", "missing-image-only", "extra-image", "duplicate-image", "wrong-image", "wrong-task-image",
		"unadmitted", "disabled-output", "aux-claims-file", "nil-sources", "bad-tag", "duplicate-aux",
		"image-only", "image-only-tag", "orphan", "downgrade", "wrong-generation",
	} {
		t.Run(change, func(t *testing.T) {
			checkTraceCopy(t, bin, gen, func(dir string) {
				var v bundle.TraceLock
				requireOK(t, json.Unmarshal([]byte(raw), &v))
				tr := &v.Trace
				aux := &tr.Tasks[slices.IndexFunc(tr.Tasks, func(row bundle.Task) bool { return row.Process == "PREP" })]
				other := pack.Digest([]byte("JOIN"))
				switch change {
				case "missing-image":
					tr.Images = slices.Delete(tr.Images, 4, 5) // UNUSED
				case "missing-image-only":
					tr.Images = tr.Images[:5] // VERIFY
				case "extra-image":
					tr.Images = append(tr.Images, bundle.ProcessImage{Process: "OTHER", Image: other})
				case "duplicate-image":
					tr.Images[4] = tr.Images[0]
				case "wrong-image":
					tr.Images[3].Image = other // PREP
				case "wrong-task-image":
					aux.Image = other
				case "unadmitted":
					aux.Process = "OTHER"
				case "disabled-output":
					aux.Process = "INACTIVE"
				case "aux-claims-file":
					aux.Sources = tr.Tasks[0].Sources
				case "nil-sources":
					aux.Sources = nil
				case "bad-tag":
					aux.Tag = "s000001"
				case "duplicate-aux":
					dup := *aux
					dup.ID, dup.Hash = "100", strings.Repeat("e", 32)
					tr.Tasks = append(tr.Tasks, dup)
				case "image-only", "image-only-tag":
					// VERIFY shares PREP's admitted image, but no task rights.
					extra := *aux
					extra.Process, extra.ID, extra.Hash = "VERIFY", "100", strings.Repeat("e", 32)
					if change == "image-only-tag" {
						extra.Tag = "s000001"
					}
					tr.Tasks = append(tr.Tasks, extra)
				case "orphan":
					tr.Tasks = tr.Tasks[:3] // no JOIN, counts.tsv still present
				case "downgrade":
					v.Version = 5
				case "wrong-generation":
					v.Generation = "different"
				}
				for i, row := range tr.Tasks {
					tr.Tasks[i].Source = v.TaskSource(row)
				}
				updated, err := json.Marshal(v)
				requireOK(t, err)
				writeFixture(t, dir, "lock.json", strings.ReplaceAll(string(updated), v.Evidence.Receipt, v.Receipt()))
			})
		})
	}
}

func TestNextflowInventoryAdmission(t *testing.T) {
	bin := buildService(t)
	s, inputs, _, _ := gitService(t, bin, "inventory")
	defer s.stop()
	s.stop()
	var cfg deployment
	var site runner.Site
	requireOK(t, loadConfig(s.cfg, &cfg))
	requireOK(t, loadConfig(cfg.SiteProfile, &site))
	approved := lockInputPack(t, cfg.PackDir).Processes()
	requireOK(t, site.CheckImages(t.Context(), approved))
	for _, change := range []string{"missing-unused", "missing-image-only", "extra", "substitute", "shared-conflict", "wrong-sif"} {
		t.Run(change, func(t *testing.T) {
			bad := site
			m := maps.Clone(site.TaskImages)
			switch change {
			case "missing-unused":
				delete(m, "UNUSED")
			case "missing-image-only":
				delete(m, "VERIFY")
			case "extra":
				m["EXTRA"] = m["COUNT"]
			case "substitute":
				delete(m, "PREP")
				m["EXTRA"] = m["COUNT"]
			case "shared-conflict":
				m["UNUSED"] = runner.TaskImage{Image: m["JOIN"].Image, SHA256: m["COUNT"].SHA256}
			case "wrong-sif":
				m["JOIN"] = runner.TaskImage{Image: m["COUNT"].Image, SHA256: m["JOIN"].SHA256}
			}
			bad.TaskImages = m
			writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), bad)
			if bad.CheckImages(t.Context(), approved) == nil || s.start() == nil {
				t.Fatal("invalid site accepted")
			}
		})
	}
	writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), site)
	s.restart()
	for _, fault := range []string{"unknown", "aux-image", "aux-tag", "branch", "orphan", "image-only", "image-only-tag", "image-only-failed"} {
		t.Run(fault, func(t *testing.T) {
			want := "verification_failed"
			if fault == "image-only-failed" {
				want = "failed" // Nonzero exit, no usable checkpoint for a retry.
			}
			id, st := startTrace(t, s, inputs, fault, fault, want)
			if st["current_generation_id"] != nil || st["resume_eligible"] == true {
				t.Fatal("published or resumable")
			}
			unavailableTasks(t, s, id)
		})
	}
	id, st := startTrace(t, s, inputs, "skip", "no-prep", "succeeded")
	gen := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", st["current_generation_id"].(string))
	checkTraceCopy(t, bin, gen, nil)
	var lock bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, gen, "lock.json")), &lock))
	if len(lock.Trace.Images) != 6 || len(lock.Trace.Tasks) != 3 {
		t.Fatal("synthesized a skipped task")
	}
}

func TestNextflowInventoryContract(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	const file = "workflow.yaml"
	custom := readFixture(t, dir, file)
	writeFixture(t, dir, file, strings.Replace(custom, "driver: custom", "driver: custom\n  processes: {X: auxiliary}", 1))
	compilePack(t, dir, false, "--write")
	next := strings.NewReplacer("driver: custom", "driver: nextflow\n  output_mode: files", "resume_capability: none", "resume_capability: nextflow", "role: counts, glob:", "role: counts, process: 'FLOW:JOIN', glob:").Replace(custom)
	const inventory = "{'FLOW:JOIN': output, PREP: auxiliary, prep: auxiliary}"
	decl := strings.Replace(next, "driver: nextflow", "driver: nextflow\n  processes: "+inventory, 1)
	writeFixture(t, dir, file, decl)
	a := lockInputPack(t, dir)
	want := map[string]bool{"FLOW:JOIN": true, "PREP": true, "prep": true}
	if !maps.Equal(a.Processes(), want) {
		t.Fatal("process names changed")
	}
	contract := a.ResultContract()
	requireOK(t, bundle.CheckContract(contract))
	for _, bad := range []string{
		"{}", "null", "{PREP: auxiliary}", "{'FLOW:JOIN': auxiliary}", "{'FLOW:JOIN': image_only}",
		"{'FLOW:JOIN': output, UNUSED: output}", "{'FLOW:JOIN': output, X: any}", "{'FLOW:JOIN': output, '.*': auxiliary}",
		"{'FLOW:JOIN': output, PREP: output, PREP: auxiliary}", "{'FLOW:JOIN': output, X: image_only, X: auxiliary}",
		"{'FLOW:JOIN': {auxiliary_tag: prep}}", "{'FLOW:JOIN': output, X: {auxiliary_tag: s000001}}",
		"{'FLOW:JOIN': output, X: {auxiliary_tag: prep, when_config: {missing: true}}}",
	} {
		writeFixture(t, dir, file, strings.Replace(decl, inventory, bad, 1))
		compilePack(t, dir, false, "--write")
		if readFixture(t, dir, "pack.lock.json") != string(a.Lock()) {
			t.Fatal("invalid inventory changed the lock")
		}
	}
	for _, bad := range []any{
		nil, record{}, record{"PREP": "auxiliary"}, record{"FLOW:JOIN": "auxiliary"}, record{"FLOW:JOIN": "image_only"},
		record{"FLOW:JOIN": "output", "EXTRA": "output"}, record{"FLOW:JOIN": "output", "bad*": "auxiliary"}, record{"FLOW:JOIN": "output", "X": "any"},
		json.RawMessage(`{"FLOW:JOIN":"output","X":"image_only","X":"auxiliary"}`),
		record{"FLOW:JOIN": record{"auxiliary_tag": "prep"}},
		record{"FLOW:JOIN": "output", "X": record{"auxiliary_tag": "s000001"}},
		record{"FLOW:JOIN": "output", "X": record{"auxiliary_tag": "prep", "when_config": nil}},
		record{"FLOW:JOIN": "output", "X": "tagged_auxiliary"},
	} {
		var d record
		requireOK(t, json.Unmarshal(contract, &d))
		d["processes"] = bad
		b, err := json.Marshal(d)
		requireOK(t, err)
		if bundle.CheckContract(b) == nil {
			t.Fatal("invalid independent dictionary accepted", bad)
		}
	}
	if bundle.CheckContract([]byte(strings.Replace(string(contract), `"1.8"`, `"1.4"`, 1))) == nil {
		t.Fatal("downgraded inventory")
	}

	const tagged = `{"FLOW:JOIN":"output","PREP":{"auxiliary_tag":"build","when_config":{"unit":"fragments"}},"prep":{"auxiliary_tag":"{sample}"}}`
	writeFixture(t, dir, file, strings.Replace(decl, inventory, tagged, 1))
	b := lockInputPack(t, dir)
	doc, err := b.SampleDocument(record{"samples": []any{record{"sample": "A"}, record{"sample": "A"}, record{"sample": "B"}}})
	requireOK(t, err)
	frozen, err := bundle.Plan(b.ResultContract(), doc)
	requireOK(t, err)
	raw, err := json.Marshal(lifecycle.TaskPlan(b.GitSource(), frozen))
	requireOK(t, err)
	var plan runner.TracePlan
	requireOK(t, json.Unmarshal(raw, &plan))
	if b.LockDigest() == a.LockDigest() || frozen.ProcessesSHA != pack.Digest([]byte(tagged)) ||
		!maps.Equal(plan.Processes.Names(), want) || plan.Processes["PREP"] != "tagged_auxiliary" || plan.Processes["prep"] != "tagged_auxiliary" ||
		!maps.Equal(plan.AuxiliaryTags, map[string]string{"PREP": "build", "prep": "{sample}"}) ||
		!maps.Equal(plan.AuxiliaryOwners["build"], map[string]string{"build": ""}) ||
		!maps.Equal(plan.AuxiliaryOwners["{sample}"], map[string]string{"s000001": "A", "s000002": "B"}) || len(plan.Rules) != 1 {
		t.Fatal("tagged auxiliaries differ from frozen process or sample inventory")
	}
}

func TestNextflowInventoryProcessNames(t *testing.T) {
	for _, kind := range []string{"auxiliary", "image_only", "output", "legacy-output"} {
		t.Run(kind, func(t *testing.T) {
			dir, _, _ := observationPack(t, "zero")
			const file = "workflow.yaml"
			engine := "driver: nextflow\n  output_mode: files"
			selector := "FLOW:IDLE"
			switch kind {
			case "auxiliary", "image_only":
				engine += "\n  processes: {JOIN: output, 'FLOW:IDLE': " + kind + "}"
				selector = "JOIN"
			case "output":
				engine += "\n  processes: {'FLOW:IDLE': output}"
			}
			decl := strings.NewReplacer("driver: custom", engine, "resume_capability: none", "resume_capability: nextflow",
				"role: counts, glob:", "role: counts, process: '"+selector+"', glob:").Replace(readFixture(t, dir, file))
			writeFixture(t, dir, file, decl)
			// Mutate the public dictionary separately, even when compilation
			// refuses to generate it for the candidate name.
			contract := string(lockInputPack(t, dir).ResultContract())
			for _, name := range []string{"FLOW:IDLE", "FILE", "FILE_A:IDLE", "OPS:FILE:IDLE", "file:IDLE", "FILE:IDLE", "FiLe:IDLE"} {
				t.Run(name, func(t *testing.T) {
					valid := name != "file:IDLE" && name != "FILE:IDLE" && name != "FiLe:IDLE"
					replace := func(s string) string { return strings.ReplaceAll(s, "FLOW:IDLE", name) }
					if (bundle.CheckContract([]byte(replace(contract))) == nil) != valid {
						t.Error("independent dictionary disagrees")
					}
					writeFixture(t, dir, file, replace(decl))
					snapshot := func() [2]string {
						return [2]string{readFixture(t, dir, "pack.lock.json"), readFixture(t, dir, "workbench.schema.json")}
					}
					before := snapshot()
					compilePack(t, dir, valid)
					if snapshot() != before {
						t.Fatal("preview modified compiled files")
					}
					compilePack(t, dir, valid, "--write")
					if !valid && snapshot() != before {
						t.Fatal("rejection modified compiled files")
					}
				})
			}
		})
	}
}

func TestNextflowInventorySiteFields(t *testing.T) {
	dir := t.TempDir()
	const name = "site.json"
	for _, s := range []string{
		`{"TaskImages":{"JOIN":{},"JOIN":{}}}`,
		`{"TaskImages":{"JOIN":{}},"taskimages":{"JOIN":{}}}`,
		`{"TaskImages":{"JOIN":{"sha256":"bad","SHA256":"good"}}}`,
		`{"TaskImages":{"JOIN":{"Image":"bad","image":"good"}}}`,
	} {
		writeFixture(t, dir, name, s)
		if loadConfig(filepath.Join(dir, name), &runner.Site{}) == nil {
			t.Fatal("accepted merged site", s)
		}
	}
	writeFixture(t, dir, name, `{"taskimages":{"PREP":{"image":"first"},"prep":{"Image":"second"}}}`)
	var site runner.Site
	requireOK(t, loadConfig(filepath.Join(dir, name), &site))
	if site.TaskImages["PREP"].Image != "first" || site.TaskImages["prep"].Image != "second" {
		t.Fatal("merged distinct names")
	}
}

// A changed assignment to an otherwise valid, admitted image must fail
// against a retained Attempt before any new work is reserved.
func TestNextflowInventoryResume(t *testing.T) {
	t.Setenv("HELIXWEAVE_TEST_NEXTFLOW", "")
	bin := buildService(t)
	s, inputs := traceVariant(t, bin, "inventory")
	defer s.stop()
	id, first := startTrace(t, s, inputs, "recover", "interrupt", "retryable")
	path := "runs/" + id
	parent := first["last_attempt_id"].(string)
	request := record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": first["revision"], "operation_key": "resume", "parent_attempt_id": parent, "cache_envelope_sha256": first["cache_envelope_sha256"]}
	s.stop()
	var cfg deployment
	var site runner.Site
	requireOK(t, loadConfig(s.cfg, &cfg))
	requireOK(t, loadConfig(cfg.SiteProfile, &site))
	writeSite := func() { writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), site) }
	site.TaskImages["PREP"] = site.TaskImages["JOIN"]
	writeSite()
	s.restart()
	unavailableTasks(t, s, id)
	s.request("POST", path+"/start", request, false, 409)
	if got := s.request("GET", path, nil, false, 200)["run"].(record); got["last_attempt_id"] != parent || got["revision"] != first["revision"] {
		t.Fatal("reserved under a changed mapping")
	}
	s.stop()
	site.TaskImages["PREP"] = site.TaskImages["COUNT"]
	writeSite()
	requireOK(t, os.Remove(filepath.Join(s.volumes[safefs.Work], path, "cache/launch/interrupt")))
	s.restart()
	s.request("POST", path+"/start", request, false, 200)
	last := waitTrace(t, s, id, "succeeded")
	gen := filepath.Join(s.volumes[safefs.Bundle], path, "generations", last["current_generation_id"].(string))
	var lock bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, gen, "lock.json")), &lock))
	if lock.Version != 6 || lock.Execution.Source != nil || len(lock.Execution.Cache.Keys) != 3 || len(lock.Trace.Tasks) != 4 {
		t.Fatal("bad cache inventory")
	}
	if !slices.ContainsFunc(lock.Trace.Tasks, func(row bundle.Task) bool {
		return row.Process == "PREP" && row.Status == "CACHED" && row.Origin == parent && row.Sources != nil && len(row.Sources) == 0
	}) {
		t.Fatal("missing auxiliary cache provenance")
	}
	checkTraceCopy(t, bin, gen, nil)
	t.Run("image-only-fake-cache", func(t *testing.T) {
		checkTraceCopy(t, bin, gen, func(dir string) {
			// Add a plausible hit on the same session and parent. Recompute
			// the reuse key, receipt, file proofs and outer manifest.
			hit := lock.Trace.Tasks[slices.IndexFunc(lock.Trace.Tasks, func(row bundle.Task) bool { return row.Process == "PREP" })]
			hit.Process, hit.ID, hit.Hash = "VERIFY", "100", strings.Repeat("e", 32)
			lock.Trace.Tasks = append(lock.Trace.Tasks, hit)
			cache := &lock.Execution.Cache
			cache.Keys = append(cache.Keys, lock.ReuseKey(hit, map[string]bundle.File{}))
			raw, err := json.Marshal(lock)
			requireOK(t, err)
			writeFixture(t, dir, "lock.json", strings.ReplaceAll(string(raw), lock.Evidence.Receipt, lock.Receipt()))
		})
	})
}
