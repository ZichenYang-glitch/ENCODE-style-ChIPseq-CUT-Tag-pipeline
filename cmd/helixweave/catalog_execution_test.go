package main

import (
	"encoding/json"
	"maps"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Run the first counter before drafting the addition. Both use sample A and
// publish counts.tsv, with different plans and disjoint reference grants.
func TestCatalogAddExecution(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"),
		"reference: null", "reference: {contract: ref-v1, bind_params: {sequence: resource}}", 1))
	writeFixture(t, dir, "upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object",
		"properties":{"input":{"type":"string"},"unit":{"const":"fragments"},"resource":{"type":"string","format":"file-path","exists":true}}}`)
	first := counterRun{wf: "sample-count", lock: lockInputPack(t, dir).LockDigest(), count: 8}
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/first.tsv", Parameters: "plan/first.json"}
		d.EngineParams = record{"input": d.PlanFiles.SampleSheet}
		d.ReferenceRevisions = []string{"v1"}
		for _, id := range []string{"v1", "v2", "unselected"} {
			d.References = append(d.References, sequenceRef(t, d.Volumes[safefs.Reference], id))
		}
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	execute := func(r *counterRun, options bool) string {
		t.Helper()
		r.plan(t, s, options)
		s.request("POST", "runs/"+r.id+"/start", initialTrace(), false, 200)
		return waitTrace(t, s, r.id, "succeeded")["current_generation_id"].(string)
	}
	generation := execute(&first, false)
	visible := func(id, want string) {
		t.Helper()
		items := s.request("GET", "workflows/"+id+"/reference-profiles", nil, false, 200)["profiles"].([]any)
		if len(items) != 1 || items[0].(record)["reference_profile_revision_id"] != want {
			t.Fatalf("%s saw %v", id, items)
		}
	}
	visible(first.wf, "v1")
	original := func() record {
		t.Helper()
		path := "runs/" + first.id + "/"
		return record{
			"run":        s.request("GET", "runs/"+first.id, nil, false, 200)["run"],
			"draft":      s.request("GET", countAPI+"intake-draft", nil, true, 200),
			"plan":       readFixture(t, d.Volumes[safefs.Database], "locks/"+first.id+"/plan.json"),
			"parameters": readFixture(t, d.Volumes[safefs.Work], path+"cache/config/first.json"),
			"handoff":    first.handoff(t, s, generation),
		}
	}
	before := original()
	var params record
	requireOK(t, json.Unmarshal([]byte(before["parameters"].(string)), &params))
	if params["input"] != "plan/first.tsv" || params["resource"] != "v1.fa" {
		t.Fatal(params)
	}

	second := counterExecutionPack(t, s, d, referenceCounter(t, "extra-count", false))
	settings := record{
		"PackDir": second.PackDir, "PackLockSHA256": second.PackLockSHA256, "SiteProfile": second.SiteProfile,
		"PlanFiles":          pack.PlanFiles{SampleSheet: "plan/second.tsv", Parameters: "plan/second.json"},
		"ReferenceRevisions": []string{"v2"},
	}
	entry := s.write(settings)
	args := []string{"add-execution", entry, "--version", "1.0.0", "--lock-sha256", second.PackLockSHA256}
	observe := observeService(t, s)
	state := observe()
	preview := catalogCLI(t, s.cfg, "", args...)
	if preview.Action != "add_execution" || preview.Apply != "restart" || preview.Written || preview.ID != "extra-count" ||
		preview.Version != "1.0.0" || preview.Lock != second.PackLockSHA256 || !slices.Equal(preview.Revisions, []string{"v2"}) || preview.DefaultRevisions != nil {
		t.Fatal(preview)
	}
	out := filepath.Join(t.TempDir(), "next.json")
	for _, ids := range [][]string{nil, {}, {"missing"}, {"v2", "v2"}} {
		unapproved := maps.Clone(settings)
		unapproved["ReferenceRevisions"] = ids
		bad := slices.Clone(args)
		bad[1] = s.write(unapproved)
		catalogCLI(t, s.cfg, "REFERENCE_INVALID", append(bad, "--out", out)...)
	}
	written := catalogCLI(t, s.cfg, "", append(args, "--out", out)...)
	preview.Written = true
	if !reflect.DeepEqual(written, preview) || observe() != state {
		t.Fatal("drafting differed from preview or changed the live database")
	}
	s.request("GET", "workflows/extra-count/schema", nil, false, 404)
	var staged deployment
	requireOK(t, loadConfig(out, &staged))
	var want executionPack
	requireOK(t, loadConfig(entry, &want))
	d.ExecutionPacks = []executionPack{want}
	if !reflect.DeepEqual(d, staged) {
		t.Fatal("site changed or execution settings leaked from the default")
	}
	if r := catalogCLI(t, out, "", append(args, "--out", out)...); r.Action != "unchanged" || r.Written {
		t.Fatal(r)
	}

	// Only the fixture operator installs the reviewed draft.
	s.stop()
	requireOK(t, os.Rename(out, s.cfg))
	s.restart()
	visible(first.wf, "v1")
	visible("extra-count", "v2")
	next := counterRun{wf: "extra-count", lock: second.PackLockSHA256, count: 19}
	otherGeneration := execute(&next, true)
	other := readFixture(t, d.Volumes[safefs.Work], "runs/"+next.id+"/cache/config/second.json")
	var otherParams record
	requireOK(t, json.Unmarshal([]byte(other), &otherParams))
	if otherParams["input"] != nil || otherParams["resource"] != "v2.fa" || otherParams["copies"] != float64(2) {
		t.Fatal(otherParams)
	}
	if !reflect.DeepEqual(before, original()) || first.id == next.id || generation == otherGeneration {
		t.Fatal("prior draft, sealed plan, cache or history changed")
	}
	next.handoff(t, s, otherGeneration)
}

// With no controller or database, even a failed request with --out must
// leave both inputs, any existing destination and all site volumes intact.
func TestCatalogExecutionBoundaries(t *testing.T) {
	dir := t.TempDir()
	save := func(name string, v any) string {
		writeFixture(t, dir, name, v)
		return filepath.Join(dir, name)
	}
	profile := func(name string, p localPack) string {
		return save(name, runner.Site{
			Engine: "custom", Version: "1", Program: "/usr/bin/python3", Runtime: "local",
			Entry: filepath.Join(p.PackDir, "upstream/count.py"), Profile: strings.Repeat("a", 64), Endpoint: "local",
		})
	}
	first := referenceCounter(t, "sample-count", false)
	volumes := map[safefs.Role]string{}
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		volumes[role] = t.TempDir()
	}
	site := record{
		"PackDir": first.PackDir, "PackLockSHA256": first.PackLockSHA256, "SiteProfile": profile("first.json", first),
		"Volumes": volumes, "Reference": sequenceRef(t, volumes[safefs.Reference], "v1"), "executionpacks": []any{},
		"PlanFiles": pack.PlanFiles{SampleSheet: "plan/first.tsv", Parameters: "plan/first.json"},
		"Listen":    "127.0.0.1:8010", "Origin": "http://127.0.0.1:8010", "HeavyRoles": []string{"large"},
	}
	second := extraPack(t)
	settings := record{"PackDir": second.PackDir, "packlocksha256": second.PackLockSHA256, "SiteProfile": profile("second.json", second)}
	source, entry := save("site.json", site), save("entry.json", settings)
	original := readFixture(t, dir, "entry.json")
	out := filepath.Join(dir, "next.json")
	apply := func(config, input, dst, code string, flags ...string) catalogChange {
		t.Helper()
		args := []string{"add-execution", input, "--out", dst}
		return catalogCLI(t, config, code, append(args, flags...)...)
	}
	approval := []string{"--version", "2.0.0", "--lock-sha256", second.PackLockSHA256}
	apply(source, entry, out, "INVALID_ARGUMENTS", approval[:2]...)
	apply(source, entry, out, "INVALID_ARGUMENTS", approval[2:]...)
	apply(source, entry, out, "LOCK_INVALID", "--version", "2.0.0", "--lock-sha256", strings.Repeat("0", 64))
	apply(source, entry, out, "VERSION_CONFLICT", "--version", "1.0.0", "--lock-sha256", second.PackLockSHA256)
	alter := func(base, extra record) string {
		v := maps.Clone(base)
		maps.Copy(v, extra)
		return save("bad.json", v)
	}
	for _, extra := range []record{
		{"Volumes": volumes}, {"scanroots": record{}}, {"Listen": "127.0.0.1:8020"}, {"HeavyRoles": []string{}},
		{"Reference": nil}, {"ReadOnlyPacks": []any{}}, {"RecoveryOnly": true}, {"candidate_lock_sha256": second.PackLockSHA256},
		{"PackLockSHA256": second.PackLockSHA256}, {"SiteProfile": site["SiteProfile"]},
		{"EngineParams": record{"input": "plan/first.tsv"}}, {"PlanFiles": record{"samplesheet": "../other"}},
	} {
		apply(source, alter(settings, extra), out, "INVALID_EXECUTION", approval...)
	}
	apply(source, alter(settings, record{"packlocksha256": nil}), out, "LOCK_INVALID", approval...)
	apply(alter(site, record{"PackLockSHA256": ""}), entry, out, "INVALID_SITE", approval...)
	apply(alter(site, record{"ReadOnlyPacks": []localPack{second}}), entry, out, "READ_ONLY_PACK", approval...)
	history := maps.Clone(settings)
	history["RecoveryOnly"] = true
	apply(alter(site, record{"executionpacks": []record{history}}), entry, out, "VERSION_CONFLICT", approval...)
	active := extraPack(t)
	writeFixture(t, active.PackDir, "workflow.yaml", strings.Replace(readFixture(t, active.PackDir, "workflow.yaml"), "2.0.0", "3.0.0", 1))
	active.PackLockSHA256 = lockInputPack(t, active.PackDir).LockDigest()
	apply(alter(site, record{"executionpacks": []localPack{active}}), entry, out, "ACTIVE_PACK", approval...)
	apply(source, entry, source, "OUTPUT_UNAVAILABLE", approval...)
	apply(source, entry, filepath.Join(second.PackDir, "next.json"), "OUTPUT_UNAVAILABLE", approval...)
	apply(source, entry, filepath.Join(volumes[safefs.Database], "next.json"), "OUTPUT_UNAVAILABLE", approval...)
	if _, err := os.Stat(out); !os.IsNotExist(err) {
		t.Fatal("failed change created a candidate")
	}
	got := apply(source, entry, out, "", approval...)
	if !got.Written || !slices.Equal(got.DefaultRevisions, []string{"v1"}) || got.Revisions == nil || len(got.Revisions) != 0 {
		t.Fatal(got)
	}
	site["ReferenceRevisions"], settings["ReferenceRevisions"] = []string{"v1"}, []string{}
	site["executionpacks"] = []record{settings}
	want, err := json.Marshal(site)
	requireOK(t, err)
	expected, err := pack.JSON(want)
	requireOK(t, err)
	actual, err := pack.JSON([]byte(readFixture(t, dir, "next.json")))
	requireOK(t, err)
	if !reflect.DeepEqual(actual, expected) {
		t.Fatal("unexpected change outside explicit grants and the new execution entry")
	}
	apply(source, entry, out, "OUTPUT_UNAVAILABLE", approval...)
	if readFixture(t, dir, "entry.json") != original {
		t.Fatal("entry was rewritten")
	}
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle} {
		files, err := os.ReadDir(volumes[role])
		requireOK(t, err)
		if len(files) != 0 {
			t.Fatal("unexpected writes to", role)
		}
	}
}
