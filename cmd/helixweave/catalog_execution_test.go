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
	for _, ids := range [][]string{{"missing"}, {"v2", "v2"}} {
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

func catalogCounterVersion(t *testing.T, dir, version string) localPack {
	t.Helper()
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), `version: "1.0.0"`, `version: "`+version+`"`, 1))
	return localPack{dir, lockInputPack(t, dir).LockDigest()}
}

func catalogProfile(t *testing.T, p localPack) string {
	t.Helper()
	dir := t.TempDir()
	writeFixture(t, dir, "profile.json", runner.Site{
		Engine: "custom", Version: "1", Program: "/usr/bin/python3", Runtime: "local",
		Entry: filepath.Join(p.PackDir, "upstream/count.py"), Profile: strings.Repeat("a", 64), Endpoint: "local",
	})
	return filepath.Join(dir, "profile.json")
}

// Omission grants the default both revisions and the additional counter
// none. Switch each in turn and check the complete document after each edit.
func TestCatalogSwitchExecution(t *testing.T) {
	save := func(v any) string {
		dir := t.TempDir()
		writeFixture(t, dir, "input.json", v)
		return filepath.Join(dir, "input.json")
	}
	settings := func(p localPack) record {
		return record{"packdir": p.PackDir, "PackLockSHA256": p.PackLockSHA256, "SiteProfile": catalogProfile(t, p)}
	}
	first := referenceCounter(t, "sample-count", true)
	second := extraPack(t)
	root := t.TempDir()
	site := record{
		"Volumes": map[safefs.Role]string{safefs.Reference: root}, "HeavyRoles": []string{"large"},
		"References": []*pack.Reference{sequenceRef(t, root, "v1"), sequenceRef(t, root, "v2")},
	}
	primary, extra := settings(first), settings(second)
	primary["planfiles"] = pack.PlanFiles{Parameters: "plan/first.json"}
	primary["EngineParams"] = record{"large": json.Number("9007199254740993"), "enabled": false}
	primary["Hooks"], primary["Outputs"] = record{"Interpreters": record{}}, []record{}
	extra["recoveryonly"] = false
	configure := func(top record, entries ...record) record {
		doc := maps.Clone(site)
		maps.Copy(doc, top)
		doc["executionpacks"] = entries
		return doc
	}
	checkSite := func(path string, top record, entries ...record) {
		t.Helper()
		want, err := json.Marshal(configure(top, entries...))
		requireOK(t, err)
		expected, err := pack.JSON(want)
		requireOK(t, err)
		if got := catalogDocument(path, new(deployment)); !reflect.DeepEqual(got, expected) {
			t.Fatal("unexpected change to site, execution settings or recovery history")
		}
	}
	stage := func(config, id string, entry record, before, after catalogVersion) string {
		t.Helper()
		args := []string{"switch-execution", save(entry), "--workflow", id, "--version", after.Version, "--lock-sha256", after.Lock}
		r := catalogCLI(t, config, "", args...)
		if r.Action != "switch_execution" || r.ID != id || r.Apply != "restart" || r.Written ||
			!reflect.DeepEqual(r.Previous, &before) || !reflect.DeepEqual(r.catalogVersion, after) {
			t.Fatal(r)
		}
		out := filepath.Join(t.TempDir(), "draft.json")
		r.Written = true
		if got := catalogCLI(t, config, "", append(args, "--out", out)...); !reflect.DeepEqual(r, got) {
			t.Fatal("draft differs from preview", got)
		}
		if got := catalogCLI(t, out, "", append(args, "--out", out)...); got.Action != "unchanged" || got.Written || got.Apply != "none" {
			t.Fatal(got)
		}
		return out
	}
	source := save(configure(primary, extra))
	nextExtra := catalogCounterVersion(t, referenceCounter(t, "extra-count", false).PackDir, "3.0.0")
	withRef := settings(nextExtra)
	withRef["PlanFiles"], withRef["ReferenceRevisions"] = pack.PlanFiles{Parameters: "plan/extra.json"}, []string{"v2"}
	pending := maps.Clone(withRef)
	delete(pending, "ReferenceRevisions")
	catalogCLI(t, source, "REFERENCE_INVALID", "switch-execution", save(pending), "--workflow", "extra-count", "--version", "3.0.0", "--lock-sha256", nextExtra.PackLockSHA256)
	one := stage(source, "extra-count", withRef, catalogVersion{"2.0.0", second.PackLockSHA256, []string{}},
		catalogVersion{"3.0.0", nextExtra.PackLockSHA256, []string{"v2"}})
	extra["recoveryonly"] = true
	checkSite(one, primary, withRef, extra)

	dir, _, _ := observationPack(t, "zero")
	next := catalogCounterVersion(t, dir, "2.0.0")
	withoutRef := settings(next)
	withoutRef["recoveryonly"] = false
	two := stage(one, "sample-count", withoutRef, catalogVersion{"1.0.0", first.PackLockSHA256, []string{"v1", "v2"}},
		catalogVersion{"2.0.0", next.PackLockSHA256, []string{}})
	delete(withoutRef, "recoveryonly")
	withoutRef["ReferenceRevisions"] = []string{}
	primary["RecoveryOnly"], primary["ReferenceRevisions"] = true, []string{"v1", "v2"}
	checkSite(two, withoutRef, withRef, extra, primary)

	// Switching again keeps the older recovery lock and the exact subset
	// selected by the outgoing version of the same workflow.
	latest := catalogCounterVersion(t, referenceCounter(t, "extra-count", false).PackDir, "4.0.0")
	limited := settings(latest)
	limited["PlanFiles"], limited["ReferenceRevisions"] = withRef["PlanFiles"], []string{"v1"}
	three := stage(two, "extra-count", limited, catalogVersion{"3.0.0", nextExtra.PackLockSHA256, []string{"v2"}},
		catalogVersion{"4.0.0", latest.PackLockSHA256, []string{"v1"}})
	withRef["RecoveryOnly"] = true
	checkSite(three, withoutRef, limited, extra, primary, withRef)
}

// Create a Run before switching, but defer its first preflight until the
// service has loaded the draft. Both versions expose the same form.
func TestCatalogSwitchExecutionRuns(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	d.Reference = sequenceRef(t, s.volumes[safefs.Reference], "v1")
	d.ReferenceRevisions = []string{}
	other := counterExecutionPack(t, s, d, extraPack(t))
	other.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	d.ExecutionPacks = []executionPack{other}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const draft = countAPI + "intake-draft"
	create := func(saved record, key string) record {
		v := editing(saved)
		v["mode"], v["samples"] = "issue_snapshot", []record{{"sample": "A", "fragments": 8}}
		snap := s.request("POST", countAPI+"validate", v, false, 200)
		req := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": key}
		return s.request("POST", countAPI+"runs", req, false, 200)["run"].(record)
	}
	put := editing(s.request("GET", draft, nil, true, 200))
	put["sample_rows"] = []record{{"row_id": "r", "cells": record{"sample": "A", "fragments": "8"}}}
	old := create(s.request("PUT", draft, put, true, 200), "old")

	next, _, _ := observationPack(t, "zero")
	current := counterExecutionPack(t, s, d, catalogCounterVersion(t, next, "2.0.0"))
	out := filepath.Join(t.TempDir(), "next.json")
	r := catalogCLI(t, s.cfg, "", "switch-execution", s.write(current), "--workflow", "sample-count",
		"--version", "2.0.0", "--lock-sha256", current.PackLockSHA256, "--out", out)
	if !r.Written || r.Previous == nil || !reflect.DeepEqual(r.Previous.Revisions, []string{}) || !reflect.DeepEqual(r.Revisions, []string{}) {
		t.Fatal(r)
	}
	s.stop()
	requireOK(t, os.Rename(out, s.cfg))
	s.restart()
	blocked := s.request("GET", draft, nil, true, 200)
	accept := record{"draft_id": blocked["draft_id"], "base_revision": blocked["revision"], "contract_sha256": blocked["contract_sha256"], "confirm_pack_lock_sha256": current.PackLockSHA256}
	fresh := create(s.request("PUT", draft, accept, true, 200), "new")
	check := func(run record, lock string) {
		t.Helper()
		id := run["run_id"].(string)
		s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": run["revision"]}, false, 200)
		plan, err := runner.DecodePlan([]byte(readFixture(t, s.volumes[safefs.Database], "locks/"+id+"/plan.json")))
		requireOK(t, err)
		if plan.PackLock != lock {
			t.Fatalf("planned with %s, want %s", plan.PackLock, lock)
		}
	}
	check(old, d.PackLockSHA256)
	check(fresh, current.PackLockSHA256)
	second := counterRun{wf: "extra-count", lock: other.PackLockSHA256, count: 19}
	second.plan(t, s, true)
}

// With no controller or database, even a failed request with --out must
// leave both inputs, any existing destination and all site volumes intact.
func TestCatalogExecutionBoundaries(t *testing.T) {
	dir := t.TempDir()
	save := func(name string, v any) string {
		writeFixture(t, dir, name, v)
		return filepath.Join(dir, name)
	}
	first := referenceCounter(t, "sample-count", false)
	volumes := map[safefs.Role]string{}
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		volumes[role] = t.TempDir()
	}
	site := record{
		"PackDir": first.PackDir, "PackLockSHA256": first.PackLockSHA256, "SiteProfile": catalogProfile(t, first),
		"Volumes": volumes, "Reference": sequenceRef(t, volumes[safefs.Reference], "v1"), "executionpacks": []any{},
		"PlanFiles": pack.PlanFiles{SampleSheet: "plan/first.tsv", Parameters: "plan/first.json"},
		"Listen":    "127.0.0.1:8010", "Origin": "http://127.0.0.1:8010", "HeavyRoles": []string{"large"},
	}
	second := extraPack(t)
	settings := record{"PackDir": second.PackDir, "packlocksha256": second.PackLockSHA256, "SiteProfile": catalogProfile(t, second)}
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
	rejectSwitch := func(config, code string, flags ...string) {
		t.Helper()
		args := []string{"switch-execution", entry, "--out", out}
		catalogCLI(t, config, code, append(args, flags...)...)
	}
	switchArgs := append([]string{"--workflow", "extra-count"}, approval...)
	rejectSwitch(source, "INVALID_ARGUMENTS", approval...)
	rejectSwitch(source, "PACK_ID_MISMATCH", append([]string{"--workflow", "sample-count"}, approval...)...)
	rejectSwitch(source, "PACK_NOT_FOUND", switchArgs...)
	rejectSwitch(alter(site, record{"ReadOnlyPacks": []localPack{second}}), "READ_ONLY_PACK", switchArgs...)
	rejectSwitch(alter(site, record{"executionpacks": []localPack{second}}), "VERSION_CONFLICT", switchArgs...)
	active := extraPack(t)
	writeFixture(t, active.PackDir, "workflow.yaml", strings.Replace(readFixture(t, active.PackDir, "workflow.yaml"), "Extra count", "Same version", 1))
	active.PackLockSHA256 = lockInputPack(t, active.PackDir).LockDigest()
	if active.PackLockSHA256 == second.PackLockSHA256 {
		t.Fatal("fixture needs two different locks for the same version")
	}
	rejectSwitch(alter(site, record{"executionpacks": []localPack{active}}), "VERSION_CONFLICT", switchArgs...)
	writeFixture(t, active.PackDir, "workflow.yaml", strings.Replace(readFixture(t, active.PackDir, "workflow.yaml"), "2.0.0", "3.0.0", 1))
	active.PackLockSHA256 = lockInputPack(t, active.PackDir).LockDigest()
	config := alter(site, record{"executionpacks": []localPack{active}})
	apply(config, entry, out, "ACTIVE_PACK", approval...)
	rejectSwitch(config, "LOCK_INVALID", "--workflow", "extra-count", "--version", "2.0.0", "--lock-sha256", active.PackLockSHA256)
	rejectSwitch(config, "VERSION_CONFLICT", "--workflow", "extra-count", "--version", "3.0.0", "--lock-sha256", second.PackLockSHA256)
	rejectSwitch(alter(site, record{"executionpacks": []any{active, history}}), "VERSION_CONFLICT", switchArgs...)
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

// Save the second workflow before the site's first reference exists. Only
// the fixture counter publishes a result. The second stops at preflight.
func TestCatalogPendingReference(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := startService(t, t.Context(), buildService(t), dir, 4)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	first := counterRun{wf: "sample-count", lock: d.PackLockSHA256, count: 8}
	first.plan(t, s, false)
	s.request("POST", "runs/"+first.id+"/start", initialTrace(), false, 200)
	generation := waitTrace(t, s, first.id, "succeeded")["current_generation_id"].(string)
	before := first.handoff(t, s, generation)

	entry := referenceCounter(t, "extra-count", false)
	writeFixture(t, entry.PackDir, "workflow.yaml", strings.NewReplacer(
		"driver: custom", "driver: custom\n  output_mode: files",
		"required_anchors: [counts.tsv]", "required_anchors: []",
	).Replace(readFixture(t, entry.PackDir, "workflow.yaml")))
	entry.PackLockSHA256 = lockInputPack(t, entry.PackDir).LockDigest()
	second := counterExecutionPack(t, s, d, entry)
	second.PlanFiles = pack.PlanFiles{SampleSheet: "plan/second.tsv", Parameters: "plan/second.json"}
	out := filepath.Join(t.TempDir(), "candidate.json")
	add := catalogCLI(t, s.cfg, "", "add-execution", s.write(second), "--version", "1.0.0", "--lock-sha256", second.PackLockSHA256, "--out", out)
	if !add.Written || !strings.Contains(add.Hint, "ReferenceRevisions") {
		t.Fatal(add)
	}
	requireOK(t, loadConfig(out, &d))
	if d.ReferenceRevisions == nil || d.ExecutionPacks[0].ReferenceRevisions == nil {
		t.Fatal("the saved site must pin both empty grants before the registry grows")
	}
	s.stop()
	requireOK(t, os.Rename(out, s.cfg))
	s.restart()
	const api = "workflows/extra-count/"
	const path = api + "intake-draft"
	checkFirst := func() {
		t.Helper()
		if s.request("GET", "workflows/sample-count", nil, false, 200)["workflow"].(record)["ready"] != true ||
			!reflect.DeepEqual(first.draft, s.request("GET", countAPI+"intake-draft", nil, true, 200)) ||
			!reflect.DeepEqual(before, first.handoff(t, s, generation)) {
			t.Fatal("first workflow, draft or publication changed")
		}
	}
	checkFirst()
	info := s.request("GET", "workflows/extra-count", nil, false, 200)
	w := info["workflow"].(record)
	if w["ready"] != false || w["reference_ready"] != false || info["environment"].(record)["reference_ready"] != false ||
		!reflect.DeepEqual(w["readiness_reasons"], []any{"REFERENCE_UNAVAILABLE"}) {
		t.Fatal(info)
	}
	put := editing(s.request("GET", path, nil, true, 200))
	put["sample_rows"] = []record{{"row_id": "r", "cells": record{"sample": "B", "fragments": "19"}}}
	saved := s.request("PUT", path, put, true, 200)
	validate := func(draft record, status int) record {
		t.Helper()
		body := editing(draft)
		body["mode"], body["samples"] = "issue_snapshot", []record{{"sample": "B", "fragments": 19}}
		return s.request("POST", api+"validate", body, false, status)
	}
	blocked := validate(saved, 200)
	if blocked["valid"] != false || blocked["snapshot_id"] != nil || blocked["issues"].([]any)[0].(record)["code"] != "REFERENCE_UNAVAILABLE" {
		t.Fatal(blocked)
	}

	s.stop()
	d.Reference = sequenceRef(t, s.volumes[safefs.Reference], "v1")
	d.ExecutionPacks[0].ReferenceRevisions = []string{"absent"}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	if s.start() == nil {
		t.Fatal("an unknown explicit revision was treated as pending")
	}
	d.ExecutionPacks[0].ReferenceRevisions = []string{}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	grant, prompt := newDockerFixture(t).interact(func() bool { return true }, "y\n", false, true,
		second.PackDir, "--config", s.cfg, "--reference", "v1")
	if !grant.Written || grant.Apply != "restart" || !strings.Contains(grant.Hint, "尚未加载") ||
		!strings.Contains(prompt, "补选参考") || !strings.Contains(prompt, "参考 []") ||
		!strings.Contains(prompt, "参考  v1") || strings.Count(prompt, "[y/N]") != 1 {
		t.Fatal(grant.installText(), prompt)
	}
	if s.request("GET", "workflows/extra-count", nil, false, 200)["workflow"].(record)["reference_ready"] != false {
		t.Fatal("grant applied to the running service")
	}
	s.stop()
	requireOK(t, loadConfig(grant.Site, &d))
	requireOK(t, os.Rename(grant.Site, s.cfg))
	s.restart()
	checkFirst()
	if s.request("GET", "workflows/extra-count", nil, false, 200)["workflow"].(record)["ready"] != true ||
		!reflect.DeepEqual(saved, s.request("GET", path, nil, true, 200)) {
		t.Fatal("expected the original draft and a ready workflow")
	}
	validate(saved, 409)
	confirm := record{"draft_id": saved["draft_id"], "base_revision": saved["revision"], "contract_sha256": saved["contract_sha256"],
		"confirm_pack_lock_sha256": second.PackLockSHA256, "reference_profile_revision_id": "v1"}
	fixed := s.request("PUT", path, confirm, true, 200)
	if !reflect.DeepEqual(fixed["sample_rows"], saved["sample_rows"]) || fixed["reference_profile_revision_id"] != "v1" {
		t.Fatal(fixed)
	}
	issue := func(key string) record {
		snap := validate(fixed, 200)
		return record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": key}
	}
	create, unused := issue("second"), issue("unused")
	run := s.request("POST", api+"runs", create, false, 200)["run"].(record)
	// Withdrawing the grant must neither advance this Run nor replace its
	// snapshot. Reinstating the exact revision lets the same Run proceed.
	preflight := "runs/" + run["run_id"].(string) + "/preflight"
	request := record{"expected_run_revision": run["revision"]}
	for _, grants := range [][]string{{}, {"v1"}} {
		s.stop()
		d.ExecutionPacks[0].ReferenceRevisions = grants
		requireOK(t, os.Rename(s.write(d), s.cfg))
		s.restart()
		if len(grants) == 0 {
			if receipt := s.request("POST", api+"runs", create, false, 200)["run"]; !reflect.DeepEqual(receipt, run) {
				t.Fatal("lost existing receipt")
			}
			s.request("POST", api+"runs", unused, false, 409)
			const hint = "Ask the site administrator to restore this run's original reference binding, then retry."
			detail := record{"code": "REFERENCE_UNAVAILABLE", "severity": "error", "message": hint}
			blocked := s.request("POST", preflight, request, false, 409)
			if blocked["code"] != "SNAPSHOT_STALE" || !reflect.DeepEqual(blocked["issues"], []any{
				record{"code": "SNAPSHOT_STALE", "severity": "error", "message": "SNAPSHOT_STALE"}, detail,
			}) {
				t.Fatalf("wrong recovery advice for a withdrawn reference: %v", blocked)
			}
			retry := s.cli("", "run", "submit", "extra-count", "--operation-key", "second",
				"--snapshot-id", create["snapshot_id"].(string), "--confirm-snapshot", create["snapshot_sha256"].(string))
			if retry["error"] != "SNAPSHOT_STALE" || !reflect.DeepEqual(retry["issues"], []any{detail}) {
				t.Fatal(retry)
			}
		} else {
			resumed := s.request("POST", preflight, request, false, 200)["run"].(record)
			if resumed["run_id"] != run["run_id"] || resumed["state"] != "planned" {
				t.Fatal(resumed)
			}
		}
	}
	checkFirst()
}
