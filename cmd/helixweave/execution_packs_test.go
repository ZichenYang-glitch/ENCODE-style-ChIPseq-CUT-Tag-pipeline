package main

import (
	"context"
	"database/sql"
	"encoding/binary"
	"encoding/json"
	"os"
	"path/filepath"
	"reflect"
	"strconv"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

func counterExecutionPack(t *testing.T, s serviceTest, d deployment, entry localPack) executionPack {
	t.Helper()
	var site runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &site))
	rel, err := filepath.Rel(d.PackDir, site.Entry)
	requireOK(t, err)
	site.Entry = filepath.Join(entry.PackDir, rel)
	return executionPack{executionSettings: executionSettings{localPack: entry, SiteProfile: s.write(site), Hooks: d.Hooks}}
}

type counterRun struct {
	wf, lock string
	count    int
	id       string
	draft    record
}

func (r *counterRun) plan(t *testing.T, s serviceTest, withOptions bool) {
	t.Helper()
	base := "workflows/" + r.wf + "/"
	schema := s.request("GET", base+"schema", nil, false, 200)
	_, copies := schema["config_schema"].(record)["properties"].(record)["copies"]
	empty := s.request("GET", base+"intake-draft", nil, true, 200)
	if copies != withOptions || empty["contract_sha256"] != schema["contract_sha256"] || empty["pack_lock_sha256"] != r.lock || empty["revision"] != float64(0) {
		t.Fatalf("wrong schema or draft for %s", r.wf)
	}
	put := editing(empty)
	if copies {
		put["config"] = record{"copies": 2}
	}
	put["sample_rows"] = []record{{"row_id": "r", "cells": record{"sample": "A", "fragments": strconv.Itoa(r.count)}}}
	r.draft = s.request("PUT", base+"intake-draft", put, true, 200)
	if withOptions {
		scan := record{"root_id": "intake", "draft_id": r.draft["draft_id"], "contract_sha256": r.draft["contract_sha256"], "base_revision": r.draft["revision"]}
		s.request("POST", "intake-scans", scan, true, 200)
		scan["draft_id"] = "foreign"
		s.request("POST", "intake-scans", scan, true, 409)
	}
	inputs := editing(r.draft)
	inputs["config"], inputs["mode"], inputs["samples"] = put["config"], "issue_snapshot", []record{{"sample": "A", "fragments": r.count}}
	snap := s.request("POST", base+"validate", inputs, false, 200)
	create := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": r.wf}
	if withOptions {
		s.request("POST", countAPI+"runs", create, false, 409)
	}
	run := s.request("POST", base+"runs", create, false, 200)["run"].(record)
	r.id = run["run_id"].(string)
	s.request("POST", "runs/"+r.id+"/preflight", record{"expected_run_revision": run["revision"]}, false, 200)
}

func (r counterRun) handoff(t *testing.T, s serviceTest, gen string) record {
	t.Helper()
	path := "runs/" + r.id + "/"
	h := s.request("GET", path+"generations/"+gen+"/handoff", nil, false, 200)
	var bundle pack.BundleHandoff
	requireOK(t, json.Unmarshal([]byte(h["bundle_json"].(string)), &bundle))
	metrics := s.request("GET", path+"qc-metrics?generation_id="+gen, nil, false, 200)["metrics"].([]any)
	if bundle.Pack.ID != r.wf || bundle.Pack.Lock != r.lock || len(metrics) != 1 || metrics[0].(record)["value"] != strconv.Itoa(r.count) {
		t.Fatalf("wrong delivery for %s: %+v %v", r.wf, bundle.Pack, metrics)
	}
	return h
}

func TestExecutionPacksService(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	extra := extraPack(t)
	second := counterExecutionPack(t, s, d, extra)
	second.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	d.ExecutionPacks = []executionPack{second, second}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	if s.start() == nil {
		t.Fatal("duplicate execution pack accepted")
	}
	d.ExecutionPacks = []executionPack{second}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)

	// Reuse the same user, row ID and sample name. Both runs must deliver
	// the count and the exact Pack identity selected by their own draft.
	runs := []counterRun{
		{wf: "sample-count", lock: d.PackLockSHA256, count: 8},
		{wf: "extra-count", lock: extra.PackLockSHA256, count: 19},
	}
	for i := range runs {
		r := &runs[i]
		r.plan(t, s, i == 1)
		s.request("POST", "runs/"+r.id+"/start", initialTrace(), false, 200)
	}
	for _, r := range runs {
		gen := waitTrace(t, s, r.id, "succeeded")["current_generation_id"].(string)
		r.handoff(t, s, gen)
		if !reflect.DeepEqual(r.draft, s.request("GET", "workflows/"+r.wf+"/intake-draft", nil, true, 200)) {
			t.Fatalf("draft changed for %s", r.wf)
		}
	}
}

// Simulate a crash after sealing the plan and before the final SQL write.
// The old and new versions have an identical public form.
func TestExecutionPacksRestore(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	old := executionPack{executionSettings: d.executionSettings, RecoveryOnly: true}
	r := counterRun{wf: "sample-count", lock: old.PackLockSHA256, count: 8}
	r.plan(t, s, false)
	s.stop()
	db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
	requireOK(t, err)
	_, err = db.Exec("UPDATE runs SET state='validating' WHERE run_id=?", r.id)
	requireOK(t, err)
	requireOK(t, db.Close())

	dir2, _, _ := observationPack(t, "zero")
	writeFixture(t, dir2, "workflow.yaml", strings.Replace(readFixture(t, dir2, "workflow.yaml"), `version: "1.0.0"`, `version: "2.0.0"`, 1))
	current := counterExecutionPack(t, s, d, localPack{dir2, lockInputPack(t, dir2).LockDigest()})
	second := counterExecutionPack(t, s, d, extraPack(t))
	second.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	d.PackDir, d.PackLockSHA256, d.SiteProfile = current.PackDir, current.PackLockSHA256, current.SiteProfile
	d.ExecutionPacks = []executionPack{old}
	d.ExecutionPacks[0].RecoveryOnly = false
	requireOK(t, os.Rename(s.write(d), s.cfg))
	if s.start() == nil {
		t.Fatal("two current versions with one ID accepted")
	}
	d.ExecutionPacks = []executionPack{second}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	path := "runs/" + r.id
	status := func() record { return s.request("GET", path, nil, false, 200)["run"].(record) }
	st := status()
	if st["state"] != "validating" {
		t.Fatalf("missing version changed old Run: %v", st)
	}
	if v := s.request("POST", path+"/start", initialTrace(), false, 409); v["code"] != "SNAPSHOT_STALE" || v["issues"].([]any)[1].(record)["code"] != "PACK_VERSION_UNAVAILABLE" {
		t.Fatal(v)
	}
	b := counterRun{wf: "extra-count", lock: second.PackLockSHA256, count: 19}
	b.plan(t, s, true)
	s.request("POST", "runs/"+b.id+"/start", initialTrace(), false, 200)
	waitTrace(t, s, b.id, "succeeded")
	if !reflect.DeepEqual(st, status()) {
		t.Fatal("unrelated execution changed waiting Run")
	}
	s.stop()
	d.ExecutionPacks = append(d.ExecutionPacks, old)
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	st = status()
	if st["state"] != "planned" {
		t.Fatalf("sealed plan not recovered: %v", st)
	}
	if draft := s.request("GET", countAPI+"intake-draft", nil, true, 200); draft["pack_lock_sha256"] != current.PackLockSHA256 || draft["requires_pack_confirmation"] != true {
		t.Fatal("historical version became current")
	}
	start := initialTrace()
	start["expected_run_revision"] = st["revision"]
	s.request("POST", path+"/start", start, false, 200)
	gen := waitTrace(t, s, r.id, "succeeded")["current_generation_id"].(string)
	h := s.request("GET", path+"/generations/"+gen+"/handoff", nil, false, 200)
	var got pack.BundleHandoff
	requireOK(t, json.Unmarshal([]byte(h["bundle_json"].(string)), &got))
	if got.Pack.Lock != r.lock {
		t.Fatal("delivery changed Pack on recovery")
	}
}

func referencePair(t *testing.T) (serviceTest, deployment) {
	t.Helper()
	dir, _ := inputPack(t, false)
	other, _ := inputPack(t, false)
	writeFixture(t, other, "workflow.yaml", strings.Replace(readFixture(t, other, "workflow.yaml"), "id: sample-count", "id: extra-count", 1))
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	t.Cleanup(s.stop)
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	second := counterExecutionPack(t, s, d, localPack{other, lockInputPack(t, other).LockDigest()})
	d.ExecutionPacks = []executionPack{second}
	return s, d
}

// Both packs select the same synthetic v1 file. Only the second selects v2.
// A third site revision is not selected by either.
func TestExecutionPacksReferences(t *testing.T) {
	s, d := referencePair(t)
	for _, version := range []string{"v1", "v2", "v3"} {
		d.References = append(d.References, sequenceRef(t, s.volumes[safefs.Reference], version))
	}
	d.ReferenceRevisions = []string{"v1"}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	if items := s.request("GET", "workflows/extra-count/reference-profiles", nil, false, 200)["profiles"].([]any); len(items) != 0 {
		t.Fatal("additional Pack implicitly received the site's references")
	}
	s.stop()
	d.ExecutionPacks[0].ReferenceRevisions = []string{"v1", "v2"}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	for wf, n := range map[string]int{"sample-count": 1, "extra-count": 2} {
		profiles := s.request("GET", "workflows/"+wf+"/reference-profiles", nil, false, 200)["profiles"].([]any)
		if len(profiles) != n {
			t.Fatalf("%s: %v", wf, profiles)
		}
		for i, p := range profiles {
			if p.(record)["manifest_sha256"] != d.References[i].ClosureSHA256 {
				t.Fatalf("%s: %v", wf, p)
			}
		}
	}
	db := controlSQL{serviceDB(t, s.volumes[safefs.Database]), t}
	defer func() { _ = db.Close() }()
	if db.count("SELECT count(*) FROM reference_revisions") != 2 {
		t.Fatal("unexpected site revision inventory")
	}
}

// A single MCP session can change workflows between pages. The cursor
// advances the selected workflow's view, never a site-wide inventory.
func TestMCPReferencePages(t *testing.T) {
	s, d := referencePair(t)
	second := &d.ExecutionPacks[0]
	for i := range 201 {
		version := "v" + strconv.Itoa(i)
		// The second HTTP page fits the client but exceeds the escaped MCP envelope.
		if i >= 100 && i < 200 {
			version += strings.Repeat("a", 100)
		}
		d.References = append(d.References, sequenceRef(t, s.volumes[safefs.Reference], version))
		second.ReferenceRevisions = append(second.ReferenceRevisions, version)
	}
	d.ReferenceRevisions = []string{"v0"}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	client := parameterSession(t, s, "read-only", s.token)
	read := draftTool(t, client)
	first := read("extra-count", "get_pack_contract", nil)
	page := first["listCompatibleReferenceProfiles"].(record)
	cursor, ok := page["next_cursor"].(string)
	if !ok || page["complete"] != false || len(page["profiles"].([]any)) != 100 {
		t.Fatal("expected more than one page")
	}
	primary := read("sample-count", "get_pack_contract", nil)["listCompatibleReferenceProfiles"]
	if !pack.EqualJSON(primary, s.request("GET", countAPI+"reference-profiles", nil, true, 200)) {
		t.Fatal("primary Pack received the other Pack's references")
	}
	nextPage := func(wf string) record {
		return callMCPTool(t, client, "get_pack_contract", record{"workflow_id": wf, "cursor": cursor})
	}
	if other := nextPage("sample-count")["listCompatibleReferenceProfiles"].(record); len(other["profiles"].([]any)) != 0 {
		t.Fatal("a cursor from another Pack exposed unselected references")
	}
	found := len(page["profiles"].([]any))
	for !page["complete"].(bool) {
		cursor = page["next_cursor"].(string)
		next := nextPage("extra-count")
		page = next["listCompatibleReferenceProfiles"].(record)
		rows := page["profiles"].([]any)
		if len(rows) == 0 || found == 100 && len(rows) >= 100 {
			t.Fatal("expected a smaller nonempty page")
		}
		for _, item := range rows {
			if found >= len(d.References) || item.(record)["reference_profile_revision_id"] != d.References[found].Version {
				t.Fatal("missing, repeated or reordered revision", found)
			}
			found++
		}
		for _, key := range []string{"getWorkflow", "getWorkflowSchema"} {
			if !pack.EqualJSON(first[key], next[key]) {
				t.Fatalf("pagination changed %s", key)
			}
		}
	}
	if found != len(d.References) {
		t.Fatal("incomplete inventory", found)
	}
	last := s.request("GET", "workflows/extra-count/reference-profiles?cursor="+cursor, nil, true, 200)
	if !pack.EqualJSON(page, last) || !pack.EqualJSON(last, s.cli("", "ref", "list", "extra-count", "--cursor", cursor)) {
		t.Fatal("MCP, CLI and HTTP returned different final pages")
	}

}

func TestExecutionPacksShareSIF(t *testing.T) {
	f := setupControl(t)
	dir := t.TempDir()
	image := runner.TaskImage{Image: filepath.Join(dir, "shared.sif"), SHA256: pack.Digest([]byte("fixture"))}
	writeFixture(t, dir, "shared.sif", "fixture")
	tool := filepath.Join(t.TempDir(), "apptainer")
	requireOK(t, os.WriteFile(tool, []byte("#!/bin/sh\nexit 1\n"), 0700))
	makePack := func(id, process string) executionPack {
		t.Helper()
		root, _, _ := observationPack(t, "zero")
		decl := strings.NewReplacer(
			"id: sample-count", "id: "+id,
			"driver: custom", "driver: nextflow\n  output_mode: files",
			"resume_capability: none", "resume_capability: nextflow",
			"role: counts, glob:", "role: counts, process: "+process+", glob:",
		).Replace(readFixture(t, root, "workflow.yaml"))
		writeFixture(t, root, "workflow.yaml", decl)
		ast := lockInputPack(t, root)
		site := f.driver.Site
		site.Engine, site.Runtime, site.Entry = "nextflow", "apptainer", filepath.Join(root, ast.Entrypoint())
		site.ApptainerPath = tool
		site.TaskImages = map[string]runner.TaskImage{process: image}
		writeFixture(t, root, "site.json", site)
		return executionPack{executionSettings: executionSettings{localPack: localPack{root, ast.LockDigest()}, SiteProfile: filepath.Join(root, "site.json")}}
	}
	first, second := makePack("first", "ONE"), makePack("second", "TWO")
	d := deployment{executionSettings: first.executionSettings, ExecutionPacks: []executionPack{second}}

	fd, err := unix.InotifyInit1(unix.IN_NONBLOCK | unix.IN_CLOEXEC)
	requireOK(t, err)
	defer func() { _ = unix.Close(fd) }()
	_, err = unix.InotifyAddWatch(fd, image.Image, unix.IN_OPEN|unix.IN_ACCESS|unix.IN_CLOSE_NOWRITE)
	requireOK(t, err)
	for load := range 2 {
		c, refs, err := d.executors(t.Context(), f.roots, nil)
		requireOK(t, err)
		requireOK(t, bindExecutors(t.Context(), f.db, &c, refs))
		if len(c.Runs.Versions.ByLock) != 2 || !c.Environment.Offline || c.Environment.Containers != 1 || c.Environment.Available != 1 {
			t.Fatalf("incomplete site admission: %+v", c.Environment)
		}
		// Opening and closing on each visit also separates consecutive reads
		// so inotify cannot coalesce accesses from different probes.
		var buf [32 * unix.SizeofInotifyEvent]byte
		n, err := unix.Read(fd, buf[:])
		requireOK(t, err)
		events := make([]unix.InotifyEvent, n/unix.SizeofInotifyEvent)
		_, err = binary.Decode(buf[:n], binary.NativeEndian, events)
		requireOK(t, err)
		var masks []uint32
		for _, event := range events {
			masks = append(masks, event.Mask)
		}
		want := []uint32{unix.IN_OPEN, unix.IN_ACCESS, unix.IN_CLOSE_NOWRITE, unix.IN_OPEN, unix.IN_CLOSE_NOWRITE}
		if !reflect.DeepEqual(masks, want) {
			t.Fatalf("load %d: got SIF events %v, want %v", load, masks, want)
		}
	}
	requireOK(t, os.Remove(tool))
	if _, _, err := d.executors(t.Context(), f.roots, nil); err == nil || strings.Contains(err.Error(), tool) {
		t.Fatalf("missing site executable should fail admission without disclosing its path: %v", err)
	}
}

func TestApptainerEnvironment(t *testing.T) {
	ambient := t.TempDir()
	requireOK(t, os.WriteFile(filepath.Join(ambient, "apptainer"), []byte("#!/bin/sh\nexit 0\n"), 0700))
	dir := t.TempDir()
	writeFixture(t, dir, "test.sif", "fixture")
	ref := runner.TaskImage{Image: filepath.Join(dir, "test.sif"), SHA256: pack.Digest([]byte("fixture"))}
	for _, name := range []string{"../../packs/sample-count", bulkDir} {
		root, err := openReference(name)
		requireOK(t, err)
		ast, err := pack.Compile(root)
		requireOK(t, root.Close())
		requireOK(t, err)
		hooks, err := fixtureSite(ast)
		requireOK(t, err)
		t.Run(ast.Driver(), func(t *testing.T) {
			site := runner.Site{Engine: ast.Driver(), Runtime: "apptainer", Program: "/bin/sh", Config: hooks.Processes}
			if site.Engine == "nextflow" {
				site.TaskImages = map[string]runner.TaskImage{"COUNT": ref}
			} else {
				site.Image, site.ImageSHA = ref.Image, ref.SHA256
			}
			regular, noexec := safefs.Mount{}, safefs.Mount{NoExec: true}
			check := func(work safefs.Mount) bool {
				t.Helper()
				env := environment(t.Context(), site, work, ast, hooks, new(runner.ImageAdmission))
				if env.Containers != 1 || env.Offline != (env.Available == 1) {
					t.Fatal(env)
				}
				return env.Offline
			}
			// A host may already have a system installation. Its result must
			// be independent of the personal search path in both directions.
			t.Setenv("PATH", t.TempDir())
			system := check(regular)
			t.Setenv("PATH", ambient)
			if check(regular) != system {
				t.Fatal("ambient apptainer changed site readiness")
			}
			if check(noexec) != system {
				t.Fatal("work mount changed system installation readiness")
			}
			site.ApptainerPath = filepath.Join(t.TempDir(), "apptainer")
			requireOK(t, os.WriteFile(site.ApptainerPath, []byte("#!/bin/sh\nexit 0\n"), 0700))
			if !check(regular) {
				t.Fatal("site installation unavailable")
			}
			if check(noexec) != (site.Engine != "nextflow") {
				t.Fatal("only the private Nextflow launcher needs an executable work mount")
			}
			t.Run("host-program", func(t *testing.T) {
				host := site
				if host.Engine != "nextflow" {
					host.Runtime = "local"
				}
				host.Program = filepath.Join(t.TempDir(), "program")
				requireOK(t, os.WriteFile(host.Program, nil, 0600))
				for _, mode := range []os.FileMode{0700, 0600, 0601} {
					requireOK(t, os.Chmod(host.Program, mode))
					// A privileged process may execute a 0601 file even though its ordinary owner cannot.
					want := unix.Access(host.Program, unix.X_OK) == nil
					env := environment(t.Context(), host, regular, ast, hooks, new(runner.ImageAdmission))
					if env.Offline != want {
						t.Errorf("%s program %04o: offline=%t, want X_OK=%t", host.Runtime, mode, env.Offline, want)
					}
				}
			})
			requireOK(t, os.Remove(site.ApptainerPath))
			if check(regular) {
				t.Fatal("missing site installation fell back to another executable")
			}
			if site.Engine == "nextflow" {
				site.Runtime = "docker"
				if !check(noexec) {
					t.Fatal("Docker incorrectly required the private Apptainer launcher")
				}
			}
		})
	}
}

// A reserved Attempt must survive polling while its Pack is absent. Retrying
// its original request can still return the receipt without launching anything.
func TestExecutionPacksQueued(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	i, err := f.svc.Reserve(ctx, f.p, f.plan)
	requireOK(t, err)
	reads := 0
	v := &lifecycle.Versions{Control: f.disk.Control, Load: func(ctx context.Context, id string) (lifecycle.Snapshot, error) {
		reads++
		return f.db.RunBinding(ctx, id)
	}}
	svc := f.svc
	svc.Versions = v
	x := &lifecycle.Executor{Store: f.db, Versions: v, Disk: f.disk, Local: f.driver}
	requireOK(t, svc.Recover(ctx, nil))
	for range 3 {
		requireOK(t, x.Poll(ctx))
	}
	st := f.state(t)
	if reads != 1 || st.Phase != "queued" || st.Attempt.Phase != "reserved" || st.Attempt.Intent != i {
		t.Fatalf("waiting Attempt changed, snapshot reads %d, phase %s", reads, st.Phase)
	}
	retry, err := x.Start(ctx, f.p, f.runID, f.plan.Key, "", "", f.plan.Revision)
	requireOK(t, err)
	if retry != i {
		t.Fatal("lost original receipt")
	}
	requireOK(t, svc.Cancel(ctx, f.p, f.runID, st.Revision, "stop"))
	requireOK(t, x.Poll(ctx))
	if f.state(t).Phase != "cancelled" {
		t.Fatal("offline Pack prevented cancellation")
	}
}

// Retrying a creation request consumes no new snapshot. Only the user, key,
// workflow and immutable snapshot identify the receipt, even after an upgrade.
func TestExecutionPacksCreationReceipt(t *testing.T) {
	for _, mode := range []string{"recovery-only", "new-contract"} {
		t.Run(mode, func(t *testing.T) {
			dir, _, _ := observationPack(t, "zero")
			s, saved := startCatalogService(t, dir)
			defer s.stop()
			var d deployment
			requireOK(t, loadConfig(s.cfg, &d))
			old := executionPack{executionSettings: d.executionSettings, RecoveryOnly: true}
			issue := func(key string) record {
				data := editing(saved)
				data["mode"], data["samples"] = "issue_snapshot", []record{{"sample": "A", "fragments": 8}}
				v := s.request("POST", countAPI+"validate", data, false, 200)
				return record{"snapshot_id": v["snapshot_id"], "snapshot_sha256": v["snapshot_sha256"], "create_key": key}
			}
			req, unused := issue("receipt"), issue("unused")
			original := s.request("POST", countAPI+"runs", req, false, 200)["run"].(record)
			s.stop()
			other := extraPack(t)
			next := counterExecutionPack(t, s, d, other)
			d.PackDir, d.PackLockSHA256, d.SiteProfile = next.PackDir, next.PackLockSHA256, next.SiteProfile
			d.ExecutionPacks = []executionPack{old}
			if mode == "new-contract" {
				writeFixture(t, other.PackDir, "workflow.yaml", strings.Replace(readFixture(t, other.PackDir, "workflow.yaml"), "id: extra-count", "id: sample-count", 1))
				nextWF := lockInputPack(t, other.PackDir)
				if pack.Digest(nextWF.Projection()) == saved["contract_sha256"] {
					t.Fatal("test requires a changed contract")
				}
				d.PackLockSHA256 = nextWF.LockDigest()
			}
			requireOK(t, os.Rename(s.write(d), s.cfg))
			s.restart()
			if got := s.request("POST", countAPI+"runs", req, false, 200)["run"]; !reflect.DeepEqual(original, got) {
				t.Fatalf("creation receipt changed: %v", got)
			}
			s.request("POST", countAPI+"runs", unused, false, 409)
			s.request("POST", "workflows/extra-count/runs", req, false, 409)
			s.request("POST", countAPI+"runs", record{"snapshot_id": req["snapshot_id"], "snapshot_sha256": strings.Repeat("0", 64), "create_key": req["create_key"]}, false, 409)
			db := controlSQL{serviceDB(t, s.volumes[safefs.Database]), t}
			defer func() { _ = db.Close() }()
			if db.count("SELECT count(*) FROM runs") != 1 || db.count("SELECT count(*) FROM run_attempts") != 0 {
				t.Fatal("replay created new work")
			}
		})
	}
}
