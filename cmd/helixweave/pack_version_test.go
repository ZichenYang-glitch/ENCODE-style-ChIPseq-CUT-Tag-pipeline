package main

import (
	"io"
	"net/http"
	"os"
	"reflect"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// A change of the installed version need not change the public form.
func TestPackVersionBinding(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	original := readFixture(t, dir, "workflow.yaml")
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const draftPath = countAPI + "intake-draft"
	get := func() record { return s.request("GET", draftPath, nil, true, 200) }
	empty := get()
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	swap := func(version string) {
		t.Helper()
		s.stop()
		writeFixture(t, dir, "workflow.yaml", strings.Replace(original, `version: "1.0.0"`, `version: "`+version+`"`, 1))
		wf := lockInputPack(t, dir)
		if wf.Version() != version || pack.Digest(wf.Projection()) != empty["contract_sha256"] {
			t.Fatal("fixture changed form")
		}
		d.PackLockSHA256 = pack.Digest(wf.Lock())
		requireOK(t, os.Rename(s.write(d), s.cfg))
		s.restart()
	}
	put := editing(empty)
	put["sample_rows"] = []record{{"row_id": "r", "cells": record{"sample": "A", "fragments": "8"}}}
	swap("2.0.0")
	s.request("PUT", draftPath, put, true, 409)
	swap("1.0.0")
	saved := s.request("PUT", draftPath, put, true, 200)
	validate := editing(saved)
	validate["mode"], validate["samples"] = "issue_snapshot", []record{{"sample": "A", "fragments": 8}}
	create := func(key string) record {
		snap := s.request("POST", countAPI+"validate", validate, false, 200)
		return record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": key}
	}
	started, unused := create("first"), create("second")
	run := s.request("POST", countAPI+"runs", started, false, 200)["run"].(record)
	path := "runs/" + run["run_id"].(string)
	db := controlSQL{serviceDB(t, s.volumes[safefs.Database]), t}
	defer func() { _ = db.Close() }()
	swap("2.0.0")
	blocked := get()
	if blocked["requires_pack_confirmation"] != true || blocked["pack_lock_sha256"] != d.PackLockSHA256 || blocked["pack_version"] != "2.0.0" || !reflect.DeepEqual(blocked["sample_rows"], saved["sample_rows"]) {
		t.Fatal("unmarked or lost old draft")
	}
	patch := record{"schema_version": "intake-patch-v1", "agent_id": "agent", "proposal_id": "p", "draft_id": saved["draft_id"], "base_revision": saved["revision"], "contract_sha256": saved["contract_sha256"], "commands": []record{{"type": "remove_rows", "row_ids": []string{"r"}}}}
	edit := editing(saved)
	edit["sample_rows"] = []record{}
	s.request("PUT", draftPath, edit, true, 409)
	s.request("PUT", draftPath, patch, false, 409)
	s.request("POST", countAPI+"validate", validate, false, 409)
	s.request("POST", countAPI+"runs", unused, false, 409)
	if !reflect.DeepEqual(run, s.request("POST", countAPI+"runs", started, false, 200)["run"]) {
		t.Fatal("lost creation receipt")
	}
	pre := record{"expected_run_revision": run["revision"]}
	s.request("POST", path+"/preflight", pre, false, 409)
	if !reflect.DeepEqual(run, s.request("GET", path, nil, false, 200)["run"]) || !reflect.DeepEqual(blocked, get()) {
		t.Fatal("changed run or draft before confirmation")
	}
	accept := record{"draft_id": blocked["draft_id"], "base_revision": blocked["revision"], "contract_sha256": blocked["contract_sha256"], "confirm_pack_lock_sha256": d.PackLockSHA256}
	s.request("PUT", draftPath, accept, false, 403)
	accept["sample_rows"] = []record{}
	s.request("PUT", draftPath, accept, true, 422)
	delete(accept, "sample_rows")
	swap("3.0.0")
	s.request("PUT", draftPath, accept, true, 409)
	swap("1.0.0")
	if !reflect.DeepEqual(saved, get()) {
		t.Fatal("rollback lost original draft")
	}
	swap("2.0.0")
	confirmed := s.request("PUT", draftPath, accept, true, 200)
	if confirmed["requires_pack_confirmation"] == true || confirmed["revision"] != saved["revision"].(float64)+1 || confirmed["draft_id"] != saved["draft_id"] || !reflect.DeepEqual(saved["sample_rows"], confirmed["sample_rows"]) {
		t.Fatal("confirmation changed inputs")
	}
	s.request("PUT", draftPath, accept, true, 409)
	s.request("PUT", draftPath, edit, true, 409)
	if db.count("SELECT count(*) FROM runs") != 1 || db.count("SELECT count(*) FROM run_attempts") != 0 || db.count("SELECT count(*) FROM input_snapshots WHERE kind='snapshot'") != 2 {
		t.Fatal("confirmation created a snapshot or execution")
	}
	s.stop()
	s.restart()
	if !reflect.DeepEqual(confirmed, get()) {
		t.Fatal("confirmation not durable")
	}
	validate["base_revision"] = confirmed["revision"]
	next := s.request("POST", countAPI+"runs", create("next"), false, 200)["run"].(record)
	id := next["run_id"].(string)
	path = "runs/" + id
	s.request("POST", path+"/preflight", record{"expected_run_revision": next["revision"]}, false, 200)
	swap("3.0.0")
	s.request("POST", path+"/start", initialTrace(), false, 409)
	if db.count("SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("a different pack launched the frozen plan")
	}
	swap("2.0.0")
	s.request("POST", path+"/start", initialTrace(), false, 200)
	generation := waitTrace(t, s, id, "succeeded")["current_generation_id"].(string)
	// A historical download belongs to the generation even if the active
	// version changes. Compare the content and its handoff on both sides.
	inspect := func() record {
		t.Helper()
		req, err := http.NewRequestWithContext(t.Context(), "GET", s.origin+"/api/v1/"+path+"/artifacts/counts/download?generation_id="+generation, nil)
		requireOK(t, err)
		req.Header.Set("Authorization", "Bearer "+s.token)
		res, err := http.DefaultClient.Do(req)
		requireOK(t, err)
		defer func() { _ = res.Body.Close() }()
		bytes, err := io.ReadAll(res.Body)
		requireOK(t, err)
		if res.StatusCode != 200 || res.Header.Get("Content-Disposition") != "attachment" || string(bytes) != "fragments\n8\n" {
			t.Fatalf("historical download %d, disposition %q, %q", res.StatusCode, res.Header.Get("Content-Disposition"), bytes)
		}
		handoff := s.request("GET", path+"/generations/"+generation+"/handoff", nil, false, 200)
		for _, resource := range []string{"artifacts", "qc-metrics"} {
			page := s.request("GET", path+"/"+resource+"?generation_id="+generation, nil, false, 200)
			if page["run_id"] != id || page["generation_id"] != generation || page["manifest_sha256"] != handoff["manifest_sha256"] {
				t.Fatal("result belongs to a different publication", resource, page)
			}
		}
		return handoff
	}
	originalHandoff := inspect()
	// The same user owns both runs. A valid generation from one must not
	// resolve under the other, even after the successful download above.
	other := "runs/" + run["run_id"].(string)
	for _, suffix := range []string{
		"/artifacts?generation_id=" + generation,
		"/qc-metrics?generation_id=" + generation,
		"/artifacts/counts/download?generation_id=" + generation,
		"/generations/" + generation + "/handoff",
	} {
		s.request("GET", other+suffix, nil, false, 404)
	}
	swap("3.0.0")
	if !reflect.DeepEqual(originalHandoff, inspect()) || db.count("SELECT count(*) FROM run_attempts") != 1 {
		t.Fatal("historical delivery changed with the active version")
	}
}
