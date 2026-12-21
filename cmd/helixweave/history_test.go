package main

import (
	"fmt"
	"path/filepath"
	"testing"
)

func TestResumeSampleSearchAcrossNewRuns(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	d := s.request("GET", path, nil, false, 200)
	put := editing(d)
	var rows, samples []record
	for i := 1; i <= 21; i++ {
		name := fmt.Sprintf("S%02d", i)
		rows = append(rows, record{"row_id": name, "cells": record{"sample": name, "fragments": "7"}})
		samples = append(samples, record{"sample": name, "fragments": 7})
	}
	put["sample_rows"] = rows
	d = s.request("PUT", path, put, true, 200)
	create := func(key string) string {
		validate := editing(d)
		validate["mode"], validate["samples"] = "issue_snapshot", samples
		snap := s.request("POST", countAPI+"validate", validate, false, 200)
		return s.request("POST", countAPI+"runs", record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": key}, false, 200)["run"].(record)["run_id"].(string)
	}
	search := func(query string, cursor any, want int) record {
		q := record{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "sample_query": query}
		if cursor != nil {
			q["cursor"] = cursor
		}
		return s.request("POST", "intake-scans", q, false, want)
	}
	empty := search("", nil, 200)
	old := create("older")
	tail := search("", empty["next_cursor"], 200)
	if len(tail["saved_samples"].([]any)) != 1 || tail["has_runs"] != false || tail["next_cursor"] != nil {
		t.Fatal("new run appeared in draft-only search")
	}
	first := search("", nil, 200)
	create("during-draft")
	second := search("", first["next_cursor"], 200)
	cursor := second["next_cursor"]
	if cursor == nil {
		t.Fatal("missing cursor into saved Run")
	}
	create("newer")
	search("other", cursor, 422)
	last := search("", cursor, 200)
	count := 0
	for _, page := range []record{first, second, last} {
		for _, raw := range page["saved_samples"].([]any) {
			row := raw.(record)
			if count < 21 && row["run_id"] != nil || count >= 21 && row["run_id"] != old || row["record"] != float64(count%21+1) {
				t.Fatal(count, row)
			}
			count++
		}
	}
	if count != 42 || last["next_cursor"] != nil {
		t.Fatal("skipped or repeated a saved sample", count)
	}
	fresh := search("", nil, 200)
	if search("", fresh["next_cursor"], 200)["saved_samples"].([]any)[1].(record)["run_id"] == old {
		t.Fatal("new search excluded newer runs")
	}
	put = editing(d)
	put["sample_rows"] = rows
	d = s.request("PUT", path, put, true, 200)
	search("", cursor, 422)
}
