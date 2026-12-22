package main

import (
	"database/sql"
	"encoding/json"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestSampleAnnotationHandoff(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	get := func() record { return s.request("GET", path, nil, true, 200) }
	draft := get()
	notes := record{"source_id": "001", "batch_id": "B01", "display_name": "蓝组", "cell_type": "Type-A", "experiment_type": "Demo", "condition": "baseline"}
	rows := []record{
		{"row_id": "r1", "cells": record{"sample": "S1", "fragments": "8"}, "annotations": notes},
		{"row_id": "r2", "cells": record{"sample": "S2", "fragments": "22"}},
	}
	body := editing(draft)
	body["sample_rows"] = rows
	draft = s.request("PUT", path, body, true, 200)
	saved := get()["sample_rows"].([]any)
	if !pack.EqualJSON(saved[0].(record)["annotations"], notes) || saved[1].(record)["annotations"] != nil {
		t.Fatal("annotations changed during draft round-trip")
	}
	validate := editing(draft)
	validate["mode"], validate["samples"] = "issue_snapshot", []record{{"sample": "S1", "fragments": 8}, {"sample": "S2", "fragments": 22}}
	snap := s.request("POST", countAPI+"validate", validate, false, 200)
	st := s.cli("", "run", "submit", "sample-count", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
	id, gen := st["run_id"].(string), st["current_generation_id"].(string)
	// Later changes, including reuse of the same row IDs, cannot alter the frozen copy.
	rows[0]["annotations"] = record{"display_name": "edited later"}
	body = editing(draft)
	body["sample_rows"] = rows
	s.request("PUT", path, body, true, 200)
	// Give a second test account read access to the result, not the draft.
	member := s.request("POST", "auth/accounts", record{"username": "reader", "password": "member-pass"}, true, 200)["account"].(record)["user_id"].(string)
	s.stop()
	db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
	requireOK(t, err)
	acl, err := json.Marshal(record{member: auth.Read})
	requireOK(t, err)
	_, err = db.Exec("UPDATE runs SET acl_json=? WHERE run_id=?", string(acl), id)
	requireOK(t, err)
	requireOK(t, db.Close())
	readerToken := s.cli("", "auth", "token", "--username", "reader", "--scopes", "read", "--config", s.cfg)["token"].(string)
	reader, err := httpapi.NewClient(s.origin, readerToken)
	requireOK(t, err)
	s.restart()
	_, err = reader.Command(t.Context(), []string{"bundle", "handoff", id, "--generation", gen})
	requireOK(t, err)
	if _, err = reader.Command(t.Context(), []string{"bundle", "handoff", id, "--generation", gen, "--with-sample-annotations"}); err == nil || err.Error() != "SCOPE_INSUFFICIENT" {
		t.Fatal("shared result disclosed sample details", err)
	}
	ordinary := s.cli("", "bundle", "handoff", id)
	if _, ok := ordinary["sample_annotations"]; ok {
		t.Fatal("ordinary handoff included private sample information")
	}
	view := s.cli("", "bundle", "handoff", id, "--generation", gen, "--with-sample-annotations")
	want := []any{record{"row_id": "r1", "sample_id": "S1", "annotations": notes}, record{"row_id": "r2", "sample_id": "S2", "annotations": record{}}}
	if !pack.EqualJSON(view["sample_annotations"], want) || view["bundle_json"] != ordinary["bundle_json"] || view["manifest_sha256"] != ordinary["manifest_sha256"] {
		t.Fatal("wrong annotations or canonical byte drift")
	}
	generation := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", gen)
	inspected := s.cli("", "bundle", "inspect", generation, "--manifest-sha256", view["manifest_sha256"].(string))
	raw, err := json.Marshal(inspected)
	requireOK(t, err)
	if !pack.EqualJSON(inspected["samples"].(record)["samples"], []any{"S1", "S2"}) || strings.Contains(string(raw), "蓝组") {
		t.Fatal("descriptions reached the scientific documents")
	}
}
