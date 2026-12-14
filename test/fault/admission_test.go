//go:build faultinject

package fault_test

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func projectionsAndAdmission(t *testing.T) {
	t.Run("trusted-reindex", reindex)
	t.Run("96-row-CAS-publish", scale)
	t.Run("credential-and-patch-admission", admission)
	t.Run("root-and-scheduler-admission", sitePolicy)
}

const workflow = "workflows/sample-count/"

func (f *fixture) api(t *testing.T, h http.Handler, method, path string, body object) object {
	t.Helper()
	var raw []byte
	if body != nil {
		raw = encoded(t, body)
	}
	w := response(h, f.request(t.Context(), method, path, raw))
	checkResponse(t, w, 200, "")
	var out object
	must(t, json.Unmarshal(w.Body.Bytes(), &out))
	return out
}
func scale(t *testing.T) {
	f := newFixture(t)
	h := f.handler(t, nil)
	ctx, cancel := context.WithTimeout(t.Context(), 30*time.Second)
	defer cancel()
	path := workflow + "intake-draft"
	d := f.api(t, h, "GET", path, nil)
	var rows, samples []object
	for n := 1; n <= 96; n++ {
		label := fmt.Sprintf("S%03d", n)
		rows = append(rows, object{"row_id": "row-" + label, "cells": object{"sample": label, "fragments": strconv.Itoa(n)}})
		samples = append(samples, object{"sample": label, "fragments": n})
	}
	changes := object{"base_revision": d["revision"], "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "sample_rows": rows, "config": object{}, "options": object{}}
	first := encoded(t, changes)
	rows[0]["row_id"] = "alternative"
	second := encoded(t, changes)
	put := func(raw []byte) error {
		w := response(h, f.request(ctx, "PUT", path, raw))
		if w.Code == 200 {
			return nil
		}
		if w.Code == 409 && bytes.Contains(w.Body.Bytes(), []byte("REVISION_CONFLICT")) {
			return run.ErrConflict
		}
		return fmt.Errorf("draft CAS: %d %s", w.Code, w.Body)
	}
	errs := race(func() error { return put(first) }, func() error { return put(second) })
	if (errs[0] == nil) == (errs[1] == nil) || !errors.Is(errors.Join(errs...), run.ErrConflict) {
		t.Fatal("CAS results", errs)
	}
	saved := f.api(t, h, "GET", path, nil)
	if saved["revision"] != float64(1) || len(saved["sample_rows"].([]any)) != 96 {
		t.Fatal("incomplete draft")
	}
	firstRow := saved["sample_rows"].([]any)[0].(object)["row_id"]
	if errs[0] == nil && firstRow != "row-S001" || errs[1] == nil && firstRow != "alternative" {
		t.Fatal("persisted draft differs from winning edit", firstRow)
	}
	validate := object{"mode": "shadow", "config": object{}, "options": object{}, "samples": samples, "draft_id": d["draft_id"], "base_revision": 1, "contract_sha256": d["contract_sha256"]}
	if v := f.api(t, h, "POST", workflow+"validate", validate); v["valid"] != true || v["snapshot_id"] != nil {
		t.Fatal(v)
	}
	validate["mode"] = "issue_snapshot"
	snap := f.api(t, h, "POST", workflow+"validate", validate)
	rec := f.api(t, h, "POST", workflow+"runs", object{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "scale"})["run"].(object)
	id := rec["run_id"].(string)
	route := "runs/" + id + "/"
	plan := f.api(t, h, "POST", route+"preflight", object{"expected_run_revision": rec["revision"]})["run"].(object)
	started := f.api(t, h, "POST", route+"start", object{"schema_version": "run-start-v1", "operation_key": "count", "expected_run_revision": plan["revision"], "parent_attempt_id": nil, "cache_envelope_sha256": nil, "mode": "initial"})
	// A reader uses the public paginated API while the writer drives the
	// installed engine through its ordinary controller polling entry point.
	done := make(chan error, 1)
	go func() {
		for {
			if err := f.worker.Poll(ctx); err != nil {
				done <- err
				return
			}
			var phase string
			if e := f.sql.QueryRowContext(ctx, "SELECT state FROM runs WHERE run_id=?", id).Scan(&phase); e != nil {
				done <- e
				return
			}
			switch phase {
			case "succeeded":
				done <- nil
				return
			case "failed", "cancelled", "retryable":
				done <- fmt.Errorf("terminal %s", phase)
				return
			}
			select {
			case <-ctx.Done():
				done <- ctx.Err()
				return
			case <-time.After(10 * time.Millisecond):
			}
		}
	}()
	reads := 0
	var readErr error
readLoop:
	for {
		w := response(h, f.request(ctx, "GET", "runs?limit=1", nil))
		if w.Code != 200 || !bytes.Contains(w.Body.Bytes(), []byte(id)) {
			readErr = fmt.Errorf("run list %d: %s", w.Code, w.Body)
			cancel()
			break
		}
		reads++
		select {
		case err := <-done:
			must(t, err)
			break readLoop
		case <-time.After(8 * time.Millisecond):
		}
	}
	if readErr != nil {
		t.Fatal(errors.Join(readErr, <-done))
	}
	detail := f.api(t, h, "GET", "runs/"+id, nil)
	g := detail["run"].(object)["current_generation_id"].(string)
	if len(detail["attempts"].([]any)) != 1 || detail["attempts"].([]any)[0].(object)["attempt_id"] != started["attempt_id"] || reads < 2 {
		t.Fatal("Attempt or concurrent reads missing")
	}
	base := "runs/" + id + "/generations/" + g
	must(t, verifyAt(f.disk.Results, base))
	sealed, err := pack.Read(f.volumes[safefs.Bundle], base+"/samples.json", 1<<20)
	must(t, err)
	var identities struct{ Samples []string }
	must(t, json.Unmarshal(sealed, &identities))
	if len(identities.Samples) != 96 {
		t.Fatal("sealed samples", len(identities.Samples))
	}
	for n, id := range identities.Samples {
		if id != samples[n]["sample"] {
			t.Fatal("sealed identity", n, id)
		}
	}
	cat := f.api(t, h, "GET", route+"artifacts?generation_id="+g, nil)
	metrics := f.api(t, h, "GET", route+"qc-metrics?generation_id="+g, nil)["metrics"].([]any)
	if len(cat["artifacts"].([]any)) != 1 || len(metrics) != 1 {
		t.Fatal("projection count")
	}
	metric := metrics[0].(object)
	if metric["value"] != "4656" || metric["unit"] != "count" || metric["source_artifact_id"] != "counts" {
		t.Fatal(metric)
	}
	w := response(h, f.request(ctx, "GET", route+"artifacts/counts/download?generation_id="+g, nil))
	checkResponse(t, w, 200, "")
	if strings.TrimSpace(w.Body.String()) != "fragments\n4656" {
		t.Fatal("published count", w.Body)
	}
	if f.count(t, "SELECT count(*) FROM security_audit_events WHERE event_key=?", "published/"+id+"/"+g) != 1 {
		t.Fatal("publish event count")
	}
}

func admission(t *testing.T) {
	f := newFixture(t)
	f.planned(t)
	ctx := t.Context()
	headers := make(chan http.Header, 1)
	sidecar := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		headers <- r.Header.Clone()
		w.Header().Set("Content-Type", "text/event-stream")
		fmt.Fprint(w, "data: done\n\n")
	}))
	defer sidecar.Close()
	slot, err := httpapi.NewRelay("test", sidecar.URL)
	must(t, err)
	h := f.handler(t, slot)
	path := workflow + "intake-draft"
	// planned seeded a normalized, pre-lock draft. Confirm it before
	// exercising payload validation and the proposal-only token.
	legacy := f.api(t, h, "GET", path, nil)
	original := f.api(t, h, "PUT", path, object{
		"draft_id": legacy["draft_id"], "base_revision": legacy["revision"],
		"contract_sha256": legacy["contract_sha256"], "confirm_pack_lock_sha256": f.ast.LockDigest(),
	})
	row := original["sample_rows"].([]any)[0].(object)["row_id"]
	cell := object{"type": "set_cell", "row_id": row, "column": "sample", "value": "A2"}
	patch := object{"draft_id": original["draft_id"], "base_revision": original["revision"], "contract_sha256": original["contract_sha256"], "agent_id": "test", "proposal_id": "review", "schema_version": "intake-patch-v1", "commands": []object{cell}}
	for _, tc := range []struct {
		name    string
		command object
		extra   bool
	}{
		{"path separator", object{"type": "set_cell", "row_id": row, "column": "sample", "value": "subdir/name"}, false},
		{"undeclared engine parameter", object{"type": "set_config", "path": []string{"engine_args"}, "value": "fixture"}, false},
		{"bypass validation", object{"type": "skip_validation"}, false},
		{"client approval", cell, true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			input := maps.Clone(patch)
			input["commands"] = []object{cell, tc.command}
			if tc.extra {
				input["confirmed"] = true
			}
			checkResponse(t, response(h, f.request(ctx, "PUT", path, encoded(t, input))), 422, "INVALID_REQUEST")
		})
	}
	raw := encoded(t, patch)
	r := f.request(ctx, "PUT", path, raw)
	r.Header.Del("X-CSRF-Token")
	checkResponse(t, response(h, r), 403, "SCOPE_INSUFFICIENT")
	r = f.request(ctx, "PUT", path, raw)
	r.Header.Set("Authorization", "Bearer "+f.browser.Value)
	checkResponse(t, response(h, r), 401, "UNAUTHORIZED")
	r = f.request(ctx, "GET", path, nil)
	r.Header.Del("Cookie")
	r.AddCookie(&http.Cookie{Name: "helixweave_session", Value: f.token.Value})
	checkResponse(t, response(h, r), 401, "UNAUTHORIZED")
	r = f.request(ctx, "PUT", path, raw)
	r.Header.Set("Authorization", "Bearer "+f.token.Value)
	preview := response(h, r)
	checkResponse(t, preview, 200, "")
	var result object
	must(t, json.Unmarshal(preview.Body.Bytes(), &result))
	if result["requires_human_approval"] != true {
		t.Fatal("absent preview barrier")
	}
	after := f.api(t, h, "GET", path, nil)
	if after["revision"] != original["revision"] || !bytes.Equal(encoded(t, after["sample_rows"]), encoded(t, original["sample_rows"])) {
		t.Fatal("proposal wrote draft")
	}

	must(t, f.db.PutUser(ctx, "other", "visitor", "unused", "member"))
	outsider, err := auth.NewToken("other", auth.Read|auth.Execute, time.Now(), time.Now().Add(time.Hour))
	must(t, err)
	must(t, f.db.PutSession(ctx, outsider.Record))
	// An unrelated but valid bearer cannot inherit the ambient owner's ACL.
	for _, method := range []string{"GET", "POST"} {
		target := "runs/" + f.start.Run
		var data []byte
		if method == "POST" {
			target += "/start"
			data = []byte("{}")
		}
		r = f.request(ctx, method, target, data)
		r.Header.Set("Authorization", "Bearer "+outsider.Value)
		checkResponse(t, response(h, r), 403, "SCOPE_INSUFFICIENT")
	}
	if f.count(t, "SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("unexpected Attempt")
	}
	raw = []byte(`{"context":[]}`)
	r = f.request(ctx, "POST", "agent-slots/test/runs", raw)
	relayed := response(h, r)
	checkResponse(t, relayed, 200, "")
	if relayed.Body.String() != "data: done\n\n" {
		t.Fatal("bad SSE body")
	}
	forwarded := <-headers
	for _, key := range []string{"Cookie", "Authorization", "X-CSRF-Token", "Origin"} {
		if forwarded.Get(key) != "" {
			t.Fatal("forwarded header", key)
		}
	}
	r = f.request(ctx, "POST", "agent-slots/test/runs", raw)
	r.Header.Set("Authorization", "Bearer "+f.token.Value)
	checkResponse(t, response(h, r), 403, "SCOPE_INSUFFICIENT")
	if len(headers) != 0 {
		t.Fatal("denied request reached relay")
	}
}
func sitePolicy(t *testing.T) {
	f := newFixture(t)
	f.planned(t)
	for _, mode := range []string{"scheduler-single-allocation", "scheduler-native", "slurm", "pbs"} {
		request := f.start
		request.Mode = mode
		if _, err := f.svc.Reserve(t.Context(), f.user, request); !errors.Is(err, run.ErrDenied) {
			t.Fatal(mode, err)
		}
	}
	if f.count(t, "SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("scheduler reserved a local Attempt")
	}
	const name = "example.txt"
	for _, role := range []safefs.Role{safefs.Work, safefs.Bundle} {
		must(t, f.volumes[role].Write(name, strings.NewReader(string(role)), false))
	}
	inside := filepath.Join(f.root, string(safefs.Work))
	for _, tc := range []struct{ alias, target string }{{"same-root", name}, {"other-root", filepath.Join(f.root, string(safefs.Bundle), name)}} {
		must(t, os.Symlink(tc.target, filepath.Join(inside, tc.alias)))
		if file, err := f.local.Work.Read(tc.alias); err == nil {
			file.Close()
			t.Fatal("accepted symbolic link", tc.alias)
		}
	}
	marker, err := pack.Read(f.local.Work, name, 64)
	must(t, err)
	if string(marker) != string(safefs.Work) {
		t.Fatal("wrong root")
	}
}
