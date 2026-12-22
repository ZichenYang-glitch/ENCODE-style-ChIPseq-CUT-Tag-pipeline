package main

import (
	"bytes"
	"encoding/json"
	"fmt"
	"maps"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"sync/atomic"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

const extraDraft = "workflows/extra-count/intake-draft"

func scanInputs(t *testing.T, n int) (string, string, []record) {
	t.Helper()
	root := t.TempDir()
	rows := make([]record, n)
	for i := range n {
		name := fmt.Sprintf("S%04d", i)
		writeFixture(t, root, name+".tsv", "test\n")
		rows[i] = record{"row_id": name, "cells": record{"sample": name}}
	}
	dir := genericSingleFilePack(t, true)
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "id: sample-count", "id: extra-count", 1))
	return root, dir, rows
}

func savedScanSite(t *testing.T, n int) (serviceTest, record, string) {
	t.Helper()
	root, dir, rows := scanInputs(t, n)
	s := prepareService(t, t.Context(), buildService(t), genericSingleFilePack(t, true), 0)
	var site deployment
	requireOK(t, loadConfig(s.cfg, &site))
	site.ScanRoots = map[string]string{"intake": root}
	site.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	second := counterExecutionPack(t, s, site, localPack{dir, lockInputPack(t, dir).LockDigest()})
	second.PlanFiles = site.PlanFiles
	site.ExecutionPacks = []executionPack{second}
	requireOK(t, os.Rename(s.write(site), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	put := editing(s.request("GET", extraDraft, nil, true, 200))
	put["sample_rows"] = rows
	return s, s.request("PUT", extraDraft, put, true, 200), root
}

// Compare each client with the same ordered fixture. Separate previews have
// independent opaque file handles, so verify the binding within each page.
func checkWorkflowPages(t *testing.T, d record, next func(string) record) record {
	t.Helper()
	var first record
	cursor := ""
	for page := 0; page < 20; page++ {
		v := next(cursor)
		part := v["pairing_page"].(record)
		if page == 0 {
			first = part
		}
		if part["draft_id"] != d["draft_id"] || part["base_revision"] != d["revision"] || part["contract_sha256"] != d["contract_sha256"] ||
			part["proposal_id"] != first["proposal_id"] || v["proposal_digest"] != first["proposal_digest"] || v["total_entries"] != float64(2000) || v["total_issues"] != float64(0) {
			t.Fatal("wrong draft or proposal", page)
		}
		files, entries := v["files"].([]any), part["entries"].([]any)
		if len(files) != 100 || len(entries) != 100 {
			t.Fatal("incomplete page", page)
		}
		for i, entry := range entries {
			cells, f := entry.(record)["cells"].(record), files[i].(record)
			want := fmt.Sprintf("S%04d", 100*page+i)
			if cells["sample"] != want || f["display_path"] != want+".tsv" || cells["input_file"] != f["file_ref"] {
				t.Fatal("incorrect binding", want)
			}
		}
		if v["complete"] != (page == 19) || (v["next_cursor"] == nil) != (page == 19) {
			t.Fatal("incorrect continuation", page)
		}
		cursor, _ = v["next_cursor"].(string)
	}
	return first
}

func confirmScan(d, part record) record {
	put := editing(d)
	put["sample_rows"] = []record{}
	put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": part["proposal_id"], "proposal_digest": part["proposal_digest"]}}
	return put
}

func TestWorkflowScanLargeDraft(t *testing.T) {
	s, d, _ := savedScanSite(t, 2000)
	session := parameterSession(t, s, "read-only", s.token)
	_, err := session.CallTool(t.Context(), &mcp.CallToolParams{Name: "get_intake_draft", Arguments: record{"workflow_id": "extra-count"}})
	if err == nil || !strings.Contains(err.Error(), "RESPONSE_LIMIT") {
		t.Fatalf("expected oversized draft: %v", err)
	}
	checkWorkflowPages(t, d, func(cursor string) record {
		args := []string{"intake", "scan", "--root", "intake", "--workflow", "extra-count"}
		if cursor != "" {
			args = append(args, "--cursor", cursor)
		}
		return s.cli("", args...)
	})
	proposal := checkWorkflowPages(t, d, func(cursor string) record {
		body := record{"root_id": "intake", "workflow_id": "extra-count"}
		if cursor != "" {
			body["cursor"] = cursor
		}
		return callMCPTool(t, session, "scan_intake_files", record{"body": body})
	})
	checkWorkflowPages(t, d, func(cursor string) record {
		return s.request("POST", "intake-scans", record{"root_id": "intake", "view": "groups", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "cursor": cursor}, true, 200)
	})
	start := time.Now()
	saved := s.request("PUT", extraDraft, confirmScan(d, proposal), true, 200)
	t.Logf("whole-batch confirmation PUT including file verification: %s", time.Since(start))
	if saved["revision"] != float64(2) || len(saved["sample_rows"].([]any)) != 2000 || saved["pairing_confirmation"].(record)["proposal_digest"] != proposal["proposal_digest"] {
		t.Fatal("incomplete confirmation")
	}
	if s.request("GET", countAPI+"intake-draft", nil, true, 200)["revision"] != float64(0) {
		t.Fatal("changed default draft")
	}
}

func TestWorkflowScanConflicts(t *testing.T) {
	s, d, root := savedScanSite(t, 101)
	body := record{"root_id": "intake", "view": "groups", "workflow_id": "extra-count"}
	mixed := maps.Clone(body)
	mixed["draft_id"], mixed["base_revision"], mixed["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
	s.request("POST", "intake-scans", mixed, true, 422)
	for _, key := range []string{"draft_id", "base_revision", "contract_sha256", "sample_query", "sample_run_id"} {
		mixed := maps.Clone(body)
		mixed[key] = nil
		s.request("POST", "intake-scans", mixed, true, 422)
	}
	s.request("POST", "intake-scans", record{"root_id": "intake", "workflow_id": "extra-count"}, true, 422)
	for _, v := range []any{"", nil, 1} {
		bad := maps.Clone(body)
		bad["workflow_id"] = v
		s.request("POST", "intake-scans", bad, true, 422)
	}
	preview := func() (record, record) {
		first := s.request("POST", "intake-scans", body, true, 200)
		more := maps.Clone(body)
		more["cursor"] = first["next_cursor"]
		last := s.request("POST", "intake-scans", more, true, 200)
		if last["complete"] != true {
			t.Fatal("expected two pages")
		}
		return first["pairing_page"].(record), last["pairing_page"].(record)
	}
	first, _ := preview()
	writeFixture(t, root, "S0100.tsv", "replaced")
	s.request("PUT", extraDraft, confirmScan(d, first), true, 422)
	sub := filepath.Join(root, "duplicate")
	requireOK(t, os.Mkdir(sub, 0700))
	writeFixture(t, sub, "S0100.tsv", "duplicate")
	first, last := preview()
	if len(first["issues"].([]any)) != 0 || last["issues"].([]any)[0].(record)["code"] != "AMBIGUOUS_SAMPLE_FILE" {
		t.Fatal("expected conflict on last page")
	}
	s.request("PUT", extraDraft, confirmScan(d, first), true, 422)
	if !reflect.DeepEqual(s.request("GET", extraDraft, nil, true, 200), d) {
		t.Fatal("rejected batch changed draft")
	}
}

func TestCLIWorkflowScanReads(t *testing.T) {
	ctx := t.Context()
	f := setupControl(t)
	path, dir, rows := scanInputs(t, 2000)
	root, err := openReference(path)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	wf := lockInputPack(t, dir)
	raw, err := json.Marshal(record{"sample_rows": rows, "pack_lock_sha256": wf.LockDigest()})
	requireOK(t, err)
	saved, err := f.db.SaveDraft(ctx, f.p, lifecycle.DraftInput{Workflow: wf.ID(), Contract: pack.Digest(wf.Projection()), PackLock: wf.LockDigest(), Payload: raw})
	requireOK(t, err)
	reads := &catalogDraftReads{Store: f.db}
	scanner := &pack.Scanner{Roots: map[string]*safefs.Root{"intake": root}}
	var requests atomic.Int64
	serve := func(active *pack.AST) string {
		srv := httptest.NewUnstartedServer(nil)
		cfg := httpapi.Config{Origin: "http://" + srv.Listener.Addr().String(), Store: reads, Workflow: active}
		cfg.Scanner = scanner
		h, err := httpapi.New(cfg)
		requireOK(t, err)
		srv.Config.Handler = http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
			requests.Add(1)
			h.ServeHTTP(w, r)
		})
		srv.Start()
		t.Cleanup(srv.Close)
		return srv.URL
	}
	origin := serve(wf)
	token, err := f.db.IssueToken(ctx, "user", auth.Read)
	requireOK(t, err)
	t.Setenv("HELIXWEAVE_URL", origin)
	t.Setenv("HELIXWEAVE_TOKEN", token)
	d := record{"draft_id": saved.SnapshotID, "revision": float64(saved.Revision), "contract_sha256": saved.Contract}
	var continuation string
	checkWorkflowPages(t, d, func(cursor string) record {
		args := []string{"intake", "scan", "--root", "intake", "--workflow", wf.ID(), "--json"}
		if cursor != "" {
			continuation = cursor
			args = append(args, "--cursor", cursor)
		}
		var buf bytes.Buffer
		if run(args, &buf) != 0 {
			t.Fatal(buf.String())
		}
		var page record
		requireOK(t, json.Unmarshal(buf.Bytes(), &page))
		return page
	})
	if requests.Load() != 20 || reads.reads.Load() != 1 {
		t.Fatalf("requests=%d full reads=%d", requests.Load(), reads.reads.Load())
	}

	// Keep the proposal alive to test rejection independently of process restart.
	reject := func(url, bearer, code string) {
		c, err := httpapi.NewClient(url, bearer)
		requireOK(t, err)
		_, err = c.Call(ctx, "createIntakeScan", nil, record{"root_id": "intake", "view": "groups", "workflow_id": wf.ID(), "cursor": continuation}, 1<<20)
		if err == nil || err.Error() != code {
			t.Fatalf("got %v, want %s", err, code)
		}
	}
	requireOK(t, f.db.PutUser(ctx, "bob", "bob", "test", "member"))
	other, err := f.db.IssueToken(ctx, "bob", auth.Read)
	requireOK(t, err)
	reject(origin, other, "INVALID_REQUEST")
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "version: \"1.0.0\"", "version: \"2.0.0\"", 1))
	changed := lockInputPack(t, dir)
	if changed.LockDigest() == wf.LockDigest() || pack.Digest(changed.Projection()) != saved.Contract {
		t.Fatal("expected a new lock with unchanged form")
	}
	reject(serve(changed), token, "PACK_CONFIRMATION_REQUIRED")
}
