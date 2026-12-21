package main

import (
	"encoding/json"
	"io"
	"maps"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

func genericSingleFilePack(t *testing.T, outputFiles bool) string {
	t.Helper()
	dir, _, _ := observationPack(t, "zero")
	decl := readFixture(t, dir, "workflow.yaml")
	decl = strings.NewReplacer(
		"expose_columns: [sample, fragments]", "expose_columns: [sample, input_file]",
		"path_columns: []", "path_columns: [input_file]",
	).Replace(decl)
	if outputFiles {
		// This is an ordinary script. It knows its input column and the
		// declared destination, but nothing about scan handles or host paths.
		const script = `import csv, sys
from pathlib import Path
rows = list(csv.DictReader(sys.stdin, delimiter="\t"))
files = [Path(row["input_file"]) for row in rows]
assert files == [Path("a.tsv"), Path("sample_R1.tsv")]
assert not Path("readme.txt").exists() and not Path("link.tsv").exists()
total = 0
for f in files:
    try:
        f.write_text("changed")
    except PermissionError:
        pass
    except OSError as error:
        import errno
        assert error.errno == errno.EROFS
    else:
        raise RuntimeError("writable input")
    total += int(f.read_text().splitlines()[1].split("\t")[1])
Path("results").mkdir()
Path("results/counts.tsv").write_text("fragments\n%d\n" % total)
`
		decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(script)), 1)
		writeFixture(t, dir, "upstream/count.py", script)

		decl = strings.Replace(decl, "driver: custom", "driver: custom\n  output_mode: files", 1)
	}
	// Remove hooks so standard declarative planning renders plan/samples.tsv directly.
	decl = strings.Split(decl, "hooks:\n")[0]
	decl = strings.Replace(decl, "qualification_tier: qualified", "qualification_tier: standard", 1)
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "upstream/sample.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema",
		"type":"object","additionalProperties":false,"required":["sample","input_file"],
		"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"file-path","pattern":"\\.tsv$"}}}`)
	lockInputPack(t, dir)
	return dir
}

func TestGenericSingleFileEndToEnd(t *testing.T) {
	dir := genericSingleFilePack(t, true)
	root := t.TempDir()
	outside := filepath.Join(t.TempDir(), "escape.tsv")
	writeFixture(t, filepath.Dir(outside), "escape.tsv", "x\n")
	writeFixture(t, root, "a.tsv", "id\tval\na\t10\n")
	writeFixture(t, root, "sample_R1.tsv", "id\tval\nr1\t20\n")
	writeFixture(t, root, "readme.txt", "ignored by pattern\n")
	requireOK(t, os.Symlink(outside, filepath.Join(root, "link.tsv")))

	conflictRoot := t.TempDir()
	writeFixture(t, conflictRoot, "a.tsv", "v1\n")
	requireOK(t, os.Mkdir(filepath.Join(conflictRoot, "sub"), 0700))
	writeFixture(t, filepath.Join(conflictRoot, "sub"), "a.tsv", "v2\n")

	nextRoot := t.TempDir()
	writeFixture(t, nextRoot, "c.tsv", "id\tval\nc\t30\n")

	bin := buildService(t)
	s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
		d.ScanRoots = map[string]string{"intake": root, "conflict": conflictRoot, "next": nextRoot}
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)

	// 1. Web and CLI see identical schema with input_file and x-helixweave-path-columns (never fastq_1/R1).
	webSchema := s.request("GET", countAPI+"schema", nil, true, 200)
	cliSchema := s.cli("", "pack", "schema", "sample-count")
	if !reflect.DeepEqual(webSchema, cliSchema) {
		t.Fatal("Web and CLI schemas differ")
	}
	sampleSchema := webSchema["sample_schema"].(record)
	if !reflect.DeepEqual(sampleSchema["x-helixweave-path-columns"], []any{"input_file"}) {
		t.Fatalf("missing x-helixweave-path-columns: %+v", sampleSchema)
	}
	props := sampleSchema["items"].(record)["properties"].(record)
	if props["input_file"] == nil || props["fastq_1"] != nil || props["fastq_2"] != nil {
		t.Fatalf("unexpected sample schema properties: %+v", props)
	}

	const draftPath = countAPI + "intake-draft"
	d := s.request("GET", draftPath, nil, true, 200)

	// 2. Reject traversal, raw host paths, and same-name conflicts before any confirmation.
	s.request("POST", "intake-scans", record{"root_id": "intake", "prefix": "../outside"}, true, 422)
	conflictScan := s.request("POST", "intake-scans", record{"root_id": "conflict"}, true, 200)
	conflictProposal := conflictScan["pairing_proposal"].(record)
	if len(conflictProposal["entries"].([]any)) != 0 || conflictProposal["issues"].([]any)[0].(record)["code"] != "AMBIGUOUS_SAMPLE_FILE" {
		t.Fatalf("expected AMBIGUOUS_SAMPLE_FILE, got %+v", conflictProposal)
	}
	badConfirm := editing(d)
	badConfirm["sample_rows"] = []record{}
	badConfirm["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": conflictProposal["proposal_id"], "proposal_digest": conflictProposal["proposal_digest"]}}
	s.request("PUT", draftPath, badConfirm, true, 422)

	for _, rawInput := range []string{"/etc/passwd", "../a.tsv", "a.tsv", "file-forged"} {
		badPut := editing(d)
		badPut["sample_rows"] = []record{{"row_id": "r1", "cells": record{"sample": "a", "input_file": rawInput}}}
		s.request("PUT", draftPath, badPut, true, 422)
		shadow := record{"mode": "shadow", "config": record{}, "options": record{}, "samples": []record{{"sample": "a", "input_file": rawInput}}}
		if res := s.request("POST", countAPI+"validate", shadow, true, 200); res["valid"] != false {
			t.Fatalf("shadow validate accepted unconfirmed input %q: %+v", rawInput, res)
		}
	}

	// 3. Controlled scan (Web + CLI) discovers a.tsv and sample_R1.tsv without symlink or read-end remapping.
	cliRoots := s.cli("", "intake", "roots")["roots"].([]any)
	if len(cliRoots) != 3 {
		t.Fatalf("CLI intake roots = %+v", cliRoots)
	}
	cliScan := s.cli("", "intake", "scan", "--root", "intake")
	cliEntries := cliScan["pairing_proposal"].(record)["entries"].([]any)
	if len(cliEntries) != 2 || cliEntries[0].(record)["cells"].(record)["input_file"] == "" {
		t.Fatalf("CLI intake scan failed: %+v", cliScan)
	}
	scan := s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 200)
	for _, f := range scan["files"].([]any) {
		if f.(record)["display_path"] == "link.tsv" {
			t.Fatal("symlink appeared in scan response")
		}
	}
	proposal := scan["pairing_proposal"].(record)
	entries := proposal["entries"].([]any)
	if len(proposal["issues"].([]any)) != 0 || len(entries) != 2 {
		t.Fatalf("unexpected proposal: %+v", proposal)
	}
	firstCells := entries[0].(record)["cells"].(record)
	secondCells := entries[1].(record)["cells"].(record)
	if firstCells["sample"] != "a" || firstCells["input_file"] == "" || secondCells["sample"] != "sample_R1" || secondCells["input_file"] == "" {
		t.Fatalf("unexpected generic proposal cells: %+v %+v", firstCells, secondCells)
	}
	if _, hasFastq := firstCells["fastq_1"]; hasFastq {
		t.Fatalf("proposal fabricated fastq_1: %+v", firstCells)
	}

	// Wrong proposal digest is rejected.
	forgedPut := editing(d)
	forgedPut["sample_rows"] = []record{}
	forgedPut["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": strings.Repeat("0", 64)}}
	s.request("PUT", draftPath, forgedPut, true, 422)

	// 4. Confirm scan into draft and check IntakeDraft projection preserves input_file (never r1_binding_id).
	confirmPut := editing(d)
	confirmPut["sample_rows"] = []record{}
	confirmPut["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
	d = s.request("PUT", draftPath, confirmPut, true, 200)
	rows := d["sample_rows"].([]any)
	intake := d["intake"].(record)
	if len(rows) != 2 || len(intake["bindings"].([]any)) != 2 || d["pairing_confirmation"] == nil {
		t.Fatalf("confirmation failed: %+v", d)
	}
	rawIntake, err := json.Marshal(intake)
	requireOK(t, err)
	parsedIntake, err := pack.ParseIntake(rawIntake)
	requireOK(t, err)
	for _, r := range parsedIntake.Rows {
		if r.R1 != nil || r.R2 != nil || r.Fields["input_file"] == nil {
			t.Fatalf("IntakeDraft did not preserve input_file column: %+v", r)
		}
	}

	// 5. Swapping input_file handles between samples is rejected in both shadow and issue_snapshot.
	samples := []record{
		maps.Clone(rows[0].(record)["cells"].(record)),
		maps.Clone(rows[1].(record)["cells"].(record)),
	}
	swappedA, swappedB := maps.Clone(samples[0]), maps.Clone(samples[1])
	swappedA["input_file"], swappedB["input_file"] = swappedB["input_file"], swappedA["input_file"]
	for _, mode := range []string{"shadow", "issue_snapshot"} {
		badVal := editing(d)
		badVal["mode"], badVal["samples"] = mode, []record{swappedA, swappedB}
		res := s.request("POST", countAPI+"validate", badVal, true, 200)
		if res["valid"] != false || res["snapshot_id"] != nil {
			t.Fatalf("accepted swapped input_file in %s: %+v", mode, res)
		}
	}

	// 6. Web and CLI issue matching snapshots and native samplesheet digest.
	valReq := editing(d)
	valReq["mode"], valReq["samples"] = "issue_snapshot", samples
	snap := s.request("POST", countAPI+"validate", valReq, true, 200)
	if snap["valid"] != true || snap["snapshot_id"] == nil || snap["samplesheet_sha256"] == nil {
		t.Fatalf("Web issue_snapshot failed: %+v", snap)
	}
	cliSnap := s.cli("", "validate", "sample-count", "--file", s.write(valReq), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
	if cliSnap["snapshot_sha256"] != snap["snapshot_sha256"] || cliSnap["samplesheet_sha256"] != snap["samplesheet_sha256"] {
		t.Fatalf("CLI and Web snapshot mismatch: cli=%+v web=%+v", cliSnap, snap)
	}
	wantSheet := "sample\tinput_file\ns000001\ta.tsv\ns000002\tsample_R1.tsv\n"
	if snap["samplesheet_sha256"] != pack.Digest([]byte(wantSheet)) {
		t.Fatalf("samplesheet_sha256 = %v, want %s (%q)", snap["samplesheet_sha256"], pack.Digest([]byte(wantSheet)), wantSheet)
	}

	// 7. Create run and preflight -> verify persisted native plan/samples.tsv preserves sample & input_file.
	runID := s.request("POST", countAPI+"runs", record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "generic-1"}, false, 200)["run"].(record)["run_id"].(string)
	s.request("POST", "runs/"+runID+"/preflight", record{"expected_run_revision": 1}, false, 200)
	var savedPlan struct {
		Inputs map[string][]byte
	}
	requireOK(t, json.Unmarshal([]byte(readFixture(t, s.volumes[safefs.Database], "locks/"+runID+"/plan.json")), &savedPlan))
	if string(savedPlan.Inputs["samples.tsv"]) != wantSheet {
		t.Fatalf("persisted plan/samples.tsv = %q, want %q", savedPlan.Inputs["samples.tsv"], wantSheet)
	}

	runPath := "runs/" + runID + "/"
	s.request("POST", runPath+"start", initialTrace(), false, 200)
	gen := waitTrace(t, s, runID, "succeeded")["current_generation_id"].(string)
	req, err := http.NewRequestWithContext(t.Context(), "GET", s.origin+"/api/v1/"+runPath+"artifacts/counts/download?generation_id="+gen, nil)
	requireOK(t, err)
	req.Header.Set("Authorization", "Bearer "+s.token)
	res, err := http.DefaultClient.Do(req)
	requireOK(t, err)
	out, err := io.ReadAll(res.Body)
	requireOK(t, err)
	requireOK(t, res.Body.Close())
	if res.StatusCode != 200 || string(out) != "fragments\n30\n" {
		t.Fatal("unexpected script output", res.StatusCode, string(out))
	}
	s.request("GET", runPath+"generations/"+gen+"/handoff", nil, false, 200)

	// 8. MCP surface shares the same operations: contract, draft, scan, propose_intake_draft (preview only).
	ctx := t.Context()
	mcpCmd := exec.CommandContext(ctx, bin, "mcp", "--mode", "draft")
	mcpCmd.Env = append(os.Environ(), "HELIXWEAVE_URL="+s.origin, "HELIXWEAVE_TOKEN="+s.token)
	session, err := mcp.NewClient(&mcp.Implementation{Name: "test", Version: "1"}, nil).Connect(ctx, &mcp.CommandTransport{Command: mcpCmd}, nil)
	requireOK(t, err)
	defer func() { _ = session.Close() }()
	callTool := func(name string, args map[string]any) record {
		t.Helper()
		res, err := session.CallTool(ctx, &mcp.CallToolParams{Name: name, Arguments: args})
		requireOK(t, err)
		if res.IsError {
			t.Fatalf("MCP %s failed: %+v", name, res)
		}
		var out record
		requireOK(t, json.Unmarshal([]byte(res.Content[0].(*mcp.TextContent).Text), &out))
		return out
	}
	mcpContract := callTool("get_pack_contract", map[string]any{"workflow_id": "sample-count"})
	if !reflect.DeepEqual(mcpContract["getWorkflowSchema"].(record)["sample_schema"].(record)["x-helixweave-path-columns"], []any{"input_file"}) {
		t.Fatalf("MCP contract missing x-helixweave-path-columns: %+v", mcpContract)
	}
	mcpScan := callTool("scan_intake_files", map[string]any{"body": record{"root_id": "next"}})
	nextProp := mcpScan["pairing_proposal"].(record)
	if nextProp["entries"].([]any)[0].(record)["cells"].(record)["input_file"] == "" {
		t.Fatalf("MCP scan missing input_file: %+v", mcpScan)
	}
	patchBody := record{
		"schema_version":  "intake-patch-v1",
		"proposal_id":     "replace-generic",
		"agent_id":        "test-agent",
		"draft_id":        d["draft_id"],
		"base_revision":   d["revision"],
		"contract_sha256": d["contract_sha256"],
		"commands": []record{
			{"type": "remove_rows", "row_ids": []any{rows[0].(record)["row_id"], rows[1].(record)["row_id"]}},
			{"type": "apply_pairing", "pairing_proposal_id": nextProp["proposal_id"], "proposal_digest": nextProp["proposal_digest"]},
		},
	}
	mcpPreview := callTool("propose_intake_draft", map[string]any{"workflow_id": "sample-count", "body": patchBody})
	if mcpPreview["requires_human_approval"] != true {
		t.Fatalf("MCP propose_intake_draft did not require human approval: %+v", mcpPreview)
	}
	previewRows := mcpPreview["preview"].(record)["sample_rows"].([]any)
	if len(previewRows) != 1 || previewRows[0].(record)["cells"].(record)["sample"] != "c" || previewRows[0].(record)["cells"].(record)["input_file"] == "" {
		t.Fatalf("unexpected MCP preview rows: %+v", previewRows)
	}
	// Preview did not mutate server draft.
	if !pack.EqualJSON(d, s.request("GET", draftPath, nil, true, 200)) {
		t.Fatal("MCP preview mutated draft")
	}

	// 9. Editing input_file via set_cell invalidates pairing_confirmation and blocks snapshot issuance.
	tamperPut := editing(d)
	tamperPut["sample_rows"] = rows
	tamperPut["commands"] = []record{{"type": "set_cell", "row_id": rows[0].(record)["row_id"], "column": "input_file", "value": ""}}
	unpaired := s.request("PUT", draftPath, tamperPut, true, 200)
	if unpaired["pairing_confirmation"] != nil {
		t.Fatalf("editing input_file preserved pairing_confirmation: %+v", unpaired)
	}
	unpairedVal := editing(unpaired)
	unpairedVal["mode"] = "issue_snapshot"
	unpairedVal["samples"] = []record{
		{"sample": "a", "input_file": ""},
		samples[1],
	}
	if reply := s.request("POST", countAPI+"validate", unpairedVal, true, 409); reply["code"] != "PAIRING_CONFIRMATION_REQUIRED" {
		t.Fatalf("expected 409 PAIRING_CONFIRMATION_REQUIRED, got %+v", reply)
	}

	// 10. Reuse saved samples from runID works with input_file without leaking path or handle.
	clearPut := editing(unpaired)
	clearPut["sample_rows"] = []record{}
	d = s.request("PUT", draftPath, clearPut, true, 200)
	savedQuery := s.request("POST", "intake-scans", record{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "sample_query": "sample_r1"}, false, 200)
	hits := savedQuery["saved_samples"].([]any)
	rawHits, err := json.Marshal(hits)
	requireOK(t, err)
	if len(hits) != 1 || hits[0].(record)["has_files"] != true || strings.Contains(string(rawHits), "file-") || strings.Contains(string(rawHits), ".tsv") {
		t.Fatalf("unexpected saved sample hits: %s", rawHits)
	}
	reusedProp := s.request("POST", "intake-scans", record{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "sample_run_id": runID, "records": []int{1}}, false, 200)["pairing_proposal"].(record)
	reusePut := editing(d)
	reusePut["sample_rows"] = []record{}
	reusePut["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": reusedProp["proposal_id"], "proposal_digest": reusedProp["proposal_digest"]}}
	d = s.request("PUT", draftPath, reusePut, true, 200)
	reusedCells := d["sample_rows"].([]any)[0].(record)["cells"].(record)
	if reusedCells["sample"] != "a" || reusedCells["input_file"] == "" || reusedCells["input_file"] == samples[0]["input_file"] {
		t.Fatalf("reused generic sample did not get fresh handle: %+v", reusedCells)
	}

	// 11. Post-confirmation source mutation blocks validate/snapshot AND preflight of an earlier snapshot.
	snapBeforeDriftReq := editing(d)
	snapBeforeDriftReq["mode"], snapBeforeDriftReq["samples"] = "issue_snapshot", []record{reusedCells}
	snapBeforeDrift := s.request("POST", countAPI+"validate", snapBeforeDriftReq, true, 200)
	if snapBeforeDrift["valid"] != true || snapBeforeDrift["snapshot_id"] == nil {
		t.Fatalf("expected valid snapshot before drift: %+v", snapBeforeDrift)
	}
	driftRunID := s.request("POST", countAPI+"runs", record{"snapshot_id": snapBeforeDrift["snapshot_id"], "snapshot_sha256": snapBeforeDrift["snapshot_sha256"], "create_key": "generic-drift"}, false, 200)["run"].(record)["run_id"].(string)

	writeFixture(t, root, "a.tsv", "id\tval\na\t99\n")
	if res := s.request("POST", countAPI+"validate", snapBeforeDriftReq, true, 200); res["valid"] != false || res["snapshot_id"] != nil {
		t.Fatalf("validate accepted mutated generic file: %+v", res)
	}
	s.request("POST", "runs/"+driftRunID+"/preflight", record{"expected_run_revision": 1}, false, 409)
}

func TestGenericSingleFileCLISheetWithoutTokenRewrite(t *testing.T) {
	dir := genericSingleFilePack(t, false)
	root := t.TempDir()
	writeFixture(t, root, "a.tsv", "col\n1\n")
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		d.ScanRoots = map[string]string{"intake": root}
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)

	// CLI reads draft and scans controlled root, previews intake-patch-v1; human confirms via browser session.
	d := s.cli("", "draft", "get", "sample-count")
	scan := s.cli("", "intake", "scan", "--root", "intake")
	proposal := scan["pairing_proposal"].(record)
	patch := record{
		"schema_version":  "intake-patch-v1",
		"proposal_id":     "cli-generic-1",
		"agent_id":        "cli-user",
		"draft_id":        d["draft_id"],
		"base_revision":   d["revision"],
		"contract_sha256": d["contract_sha256"],
		"commands":        []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}},
	}
	preview := s.cli("", "draft", "put", "sample-count", "--file", s.write(patch), "--if-revision", "0", "--contract-sha256", d["contract_sha256"].(string))
	if preview["requires_human_approval"] != true {
		t.Fatalf("expected human approval preview from CLI draft put: %+v", preview)
	}
	d = s.request("PUT", countAPI+"intake-draft", patch, true, 200)
	cells := d["sample_rows"].([]any)[0].(record)["cells"].(record)
	if cells["sample"] != "a" || cells["input_file"] == "" {
		t.Fatalf("unexpected draft cells: %+v", cells)
	}
	valBody := editing(d)
	valBody["samples"] = []record{cells}
	snap := s.cli("", "validate", "sample-count", "--file", s.write(valBody), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
	wantSheet := "sample\tinput_file\na\ta.tsv\n"
	if snap["samplesheet_sha256"] != pack.Digest([]byte(wantSheet)) {
		t.Fatalf("samplesheet_sha256 = %v, want %s", snap["samplesheet_sha256"], pack.Digest([]byte(wantSheet)))
	}
	runID := s.request("POST", countAPI+"runs", record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "cli-generic"}, false, 200)["run"].(record)["run_id"].(string)
	s.request("POST", "runs/"+runID+"/preflight", record{"expected_run_revision": 1}, false, 200)
	var savedPlan struct {
		Inputs map[string][]byte
	}
	requireOK(t, json.Unmarshal([]byte(readFixture(t, s.volumes[safefs.Database], "locks/"+runID+"/plan.json")), &savedPlan))
	if string(savedPlan.Inputs["samples.tsv"]) != wantSheet {
		t.Fatalf("plan/samples.tsv = %q, want %q", savedPlan.Inputs["samples.tsv"], wantSheet)
	}
}
