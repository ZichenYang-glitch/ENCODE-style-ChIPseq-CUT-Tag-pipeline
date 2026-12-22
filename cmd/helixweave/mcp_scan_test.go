package main

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func groupedScanService(t *testing.T, root string) serviceTest {
	t.Helper()
	s := startService(t, t.Context(), buildService(t), genericSingleFilePack(t, true), 0, func(d *deployment) {
		d.ScanRoots = map[string]string{"intake": root}
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	})
	t.Cleanup(s.stop)
	return s
}

func TestMCPGroupedScan(t *testing.T) {
	root := t.TempDir()
	s := groupedScanService(t, root)
	session := parameterSession(t, s, "read-only", s.token)
	for i := 0; i < 2000; i++ {
		writeFixture(t, root, fmt.Sprintf("S%04d.tsv", i), "test\n")
	}
	body := record{"root_id": "intake"}
	var digest, id string
	count := 0
	for page := 1; ; page++ {
		resp := callMCPTool(t, session, "scan_intake_files", record{"body": body})
		part := resp["pairing_page"].(record)
		if page == 1 {
			digest = resp["proposal_digest"].(string)
			id = part["proposal_id"].(string)
		}
		if resp["pairing_proposal"] != nil || digest == "" || part["proposal_digest"] != digest || part["proposal_id"] != id || resp["total_entries"] != float64(2000) {
			t.Fatal("unexpected page identity", page)
		}
		files := resp["files"].([]any)
		entries := part["entries"].([]any)
		if len(files) == 0 || len(files) != len(entries) || count+len(files) > 2000 {
			t.Fatal("incomplete page", page)
		}
		for i, file := range files {
			f := file.(record)
			if f["display_path"] != fmt.Sprintf("S%04d.tsv", count) || entries[i].(record)["cells"].(record)["input_file"] != f["file_ref"] {
				t.Fatal("lost file binding", count)
			}
			count++
		}
		if resp["next_cursor"] == nil {
			if count != 2000 || page != 20 || resp["complete"] != true {
				t.Fatal("unexpected scan size", count, page)
			}
			t.Logf("scanned %d files in %d MCP pages", count, page)
			break
		}
		body["cursor"] = resp["next_cursor"]
	}
	// The Web operation can apply the same complete proposal in one draft edit.
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	put := editing(s.request("GET", path, nil, true, 200))
	put["sample_rows"] = []record{}
	put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": id, "proposal_digest": digest}}
	saved := s.request("PUT", path, put, true, 200)
	if saved["revision"] != float64(1) || len(saved["sample_rows"].([]any)) != count || saved["pairing_confirmation"].(record)["proposal_digest"] != digest {
		t.Fatal("incomplete draft confirmation")
	}
	writeFixture(t, root, "extra.tsv", "extra")
	if v := s.request("POST", "intake-scans", record{"root_id": "intake", "view": "groups"}, false, 422); v["code"] != "SCAN_TOO_LARGE" {
		t.Fatal(v)
	}
}

func TestMCPGroupedScanEscapedPaths(t *testing.T) {
	root := t.TempDir()
	// A full page fits as HTTP JSON but exceeds the budget as MCP text.
	dir := filepath.Join(root, strings.Repeat(`"`, 120))
	requireOK(t, os.Mkdir(dir, 0700))
	for i := range 100 {
		writeFixture(t, dir, fmt.Sprintf("S%03d.tsv", i), "test\n")
	}
	s := groupedScanService(t, root)
	raw := s.request("POST", "intake-scans", record{"root_id": "intake"}, false, 200)
	if raw["complete"] != true || len(raw["files"].([]any)) != 100 || raw["pairing_proposal"] == nil {
		t.Fatal("raw file view was split")
	}
	session := parameterSession(t, s, "read-only", s.token)
	body := record{"root_id": "intake"}
	first := callMCPTool(t, session, "scan_intake_files", record{"body": body})
	if first["next_cursor"] == nil || first["complete"] != false {
		t.Fatal("escaped paths did not shrink the page")
	}
	count := len(first["files"].([]any))
	page := first
	for page["next_cursor"] != nil {
		body["cursor"] = page["next_cursor"]
		page = callMCPTool(t, session, "scan_intake_files", record{"body": body})
		count += len(page["files"].([]any))
		if page["proposal_digest"] != first["proposal_digest"] || count > 100 {
			t.Fatal("unexpected continuation")
		}
	}
	if page["complete"] != true || count != 100 {
		t.Fatal("lost entries while shrinking the page")
	}
}
