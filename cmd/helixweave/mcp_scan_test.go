package main

import (
	"fmt"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestMCPGroupedScan(t *testing.T) {
	root := t.TempDir()
	s := startService(t, t.Context(), buildService(t), genericSingleFilePack(t, true), 0, func(d *deployment) {
		d.ScanRoots = map[string]string{"intake": root}
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	})
	defer s.stop()
	session := parameterSession(t, s, "read-only", s.token)
	for i := 0; i < 2000; i++ {
		writeFixture(t, root, fmt.Sprintf("S%04d.tsv", i), "test\n")
	}
	body := record{"root_id": "intake"}
	var digest string
	count := 0
	for page := 1; ; page++ {
		resp := callMCPTool(t, session, "scan_intake_files", record{"body": body})
		part := resp["pairing_page"].(record)
		if page == 1 {
			digest = resp["proposal_digest"].(string)
		}
		if resp["pairing_proposal"] != nil || digest == "" || part["proposal_digest"] != digest || resp["total_entries"] != float64(2000) {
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
			if count != 2000 || resp["complete"] != true {
				t.Fatal("truncated scan", count)
			}
			t.Logf("scanned %d files in %d MCP pages", count, page)
			break
		}
		body["cursor"] = resp["next_cursor"]
	}
	writeFixture(t, root, "extra.tsv", "extra")
	if v := s.request("POST", "intake-scans", record{"root_id": "intake", "view": "groups"}, false, 422); v["code"] != "SCAN_TOO_LARGE" {
		t.Fatal(v)
	}
}
