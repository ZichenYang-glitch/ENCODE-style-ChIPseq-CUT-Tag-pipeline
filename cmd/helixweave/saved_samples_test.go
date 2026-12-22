package main

import (
	"encoding/json"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestReuseSavedReads(t *testing.T) {
	dir, _ := inputPack(t, false)
	root := t.TempDir()
	inputFiles(t, root)
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		d.References = []*pack.Reference{sequenceRef(t, d.Volumes[safefs.Reference], "v1")}
		d.ScanRoots["intake"] = root
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	get := func() record { return s.request("GET", path, nil, true, 200) }
	d := get()
	scan := func(fields record, want int) record {
		t.Helper()
		fields["draft_id"], fields["base_revision"], fields["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
		return s.request("POST", "intake-scans", fields, false, want)
	}
	pair := func(proposal record, want int) record {
		t.Helper()
		put := editing(d)
		put["sample_rows"] = d["sample_rows"]
		put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
		return s.request("PUT", path, put, true, want)
	}
	d = pair(scan(record{"root_id": "intake"}, 200)["pairing_proposal"].(record), 200)
	var samples []record
	for _, v := range d["sample_rows"].([]any) {
		cells := v.(record)["cells"].(record)
		cells["library_id"], cells["lane_id"], cells["reference_id"], cells["strandedness"] = "Library-B", "L01", "v1", "auto"
		samples = append(samples, cells)
	}
	oldRef := samples[0]["fastq_1"]
	originalPair := d["pairing_confirmation"]
	notes := record{"display_name": "Library One", "cell_type": "Type-X", "source_id": "001"}
	d["sample_rows"].([]any)[0].(record)["annotations"] = notes
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	d = s.request("PUT", path, put, true, 200)
	if !pack.EqualJSON(d["pairing_confirmation"], originalPair) || !pack.EqualJSON(d["sample_rows"], get()["sample_rows"]) || !pack.EqualJSON(d["sample_rows"].([]any)[0].(record)["cells"], samples[0]) {
		t.Fatal("adding annotations changed the confirmed files or sample identity")
	}
	validate := editing(d)
	validate["mode"], validate["samples"] = "issue_snapshot", samples
	snapshot := s.request("POST", countAPI+"validate", validate, false, 200)
	if snapshot["valid"] != true {
		t.Fatal(snapshot["issues"])
	}
	id := s.request("POST", countAPI+"runs", record{"snapshot_id": snapshot["snapshot_id"], "snapshot_sha256": snapshot["snapshot_sha256"], "create_key": "source"}, false, 200)["run"].(record)["run_id"]

	clear := func() {
		body := editing(d)
		body["sample_rows"] = []record{}
		d = s.request("PUT", path, body, true, 200)
	}
	clear()
	find := func() []any { return scan(record{"sample_query": "library-b"}, 200)["saved_samples"].([]any) }
	hits := find()
	for _, term := range []string{"library one", "type-X", "001"} {
		got := scan(record{"sample_query": term}, 200)["saved_samples"].([]any)
		if len(got) != 1 || !pack.EqualJSON(got[0].(record)["annotations"], notes) || got[0].(record)["run_id"] != id {
			t.Fatal("frozen descriptions missing from saved samples", term)
		}
	}
	raw, err := json.Marshal(hits)
	requireOK(t, err)
	if len(hits) != 2 || hits[0].(record)["run_id"] != id || hits[0].(record)["has_files"] != true || strings.Contains(string(raw), "file-") || strings.Contains(string(raw), "fastq") || strings.Contains(string(raw), ".fq") {
		t.Fatal("wrong source or file details leaked")
	}
	selectOne := func(want int) record { return scan(record{"sample_run_id": id, "records": []int{1}}, want) }
	scan(record{"sample_run_id": id, "records": []int{1, 1}}, 422)
	scan(record{"sample_query": "", "root_id": "intake"}, 422)
	proposal := selectOne(200)["pairing_proposal"].(record)
	d = pair(proposal, 200)
	rows := d["sample_rows"].([]any)
	cells := rows[0].(record)["cells"].(record)
	if len(rows) != 1 || oldRef == cells["fastq_1"] || cells["lane_id"] != "L01" || d["pairing_confirmation"] == nil {
		t.Fatal("not freshly paired")
	}
	if !pack.EqualJSON(rows[0].(record)["annotations"], notes) || !pack.EqualJSON(proposal["entries"].([]any)[0].(record)["annotations"], notes) {
		t.Fatal("lost annotations on reuse")
	}
	if find()[1].(record)["already_bound"] != true {
		t.Fatal("existing file not identified")
	}
	selectOne(422)
	check := editing(d)
	check["mode"], check["samples"] = "shadow", []record{cells}
	if v := s.request("POST", countAPI+"validate", check, false, 200); v["valid"] != true {
		t.Fatal(v["issues"])
	}

	clear()
	pending := selectOne(200)["pairing_proposal"].(record)
	writeFixture(t, root, "S_R1.fq", "changed\n")
	pair(pending, 422)
	if find()[0].(record)["needs_pairing"] != true {
		t.Fatal("missing re-pair warning")
	}
	selectOne(422)
	if !pack.EqualJSON(d, get()) {
		t.Fatal("failed reuse modified draft")
	}
}
