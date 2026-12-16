package main

import (
	"bytes"
	"database/sql"
	"encoding/json"
	"maps"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
)

func inputPack(t *testing.T, native bool) (string, *pack.AST) {
	t.Helper()
	dir, _, _ := observationPack(t, "zero")
	upstream := "../../src/encode_pipeline/contracts/nfcore_rnaseq"
	replace := strings.NewReplacer(
		"format: tsv", "format: csv",
		"[sample, fragments]", "[sample, fastq_1, fastq_2, strandedness, percent_mapped]",
		"path_columns: []", "path_columns: [fastq_2, fastq_1]\n    column_map: {sample_id: sample, lane_id: null}\n    internal_columns: [library_id, lane_id, layout, reference_id]",
		"reference: null", "reference: {contract: ref-v1, bind_params: {sequence: fasta}}")
	decl := replace.Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "upstream/sample.json", readFixture(t, upstream, "samplesheet-schema-3.26.0.json"))
	if native {
		writeFixture(t, dir, "upstream/params.json", readFixture(t, upstream, "nextflow-schema-3.26.0.json"))
		decl = strings.NewReplacer("sections: []", "sections: [{id: mapping, title: Threshold, expose: [min_mapped_reads]}]", "unit: fragments", "aligner: star_salmon").Replace(decl)
	} else {
		writeFixture(t, dir, "upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"unit":{"type":"string"},"fasta":{"type":"string","format":"file-path","exists":true}},"required":["unit","fasta"]}`)
	}
	writeFixture(t, dir, "workflow.yaml", decl)
	return dir, lockInputPack(t, dir)
}

func lockInputPack(t *testing.T, dir string) *pack.AST {
	t.Helper()
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	a, e := pack.Compile(root)
	requireOK(t, e)
	again, e := pack.Compile(root)
	requireOK(t, e)
	if !bytes.Equal(a.Projection(), again.Projection()) || !bytes.Equal(a.Lock(), again.Lock()) {
		t.Fatal("compile drift")
	}
	writeFixture(t, dir, "pack.lock.json", string(a.Lock()))
	writeFixture(t, dir, "workbench.schema.json", string(a.Projection()))
	return a
}

func sequenceRef(t *testing.T, dir, version string) *pack.Reference {
	return namedSequenceRef(t, dir, version, version+".fa")
}

func namedSequenceRef(t *testing.T, dir, version, name string) *pack.Reference {
	t.Helper()
	data := "fixture " + version + "\n"
	writeFixture(t, dir, name, data)
	members := []pack.ReferenceMember{{Slot: "sequence", Path: name, Size: int64(len(data)), SHA: pack.Digest([]byte(data))}}
	b, e := json.Marshal(members)
	requireOK(t, e)
	b, e = jcs.Transform(b)
	requireOK(t, e)
	return &pack.Reference{Name: "ref-" + version, Version: version, Assembly: "synthetic", Contract: "ref-v1", ClosureSHA256: pack.Digest(b), Members: members}
}

const nativeCSV = "sample,fastq_1,fastq_2,strandedness,percent_mapped\nS,S_R1.fq,S_R2.fq,auto,25\nS1,S1_R1.fq,,auto,25\n"

func inputFiles(t *testing.T, dir string) {
	for _, name := range []string{"S_R1.fq", "S_R2.fq", "S1_R1.fq"} {
		writeFixture(t, dir, name, "synthetic\n")
	}
}

func TestNativeConformance(t *testing.T) {
	dir, _ := inputPack(t, true)
	f := filepath.Join(dir, "fixtures")
	ref := sequenceRef(t, f, "v1")
	inputFiles(t, f)
	first := record{"sample_id": "S", "library_id": "b", "lane_id": "1", "layout": "PE", "reference_id": "v1", "strandedness": "auto", "percent_mapped": 25, "fastq_1": "S_R1.fq", "fastq_2": "S_R2.fq"}
	second := record{"sample_id": "S1", "library_id": "b", "lane_id": "1", "layout": "SE", "reference_id": "v1", "strandedness": "auto", "percent_mapped": 25, "fastq_1": "S1_R1.fq", "fastq_2": ""}
	cases := []record{}
	add := func(name, outcome string, row record) {
		cases = append(cases, record{"case_id": name, "inputs": record{"config": record{"min_mapped_reads": 5}, "samples": []record{row, second}, "options": record{}}, "reference": ref, "expected": outcome, "samplesheet_sha256": pack.Digest([]byte(nativeCSV))})
	}
	add("native", "pass", first)
	for name, change := range map[string]record{
		"enum": {"strandedness": "invalid"}, "upper": {"percent_mapped": 101}, "negative": {"percent_mapped": -1},
		"missing": {"fastq_1": "none.fq"}, "escape": {"fastq_1": "../S_R1.fq"}, "alias": {"fastq_1": "S1_R1.fq"},
		"mismatched-layout": {"layout": "SE"}, "reference": {"reference_id": "absent"}, "native-alias": {"sample": "S"},
		"suffix": {"fastq_1": "v1.fa"}, "space": {"sample_id": "A B"}, "missing-required": {"strandedness": ""},
	} {
		row := maps.Clone(first)
		maps.Copy(row, change)
		add(name, "schema-reject", row)
	}
	writeFixture(t, f, "conformance.json", cases)
	bin := buildService(t)
	check := func(pass bool) {
		t.Helper()
		b, e := exec.CommandContext(t.Context(), bin, "pack", "conformance", dir, "--inputs-only", "--json").CombinedOutput()
		var report suiteReport
		if json.Unmarshal(b, &report) != nil || (e == nil) != pass || report.OK != pass || len(report.Cases) != len(cases)+1 {
			t.Fatalf("%v %s", e, b)
		}
	}
	check(true)
	cases[0]["samplesheet_sha256"] = strings.Repeat("0", 64)
	writeFixture(t, f, "conformance.json", cases)
	check(false)
}

func TestControlledSnapshot(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"native", "multiple", "read-drift", "ref-drift", "registry-drift"} {
		t.Run(mode, func(t *testing.T) {
			native := mode == "native" || mode == "multiple"
			dir, a := inputPack(t, native)
			reads := t.TempDir()
			inputFiles(t, reads)
			var refs []*pack.Reference
			s := prepareService(t, t.Context(), bin, dir, 0, func(d *deployment) {
				refs = []*pack.Reference{sequenceRef(t, d.Volumes[safefs.Reference], "v1")}
				if mode == "multiple" {
					refs = append(refs, sequenceRef(t, d.Volumes[safefs.Reference], "v2"))
				}
				d.References = refs
				d.ScanRoots["intake"] = reads
				d.PlanFiles = pack.PlanFiles{Parameters: "plan/p.json", SampleSheet: "plan/samples.csv"}
			})
			defer s.stop()
			if native {
				rejectSiteLayout(t, bin, s, "missing native engine input")
				// A legacy site without a plan still supports confirmation only.
				var d deployment
				requireOK(t, loadConfig(s.cfg, &d))
				d.PlanFiles = pack.PlanFiles{}
				writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d)
			}
			s.restart()
			base := "workflows/sample-count/"
			draft := base + "intake-draft"
			profiles := s.request("GET", base+"reference-profiles?limit=1", nil, false, 200)
			page := profiles["profiles"].([]any)
			if len(page) != 1 || page[0].(record)["manifest_sha256"] != refs[0].ClosureSHA256 || profiles["complete"] != (len(refs) == 1) {
				t.Fatal(profiles)
			}
			if len(refs) > 1 {
				next := s.request("GET", base+"reference-profiles?cursor="+profiles["next_cursor"].(string), nil, false, 200)
				if next["profiles"].([]any)[0].(record)["reference_profile_revision_id"] != "v2" {
					t.Fatal(next)
				}
			}
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			d := s.request("GET", draft, nil, true, 200)
			scan := s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 200)
			proposal := scan["pairing_proposal"].(record)
			put := editing(d)
			put["sample_rows"] = d["sample_rows"]
			put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
			d = s.request("PUT", draft, put, true, 200)
			rows := d["sample_rows"].([]any)
			if len(rows) != 2 {
				t.Fatal(rows)
			}
			var samples []record
			for i, v := range rows {
				cells := v.(record)["cells"].(record)
				cells["library_id"], cells["lane_id"], cells["reference_id"], cells["strandedness"], cells["percent_mapped"] = "b", "1", "v1", "auto", "25"
				if mode == "multiple" && i == 1 {
					cells["reference_id"] = "v2"
				}
				row := maps.Clone(cells)
				row["percent_mapped"] = 25
				samples = append(samples, row)
			}
			put = editing(d)
			put["sample_rows"] = rows
			d = s.request("PUT", draft, put, true, 200)
			intake, e := json.Marshal(d["intake"])
			requireOK(t, e)
			parsed, e := pack.ParseIntake(intake)
			requireOK(t, e)
			if parsed.Rows[1].R2 != nil || parsed.Rows[1].Reference == nil || *parsed.Rows[1].Reference != samples[1]["reference_id"] {
				t.Fatal("lost row identity")
			}
			if d["pairing_confirmation"] == nil {
				t.Fatal("lost pairing")
			}
			req := editing(d)
			req["mode"], req["samples"] = "issue_snapshot", samples
			start := time.Now()
			web := s.request("POST", base+"validate", req, true, 200)
			if web["valid"] != true || web["samplesheet_sha256"] != pack.Digest([]byte(nativeCSV)) {
				t.Fatal(web)
			}
			elapsed := time.Since(start)
			s.restart()
			stored := s.cli("", "draft", "get", "sample-count")
			if !pack.EqualJSON(stored["sample_rows"], d["sample_rows"]) || stored["pairing_confirmation"] == nil {
				t.Fatal("draft drift")
			}
			cli := s.cli("", "validate", "sample-count", "--file", s.write(req), "--issue-snapshot", "--if-revision", "2", "--contract-sha256", d["contract_sha256"].(string))
			if web["snapshot_sha256"] != cli["snapshot_sha256"] || web["samplesheet_sha256"] != cli["samplesheet_sha256"] {
				t.Fatal(web, cli)
			}
			t.Logf("browser validation %s, same CLI snapshot after restart, CSV SHA-256 %s", elapsed, cli["samplesheet_sha256"])
			db, e := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, e)
			defer func() { _ = db.Close() }()
			var raw []byte
			requireOK(t, db.QueryRow("SELECT canonical_payload FROM input_snapshots WHERE snapshot_id=?", web["snapshot_id"]).Scan(&raw))
			var frozen struct {
				Version    int `json:"schema_version"`
				Inputs     any
				References []*pack.Reference
				Bindings   map[string]pack.ScanBinding
				Digest     string `json:"admission_sha256"`
			}
			requireOK(t, json.Unmarshal(raw, &frozen))
			if frozen.Version != 2 || len(frozen.References) != len(refs) || len(frozen.Bindings) != 3 || pack.Digest(raw) != web["snapshot_sha256"] {
				t.Fatal("incomplete confirmation")
			}
			rr, e := openReference(s.volumes[safefs.Reference])
			requireOK(t, e)
			defer func() { _ = rr.Close() }()
			root, e := openReference(reads)
			requireOK(t, e)
			defer func() { _ = root.Close() }()
			site, e := a.Register(rr, nil, refs)
			requireOK(t, e)
			site.Scanner = &pack.Scanner{Roots: map[string]*safefs.Root{"intake": root}}
			c, e := a.Admit(site, frozen.Inputs, frozen.Bindings)
			requireOK(t, e)
			again, e := a.SampleSheet(c.Inputs)
			requireOK(t, e)
			if c.Digest != frozen.Digest || string(c.Sheet) != nativeCSV || !bytes.Equal(c.Sheet, again) {
				t.Fatal("replay drift")
			}
			run := s.request("POST", base+"runs", record{"snapshot_id": web["snapshot_id"], "snapshot_sha256": web["snapshot_sha256"], "create_key": "submit"}, false, 200)["run"].(record)
			id := run["run_id"].(string)
			if native {
				swap := maps.Clone(req)
				one, two := maps.Clone(samples[0]), maps.Clone(samples[1])
				one["fastq_1"], two["fastq_1"] = two["fastq_1"], one["fastq_1"]
				swap["samples"], swap["mode"] = []record{one, two}, "shadow"
				if res := s.request("POST", base+"validate", swap, true, 200); res["valid"] != false {
					t.Fatal("swapped file handles accepted", res)
				}
				for _, bad := range []record{{"fastq_1": "S_R1.fq"}, {"fastq_1": samples[1]["fastq_1"]}, {"reference_id": "not-registered"}, {"reference_id": ""}, {"strandedness": "other"}} {
					invalid := maps.Clone(req)
					row := maps.Clone(samples[0])
					maps.Copy(row, bad)
					invalid["samples"] = []record{row, samples[1]}
					response := s.request("POST", base+"validate", invalid, true, 200)
					if response["valid"] != false || response["snapshot_id"] != nil || response["samplesheet_sha256"] != nil {
						t.Fatal(response)
					}
				}
				s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, 409)
				var attempts int
				requireOK(t, db.QueryRow("SELECT count(*) FROM run_attempts").Scan(&attempts))
				if attempts != 0 {
					t.Fatal("confirmation-only input became executable")
				}
				return
			}
			s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, 200)
			s.stop()
			switch mode {
			case "read-drift":
				file := filepath.Join(reads, "S_R1.fq")
				stat, e := os.Stat(file)
				requireOK(t, e)
				writeFixture(t, reads, "S_R1.fq", "SYNTHETIC\n")
				requireOK(t, os.Chtimes(file, stat.ModTime(), stat.ModTime()))
			case "ref-drift":
				path := filepath.Join(s.volumes[safefs.Reference], "v1.fa")
				requireOK(t, os.Rename(path, path+".original"))
				writeFixture(t, s.volumes[safefs.Reference], "v1.fa", "fixture v1\n")
			case "registry-drift":
				var d deployment
				requireOK(t, loadConfig(s.cfg, &d))
				d.References[0].Assembly = "other"
				writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d)
			}
			s.restart()
			startRun := record{"schema_version": "run-start-v1", "mode": "initial", "operation_key": "start", "expected_run_revision": 3, "parent_attempt_id": nil, "cache_envelope_sha256": nil}
			bad := s.request("POST", "runs/"+id+"/start", startRun, false, 409)
			var attempts int
			requireOK(t, db.QueryRow("SELECT count(*) FROM run_attempts").Scan(&attempts))
			if bad["code"] != "SNAPSHOT_STALE" || attempts != 0 {
				t.Fatal(bad, attempts)
			}
		})
	}
}
