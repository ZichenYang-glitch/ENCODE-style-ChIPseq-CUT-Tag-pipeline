package main

import (
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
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

const countAPI = "workflows/sample-count/"

func editing(d record) record {
	return record{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "config": record{}, "options": record{}}
}

func rejectSiteLayout(t *testing.T, bin string, s serviceTest, reason string) {
	t.Helper()
	state := observeService(t, s)
	before := state()
	ctx, cancel := context.WithTimeout(t.Context(), 5*time.Second)
	defer cancel()
	out, err := exec.CommandContext(ctx, bin, "serve", "--config", s.cfg, "--json").CombinedOutput()
	if err == nil || !strings.Contains(string(out), "site.PlanFiles") || !strings.Contains(string(out), reason) || state() != before {
		t.Fatalf("expected %q without a database write, got %v %s", reason, err, out)
	}
}

// Explicitly invalid layouts fail at startup. A legacy site with no layout
// retains input review, but preflight cannot save an unusable plan.
func TestReferenceParameterDelivery(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"default", "sheet-only", "envelope", "nextflow.config", "layout-drift", "member-drift", "escaped-member", "flag", "flag-plan-drift", "flag-revision-drift"} {
		t.Run(mode, func(t *testing.T) {
			dir, _, _ := observationPack(t, "zero")
			decl := strings.Replace(readFixture(t, dir, "workflow.yaml"), "reference: null", "reference: {contract: ref-v1, bind_params: {sequence: fasta}}", 1)
			schema := `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"unit":{"const":"fragments","type":"string"},"fasta":{"type":"string","format":"file-path","exists":true}},"required":["unit","fasta"]}`
			withFlag := strings.HasPrefix(mode, "flag")
			if withFlag {
				decl = strings.Replace(decl, "sequence: fasta}", "sequence: fasta}, bind_flags: {source: {slot: sequence, param: indexed, true_value: primary, false_value: secondary}}", 1)
				schema = strings.Replace(schema, `"properties":{`, `"properties":{"indexed":{"type":"boolean"},`, 1)
			}
			writeFixture(t, dir, "workflow.yaml", decl)
			writeFixture(t, dir, "upstream/params.json", schema)
			lockInputPack(t, dir)
			tag := func(ref *pack.Reference, source string) {
				ref.Members[0].Metadata = map[string]string{"source": source}
				raw, e := json.Marshal(ref.Members)
				requireOK(t, e)
				raw, e = jcs.Transform(raw)
				requireOK(t, e)
				ref.ClosureSHA256 = pack.Digest(raw)
			}
			blocked := mode == "default" || mode == "sheet-only" || mode == "envelope" || mode == "nextflow.config"
			s := prepareService(t, t.Context(), bin, dir, 0, func(d *deployment) {
				d.Reference = namedSequenceRef(t, d.Volumes[safefs.Reference], "v1", "a&b.fa")
				if withFlag {
					tag(d.Reference, "secondary")
				}
				if mode != "default" {
					d.PlanFiles.SampleSheet = "plan/samples.tsv"
				}
				if !blocked {
					d.PlanFiles.Parameters = "plan/parameters.json"
				} else if mode == "envelope" || mode == "nextflow.config" {
					d.PlanFiles.Parameters = "plan/" + mode
				}
			})
			defer s.stop()
			if blocked && mode != "default" {
				reason := "invalid site plan file"
				if mode == "sheet-only" {
					reason = "reference parameters require an approved parameter file"
				}
				rejectSiteLayout(t, bin, s, reason)
				return
			}
			s.restart()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			body := editing(s.request("GET", countAPI+"intake-draft", nil, true, 200))
			body["sample_rows"] = []record{{"row_id": "r1", "cells": record{"sample": "S", "fragments": "17"}}}
			body = editing(s.request("PUT", countAPI+"intake-draft", body, true, 200))
			body["mode"], body["samples"] = "issue_snapshot", []record{{"sample": "S", "fragments": 17}}
			snap := s.request("POST", countAPI+"validate", body, true, 200)
			s.restart()
			again := s.cli("", "validate", "sample-count", "--file", s.write(body), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", body["contract_sha256"].(string))
			if snap["snapshot_sha256"] == nil || snap["snapshot_sha256"] != again["snapshot_sha256"] {
				t.Fatal("reference snapshot changed on restart")
			}
			id := s.request("POST", countAPI+"runs", record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "confirm"}, false, 200)["run"].(record)["run_id"].(string)
			route := "runs/" + id
			dbRoot := s.volumes[safefs.Database]
			db, err := sql.Open("sqlite", filepath.Join(dbRoot, "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			check := func(want int) {
				t.Helper()
				var attempts, generations int
				requireOK(t, db.QueryRow("SELECT (SELECT count(*) FROM run_attempts), (SELECT count(*) FROM run_generations)").Scan(&attempts, &generations))
				if attempts != want || generations != want {
					t.Fatalf("attempts=%d generations=%d", attempts, generations)
				}
			}
			plan := filepath.Join(dbRoot, "locks", id, "plan.json")
			pre := record{"expected_run_revision": 1}
			if blocked {
				s.request("POST", route+"/preflight", pre, false, 409)
				if _, err = os.Stat(plan); !os.IsNotExist(err) {
					t.Fatalf("unusable plan persisted: %v", err)
				}
				check(0)
				return
			}
			s.request("POST", route+"/preflight", pre, false, 200)
			s.stop()
			var saved struct {
				Inputs     map[string][]byte
				References []pack.Reference
			}
			raw, err := os.ReadFile(plan)
			requireOK(t, err)
			requireOK(t, json.Unmarshal(raw, &saved))
			var params record
			requireOK(t, json.Unmarshal(saved.Inputs["parameters.json"], &params))
			if params["fasta"] != "a&b.fa" || saved.References[0].Members[0].Path != params["fasta"] {
				t.Fatal("missing reference in execution inputs")
			}
			if withFlag && params["indexed"] != false {
				t.Fatal("reference flag missing from persisted plan")
			}
			switch mode {
			case "flag-plan-drift":
				// The plan passes the outer file seal. Replay must still
				// compare its actual parameter against the confirmation.
				var doc map[string]json.RawMessage
				requireOK(t, json.Unmarshal(raw, &doc))
				params["indexed"] = true
				saved.Inputs["parameters.json"], err = json.Marshal(params)
				requireOK(t, err)
				doc["Inputs"], err = json.Marshal(saved.Inputs)
				requireOK(t, err)
				writeFixture(t, filepath.Dir(plan), "plan.json", doc)
				writeFixture(t, filepath.Dir(plan), "plan.sha256", pack.Digest([]byte(readFixture(t, filepath.Dir(plan), "plan.json"))))
			case "flag-revision-drift":
				var d deployment
				requireOK(t, loadConfig(s.cfg, &d))
				d.Reference.Version = "v2"
				tag(d.Reference, "primary")
				writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d)
			case "layout-drift":
				var d deployment
				requireOK(t, loadConfig(s.cfg, &d))
				d.PlanFiles.Parameters = ""
				writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d)
				rejectSiteLayout(t, bin, s, "reference parameters require an approved parameter file")
				if readFixture(t, filepath.Dir(plan), "plan.json") != string(raw) {
					t.Fatal("invalid deployment changed the sealed plan")
				}
				// A valid new layout still cannot launch the old plan.
				d.PlanFiles.Parameters = "plan/other.json"
				writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d)
			case "member-drift":
				var doc map[string]json.RawMessage
				requireOK(t, json.Unmarshal(raw, &doc))
				saved.References[0].Members[0].Path = "a<b.fa"
				doc["References"], err = json.Marshal(saved.References)
				requireOK(t, err)
				writeFixture(t, filepath.Dir(plan), "plan.json", doc)
			}
			s.restart()
			start := record{"schema_version": "run-start-v1", "mode": "initial", "operation_key": "start", "expected_run_revision": 3, "parent_attempt_id": nil, "cache_envelope_sha256": nil}
			if mode == "escaped-member" || mode == "flag" {
				s.request("POST", route+"/start", start, false, 200)
				state := s.cli("", "run", "get", id, "--wait")["run"].(record)
				if state["state"] != "succeeded" {
					t.Fatal(state)
				}
				paramsFile := readFixture(t, s.volumes[safefs.Work], route+"/cache/config/parameters.json")
				if paramsFile != string(saved.Inputs["parameters.json"]) {
					t.Fatal("materialized parameters differ from plan")
				}
				result := route + "/generations/" + state["current_generation_id"].(string)
				var bundle record
				requireOK(t, json.Unmarshal([]byte(readFixture(t, s.volumes[safefs.Bundle], result+"/bundle.json")), &bundle))
				if bundle["reference"].(record)["closure_sha256"] != saved.References[0].ClosureSHA256 || readFixture(t, s.volumes[safefs.Bundle], result+"/results/counts.tsv") != "fragments\n17\n" {
					t.Fatal("published inputs or count differ")
				}
				check(1)
			} else {
				if reply := s.request("POST", route+"/start", start, false, 409); reply["code"] != "SNAPSHOT_STALE" {
					t.Fatal(reply)
				}
				check(0)
			}
		})
	}
}

func TestMappedIntakeDraft(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	decl := strings.Replace(readFixture(t, dir, "workflow.yaml"), "[sample, fragments]", "[sample, fragments, bio, tech, kind, experiment]\n    column_map: {sample_id: sample, biological_replicate: bio, technical_replicate: tech, assay: kind, experiment_id: experiment}", 1)
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "upstream/sample.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"sample":{"type":"string"},"fragments":{"type":"integer"},"bio":{"type":"integer","maximum":2},"tech":{"type":"integer"},"kind":{"type":"string"},"experiment":{"type":"string"}},"required":["sample","fragments","bio","tech","kind"]}`)
	lockInputPack(t, dir)
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	d := s.request("GET", countAPI+"intake-draft", nil, true, 200)
	for _, tc := range []struct {
		bio, tech int
		assay     string
		ok        bool
	}{{1, 1, "x", true}, {-1, 1, "x", false}, {1, -1, "x", false}, {1, 1, "a b", false}, {3, 0, "x", false}, {0, 0, "x", true}} {
		row := record{"sample_id": "S", "fragments": "8", "biological_replicate": fmt.Sprint(tc.bio), "technical_replicate": fmt.Sprint(tc.tech), "assay": tc.assay}
		put := editing(d)
		put["sample_rows"] = []record{{"row_id": "r1", "cells": row}}
		d = s.request("PUT", countAPI+"intake-draft", put, true, 200)
		raw, e := json.Marshal(d["intake"])
		requireOK(t, e)
		parsed, e := pack.ParseIntake(raw)
		requireOK(t, e)
		r := parsed.Rows[0]
		if !pack.EqualJSON(r.Fields, record{"fragments": "8"}) || !pack.EqualJSON(d["sample_rows"].([]any)[0].(record)["cells"], row) {
			t.Fatal("identity leaked into extension or editing cells changed", tc)
		}
		if tc.ok && (r.Biological == nil || *r.Biological != tc.bio || r.Technical == nil || *r.Technical != tc.tech || r.Assay == nil || *r.Assay != tc.assay) {
			t.Fatal("canonical identity lost", tc)
		}
		row["biological_replicate"], row["technical_replicate"], row["fragments"] = tc.bio, tc.tech, 8
		for _, mode := range []string{"shadow", "issue_snapshot"} {
			req := editing(d)
			req["mode"], req["samples"] = mode, []record{row}
			reply := s.request("POST", countAPI+"validate", req, true, 200)
			if reply["valid"] != tc.ok || (reply["samplesheet_sha256"] != nil) != tc.ok || (reply["snapshot_id"] != nil) != (mode == "issue_snapshot" && tc.ok) {
				t.Fatal(tc, reply)
			}
			if tc.ok {
				row["experiment_id"] = ""
				blank := s.request("POST", countAPI+"validate", req, true, 200)
				if blank["valid"] != true || blank["samplesheet_sha256"] != reply["samplesheet_sha256"] || blank["snapshot_sha256"] != reply["snapshot_sha256"] {
					t.Fatal("omitted and blank experiment differ", reply, blank)
				}
				if mode == "issue_snapshot" {
					cli := s.cli("", "validate", "sample-count", "--file", s.write(req), "--issue-snapshot", "--if-revision", fmt.Sprint(d["revision"]), "--contract-sha256", d["contract_sha256"].(string))
					if cli["snapshot_sha256"] != reply["snapshot_sha256"] || cli["samplesheet_sha256"] != reply["samplesheet_sha256"] {
						t.Fatal("CLI and workbench differ on blank experiment", cli, reply)
					}
				}
				delete(row, "experiment_id")
			}
		}
	}
}

func TestLanePairingValidation(t *testing.T) {
	dir, _ := inputPack(t, false)
	root := t.TempDir()
	for _, lane := range []string{"one", "two"} {
		requireOK(t, os.Mkdir(filepath.Join(root, lane), 0700))
		for _, name := range []string{"S_R1.fq", "S_R2.fq"} {
			writeFixture(t, filepath.Join(root, lane), name, lane+name)
		}
	}
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		d.References = []*pack.Reference{sequenceRef(t, d.Volumes[safefs.Reference], "v1")}
		d.ScanRoots["intake"] = root
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	d := s.request("GET", countAPI+"intake-draft", nil, true, 200)
	for _, lane := range []string{"one", "two"} {
		proposal := s.request("POST", "intake-scans", record{"root_id": "intake", "prefix": lane}, true, 200)["pairing_proposal"].(record)
		put := editing(d)
		put["sample_rows"] = d["sample_rows"]
		put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
		d = s.request("PUT", countAPI+"intake-draft", put, true, 200)
	}
	var samples []record
	for i, v := range d["sample_rows"].([]any) {
		cells := v.(record)["cells"].(record)
		cells["library_id"], cells["lane_id"], cells["reference_id"], cells["strandedness"] = "lib", fmt.Sprint(i+1), "v1", "auto"
		samples = append(samples, maps.Clone(cells))
	}
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	d = s.request("PUT", countAPI+"intake-draft", put, true, 200)
	s.restart()
	for _, mode := range []string{"shadow", "issue_snapshot"} {
		req := editing(d)
		req["mode"], req["samples"] = mode, samples
		good := s.request("POST", countAPI+"validate", req, false, 200)
		if good["valid"] != true || good["samplesheet_sha256"] == nil {
			t.Fatal(good)
		}
		for _, fields := range [][]string{{"fastq_1"}, {"fastq_2"}, {"fastq_1", "fastq_2"}, {"lane_id"}} {
			a, b := maps.Clone(samples[0]), maps.Clone(samples[1])
			for _, k := range fields {
				a[k], b[k] = b[k], a[k]
			}
			req["samples"] = []record{a, b}
			bad := s.request("POST", countAPI+"validate", req, false, 200)
			if bad["valid"] != false || bad["samplesheet_sha256"] != nil || bad["snapshot_id"] != nil {
				t.Fatal(mode, fields, bad)
			}
		}
	}
	// Unsaved edits to scientific metadata are still allowed in shadow.
	req := editing(d)
	samples[0]["percent_mapped"] = 20
	req["mode"], req["samples"] = "shadow", samples
	if res := s.request("POST", countAPI+"validate", req, false, 200); res["valid"] != true {
		t.Fatal(res)
	}
}

func TestReplacePairedDraft(t *testing.T) {
	dir, _ := parameterPack(t)
	columns := strings.NewReplacer("[sample, fragments]", "[sample, fastq_1]", "path_columns: []", "path_columns: [fastq_1]")
	writeFixture(t, dir, "workflow.yaml", columns.Replace(readFixture(t, dir, "workflow.yaml")))
	writeFixture(t, dir, "upstream/sample.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema",
		"type":"object","required":["sample","fastq_1"],"additionalProperties":false,
		"properties":{"sample":{"type":"string"},"fastq_1":{"type":"string","format":"file-path"}}}`)
	lockInputPack(t, dir)
	old, next := t.TempDir(), t.TempDir()
	writeFixture(t, old, "A_R1.fq", "A")
	writeFixture(t, old, "B_R1.fq", "B")
	writeFixture(t, next, "C_R1.fq", "C")
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		d.ScanRoots = map[string]string{"old": old, "next": next}
	})
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	get := func() record { return s.request("GET", path, nil, true, 200) }
	scan := func(root string) record {
		p := s.request("POST", "intake-scans", record{"root_id": root}, true, 200)["pairing_proposal"].(record)
		return record{"type": "apply_pairing", "pairing_proposal_id": p["proposal_id"], "proposal_digest": p["proposal_digest"]}
	}
	settings := record{"enabled": false, "offset": 0}
	put := editing(get())
	put["config"], put["sample_rows"], put["commands"] = settings, []record{}, []record{scan("old")}
	before := s.request("PUT", path, put, true, 200)
	rows := before["sample_rows"].([]any)
	if len(rows) != 2 || len(before["intake"].(record)["bindings"].([]any)) != 2 {
		t.Fatal("missing original bindings")
	}
	pair := scan("next")
	put = editing(before)
	put["config"], put["sample_rows"], put["commands"] = settings, rows[:1], []record{pair}
	s.request("PUT", path, put, true, 422) // Cannot reconfirm a leftover row with another scan.
	put["sample_rows"] = []record{}
	forged := maps.Clone(pair)
	forged["proposal_digest"] = strings.Repeat("0", 64)
	put["commands"] = []record{forged}
	s.request("PUT", path, put, true, 422)
	put["commands"] = []record{pair, {"type": "add_rows", "rows": rows[:1]}}
	s.request("PUT", path, put, true, 422) // Cannot reattach a discarded handle.
	remove := record{"type": "remove_rows", "row_ids": []any{rows[0].(record)["row_id"], rows[1].(record)["row_id"]}}
	patch := record{"schema_version": "intake-patch-v1", "proposal_id": "replace", "agent_id": "test",
		"draft_id": before["draft_id"], "base_revision": before["revision"], "contract_sha256": before["contract_sha256"],
		"commands": []record{remove, pair}}
	preview := s.request("PUT", path, patch, false, 200)["preview"].(record)
	if !pack.EqualJSON(get(), before) {
		t.Fatal("rejection or preview modified the draft")
	}
	after := s.request("PUT", path, patch, true, 200)
	s.request("PUT", path, patch, true, 409)
	if after["revision"] != float64(2) || !pack.EqualJSON(get(), after) {
		t.Fatal("replacement did not commit exactly once")
	}
	put = editing(after)
	put["config"], put["sample_rows"], put["commands"] = settings, []record{}, []record{scan("next")}
	manual := s.request("PUT", path, put, true, 200)
	for _, draft := range []record{preview, after, manual} {
		rows := draft["sample_rows"].([]any)
		bindings := draft["intake"].(record)["bindings"].([]any)
		if len(rows) != 1 || len(bindings) != 1 || draft["pairing_confirmation"] == nil || !pack.EqualJSON(draft["config"], settings) {
			t.Fatal("replacement lost settings or mixed the two scans")
		}
		cells, binding := rows[0].(record)["cells"].(record), bindings[0].(record)
		if cells["sample"] != "C" || cells["fastq_1"] != binding["id"] || binding["root_id"] != "next" {
			t.Fatal("replacement did not use the new scan")
		}
	}
}

func TestReadPresenceWithoutPattern(t *testing.T) {
	dir, _ := inputPack(t, false)
	var schema record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "upstream/sample.json")), &schema))
	item := schema["items"].(record)
	mate := item["properties"].(record)["fastq_2"].(record)
	delete(mate, "pattern")
	mate["minLength"] = 0
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	ref := sequenceRef(t, dir, "v1")
	inputFiles(t, dir)
	for _, required := range []bool{false, true} {
		if required {
			item["required"] = append(item["required"].([]any), "fastq_2")
		}
		writeFixture(t, dir, "upstream/sample.json", schema)
		a := lockInputPack(t, dir)
		for _, name := range []string{"", "S_R2.fq", "absent.fq"} {
			row := record{"sample_id": "S", "library_id": "b", "lane_id": "1", "reference_id": "v1", "layout": "PE", "fastq_1": "S_R1.fq", "fastq_2": name, "strandedness": "auto"}
			if name == "" {
				row["layout"] = "SE"
			}
			in := record{"config": record{}, "samples": []any{row}, "options": record{}}
			c, err := a.AdmitFixture(root, ref, nil, in, nil)
			want := name == "S_R2.fq" || !required && name == ""
			if (err == nil) != want || !want && len(c.Sheet) != 0 {
				t.Fatalf("required=%t R2=%q err=%v sheet=%q", required, name, err, c.Sheet)
			}
		}
	}
}
