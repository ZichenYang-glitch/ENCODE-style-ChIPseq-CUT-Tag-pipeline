package main

import (
	"bytes"
	"database/sql"
	"encoding/json"
	"fmt"
	"maps"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const planCSV = "sample,experiment,fastq_1,fastq_2\ns000001,E,S_R1.fq,S_R2.fq\ns000002,,S1_R1.fq,\n"
const planParams = `{"enabled":true,"input":"plan/lanes.csv","outdir":"results","resources":["v2.fa","v1.fa"],"unit":"fragments"}`

var nativeLayout = pack.PlanFiles{Parameters: "plan/options.json", SampleSheet: "plan/lanes.csv"}

func planFixture(t *testing.T, mode string) (string, record) {
	t.Helper()
	dir, c, _ := observationPack(t, "zero")
	f := filepath.Join(dir, "fixtures")
	inputFiles(t, f)
	c["references"] = []*pack.Reference{sequenceRef(t, f, "v1"), sequenceRef(t, f, "v2")}
	c["inputs"] = record{"config": record{"enabled": true}, "options": record{}, "samples": []record{
		{"sample_id": "S", "experiment_id": "E", "layout": "PE", "fastq_1": "S_R1.fq", "fastq_2": "S_R2.fq", "reference_id": "v2"},
		{"sample_id": "S1", "layout": "SE", "fastq_1": "S1_R1.fq", "fastq_2": "", "reference_id": "v1"},
	}}
	c["samplesheet_sha256"] = pack.Digest([]byte(planCSV))
	c["plan_files"] = nativeLayout
	c["engine_params"] = record{"input": nativeLayout.SampleSheet, "outdir": "results"}
	header, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "  samplesheet:")
	decl := header + `  output_mode: files
  samplesheet:
    format: csv
    upstream_schema: upstream/sample.json
    expose_columns: [sample, experiment, fastq_1, fastq_2]
    column_map: {sample_id: sample, experiment_id: experiment}
    internal_columns: [layout, reference_id]
    path_columns: [fastq_1, fastq_2]
schema:
  upstream_params: upstream/params.json
  sections: [{id: switches, title: Switches, expose: [enabled]}]
  locked_params: {unit: fragments}
reference: {contract: ref-v1, bind_params: {sequence: resources}}
outputs:
  required_anchors: []
  artifacts:
    - {role: counts, glob: counts.tsv, scope: run, cardinality: one, format_profile: counts-v1}
    - {role: experiment, glob: 'exp/{experiment}.bin', scope: experiment, cardinality: one, format_profile: opaque}
    - {role: item, glob: '{sample}/item.bin', scope: sample, cardinality: one, format_profile: opaque}
    - {role: lanes, glob: '{sample}/lane-*.bin', scope: sample, cardinality: many, format_profile: opaque}
    - {role: note, glob: '{sample}/note-*.bin', scope: sample, cardinality: optional, format_profile: opaque}
`
	// The lane's generated artifact ID is also a legal, unrelated run role.
	// Freeze the lane via an anchor or the existing plan Hook, never the run file.
	if mode == "missing-one-anchor" || mode == "missing-one-hook" {
		const lane = "s000002/lane-2.bin"
		if mode == "missing-one-anchor" {
			decl = strings.Replace(decl, "required_anchors: []", "required_anchors: ["+lane+"]", 1)
		}
		decl += fmt.Sprintf("    - {role: lanes.s000002.%s, glob: 'required-*.bin', scope: run, cardinality: one, format_profile: opaque}\n", pack.Digest([]byte(lane))[:16])
	}
	standard := strings.HasSuffix(mode, "-reference") || mode == "declarative" || mode == "missing-one-anchor" || mode == "wrong-branch" || mode == "site-names" || strings.HasPrefix(mode, "mutate-")
	if standard {
		decl += `    - {role: selected, glob: route.bin, scope: run, cardinality: one, format_profile: opaque, when_config: {enabled: true, unit: fragments}}
    - {role: alternate, glob: route.bin, scope: run, cardinality: one, format_profile: opaque, when_config: {enabled: false}}
    - {role: disabled, glob: other.bin, scope: run, cardinality: optional, format_profile: opaque, when_config: {enabled: false}}
`
	}
	if strings.HasSuffix(mode, "-reference") {
		decl += `handoffs:
  - {profile: results, required: true, include_roles: [item, counts, selected, alternate, experiment]}
  - {profile: lanes, required: false, include_roles: [lanes]}
`
	}
	decl += `qc:
  dictionary: dictionary.json
  sources: [{role: counts, reader: tsv, selector: counts}]
`
	writeFixture(t, dir, "upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","additionalProperties":false,"required":["enabled","input","outdir","resources","unit"],"properties":{
	"input":{"type":"string","format":"file-path","exists":true},"outdir":{"type":"string","format":"directory-path"},
	"resources":{"type":"array","items":{"type":"string"}},"enabled":{"type":"boolean"},"unit":{"type":"string"}}}`)
	if mode == "site-names" {
		const file = "upstream/params.json"
		var schema record
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, file)), &schema))
		for name, value := range c["engine_params"].(record) {
			schema["properties"].(record)[name].(record)["const"] = value
		}
		writeFixture(t, dir, file, schema)
	}
	writeFixture(t, dir, "upstream/sample.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","required":["sample","fastq_1"],"additionalProperties":false,"properties":{
	"sample":{"type":"string","pattern":"^s[0-9]{6}$"},"experiment":{"type":"string","minLength":1},
	"fastq_1":{"type":"string","format":"file-path","exists":true},"fastq_2":{"type":"string","format":"file-path","exists":true}}}`)
	var dict record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	dict["formats"].(record)["opaque"] = record{"media_type": "application/octet-stream", "encoding": "identity", "entity_level": "owner", "unit": "bytes", "scaling": "none", "reader": "bytes", "visibility": "public", "columns": []string{}}
	writeFixture(t, dir, "dictionary.json", dict)

	engine := `import sys, json
from pathlib import Path
params = json.loads(Path("plan/options.json").read_bytes())
assert params == json.loads('` + planParams + `')
sheet = sys.stdin.buffer.read()
assert set(Path("plan").iterdir()) == {Path("plan/options.json"), Path(params["input"])}
assert sheet == Path(params["input"]).read_bytes() == ` + fmt.Sprintf("b%q", planCSV) + `
root = Path(params["outdir"])
(root / "empty").mkdir(parents=True)
def emit(name, data):
    dst = root / name
    dst.parent.mkdir(parents=True,exist_ok=True)
    dst.write_text(data)
`
	var outputs, artifacts []record
	add := func(role, token, path, body string) {
		id := role
		if token != "" {
			id += "." + token
		}
		if role == "lanes" {
			id += "." + pack.Digest([]byte(path))[:16]
		}
		mime := "application/octet-stream"
		if role == "counts" {
			mime = "text/tab-separated-values"
		}
		writeFixture(t, f, id+".out", body)
		outputs = append(outputs, record{"output": path, "role": role, "artifact_id": id, "golden": id + ".out"})
		artifacts = append(artifacts, record{"output_type": role, "relative_path": "results/" + path, "mime_type": mime})
		if body == "lane2" && mode == "wrong-owner" {
			path = "s000001/lane-2.bin"
		}
		engine += fmt.Sprintf("emit(%q,%q)\n", path, body)
	}
	add("counts", "", "counts.tsv", "fragments\n17\n")
	add("experiment", "E", "exp/E.bin", "E")
	add("item", "s000001", "s000001/item.bin", "one")
	add("item", "s000002", "s000002/item.bin", "two")
	add("lanes", "s000002", "s000002/lane-1.bin", "lane1")
	add("lanes", "s000002", "s000002/lane-2.bin", "lane2")
	add("note", "s000001", "s000001/note-a.bin", "note")
	if standard {
		add("selected", "", "route.bin", "selected")
	}
	engine += map[string]string{
		"extra-output":   `emit("foreign","extra")`,
		"wrong-branch":   `emit("other.bin","disabled")`,
		"missing":        `(root/"s000002/lane-2.bin").unlink()`,
		"two-optional":   `emit("s000001/note-b.bin","twice")`,
		"mutate-add":     `Path("plan/extra.json").write_text("{}")`,
		"mutate-write":   `Path("plan/options.json").write_text("{}")`,
		"mutate-remove":  `Path("plan/lanes.csv").unlink()`,
		"mutate-replace": `Path("plan/lanes.csv").replace("plan/options.json")`,
	}[mode]
	c["engine"] = record{"outputs": outputs}
	results := c["results"].(record)
	results["extract"] = record{"artifacts": artifacts}
	delete(results, "validate")
	delete(results, "plan")
	if !standard {
		decl = strings.Replace(decl, "qualification_tier: standard", "qualification_tier: qualified", 1) + `hooks:
  plan: {interpreter: python, entry: hooks/oneshot.py}
  extract: {interpreter: python, entry: hooks/oneshot.py}
`
		member := record{"role": "lanes", "scope": "sample", "owner": "S1", "route_id": "lanes", "relative_path": "s000002/lane-2.bin"}
		raw, e := json.Marshal(member)
		requireOK(t, e)
		script := readFixture(t, dir, "hooks/oneshot.py")
		before, _, _ := strings.Cut(script, `if verb == "validate":`)
		_, after, _ := strings.Cut(script, "response = dict(")
		script = before + `if verb == "plan":
    rows = payload["inputs"]["samples"]
    assert "experiment_id" not in rows[1] and "fastq_2" not in rows[1]
    assert [r["reference_id"] for r in rows] == ["v2","v1"]
    assert payload["reference"] == {"sequence":["v2.fa","v1.fa"]}
    assert payload["engine_params"] == {"input":"plan/lanes.csv","outdir":"results"}
    files = payload["plan_files"]
    params = dict(payload["engine_params"],unit="fragments",enabled=payload["inputs"]["config"]["enabled"],resources=payload["reference"]["sequence"])
    table = io.StringIO()
    writer = csv.writer(table,lineterminator="\n")
    writer.writerow(["sample","experiment","fastq_1","fastq_2"])
    for i,row in enumerate(rows,1):
        writer.writerow(["s%06d"%i,row.get("experiment_id"),row["fastq_1"],row.get("fastq_2")])
    content = {files["parameters"]:json.dumps(params,sort_keys=True,separators=(",",":")), files["samplesheet"]:table.getvalue()}
    argv = ["python3","upstream/count.py"]
    members = [` + string(raw) + `]
` + map[string]string{
			"nondeterministic": `    if args.request: content[files["parameters"]] += " "`,
			"unstable-route":   `    if args.request: members.clear()`,
			"extra-plan":       `    content["plan/other.json"] = "{}"`,
			"swapped":          `    content[files["parameters"]] = json.dumps(dict(params,resources=list(reversed(params["resources"]))))`,
			"read-drift":       `    content[files["samplesheet"]] = table.getvalue().replace("S_R1","S1_R1")`,
			"locked-drift":     `    content[files["parameters"]] = json.dumps(dict(params,unit="other"))`,
			"exposed-drift":    `    content[files["parameters"]] = json.dumps(dict(params,enabled=False))`,
			"reserved":         `    content[files["parameters"]] = json.dumps(dict(params,resume=True))`,
			"argv":             `    argv.append("--extra")`,
			"route":            `    members[0]["route_id"] = "unknown"`,
			"claim":            `    members[0]["owner"] = "S"`,
		}[mode] + `
    writes = []
    for name,body in content.items():
        Path(name).write_text(body)
        writes.append(dict(path=name,sha256=hashlib.sha256(body.encode()).hexdigest()))
    result = dict(command=dict(argv=argv,cwd="work",env={}),writes=writes,expected_outputs=[],members=members)
else:
    plan = payload["plan"]
    assert len(plan["owners"]) == 2 and plan["owners"][1]["experiment_id"] is None
    assert len(plan["expected_members"]) == 5 and len(payload["proofs"]) == 7
    assert any(m["route_id"] == "lanes" and m["owner"] == "S1" for m in plan["expected_members"])
    result = dict(artifacts=[dict(output_type=s["output_type"],relative_path=s["relative_path"],mime_type="text/tab-separated-values" if s["output_type"]=="counts" else "application/octet-stream") for s in payload["artifacts"]])
response = dict(` + after
		writeFixture(t, dir, "hooks/oneshot.py", script)
		results["plan"] = record{"command": record{"argv": []string{"python3", "upstream/count.py"}, "cwd": "work", "env": record{}}, "writes": []record{
			{"path": nativeLayout.Parameters, "sha256": pack.Digest([]byte(planParams))}, {"path": nativeLayout.SampleSheet, "sha256": pack.Digest([]byte(planCSV))}},
			"expected_outputs": []string{}, "members": []record{member}}
	}
	if mode == "one-reference" {
		c["references"] = c["references"].([]*pack.Reference)[1:]
		c["inputs"].(record)["samples"].([]record)[1]["reference_id"] = "v2"
		engine = strings.Replace(engine, "v1.fa", "v2.fa", 1)
	}
	decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(engine)), 1)
	writeFixture(t, dir, "upstream/count.py", engine)
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, f, "conformance.json", []record{c})
	lockInputPack(t, dir)
	return dir, c
}

func TestNativePlanDelivery(t *testing.T) {
	t.Parallel()
	bin := buildService(t)
	for _, mode := range []string{"declarative", "one-reference", "multi-reference", "qualified", "extra-output", "missing", "two-optional", "wrong-owner", "wrong-branch",
		"missing-one-anchor", "missing-one-hook",
		"site-names", "mutate-add", "mutate-write", "mutate-remove", "mutate-replace",
		"nondeterministic", "unstable-route", "extra-plan", "swapped", "read-drift", "locked-drift", "exposed-drift", "reserved", "argv", "route", "claim"} {
		t.Run(mode, func(t *testing.T) {
			dir, c := planFixture(t, mode)
			delivery := strings.HasSuffix(mode, "-reference")
			pass := delivery || mode == "declarative" || mode == "qualified" || mode == "site-names"
			engineFail := strings.HasPrefix(mode, "mutate-")
			verifyFail := slices.Contains([]string{"extra-output", "missing", "two-optional", "wrong-owner", "wrong-branch"}, mode)
			out, e := exec.CommandContext(t.Context(), bin, "pack", "conformance", dir, "--json").CombinedOutput()
			var report suiteReport
			if json.Unmarshal(out, &report) != nil || (e == nil) != pass || report.OK != pass || len(report.Cases) < 2 || report.Cases[0].Status != "pass" {
				t.Fatalf("conformance %v %s", e, out)
			}
			t.Logf("conformance %s", out)
			if engineFail && !slices.Contains(report.Cases[1].Issues, "fixture engine failed") {
				t.Fatal("expected read-only fixture plan", report)
			}
			if (mode == "nondeterministic" || mode == "unstable-route") && !slices.Contains(report.Cases[1].Issues, "plan replay differs") {
				t.Fatal("expected independent replay rejection", report)
			}
			if (verifyFail || mode == "route" || mode == "claim" || strings.HasPrefix(mode, "missing-one-")) && !slices.Contains(report.Cases[1].Issues, bundle.ErrInventory.Error()) {
				t.Fatal("expected rejection by output selection", report)
			}
			want := 0
			if verifyFail || engineFail {
				want = 4
			}
			reads := t.TempDir()
			inputFiles(t, reads)
			s := startService(t, t.Context(), bin, dir, want, func(d *deployment) {
				if delivery {
					tableSite(t, bin)(d)
				}
				d.PlanFiles = nativeLayout
				d.EngineParams = c["engine_params"].(record)
				d.ScanRoots["intake"] = reads
				d.References = []*pack.Reference{sequenceRef(t, d.Volumes[safefs.Reference], "v1"), sequenceRef(t, d.Volumes[safefs.Reference], "v2")}
			})
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			start := time.Now()
			draft := countAPI + "intake-draft"
			d := s.request("GET", draft, nil, true, 200)
			proposal := s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 200)["pairing_proposal"].(record)
			put := editing(d)
			put["sample_rows"] = d["sample_rows"]
			put["config"] = record{"enabled": true}
			put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
			d = s.request("PUT", draft, put, true, 200)
			rows := d["sample_rows"].([]any)
			var samples []record
			for i, v := range rows {
				cells := v.(record)["cells"].(record)
				cells["reference_id"], cells["experiment_id"] = []string{"v2", "v1"}[i], []string{"E", ""}[i]
				if mode == "one-reference" {
					cells["reference_id"] = "v2"
				}
				samples = append(samples, maps.Clone(cells))
			}
			put = editing(d)
			put["config"], put["sample_rows"] = record{"enabled": true}, rows
			d = s.request("PUT", draft, put, true, 200)
			req := editing(d)
			req["config"], req["samples"], req["mode"] = put["config"], samples, "issue_snapshot"
			web := s.request("POST", countAPI+"validate", req, true, 200)
			delete(samples[1], "experiment_id")
			snap := s.cli("", "validate", "sample-count", "--file", s.write(req), "--issue-snapshot", "--if-revision", "2", "--contract-sha256", d["contract_sha256"].(string))
			if web["valid"] != true || web["snapshot_sha256"] != snap["snapshot_sha256"] || snap["samplesheet_sha256"] != c["samplesheet_sha256"] {
				t.Fatal(web, snap)
			}
			db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			db.SetMaxIdleConns(0)
			ctrl := controlSQL{db, t}
			if !pass && !verifyFail && !engineFail {
				checkNoPlan(t, s, snap, ctrl)
				return
			}
			var interrupted string
			if mode == "site-names" {
				// Reproduce a stop after sealing the plan but before committing
				// the final preflight transition. Leave both seals intact.
				interrupted = createNativeRun(s, snap)
				s.request("POST", "runs/"+interrupted+"/preflight", record{"expected_run_revision": 1}, false, 200)
				s.stop()
				ctrl.exec("UPDATE runs SET state='validating' WHERE run_id=? AND state='planned'", interrupted)
				if ctrl.count("SELECT count(*) FROM runs WHERE state='validating'") != 1 {
					t.Fatal("missing interrupted plan")
				}
			}
			s.restart()
			if interrupted != "" {
				if got := s.cli("", "run", "get", interrupted)["run"].(record); got["state"] != "planned" {
					t.Fatal("failed to recover approved native inputs", got)
				}
			}
			st := s.cli("", "run", "submit", "sample-count", "--operation-key", "submit", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
			id := st["run_id"].(string)
			dirDB := filepath.Join(s.volumes[safefs.Database], "locks", id)
			base := filepath.Join(s.volumes[safefs.Bundle], "runs", id)
			var p lifecycle.Plan
			raw := readFixture(t, dirDB, "plan.json")
			requireOK(t, json.Unmarshal([]byte(raw), &p))
			expected := planParams
			if mode == "one-reference" {
				expected = strings.Replace(expected, "v1.fa", "v2.fa", 1)
			}
			if pack.Digest([]byte(raw)) != readFixture(t, dirDB, "plan.sha256") || len(p.Inputs) != 2 || string(p.Inputs["options.json"]) != expected || string(p.Inputs["lanes.csv"]) != planCSV || !slices.Equal(p.Argv, []string{"python3", "upstream/count.py"}) || len(p.Anchors) != 0 {
				t.Fatal("wrong native plan", raw)
			}
			if !pass {
				if engineFail {
					s.restart()
					st = s.cli("", "run", "get", id)["run"].(record)
					if st["state"] != "failed" || ctrl.count("SELECT count(*) FROM run_attempts") != 1 {
						t.Fatal("engine wrote a read-only plan", st)
					}
				} else if st["state"] != "verification_failed" || ctrl.count("SELECT count(*) FROM run_attempts WHERE failure_phase='extract'") != 1 {
					t.Fatal(st)
				}
				if st["current_generation_id"] != nil {
					t.Fatal(st)
				}
				for _, table := range []string{"run_generations", "run_artifacts", "run_qc_metrics"} {
					if ctrl.count("SELECT count(*) FROM "+table) != 0 {
						t.Fatal("published", table)
					}
				}
				if _, e := os.Stat(filepath.Join(base, "CURRENT")); !os.IsNotExist(e) {
					t.Fatal("unexpected CURRENT", e)
				}
				return
			}
			if st["state"] != "succeeded" {
				t.Fatal(st)
			}
			gen := st["current_generation_id"].(string)
			src := filepath.Join(base, "generations", gen)
			n := len(c["engine"].(record)["outputs"].([]record))
			if readFixture(t, base, "CURRENT") != gen+"\n" || readFixture(t, src, "results/counts.tsv") != "fragments\n17\n" || ctrl.count("SELECT count(*) FROM run_artifacts") != n || ctrl.count("SELECT count(*) FROM run_qc_metrics WHERE value_text='17'") != 1 {
				t.Fatal("projection differs")
			}
			t.Logf("first delivery %s, %d files, sheet %s, parameters %s", time.Since(start), n, pack.Digest(p.Inputs["lanes.csv"]), pack.Digest(p.Inputs["options.json"]))
			var handoff record
			requireOK(t, json.Unmarshal([]byte(readFixture(t, src, "bundle.json")), &handoff))
			lock := readFixture(t, src, "lock.json")
			if delivery {
				inspection := offlineDelivery(t, bin, src, "inspect", true)
				h := inspection["bundle"].(record)["handoffs"].([]any)
				if h[0].(record)["status"] != "ready" || !pack.EqualJSON(h[0].(record)["member_artifact_ids"], []any{"counts", "experiment.E", "item.s000001", "item.s000002", "selected"}) ||
					!pack.EqualJSON(h[1].(record)["reason_codes"], []any{"MISSING_OWNER.lanes.s000001"}) {
					t.Fatal(h)
				}
				switch mode {
				case "one-reference":
					r := c["references"].([]*pack.Reference)[0]
					if !pack.EqualJSON(handoff["reference"], record{"name": r.Name, "version": "v2", "assembly": r.Assembly, "closure_sha256": r.ClosureSHA256, "source_artifact_id": nil}) {
						t.Fatal(handoff["reference"])
					}
				case "multi-reference":
					checkPinnedMetadata(t, s, id, gen, src)
				}
			}
			if mode != "one-reference" && handoff["reference"] != nil || !strings.Contains(lock, `"frozen_plan"`) || strings.Contains(lock, "v1.fa") || strings.Contains(lock, "S_R1.fq") || !bytes.Equal(p.Samples, []byte(readFixture(t, src, "samples.json"))) {
				t.Fatal("public reference binding", lock)
			}
			for _, r := range c["references"].([]*pack.Reference) {
				if !strings.Contains(lock, r.ClosureSHA256) {
					t.Fatal("missing reference closure")
				}
			}
			s.restart()
			if got := s.cli("", "run", "get", id)["run"].(record); got["current_generation_id"] != gen || got["state"] != "succeeded" {
				t.Fatal(got)
			}
			s.stop()
			verifyShared(t, bin, src, "native")
			checkSelectionCopies(t, bin, src, mode)
		})
	}
}

func checkPinnedMetadata(t *testing.T, s serviceTest, id, gen, src string) {
	t.Helper()
	check := func(status int) {
		t.Helper()
		base := "runs/" + id + "/"
		h := s.request("GET", base+"generations/"+gen+"/handoff", nil, false, status)
		q := s.request("GET", base+"qc-metrics?generation_id="+gen, nil, false, status)
		if status == 200 && (h["handoffs"].([]any)[0].(record)["status"] != "ready" || q["ready_handoff"] != true) {
			t.Fatal(h, q)
		}
	}
	check(200)
	for _, name := range []string{"samples.json", "qc.json", "result-contract.json", "lock.json"} {
		original, held := filepath.Join(src, name), filepath.Join(t.TempDir(), name)
		requireOK(t, os.Rename(original, held))
		check(500)
		requireOK(t, os.Rename(held, original))
		check(200)
	}
	samples := readFixture(t, src, "samples.json")
	swapped := strings.Replace(samples, `"reference_id":"v2"`, `"reference_id":"v1"`, 1)
	if swapped == samples {
		t.Fatal("missing reference control")
	}
	writeFixture(t, src, "samples.json", swapped)
	check(500)
	s.restart()
	check(500)
	writeFixture(t, src, "samples.json", samples)
	check(200)
}

func checkSelectionCopies(t *testing.T, bin, src, mode string) {
	t.Helper()
	edits := [][3]string{
		{"samples.json", `"samples":["S","S1"]`, `"samples":["S","S1","S"]`},
		{"samples.json", `"reference_id":"v2"`, `"reference_id":"v1"`},
		{"lock.json", `"route_id":"default"`, `"route_id":"bad"`},
		{"lock.json", `"execution":{`, `"execution":{"engine_session_sha256":null,`},
		{"lock.json", `"cache":{`, `"cache":{"reused_task_sha256":[],`},
		{"lock.json", `"execution":{`, `"trace":null,"execution":{`},
		{"artifacts.json", `"id":"S1"`, `"id":"S"`},
	}
	if strings.HasSuffix(mode, "-reference") {
		// Version 4 already includes trace, cache and session fields. Change
		// the admitted selection rather than injecting duplicate keys.
		edits = append(edits[:3], edits[6],
			[3]string{"samples.json", "ref-v2", "foreign"},
			[3]string{"samples.json", "synthetic", "other"})
	}
	if mode != "qualified" {
		edits = append(edits, [3]string{"samples.json", `"enabled":true`, `"enabled":false`})
	} else {
		edits = append(edits, [3]string{"samples.json", `"route_id":"lanes"`, `"route_id":"other"`})
	}
	for _, edit := range edits {
		dst := t.TempDir()
		requireOK(t, os.CopyFS(dst, os.DirFS(src)))
		b := readFixture(t, dst, edit[0])
		if !strings.Contains(b, edit[1]) {
			t.Fatal("no target", edit, b)
		}
		writeFixture(t, dst, edit[0], strings.Replace(b, edit[1], edit[2], 1))
		resealCopy(t, dst, readManifest(t, dst))
		if edit[0] != "lock.json" && readFixture(t, src, "lock.json") != readFixture(t, dst, "lock.json") {
			t.Fatal("unexpected change to the frozen evidence")
		}
		cmd := exec.CommandContext(t.Context(), "unshare", "-Urn", bin, "bundle", "verify", dst, "--json")
		cmd.Dir = t.TempDir()
		cmd.Env = []string{"HOME=" + cmd.Dir, "PATH=/usr/bin:/bin"}
		out, err := cmd.CombinedOutput()
		var check bundle.Verification
		if err == nil || json.Unmarshal(out, &check) != nil || check.OK || !slices.Contains(check.Issues, "invalid result evidence") {
			t.Fatal(edit, err, string(out))
		}
	}
}

func createNativeRun(s serviceTest, snap record) string {
	req := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "submit"}
	return s.request("POST", countAPI+"runs", req, false, 200)["run"].(record)["run_id"].(string)
}

func checkNoPlan(t *testing.T, s serviceTest, snap record, ctrl controlSQL) {
	t.Helper()
	id := createNativeRun(s, snap)
	s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, 409)
	for _, name := range []string{"plan.json", "plan.sha256"} {
		if _, e := os.Stat(filepath.Join(s.volumes[safefs.Database], "locks", id, name)); !os.IsNotExist(e) {
			t.Fatal("unsafe preflight", name, e)
		}
	}
	for _, table := range []string{"run_attempts", "run_generations", "run_artifacts", "run_qc_metrics"} {
		if ctrl.count("SELECT count(*) FROM "+table) != 0 {
			t.Fatal("unexpected reservation", table)
		}
	}
}

// Both switch values must reach the engine, even when the selected
// roles share the same output path and cannot be told apart by filename.
func TestSwitchDelivery(t *testing.T) {
	bin := buildService(t)
	for _, enabled := range []bool{false, true} {
		for _, deliver := range []bool{false, true} {
			t.Run(fmt.Sprintf("enabled-%t/parameters-%t", enabled, deliver), func(t *testing.T) {
				dir, c, _ := observationPack(t, "zero")
				layout := pack.PlanFiles{SampleSheet: "plan/samples.tsv"}
				if deliver {
					layout.Parameters = "plan/options.json"
				}
				role := map[bool]string{true: "on", false: "off"}[enabled]
				c["plan_files"] = layout
				inputs := c["inputs"].(record)
				style := map[bool]string{false: "compact", true: "full"}[enabled]
				inputs["config"] = record{"enabled": enabled, "style": style, "offset": 0}
				want := "fragments\n" + map[bool]string{true: "1", false: "0"}[enabled] + "\n"
				writeFixture(t, dir, "fixtures/mode.tsv", want)
				var outputs, artifacts []record
				for _, item := range [][2]string{{"counts", "counts.tsv"}, {role, "mode.tsv"}} {
					outputs = append(outputs, record{"role": item[0], "output": item[1], "artifact_id": item[0], "golden": item[1]})
					artifacts = append(artifacts, record{"output_type": item[0], "relative_path": "results/" + item[1], "mime_type": "text/tab-separated-values"})
				}
				c["engine"] = record{"outputs": outputs}
				c["results"].(record)["extract"] = record{"artifacts": artifacts}
				writeFixture(t, dir, "fixtures/conformance.json", []record{c})
				writeFixture(t, dir, "upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","required":["enabled","unit"],"properties":{"enabled":{"type":"boolean"},"style":{"type":"string","enum":["compact","full","legacy"],"default":"compact"},"offset":{"type":"integer"},"unit":{"type":"string","const":"fragments"}}}`)
				script := `from pathlib import Path
import json
settings=json.loads(Path("plan/options.json").read_text())
switch=settings["enabled"]
assert settings["style"] == ("full" if switch else "compact")
assert type(settings["offset"]) is int and settings["offset"] == 0
root=Path("results")
root.mkdir(exist_ok=True)
(root/"counts.tsv").write_text("fragments\n17\n")
assert type(switch) is bool
(root/"mode.tsv").write_text("fragments\n%d\n" % int(switch))
`
				base := readFixture(t, dir, "upstream/count.py")
				decl := strings.NewReplacer("driver: custom", "driver: custom\n  output_mode: files",
					"sections: []", "sections: [{id: switches, title: Switches, expose: [enabled, style, offset], defaults: {style: compact, offset: 3}, overrides: {style: {enum: [compact, full]}}}]",
					pack.Digest([]byte(base)), pack.Digest([]byte(script)),
					"\nqc:", `
    - {role: on, glob: mode.tsv, scope: run, cardinality: one, format_profile: counts-v1, when_config: {enabled: true}}
    - {role: off, glob: mode.tsv, scope: run, cardinality: one, format_profile: counts-v1, when_config: {enabled: false}}
qc:`).Replace(readFixture(t, dir, "workflow.yaml"))
				writeFixture(t, dir, "workflow.yaml", decl)
				writeFixture(t, dir, "upstream/count.py", script)
				lockInputPack(t, dir)
				out, err := exec.CommandContext(t.Context(), bin, "pack", "conformance", dir, "--json").CombinedOutput()
				var report suiteReport
				if json.Unmarshal(out, &report) != nil || report.OK != deliver || (err == nil) != deliver || len(report.Cases) < 2 || report.Cases[0].Status != "pass" || !deliver && !slices.Contains(report.Cases[1].Issues, "configurable inputs require an approved parameter file") {
					t.Fatalf("conformance %v %s", err, out)
				}
				s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) { d.PlanFiles = layout })
				defer s.stop()
				s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
				schema := s.request("GET", countAPI+"schema", nil, true, 200)["config_schema"].(record)
				if items, ok := schema["x-helixweave-parameters"].([]any); !ok || len(items) != 4 {
					t.Fatal("missing upstream parameters", schema)
				}
				draft := countAPI + "intake-draft"
				put := editing(s.request("GET", draft, nil, true, 200))
				put["config"] = inputs["config"]
				put["sample_rows"] = []record{{"row_id": "r1", "cells": record{"sample": "A", "fragments": "8"}}, {"row_id": "r2", "cells": record{"sample": "B", "fragments": "9"}}}
				d := s.request("PUT", draft, put, true, 200)
				inputs["draft_id"], inputs["base_revision"], inputs["contract_sha256"], inputs["mode"] = d["draft_id"], d["revision"], d["contract_sha256"], "issue_snapshot"
				snap := s.request("POST", countAPI+"validate", inputs, true, 200)
				if snap["valid"] != true {
					t.Fatal(snap)
				}
				if !deliver {
					db, e := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
					requireOK(t, e)
					defer func() { _ = db.Close() }()
					checkNoPlan(t, s, snap, controlSQL{db, t})
					return
				}
				st := s.cli("", "run", "submit", "sample-count", "--operation-key", "submit", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
				base = filepath.Join("runs", st["run_id"].(string))
				config := readFixture(t, s.volumes[safefs.Work], filepath.Join(base, "cache/launch", st["last_attempt_id"].(string), layout.Parameters))
				generation := filepath.Join(s.volumes[safefs.Bundle], base, "generations", st["current_generation_id"].(string))
				files := readFixture(t, generation, "artifacts.json")
				if got := readFixture(t, generation, "results/mode.tsv"); got != want {
					t.Fatal("engine used the wrong switch", got)
				}
				if st["state"] != "succeeded" || config != fmt.Sprintf(`{"enabled":%t,"offset":0,"style":"%s","unit":"fragments"}`, enabled, style) || !strings.Contains(files, `"role":"`+role+`"`) {
					t.Fatal(config, files)
				}
			})
		}
	}
}

// Adapt Tibo's interleaved-lane control. The site registers v1 then v2,
// while rows select v2, v1, v2 with the first execution token reused.
func TestNativeLaneReplay(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"declarative", "qualified"} {
		t.Run(mode, func(t *testing.T) {
			dir, c := planFixture(t, mode)
			rows := c["inputs"].(record)["samples"].([]record)
			for _, row := range rows {
				row["library_id"], row["lane_id"] = "library", "1"
			}
			last := maps.Clone(rows[0])
			last["lane_id"] = "2"
			for _, col := range []string{"fastq_1", "fastq_2"} {
				name := strings.Replace(last[col].(string), "S_", "S_L2_", 1)
				last[col] = name
				writeFixture(t, dir, "fixtures/"+name, "lane 2\n")
			}
			c["inputs"].(record)["samples"] = append(rows, last)
			sheet := planCSV + "s000001,E,S_L2_R1.fq,S_L2_R2.fq\n"
			params := strings.Replace(planParams, `"v1.fa"]`, `"v1.fa","v2.fa"]`, 1)
			c["samplesheet_sha256"] = pack.Digest([]byte(sheet))
			if mode == "qualified" {
				hook := strings.NewReplacer(`["v2","v1"]`, `["v2","v1","v2"]`, `["v2.fa","v1.fa"]`, `["v2.fa","v1.fa","v2.fa"]`, `"s%06d"%i`, `"s%06d"%[1,2,1][i-1]`).Replace(readFixture(t, dir, "hooks/oneshot.py"))
				writeFixture(t, dir, "hooks/oneshot.py", hook)
				writes := c["results"].(record)["plan"].(record)["writes"].([]record)
				writes[0]["sha256"], writes[1]["sha256"] = pack.Digest([]byte(params)), c["samplesheet_sha256"]
			}
			base := readFixture(t, dir, "upstream/count.py")
			script := strings.NewReplacer(planParams, params, fmt.Sprintf("%q", planCSV), fmt.Sprintf("%q", sheet)).Replace(base)
			decl := strings.NewReplacer("internal_columns: [layout, reference_id]", "internal_columns: [layout, reference_id, library_id, lane_id]", pack.Digest([]byte(base)), pack.Digest([]byte(script))).Replace(readFixture(t, dir, "workflow.yaml"))
			writeFixture(t, dir, "workflow.yaml", decl)
			writeFixture(t, dir, "upstream/count.py", script)
			writeFixture(t, dir, "fixtures/conformance.json", []record{c})
			lockInputPack(t, dir)
			if out, err := exec.CommandContext(t.Context(), bin, "pack", "conformance", dir, "--json").CombinedOutput(); err != nil {
				t.Fatalf("%v %s", err, out)
			}
		})
	}
}
