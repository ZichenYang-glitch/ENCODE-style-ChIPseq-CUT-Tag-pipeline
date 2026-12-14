package main

import (
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// The independently path-bound rows stay fixed in every summary mutation.
// Even the malformed summaries have matching engine and fixture bytes.
func sharedPack(t *testing.T, mode string) (string, record) {
	t.Helper()
	dir, c, _ := observationPack(t, "zero")
	header, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "outputs:")
	header = strings.Replace(header, "driver: custom", "driver: custom\n  output_mode: files", 1)
	scope, field := "sample", "sample"
	ids := []string{"A", "B"}
	tokens := []string{"s000001", "s000002"}
	if mode == "spaces" {
		ids = []string{"A B", "A B "}
	}
	if strings.HasPrefix(mode, "experiment") {
		scope, field = "experiment", "experiment_id"
		tokens = []string{"E1", "E2"}
		header = strings.Replace(header, "[sample, fragments]", "[sample, fragments, experiment_id]", 1)
	}
	var schema record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "upstream/sample.json")), &schema))
	prop := schema["properties"].(record)
	prop["sample"] = record{"type": "string"}
	if scope == "experiment" {
		prop[field] = record{"type": "string"}
	}
	writeFixture(t, dir, "upstream/sample.json", schema)
	samples := []record{}
	for i, id := range ids {
		row := record{"sample": id, "fragments": 8}
		if scope == "experiment" {
			row[field] = tokens[i]
		}
		samples = append(samples, row)
	}
	c["inputs"].(record)["samples"] = samples
	decl := header + fmt.Sprintf(`outputs:
  required_anchors: []
  artifacts:
    - {role: detail, glob: 'details/{%s}.tsv', scope: %s, cardinality: one, format_profile: tab}
    - {role: original, glob: note.bin, scope: run, cardinality: one, format_profile: opaque}
    - {role: summary, glob: summary.tsv, scope: run, cardinality: one, format_profile: tab, owner_evidence_role: detail}
qc:
  dictionary: dictionary.json
  sources: [{role: summary, reader: tsv, selector: totals}]
`, scope, scope)
	writeFixture(t, dir, "dictionary.json", fmt.Sprintf(`{"version":"1.0","formats":{
"tab":{"media_type":"text/tab-separated-values","encoding":"identity","entity_level":"owner","unit":"ratio","scaling":"none","reader":"tsv","visibility":"public","columns":[{"name":"token","type":"string","unit":"id"},{"name":"yield","type":"decimal","unit":"ratio"}]},
"opaque":{"media_type":"application/octet-stream","encoding":"identity","entity_level":"run","unit":"bytes","scaling":"none","reader":"bytes","visibility":"public","columns":[]}},
"metrics":{"yield":{"source_role":"summary","selector":"totals","owner_column":"token","value_column":"yield","quantity":"yield","unit":"ratio","scope":%q,"denominator":null,"missing_policy":"required"}}}`, scope))
	const columns = "token\tyield\n"
	first, second := tokens[0]+"\t0.625\n", tokens[1]+"\t0.5\n"
	rows := first + second
	switch mode {
	case "reverse", "experiment", "spaces":
		rows = second + first
	case "missing":
		rows = first
	case "duplicate":
		rows = first + first
	case "unknown":
		rows = first + "s000003\t0.5\n"
	case "swap", "experiment-swap":
		rows = tokens[1] + "\t0.625\n" + tokens[0] + "\t0.5\n"
	case "wrong-value":
		rows = "s000001\t0.875\n" + second
	}
	engine := fmt.Sprintf(`import csv, sys
from pathlib import Path
items = list(csv.DictReader(sys.stdin, delimiter="\t"))
assert [r["sample"] for r in items] == ["s000001","s000002"]
root = Path("results")
(root / "details").mkdir(parents=True,exist_ok=True)
for item, value in zip(items, ["0.625","0.5"]):
    owner = item[%q]
    (root / "details" / (owner+".tsv")).write_text("token\tyield\n"+owner+"\t"+value+"\n")
(root / "summary.tsv").write_text(%q)
(root / "note.bin").write_bytes(b"abc")
`, field, columns+rows)
	if mode == "missing-file" {
		engine += `(root / "note.bin").unlink()
`
	}
	if mode == "misfiled" {
		engine += `(root / "details/s000002.tsv").write_bytes((root / "details/s000001.tsv").read_bytes())
`
	}
	var outputs, artifacts, metrics []record
	add := func(role, id, path, body string) {
		mime := "text/tab-separated-values"
		if role == "original" {
			mime = "application/octet-stream"
		}
		golden := id + ".golden"
		writeFixture(t, dir, "fixtures/"+golden, body)
		outputs = append(outputs, record{"role": role, "artifact_id": id, "output": path, "golden": golden})
		artifacts = append(artifacts, record{"output_type": role, "relative_path": "results/" + path, "mime_type": mime})
	}
	for i, token := range tokens {
		line := []string{first, second}[i]
		if mode == "misfiled" {
			line = first
		}
		add("detail", "detail."+token, "details/"+token+".tsv", columns+line)
		id := ids[i]
		if scope == "experiment" {
			id = token
		}
		metrics = append(metrics, record{"name": "yield", "scope": scope, scope + "_id": id, "value": []string{"0.625", "0.5"}[i], "display_name": "Yield", "unit": "ratio", "source_artifact_id": "summary"})
	}
	add("original", "original", "note.bin", "abc")
	add("summary", "summary", "summary.tsv", columns+rows)
	if mode != "plain" {
		decl = strings.Replace(decl, "qualification_tier: standard", "qualification_tier: qualified", 1) + `hooks:
  extract: {interpreter: python, entry: hooks/oneshot.py}
  qc: {interpreter: python, entry: hooks/oneshot.py}
`
		hook := readFixture(t, dir, "hooks/oneshot.py")
		before, _, _ := strings.Cut(hook, `elif verb == "extract":`)
		_, after, _ := strings.Cut(hook, "response = dict(")
		script := before + `else:
    items = payload["artifacts" if verb=="extract" else "sources"]
    plan = payload["plan"]
    assert len(plan["owners"]) == 2 and len(plan["expected_members"]) == len(items) == len(payload["proofs"])
    for s, proof in zip(items, payload["proofs"]):
        assert proof["source_artifact_id"] == s["artifact_id"] and proof["sha256"] == s["sha256"] and proof["size_bytes"] == s["size"]
        assert Path(s["relative_path"]).is_file() == (s["output_type"] != "original")
    if verb == "extract":
        result = {"artifacts":[dict(output_type=s["output_type"], relative_path=s["relative_path"], mime_type="application/octet-stream" if s["output_type"]=="original" else "text/tab-separated-values") for s in items]}
    else:
        with Path("sources/summary.tsv").open() as f:
            values = {r["token"]:r["yield"] for r in csv.DictReader(f,delimiter="\t")}
        metrics = []
        for o in plan["owners"]:
            exp = o["experiment_id"]
            key = "experiment" if exp else "sample"
            metrics.append(dict(name="yield",display_name="Yield",scope=key,value=values[exp or o["execution_token"]],unit="ratio",source_artifact_id="summary",**{key+"_id":exp or o["sample_id"]}))
        result = {"metrics":metrics}
response = dict(` + after
		if mode == "lying-hook" {
			script = strings.Replace(script, `result = {"metrics":metrics}`, `metrics[0]["value"],metrics[1]["value"] = metrics[1]["value"],metrics[0]["value"]
        result = {"metrics":metrics}`, 1)
		}
		writeFixture(t, dir, "hooks/oneshot.py", script)
	}
	c["engine"] = record{"outputs": outputs}
	c["results"] = record{"extract": record{"artifacts": artifacts}, "qc": record{"metrics": metrics}}
	writeFixture(t, dir, "fixtures/conformance.json", []record{c})
	decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(engine)), 1)
	writeFixture(t, dir, "upstream/count.py", engine)
	writeFixture(t, dir, "workflow.yaml", decl)
	r, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = r.Close() }()
	a, err := pack.Compile(r)
	requireOK(t, err)
	writeFixture(t, dir, "pack.lock.json", string(a.Lock()))
	writeFixture(t, dir, "workbench.schema.json", string(a.Projection()))
	return dir, c
}

func TestSharedSource(t *testing.T) {
	t.Parallel()
	bin := buildService(t)
	for _, mode := range []string{"plain", "reverse", "spaces", "experiment", "experiment-swap", "missing", "duplicate", "unknown", "swap", "misfiled", "wrong-value", "lying-hook", "missing-file"} {
		t.Run(mode, func(t *testing.T) {
			start := time.Now()
			ctx, cancel := context.WithTimeout(t.Context(), time.Minute)
			defer cancel()
			dir, c := sharedPack(t, mode)
			want := 4
			switch mode {
			case "plain", "reverse", "spaces", "experiment":
				want = 0
			}
			b, err := exec.CommandContext(ctx, bin, "pack", "conformance", dir, "--json").CombinedOutput()
			var report suiteReport
			if json.Unmarshal(b, &report) != nil || (err == nil) != (want == 0) || report.OK != (want == 0) || len(report.Cases) < 2 || report.Cases[0].Status != "pass" {
				t.Fatalf("conformance %v %s", err, b)
			}
			t.Logf("conformance %s", b)
			s := startService(t, ctx, bin, dir, want)
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			const draft = "workflows/sample-count/intake-draft"
			d := s.request("GET", draft, nil, true, 200)
			inputs := c["inputs"].(record)
			rows := []record{}
			for i, row := range inputs["samples"].([]record) {
				cells := record{}
				for k, v := range row {
					cells[k] = fmt.Sprint(v)
				}
				rows = append(rows, record{"row_id": fmt.Sprintf("row%d", i), "cells": cells})
			}
			d = s.request("PUT", draft, record{"base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": record{}, "options": record{}, "sample_rows": rows}, true, 200)
			inputs["draft_id"], inputs["base_revision"], inputs["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
			snap := s.cli("", "validate", "sample-count", "--file", s.write(inputs), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
			st := s.cli("", "run", "submit", "sample-count", "--operation-key", "submit", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
			id := st["run_id"].(string)
			base := filepath.Join(s.volumes[safefs.Bundle], "runs", id)
			if want != 0 {
				_, err := os.Stat(filepath.Join(base, "CURRENT"))
				if !os.IsNotExist(err) || st["state"] != "verification_failed" || st["current_generation_id"] != nil {
					t.Fatal(st, err)
				}
				return
			}
			if st["state"] != "succeeded" {
				t.Fatal(st)
			}
			gen := st["current_generation_id"].(string)
			view := s.request("GET", "runs/"+id+"/qc-metrics?generation_id="+gen, nil, false, 200)["metrics"].([]any)
			if len(view) != 2 {
				t.Fatal(view)
			}
			t.Logf("first verified view in %s, %v", time.Since(start), view)
			s.stop()
			db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			db.SetMaxIdleConns(0)
			ctrl := controlSQL{db, t}
			for n := 0; n <= 2; n++ {
				if n > 0 {
					ctrl.exec("DELETE FROM run_qc_metrics")
					b, err := exec.CommandContext(ctx, bin, "admin", "reindex", "--config", s.cfg, "--run", id, "--generation", gen, "--json").CombinedOutput()
					if err != nil {
						t.Fatalf("reindex %v %s", err, b)
					}
				}
				for i, raw := range c["results"].(record)["qc"].(record)["metrics"].([]record) {
					scope := raw["scope"].(string)
					owner := raw[scope+"_id"].(string)
					m := view[i].(record)
					if m["source_artifact_id"] != "summary" || m["value"] != raw["value"] || m["unit"] != "ratio" || m["scope"].(record)["kind"] != scope || m["scope"].(record)["id"] != owner ||
						scope == "sample" && m["sample_id"] != owner ||
						ctrl.count("SELECT count(*) FROM run_qc_metrics WHERE metric_id=? AND value_text=? AND source_artifact_id='summary'", scope+"/"+owner+"/yield", raw["value"]) != 1 {
						t.Fatal(m, raw)
					}
				}
			}
			s.restart()
			after := s.request("GET", "runs/"+id+"/qc-metrics?generation_id="+gen, nil, false, 200)["metrics"]
			if !pack.EqualJSON(view, after) {
				t.Fatal("restarted projection differs", after)
			}
			s.stop()
			verifyShared(t, bin, filepath.Join(base, "generations", gen), mode)
		})
	}
}

func verifyShared(t *testing.T, bin, src, mode string) {
	t.Helper()
	check := func(dir string, ok bool) {
		home := t.TempDir()
		cmd := exec.CommandContext(t.Context(), "unshare", "-Urn", bin, "bundle", "verify", dir, "--json")
		cmd.Dir = home
		cmd.Env = []string{"HOME=" + home, "PATH=/usr/bin:/bin"}
		out, err := cmd.CombinedOutput()
		var r bundle.Verification
		if json.Unmarshal(out, &r) != nil || r.OK != ok || (err == nil) != ok {
			t.Fatalf("verify %v %v %s", ok, err, out)
		}
	}
	copyDir := func() string { dir := t.TempDir(); requireOK(t, os.CopyFS(dir, os.DirFS(src))); return dir }
	check(copyDir(), true)
	if mode != "reverse" {
		return
	}
	// Keep both the manifest and the per-artifact proof consistent with the
	// changed table. In the second case even the QC projection is made to lie.
	// Only the independent, plan-bound originals distinguish the two cases.
	for _, swap := range []bool{false, true} {
		dir := copyDir()
		m := readManifest(t, dir)
		const name = "results/summary.tsv"
		body := "token\tyield\ns000001\t0.625\ns000002\t0.5\n"
		if swap {
			body = "token\tyield\ns000002\t0.625\ns000001\t0.5\n"
			writeFixture(t, dir, "qc.json", strings.NewReplacer(`"0.625"`, `"0.5"`, `"0.5"`, `"0.625"`).Replace(readFixture(t, dir, "qc.json")))
		}
		writeFixture(t, dir, name, body)
		for _, doc := range []string{"artifacts.json", "lock.json"} {
			writeFixture(t, dir, doc, strings.ReplaceAll(readFixture(t, dir, doc), m.Files[name].SHA256, pack.Digest([]byte(body))))
		}
		resealCopy(t, dir, m)
		check(dir, !swap)
	}
	for _, change := range []struct{ name, from, to string }{
		{"qc.json", `"0.625"`, `"0.5"`},
		{"qc.json", `["summary"]`, `["summary","detail.s000001"]`},
		{"artifacts.json", `"id":"A"`, `"id":"B"`},
		{"samples.json", "s000001", "s000002"},
		{"lock.json", `"source_artifact_id":"detail.s000001"`, `"source_artifact_id":"detail.s000002"`},
		{"lock.json", `"validator_version":"1"`, `"validator_version":"2"`},
		{"lock.json", `"validator_sha256":"`, `"validator_sha256":"a`},
		{"lock.json", `"receipt_sha256":"`, `"receipt_sha256":"a`},
		{"lock.json", `"attempt_id":"`, `"attempt_id":"x`},
		{"artifacts.json", `"artifacts":`, `"matrix_membership":null,"artifacts":`},
		{"lock.json", `"validator_version":"1"`, `"format_result":null,"validator_version":"1"`},
		{"lock.json", `"evidence":`, `"qc_hook_result_sha256":null,"evidence":`},
		{"lock.json", `"size_bytes":`, `"size_bytes":9`},
		{"lock.json", `"evidence":`, `"other":`},
	} {
		dir := copyDir()
		raw := readFixture(t, dir, change.name)
		altered := strings.Replace(raw, change.from, change.to, 1)
		if raw == altered {
			t.Fatal(change)
		}
		writeFixture(t, dir, change.name, altered)
		resealCopy(t, dir, readManifest(t, dir))
		check(dir, false)
	}
}
