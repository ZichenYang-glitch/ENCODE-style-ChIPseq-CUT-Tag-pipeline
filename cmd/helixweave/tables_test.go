package main

import (
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const quantHeader = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
const statHeader = "Trimmed\tunique\tinput_reads\tnoBg\tpairs\thits\trecords\tRSC\n"
const summaryHeader = "Sample\tTrimmed\tMapped\tYield\tFRiP\tRSC\n"

// Real headers with synthetic observations. The input, matrix, report and
// quantification orders deliberately differ. B survives in only one matrix.
func tableBodies() map[string]string {
	return map[string]string{
		"counts.tsv":             "gene_id\ts000002\ts000001\ng\t3.25\t0\nh\t2\t1\n",
		"mapped.tsv":             "Sample\tMapped\ns000002\t4.00\n",
		"s000001/quant.genes.sf": quantHeader + "h\t100\t80.5\t20.00\t1\ng\t120\t93.5\t0\t0.00\n",
		"s000002/quant.genes.sf": quantHeader + "g\t120\t90\t30\t3.2500\nh\t100\t80\t40\t2\n",
		"s000001/stats.tsv":      statHeader + "10000\t5\t100\t5\t8\t0\t2\t-1.5\n",
		"s000002/stats.tsv":      statHeader + "10001\t4\t100\t4\t8\t0\t0\t\n",
		"s000003/stats.tsv":      statHeader + "9999\t\t\t1\t8\t1\t2\t0\n",
		"general_stats.tsv":      summaryHeader + "s000003\t9999\tNA\t0.125\t0.5\t0\ns000002\t10001\t4.00\t0.500\tNA\t\ns000001\t10000\t5\t0.625\t0.000000\t-1.5\n",
		"tpm.tsv":                "gene_id\ts000001\ng\t0\nh\t20\n",
		"trimmed.tsv":            "Sample\tTrimmed\ns000003\t9999\ns000001\t10000\n",
		"mapping.tsv":            "tx_id\tgene_id\nt1\tg\nt2\th\n",
	}
}

func tablePack(t *testing.T, bodies map[string]string) (string, record, *pack.AST) {
	t.Helper()
	dir, c, _ := observationPack(t, "zero")
	decl, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "outputs:")
	decl = strings.Replace(decl, "driver: custom", "driver: custom\n  output_mode: files", 1)
	decl = strings.Replace(decl, "unit: fragments", "unit: fragments, min_reads: 10000, min_percent: 5", 1)
	decl += readFixture(t, "testdata/tables", "outputs.yaml")
	params := strings.Replace(readFixture(t, dir, "upstream/params.json"), `"properties": {`, `"properties":{"min_reads":{"type":"integer"},"min_percent":{"type":"number"},`, 1)
	writeFixture(t, dir, "upstream/params.json", params)
	writeFixture(t, dir, "dictionary.json", readFixture(t, "testdata/tables", "dictionary.json"))
	data, err := json.Marshal(bodies)
	requireOK(t, err)
	script := `import csv,sys
from pathlib import Path
assert [r["sample"] for r in csv.DictReader(sys.stdin,delimiter="\t")]==["s000001","s000002","s000003"]
for name,body in ` + string(data) + `.items():
    f=Path("results")/name
    f.parent.mkdir(parents=True,exist_ok=True)
    f.write_text(body)
`
	decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(script)), 1)
	writeFixture(t, dir, "upstream/count.py", script)
	writeFixture(t, dir, "workflow.yaml", decl)
	c["case_id"] = "three-samples"
	c["inputs"].(record)["samples"] = []record{{"sample": "A", "fragments": 8}, {"sample": "B", "fragments": 9}, {"sample": "C", "fragments": 10}}
	var outputs, artifacts, metrics []record
	for _, item := range [][2]string{
		{"counts", "counts.tsv"}, {"mapped", "mapped.tsv"}, {"quant.s000001", "s000001/quant.genes.sf"}, {"quant.s000002", "s000002/quant.genes.sf"},
		{"stats.s000001", "s000001/stats.tsv"}, {"stats.s000002", "s000002/stats.tsv"}, {"stats.s000003", "s000003/stats.tsv"},
		{"summary", "general_stats.tsv"}, {"tpm", "tpm.tsv"}, {"trimmed", "trimmed.tsv"}, {"tx2gene", "mapping.tsv"},
	} {
		id, name := item[0], item[1]
		body, ok := bodies[name]
		if !ok {
			continue
		}
		role, _, _ := strings.Cut(id, ".")
		golden := id + ".golden"
		writeFixture(t, dir, "fixtures/"+golden, body)
		outputs = append(outputs, record{"role": role, "artifact_id": id, "output": name, "golden": golden})
		artifacts = append(artifacts, record{"output_type": role, "relative_path": "results/" + name, "mime_type": "text/tab-separated-values"})
	}
	for _, metric := range [][5]string{
		{"frip", "fraction", "0", "", "0.5"}, {"mapped", "fraction", "0.05", "0.04", ""}, {"rsc", "score", "-1.5", "", "0"},
		{"trim", "count", "10000", "10001", "9999"}, {"yield", "ratio", "0.625", "0.5", "0.125"},
	} {
		for i, value := range metric[2:] {
			if value == "" {
				continue
			}
			k := metric[0]
			metrics = append(metrics, record{"name": k, "display_name": strings.ToUpper(k[:1]) + k[1:], "scope": "sample", "sample_id": string(rune('A' + i)), "unit": metric[1], "value": value, "source_artifact_id": "summary"})
		}
	}
	c["engine"] = record{"outputs": outputs}
	c["results"] = record{"extract": record{"artifacts": artifacts}, "qc": record{"metrics": metrics}}
	writeFixture(t, dir, "fixtures/conformance.json", []record{c})
	r, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = r.Close() }()
	a, err := pack.Compile(r)
	requireOK(t, err)
	requireOK(t, bundle.CheckContract(a.ResultContract()))
	writeFixture(t, dir, "pack.lock.json", string(a.Lock()))
	writeFixture(t, dir, "workbench.schema.json", string(a.Projection()))
	return dir, c, a
}

func tableSite(t *testing.T, bin string) func(*deployment) {
	t.Helper()
	data, err := os.ReadFile(bin)
	requireOK(t, err)
	sha := pack.Digest(data)
	return func(d *deployment) {
		var site runner.Site
		requireOK(t, json.Unmarshal([]byte(readFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile))), &site))
		site.TableValidator = &runner.Validator{ID: "helixweave-tables", Version: "1", SHA256: sha}
		writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
	}
}

func submitTables(t *testing.T, s serviceTest, c record) record {
	t.Helper()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const draft = "workflows/sample-count/intake-draft"
	d := s.request("GET", draft, nil, true, 200)
	inputs := c["inputs"].(record)
	rows := []record{}
	for i, row := range inputs["samples"].([]record) {
		cells := record{"sample": row["sample"], "fragments": fmt.Sprint(row["fragments"])}
		if layout, ok := row["layout"]; ok {
			cells["layout"] = layout
		}
		rows = append(rows, record{"row_id": fmt.Sprintf("row%d", i), "cells": cells})
	}
	d = s.request("PUT", draft, record{"base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": record{}, "options": record{}, "sample_rows": rows}, true, 200)
	inputs["draft_id"], inputs["base_revision"], inputs["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
	snap := s.cli("", "validate", "sample-count", "--file", s.write(inputs), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
	return s.cli("", "run", "submit", "sample-count", "--operation-key", "test", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
}

func TestTablePublication(t *testing.T) {
	t.Parallel()
	bin := buildService(t)
	for _, mode := range []string{"published", "unknown", "wrong-yield", "swapped", "mapping-equality", "wrong-unit",
		"grouped", "ungrouped", "missing-reads", "unexpected-reads", "swapped-reads"} {
		t.Run(mode, func(t *testing.T) {
			start := time.Now()
			ctx, cancel := context.WithTimeout(t.Context(), time.Minute)
			defer cancel()
			bodies := tableBodies()
			want := 4
			makePack := tablePack
			switch mode {
			case "published":
				want = 0
			case "grouped":
				want, makePack = 0, summaryPack(true)
				bodies["general_stats.tsv"] = groupedSummary
			case "ungrouped":
				want, makePack = 0, summaryPack(false)
			case "missing-reads":
				makePack = summaryPack(true)
			case "unexpected-reads":
				makePack = summaryPack(false)
				bodies["general_stats.tsv"] = groupedSummary
			case "swapped-reads":
				makePack = summaryPack(true)
				bodies["general_stats.tsv"] = swappedReads
			case "unknown":
				bodies["counts.tsv"] = "gene_id\ts000002\ng\t3.25\nh\t2\n"
			case "wrong-yield":
				bodies["general_stats.tsv"] = strings.Replace(bodies["general_stats.tsv"], "0.625", "0.875", 1)
			case "swapped":
				bodies["counts.tsv"] = strings.Replace(bodies["counts.tsv"], "s000002\ts000001", "s000001\ts000002", 1)
			case "mapping-equality":
				bodies["mapped.tsv"] += "s000001\t5\n"
			case "wrong-unit":
				bodies["s000002/quant.genes.sf"] = strings.Replace(bodies["s000002/quant.genes.sf"], "TPM\tNumReads", "NumReads\tTPM", 1)
			}
			dir, c, _ := makePack(t, bodies)
			out, err := exec.CommandContext(ctx, bin, "pack", "conformance", dir, "--json").CombinedOutput()
			var report suiteReport
			if json.Unmarshal(out, &report) != nil || report.OK != (want == 0) || (err == nil) != report.OK || len(report.Cases) < 2 || report.Cases[0].Status != "pass" {
				t.Fatalf("conformance %v %s", err, out)
			}
			t.Logf("conformance %s", out)
			s := startService(t, ctx, bin, dir, want, tableSite(t, bin))
			defer s.stop()
			st := submitTables(t, s, c)
			id := st["run_id"].(string)
			base := filepath.Join(s.volumes[safefs.Bundle], "runs", id)
			if want != 0 {
				_, err := os.Stat(filepath.Join(base, "CURRENT"))
				if !os.IsNotExist(err) || st["state"] != "verification_failed" || st["current_generation_id"] != nil {
					t.Fatal(st, err)
				}
				return
			}
			gen := st["current_generation_id"].(string)
			src := filepath.Join(base, "generations", gen)
			endpoint := "runs/" + id + "/qc-metrics?generation_id=" + gen
			view := s.request("GET", endpoint, nil, false, 200)
			t.Logf("first verified view after %s, %v", time.Since(start), view["matrix_membership"])
			checkTableView(t, view)
			if len(view["metrics"].([]any)) != 15 || readFixture(t, src, "results/general_stats.tsv") != bodies["general_stats.tsv"] {
				t.Fatal("summary bytes or measurement count changed")
			}
			s.stop()
			db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			db.SetMaxIdleConns(0)
			ctrl := controlSQL{db, t}
			for pass := range 3 {
				if pass > 0 {
					ctrl.exec("DELETE FROM run_qc_metrics")
					ctrl.exec("DELETE FROM run_artifacts")
					out, err := exec.CommandContext(ctx, bin, "admin", "reindex", "--config", s.cfg, "--run", id, "--generation", gen, "--json").CombinedOutput()
					if err != nil {
						t.Fatalf("reindex %v %s", err, out)
					}
				}
				if ctrl.count("SELECT count(*) FROM run_qc_metrics") != 12 || ctrl.count("SELECT count(*) FROM run_artifacts") != len(bodies) {
					t.Fatal("projection size")
				}
				for _, raw := range view["metrics"].([]any) {
					m := raw.(record)
					if m["status"] != "measured" {
						continue
					}
					if ctrl.count("SELECT count(*) FROM run_qc_metrics WHERE metric_id=? AND value_text=? AND unit=? AND source_artifact_id='summary'", "sample/"+m["sample_id"].(string)+"/"+m["metric"].(string), m["value"], m["unit"]) != 1 {
						t.Fatal(m)
					}
				}
			}
			s.restart()
			if after := s.request("GET", endpoint, nil, false, 200); !pack.EqualJSON(view, after) {
				t.Fatal("restarted projection differs", after)
			}
			s.stop()
			switch mode {
			case "grouped":
				checkGroupedCopies(t, bin, src)
			case "ungrouped":
				checkTraceCopy(t, bin, src, nil)
				rejectTableEdits(t, bin, src, tableEdit{"samples.json", `"include_reads":false`, `"include_reads":true`})
			default:
				checkTableCopies(t, bin, src)
			}
		})
	}
}

func checkTableView(t *testing.T, view record) {
	t.Helper()
	groups := view["matrix_membership"].([]any)
	if len(groups) != 2 || !pack.EqualJSON(groups[0].(record)["published"], []any{"B", "A"}) || !pack.EqualJSON(groups[1].(record)["published"], []any{"A"}) {
		t.Fatal(groups)
	}
	for i, v := range groups {
		m := v.(record)
		if len(m["unknown"].([]any)) != 0 || !pack.EqualJSON(m["excluded_trim"], []any{record{"sample_id": "C", "evidence_ids": []any{"summary", "stats.s000003", "trimmed"}}}) || len(m["excluded_mapping"].([]any)) != i {
			t.Fatal(m)
		}
	}
	if !pack.EqualJSON(groups[1].(record)["excluded_mapping"], []any{record{"sample_id": "B", "evidence_ids": []any{"summary", "stats.s000002", "mapped"}}}) {
		t.Fatal(groups)
	}
	var nulls []string
	for _, v := range view["metrics"].([]any) {
		m := v.(record)
		if m["source_artifact_id"] != "summary" {
			t.Fatal(m)
		}
		if m["value"] == nil {
			nulls = append(nulls, fmt.Sprint(m["sample_id"], m["metric"], m["status"], m["reason_code"]))
		}
		if m["metric"] == "frip" && m["sample_id"] == "A" && m["value"] != "0" {
			t.Fatal(m)
		}
	}
	if !slices.Equal(nulls, []string{"Bfripnot_applicableZERO_DENOMINATOR", "CmappedmissingNOT_MEASURED", "BrscmissingNOT_MEASURED"}) {
		t.Fatal(nulls)
	}
}

func TestTableTrace(t *testing.T) {
	bin := buildService(t)
	s, inputs := traceVariant(t, bin, "matrix")
	defer s.stop()
	start := time.Now()
	id, st := startTrace(t, s, inputs, "matrix", "", "succeeded")
	g := st["current_generation_id"].(string)
	src := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", g)
	s.stop()
	if body := readFixture(t, src, "results/counts.tsv"); body != "gene_id\ts000002\ts000001\ng\t9\t8\n" {
		t.Fatal(body)
	}
	var l bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, src, "lock.json")), &l))
	if l.Version != 3 || len(l.Trace.Tasks) != 3 || l.Evidence.Receipt != l.Receipt() {
		t.Fatal(l)
	}
	t.Logf("runtime=%s elapsed=%s tasks=%d", l.Trace.Runtime, time.Since(start), len(l.Trace.Tasks))
	checkTraceCopy(t, bin, src, nil)
	checkTraceCopy(t, bin, src, func(dst string) {
		for i, task := range l.Trace.Tasks {
			if task.Process == "JOIN" {
				l.Trace.Tasks[i].Sources = []string{"item.s000001"}
			}
		}
		l.Evidence.Receipt = l.Receipt()
		for i := range l.Evidence.Proofs {
			l.Evidence.Proofs[i].Receipt = l.Evidence.Receipt
		}
		writeFixture(t, dst, "lock.json", l)
	})
}
