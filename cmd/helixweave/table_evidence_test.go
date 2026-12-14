package main

import (
	"encoding/json"
	"fmt"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Drive the same reader with a fresh byte inventory for every mutation.
func analyzeTables(t *testing.T, a *pack.AST, inputs record, bodies map[string]string) (bundle.Analysis, error) {
	t.Helper()
	dir := t.TempDir()
	raw, err := json.Marshal(inputs)
	requireOK(t, err)
	wire, err := pack.JSON(raw)
	requireOK(t, err)
	doc, err := a.SampleDocument(wire)
	requireOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	requireOK(t, err)
	members, err := p.Select(slices.Collect(maps.Keys(bodies)))
	if err != nil {
		return bundle.Analysis{}, err
	}
	var artifacts []bundle.Artifact
	for _, m := range members {
		r, _ := a.Rule(m.Role)
		f := a.Format(r.Profile)
		body := bodies[m.Path]
		requireOK(t, os.MkdirAll(filepath.Dir(filepath.Join(dir, m.Path)), 0700))
		writeFixture(t, dir, m.Path, body)
		target := bundle.PruneTarget{ID: m.ID, Role: m.Role, Path: "results/" + m.Path, File: bundle.File{SHA256: pack.Digest([]byte(body)), Size: int64(len(body))}}
		artifacts = append(artifacts, bundle.Artifact{PruneTarget: target, Scope: bundle.Scope{Kind: m.Kind, ID: m.Owner}, Profile: r.Profile, Media: f.Media, Encoding: f.Encoding, Unit: f.Unit, Entity: f.Entity, Scaling: f.Scaling})
	}
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	return bundle.Analyze(root, a.ResultContract(), artifacts, p)
}

func TestTableReader(t *testing.T) {
	_, c, a := tablePack(t, tableBodies())
	inputs := c["inputs"].(record)
	_, err := analyzeTables(t, a, inputs, tableBodies())
	requireOK(t, err)
	for _, tc := range []struct{ name, file, from, to string }{
		{"duplicate-sample", "counts.tsv", "s000002", "s000001"},
		{"foreign-sample", "counts.tsv", "s000002", "s000004"},
		{"mixed-identity", "counts.tsv", "s000002", "B"},
		{"annotation-conflict", "counts.tsv", "gene_id", "s000001"},
		{"empty-cell", "counts.tsv", "3.25", ""},
		{"short-row", "counts.tsv", "3.25\t0", "3.25"},
		{"ragged", "counts.tsv", "3.25", "3\t4"},
		{"repeated-feature", "counts.tsv", "h\t", "g\t"},
		{"wrong-value", "counts.tsv", "3.25", "3.5"},
		{"negative", "counts.tsv", "3.25", "-1"},
		{"non-finite", "counts.tsv", "3.25", "NaN"},
		{"carriage-return", "counts.tsv", "\n", "\r\n"},
		{"row-limit", "counts.tsv", "3.25", strings.Repeat("1", 1<<20)},
		{"quant-unit", "s000001/quant.genes.sf", "80.5", "-1"},
		{"quant-negative", "s000001/quant.genes.sf", "1\n", "-1\n"},
		{"quant-infinite", "s000001/quant.genes.sf", "20.00", "Inf"},
		{"quant-width", "s000001/quant.genes.sf", "20.00", "20\t1"},
		{"quant-transcript-in-gene", "s000001/quant.genes.sf", "h\t", "t2\t"},
		{"quant-duplicate", "s000001/quant.genes.sf", "h\t", "g\t"},
		{"mapping-duplicate", "mapping.tsv", "t2", "t1"},
		{"mapping-misses-gene", "mapping.tsv", "t2\th", "t2\ti"},
		{"swapped-headers", "general_stats.tsv", "Mapped\tYield", "Yield\tMapped"},
		{"repeated-token", "general_stats.tsv", "s000002", "s000001"},
		{"foreign-token", "general_stats.tsv", "s000002", "s000004"},
		{"missing-token", "general_stats.tsv", "s000002\t10001\t4.00\t0.500\tNA\t\n", ""},
		{"zero-missing", "general_stats.tsv", "0.000000", "NA"},
		{"missing-zero", "general_stats.tsv", "NA\t\n", "0\t\n"},
		{"wrong-percent", "general_stats.tsv", "4.00", "0.04"},
		{"wrong-denominator", "s000001/stats.tsv", "5\t100\t", "5\t10\t"},
		{"wrong-mapping-warning", "mapped.tsv", "4.00", "5"},
		{"missing-equality-warning", "trimmed.tsv", "s000001\t10000\n", ""},
		{"unjustified-trim", "trimmed.tsv", "9999", "10001"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			b := tableBodies()
			old := b[tc.file]
			b[tc.file] = strings.Replace(old, tc.from, tc.to, 1)
			if b[tc.file] == old {
				t.Fatal("no edit")
			}
			if _, err := analyzeTables(t, a, inputs, b); err == nil {
				t.Fatal("accepted changed source")
			}
		})
	}
	t.Run("absent-matrix", func(t *testing.T) {
		b := tableBodies()
		delete(b, "counts.tsv")
		got, err := analyzeTables(t, a, inputs, b)
		if err == nil || len(got.Membership) != 1 || !slices.Equal(got.Membership[0].Unknown, []string{"A"}) {
			t.Fatal(got, err)
		}
	})
	t.Run("all-trimmed", func(t *testing.T) {
		b := tableBodies()
		for _, file := range []string{"counts.tsv", "tpm.tsv", "s000001/quant.genes.sf", "s000002/quant.genes.sf"} {
			delete(b, file)
		}
		b["mapped.tsv"] = "Sample\tMapped\n"
		b["trimmed.tsv"] = "Sample\tTrimmed\n"
		b["general_stats.tsv"] = summaryHeader
		for i := range 3 {
			token := fmt.Sprintf("s%06d", i+1)
			b[token+"/stats.tsv"] = statHeader + "9999\t\t\t1\t8\t1\t2\t0\n"
			b["trimmed.tsv"] += token + "\t9999\n"
			b["general_stats.tsv"] += token + "\t9999\tNA\t0.125\t0.5\t0\n"
		}
		got, err := analyzeTables(t, a, inputs, b)
		requireOK(t, err)
		if len(got.Membership) != 2 {
			t.Fatal(got)
		}
		for _, m := range got.Membership {
			if m.ID != nil || len(m.Published)+len(m.Mapping)+len(m.Unknown) != 0 || len(m.Trim) != 3 {
				t.Fatal(m)
			}
		}
	})
}

func TestTableContracts(t *testing.T) {
	_, _, a := tablePack(t, tableBodies())
	for _, site := range []*runner.Validator{nil, {ID: "helixweave-sha256", Version: "1"}, {ID: "helixweave-tables", Version: "2"}, {ID: "helixweave-tables", Version: "1", SHA256: strings.Repeat("1", 64)}} {
		if lifecycle.AdmitValidator(a, runner.Site{TableValidator: site}) == nil {
			t.Fatal("admitted validator", site)
		}
	}
	orig := string(a.ResultContract())
	for _, edit := range [][2]string{
		{`"schema_version":"1.5"`, `"schema_version":"1.4"`},
		{`"validation":{`, `"validation":{"qc_hook_sha256":null,`},
		{`"validator_version":"1"`, `"validator_version":"2"`},
		{`"validator_id":"helixweave-tables"`, `"validator_id":"helixweave-sha256"`},
		{`"reader":"matrix"`, `"reader":"bytes"`},
		{`/quant.genes.sf`, `/quant.sf`},
		{`"quant_role":"quant"`, `"quant_role":"stats"`},
		{`"tx2gene_role":"tx2gene"`, `"tx2gene_role":"quant"`},
		{`"entity_level":"gene"`, `"entity_level":"transcript"`},
		{`"name":"NumReads","type":"decimal","unit":"estimated_count"`, `"name":"NumReads","type":"integer","unit":"count"`},
		{`"unit":"estimated_count"`, `"unit":"integer_count"`},
		{`"unit":"percent"`, `"unit":"fraction"`},
		{`"missing_policy":"required","owner_column":"Sample"`, `"missing_policy":"required","owner_column":"foreign"`},
		{`"denominator":"records"`, `"denominator":"pairs"`},
		{`"quantity":"yield"`, `"quantity":"other"`},
	} {
		changed := strings.Replace(orig, edit[0], edit[1], 1)
		if changed == orig || bundle.CheckContract([]byte(changed)) == nil {
			t.Errorf("missed edit %v", edit)
		}
	}
}

type tableEdit struct{ file, from, to string }

func rejectTableEdits(t *testing.T, bin, src string, edits ...tableEdit) {
	t.Helper()
	checkTraceCopy(t, bin, src, func(dir string) {
		for _, edit := range edits {
			raw := readFixture(t, dir, edit.file)
			changed := strings.Replace(raw, edit.from, edit.to, 1)
			if changed == raw {
				t.Fatal(edit)
			}
			writeFixture(t, dir, edit.file, changed)
		}
	})
}

func checkTableCopies(t *testing.T, bin, src string) {
	t.Helper()
	checkTraceCopy(t, bin, src, nil)
	for _, edit := range []tableEdit{
		{"qc.json", `"qc_flag":"unclassified"`, `"qc_flag":"pass"`},
		{"lock.json", `"schema_version":3`, `"schema_version":3,"qc_hook_result_sha256":null`},
		{"qc.json", `["summary"]`, `["summary","stats.s000001"]`},
		{"qc.json", `"not_applicable"`, `"missing"`},
		{"qc.json", `"0.625"`, `"0.875"`},
		{"artifacts.json", `"published":["B","A"]`, `"published":["A","B"]`},
		{"artifacts.json", `["summary","stats.s000002","mapped"]`, `["summary","stats.s000002","trimmed"]`},
		{"artifacts.json", `"column":"s000001"`, `"column":"s000002"`},
		{"lock.json", `"rows":2`, `"rows":3`},
		{"lock.json", `"validator_version":"1"`, `"validator_version":"2"`},
		{"lock.json", `"validator_id":"helixweave-tables"`, `"validator_id":"helixweave-sha256"`},
		{"lock.json", `"format_result":`, `"other":`},
		{"lock.json", `"source_artifact_id":"counts"`, `"source_artifact_id":"tpm"`},
		{"lock.json", `"attempt_id":"`, `"attempt_id":"wrong`},
		{"lock.json", `"drain_receipt_sha256":"`, `"drain_receipt_sha256":"c`},
		{"lock.json", `"schema_version":3`, `"schema_version":2`},
		{"lock.json", `"table_validator_sha256":"`, `"table_validator_sha256":"a`},
		{"samples.json", `"min_reads":10000`, `"min_reads":9999`},
		{"result-contract.json", `"schema_version":"1.5"`, `"schema_version":"1.3"`},
	} {
		rejectTableEdits(t, bin, src, edit)
	}
	// A qualified label alone cannot stand in for a declared QC Hook.
	rejectTableEdits(t, bin, src,
		tableEdit{"bundle.json", `"qualification_tier":"standard"`, `"qualification_tier":"qualified"`},
		tableEdit{"qc.json", `"qc_flag":"unclassified"`, `"qc_flag":"fail"`})
	rejectTableCell(t, bin, src, "results/counts.tsv", "3.25", "3.75")
}

// Recompute byte and format proof bindings after a same-width cell edit.
// The independent observation must still rule out the forgery.
func rejectTableCell(t *testing.T, bin, src, name, from, to string) {
	t.Helper()
	checkTraceCopy(t, bin, src, func(dir string) {
		raw := readFixture(t, dir, name)
		body := strings.Replace(raw, from, to, 1)
		if body == raw || len(body) != len(raw) {
			t.Fatal("invalid test substitution")
		}
		writeFixture(t, dir, name, body)
		for _, doc := range []string{"artifacts.json", "lock.json"} {
			writeFixture(t, dir, doc, strings.ReplaceAll(readFixture(t, dir, doc), pack.Digest([]byte(raw)), pack.Digest([]byte(body))))
		}
		var lock bundle.TraceLock
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "lock.json")), &lock))
		var catalog struct {
			Artifacts  []bundle.Artifact   `json:"artifacts"`
			Membership []bundle.Membership `json:"matrix_membership"`
		}
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "artifacts.json")), &catalog))
		details := map[string]json.RawMessage{}
		for _, a := range catalog.Artifacts {
			if a.Details != nil {
				details[a.ID] = a.Details
			}
		}
		var qc struct{ Metrics []bundle.Measurement }
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "qc.json")), &qc))
		e := &lock.Evidence
		hash, err := json.Marshal([]any{lock.Dictionary, e.Plan, e.Proofs, catalog.Membership, details, qc.Metrics})
		requireOK(t, err)
		e.Tables, err = json.Marshal(pack.Digest(hash))
		requireOK(t, err)
		writeFixture(t, dir, "lock.json", lock)
	})
}

// No duplicate one-row owner tables. Each sample's independently bound
// quantification supplies the report total. Neither Hook receives the data.
func TestTableBoundedProof(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"large", "bad-final-cell", "swapped-owner", "gene-in-transcripts"} {
		t.Run(mode, func(t *testing.T) {
			start := time.Now()
			dir, c, _ := tablePack(t, tableBodies())
			decl, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "outputs:")
			decl = strings.Replace(decl, "qualification_tier: standard", "qualification_tier: qualified", 1)
			decl += `outputs:
  required_anchors: []
  artifacts:
    - {role: raw, glob: raw.tsv, scope: run, cardinality: one, format_profile: counts, matrix: {}}
    - {role: quant, glob: '{sample}/quant.sf', scope: sample, cardinality: one, format_profile: transcripts, tx2gene_role: tx2gene}
    - {role: tx2gene, glob: mapping.tsv, scope: run, cardinality: one, format_profile: mapping}
    - {role: summary, glob: general_stats.tsv, scope: run, cardinality: one, format_profile: report, owner_evidence_role: quant}
qc:
  dictionary: dictionary.json
  sources: [{role: summary, reader: multiqc, selector: totals}]
hooks:
  extract: {interpreter: python, entry: hooks/oneshot.py}
  qc: {interpreter: python, entry: hooks/oneshot.py}
`
			var dict record
			requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
			formats := dict["formats"].(record)
			matrix := formats["estimates"].(record)
			matrix["unit"] = "integer_count"
			matrix["columns"] = append(matrix["columns"].([]any), record{"name": "description", "unit": "text", "type": "string"})
			report := formats["general"].(record)
			report["columns"] = []record{{"name": "Sample", "type": "string", "unit": "id"}, {"name": "Total", "type": "decimal", "quantity": "estimated_count", "unit": "estimated_count"}}
			quant := formats["genes"].(record)
			quant["entity_level"] = "transcript"
			dict["formats"] = record{"transcripts": quant, "mapping": formats["mapping"], "counts": matrix, "report": report}
			dict["metrics"] = record{"total": record{"source_role": "summary", "selector": "totals", "owner_column": "Sample", "value_column": "Total", "unit": "estimated_count", "quantity": "estimated_count", "scope": "sample", "denominator": nil, "missing_policy": "required"}}
			writeFixture(t, dir, "dictionary.json", dict)
			script := `import csv,sys
from pathlib import Path
root=Path("results")
for i,row in enumerate(csv.DictReader(sys.stdin,delimiter="\t")):
    folder=root/row["sample"]
    folder.mkdir(parents=True,exist_ok=True)
    (folder/"quant.sf").write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\nt2\t1\t1\t0\t0.25\nt1\t1\t1\t0\t%d\n"%i)
(root/"mapping.tsv").write_text("tx_id\tgene_id\nt1\tg\nt2\th\n")
(root/"general_stats.tsv").write_text("Sample\tTotal\ns000003\t2.25\ns000001\t0.25\ns000002\t1.25\n")
with (root/"raw.tsv").open("w") as f:
    print("gene_id","description","s000003","s000001","s000002",sep="\t",file=f)
    for i in range(4096):
        print(i,"x"*4096,1,0,2,sep="\t",file=f)
`
			if mode == "bad-final-cell" {
				script += `    print(4096,"x",1,0,2.5,sep="\t",file=f)
`
			}
			if mode == "gene-in-transcripts" {
				script = strings.Replace(script, "t2", "h", 1)
			}
			if mode == "swapped-owner" {
				script = strings.NewReplacer("s000001\\t0.25", "s000002\\t0.25", "s000002\\t1.25", "s000001\\t1.25").Replace(script)
			}
			decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(script)), 1)
			writeFixture(t, dir, "upstream/count.py", script)
			writeFixture(t, dir, "workflow.yaml", decl)
			orig := readFixture(t, dir, "hooks/oneshot.py")
			before, _, _ := strings.Cut(orig, `elif verb == "extract":`)
			_, after, _ := strings.Cut(orig, "response = dict(")
			hook := before + `else:
    sources=payload["artifacts" if verb=="extract" else "sources"]
    assert len(sources)==len(payload["proofs"])==6
    assert len(json.dumps(payload["proofs"]))<16384
    for src,proof in zip(sources,payload["proofs"]):
        assert not Path(src["relative_path"]).exists()
        assert proof["source_artifact_id"]==src["artifact_id"] and proof["validator_id"]=="helixweave-tables"
        if src["artifact_id"]=="raw":
            assert src["size"]>16*1024*1024 and proof["format_result"]["rows"]==4096
        if src["artifact_id"]=="summary":
            cells=proof["format_result"]["metrics"]
    if verb=="extract":
        result=dict(artifacts=[dict(output_type=x["output_type"],relative_path=x["relative_path"],mime_type="text/tab-separated-values") for x in sources])
    else:
        assert all(m["qc_flag"]=="unclassified" for m in cells)
        flags={"A":"pass","B":"warning","C":"fail"}
        result=dict(metrics=[dict(flag=flags[m["scope"]["id"]],name=m["metric_key"],display_name="Total",scope="sample",sample_id=m["scope"]["id"],source_artifact_id="summary",unit=m["unit"],value=m["value_decimal"]) for m in cells])
response = dict(` + after
			writeFixture(t, dir, "hooks/oneshot.py", hook)
			lockInputPack(t, dir)
			want := 4
			if mode == "large" {
				want = 0
			}
			s := startService(t, t.Context(), bin, dir, want, tableSite(t, bin))
			defer s.stop()
			st := submitTables(t, s, c)
			id := st["run_id"].(string)
			if want != 0 {
				if st["state"] != "verification_failed" || st["current_generation_id"] != nil {
					t.Fatal(st)
				}
				return
			}
			g := st["current_generation_id"].(string)
			view := s.request("GET", "runs/"+id+"/qc-metrics?generation_id="+g, nil, false, 200)
			values := view["metrics"].([]any)
			if len(values) != 3 {
				t.Fatal(values)
			}
			for i, raw := range values {
				m := raw.(record)
				if m["qc_flag"] != []string{"pass", "warning", "fail"}[i] || m["sample_id"] != string(rune('A'+i)) || m["value"] != fmt.Sprintf("%d.25", i) || m["unit"] != "estimated_count" || m["source_artifact_id"] != "summary" {
					t.Fatal(m)
				}
			}
			src := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", g)
			t.Logf("published in %s, matrix %d B, lock %d B", time.Since(start), readManifest(t, src).Files["results/raw.tsv"].Size, readManifest(t, src).Files["lock.json"].Size)
			s.stop()
			checkTraceCopy(t, bin, src, nil)
			if !strings.Contains(readFixture(t, src, "result-contract.json"), `"qc_hook_sha256":"`+pack.Digest([]byte(hook))+`"`) {
				t.Fatal("QC Hook digest missing")
			}
			for _, edit := range []tableEdit{
				{"qc.json", `"qc_flag":"pass"`, `"qc_flag":"fail"`},
				{"qc.json", `"qc_flag":"warning"`, `"qc_flag":"unclassified"`},
				{"lock.json", `"qc_hook_result_sha256":"`, `"qc_hook_result_sha256":"a`},
				{"bundle.json", `"qualification_tier":"qualified"`, `"qualification_tier":"standard"`},
			} {
				rejectTableEdits(t, bin, src, edit)
			}
		})
	}
}

func TestTableReadGroups(t *testing.T) {
	for _, mate := range []string{"1", "2"} {
		t.Run("read"+mate, func(t *testing.T) {
			dir, c, _ := tablePack(t, tableBodies())
			decl, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "outputs:")
			writeFixture(t, dir, "workflow.yaml", decl+`outputs:
  required_anchors: []
  artifacts:
    - {role: stats, glob: '{sample}/stats.tsv', scope: sample, cardinality: one, format_profile: stats}
    - {role: summary, glob: general_stats.tsv, scope: run, cardinality: one, format_profile: general, owner_evidence_role: stats}
qc:
  dictionary: dictionary.json
  sources: [{role: summary, reader: multiqc, selector: general_stats}]
`)
			var dict record
			requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
			formats := dict["formats"].(record)
			report, stats := formats["general"].(record), formats["stats"].(record)
			report["entity_level"], stats["entity_level"] = "read"+mate, "read"+mate
			report["columns"] = report["columns"].([]any)[:2]
			stats["columns"] = stats["columns"].([]any)[:1]
			m := dict["metrics"].(record)["trim"].(record)
			m["missing_policy"] = "not_applicable"
			dict["metrics"] = record{"trim": m}
			dict["formats"] = record{"general": report, "stats": stats}
			writeFixture(t, dir, "dictionary.json", dict)
			a := lockInputPack(t, dir)
			inputs := c["inputs"].(record)
			rows := inputs["samples"].([]record)
			rows[0]["layout"], rows[1]["layout"] = "PE", "PE"
			bodies := map[string]string{
				"s000001/stats.tsv": "Trimmed\n12\n", "s000002/stats.tsv": "Trimmed\n1\n", "s000003/stats.tsv": "Trimmed\n\n",
				"general_stats.tsv": "Sample\tTrimmed\ns000002 Read " + mate + "\t1\ns000001_" + mate + "\t12\n",
			}
			got, err := analyzeTables(t, a, inputs, bodies)
			requireOK(t, err)
			if len(got.Metrics) != 3 || got.Metrics[0].Value != "12" || got.Metrics[1].Value != "1" || got.Metrics[2].Reason != "NOT_APPLICABLE" {
				t.Fatal(got.Metrics)
			}
			for _, bad := range []string{"s000002_" + mate, "s000003_" + mate, "s000001", "s000001_" + map[string]string{"1": "2", "2": "1"}[mate]} {
				altered := maps.Clone(bodies)
				altered["general_stats.tsv"] = strings.Replace(bodies["general_stats.tsv"], "s000001_"+mate, bad, 1)
				if _, err := analyzeTables(t, a, inputs, altered); err == nil {
					t.Fatal(bad)
				}
			}
			bodies["s000003/stats.tsv"] = "Trimmed\n0\n"
			if _, err := analyzeTables(t, a, inputs, bodies); err == nil {
				t.Fatal("unaccounted observation")
			}
		})
	}
}
