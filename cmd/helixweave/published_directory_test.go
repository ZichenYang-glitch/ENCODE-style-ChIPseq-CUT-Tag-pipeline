package main

import (
	"encoding/json"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

func TestPublishedDirectoryFiles(t *testing.T) {
	dir, c, _ := observationPack(t, "zero")
	head, _, _ := strings.Cut(readFixture(t, dir, "workflow.yaml"), "outputs:")
	decl := strings.NewReplacer(
		"driver: custom", "driver: nextflow\n  output_mode: files\n  internal_images: [REPORT]",
		"resume_capability: none", "resume_capability: nextflow",
	).Replace(head) + `outputs:
  required_anchors: []
  artifacts:
    - {"role":"report","process":"REPORT","published_directory":"{sample}","glob":"{sample}/report.txt","scope":"sample","cardinality":"one","format_profile":"raw"}
qc: {dictionary: dictionary.json, sources: []}
`
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "dictionary.json", `{"version":"1.0","metrics":{},"formats":{"raw":{
		"reader":"bytes","columns":[],"media_type":"application/octet-stream","encoding":"identity",
		"entity_level":"sample","unit":"bytes","scaling":"none","visibility":"public"}}}`)
	a := lockInputPack(t, dir)
	requireOK(t, lifecycle.AdmitValidator(a, runner.Site{}))
	contract := string(a.ResultContract())
	if a.Tables() || strings.Contains(contract, `"validation"`) || !strings.Contains(contract, `"schema_version":"1.10"`) {
		t.Fatal(contract)
	}
	inputs := c["inputs"].(record)
	doc, err := a.SampleDocument(inputs)
	requireOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	requireOK(t, err)
	rules := lifecycle.TaskPlan(a.GitSource(), p).Rules
	if len(rules) != 2 || len(p.Members) != 2 {
		t.Fatal(rules, p.Members)
	}
	for i, token := range []string{"s000001", "s000002"} {
		r, m := rules[i], p.Members[i]
		if r.Process != "REPORT" || r.PublishedDirectory != token || r.Tag != token || r.Owner != []string{"A", "B"}[i] ||
			r.Pattern != token+"/report.txt" || m.Owner != r.Owner || m.Path != r.Pattern || m.ID != "report."+token {
			t.Fatal(r, m)
		}
	}
	_, err = analyzeTables(t, a, inputs, map[string]string{"s000001/report.txt": "\x00\xff", "s000002/report.txt": "no header"})
	requireOK(t, err)

	// The directory and filename alone never select a table reader.
	writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "report.txt", "quant.sf", 1))
	opaque := lockInputPack(t, dir)
	requireOK(t, lifecycle.AdmitValidator(opaque, runner.Site{}))
	requireOK(t, bundle.CheckContract(opaque.ResultContract()))
	if a.LockDigest() == opaque.LockDigest() {
		t.Fatal("file change did not change the lock")
	}

	// Use identical mutations in the Pack and in the standalone reader.
	const path = "{sample}/report.txt"
	for _, edit := range [][2]string{
		{path, "report.txt"}, {path, "{sample}"}, {path, "other/{sample}/report.txt"}, {path, "{sample}/sub/file"},
		{path, "{sample}/../file"}, {path, "{sample}/.hidden"}, {path, "{sample}/*.txt"}, {path, "{sample}/file?"},
		{`"published_directory":"{sample}"`, `"published_directory":"other"`}, {`"scope":"sample"`, `"scope":"run"`},
		{`"one"`, `"optional"`}, {`"one"`, `"many"`}, {`"one"`, `"one","when_config":{"unit":"fragments"}`},
		{`"one"`, `"one","task_path":"report.txt"`}, {`"one"`, `"one","run_tag":"all"`},
	} {
		writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, edit[0], edit[1], 1))
		compilePack(t, dir, false)
		if bundle.CheckContract([]byte(strings.Replace(contract, edit[0], edit[1], 1))) == nil {
			t.Errorf("accepted sealed rule with %s", edit[1])
		}
	}
	writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "internal_images: [REPORT]", "processes: {REPORT: output}", 1))
	compilePack(t, dir, false)
	legacy := strings.NewReplacer("1.10", "1.8", `"internal_images":["REPORT"]`, `"processes":{"REPORT":"output"}`).Replace(contract)
	if bundle.CheckContract([]byte(legacy)) == nil {
		t.Fatal("accepted published_directory in a legacy contract")
	}
}

func TestPublishedDirectoryQuantification(t *testing.T) {
	// Use the existing Pack's two profiles with the annotated mapping and no
	// matrices. A matrix entity mismatch must not mask a bad quantification.
	var dict struct{ Formats map[string]record }
	requireOK(t, json.Unmarshal([]byte(readFixture(t, bulkDir, "dictionary.json")), &dict))
	mapping := dict.Formats["mapping"]
	mapping["columns"] = append(mapping["columns"].([]any), record{"name": "gene_name", "type": "string", "unit": "id"})
	for _, tc := range []struct {
		profile, file string
		ok            bool
	}{
		{"transcripts", "quant.sf", true},
		{"transcripts", "report.txt", false},
		{"genes", "quant.genes.sf", false},
	} {
		formats, err := json.Marshal(record{"map": mapping, "q": dict.Formats[tc.profile]})
		requireOK(t, err)
		raw := `{"schema_version":"1.10","internal_images":["STEP"],"required_anchors":[],"metrics":{},"tracks":[],"handoffs":[],
			"validation":{"driver":"nextflow","validator_id":"helixweave-tables","validator_version":"1"},
			"roles":{"mapping":{"process":"MAP","scope":"run","cardinality":"one","glob":"map.tsv","format_profile":"map","artifact_role":null},
			"quant":{"process":"STEP","scope":"sample","cardinality":"one","published_directory":"{sample}",
			"glob":"{sample}/` + tc.file + `","format_profile":"q","tx2gene_role":"mapping","artifact_role":null}},
			"formats":` + string(formats) + `}`
		if err := bundle.CheckContract([]byte(raw)); (err == nil) != tc.ok {
			t.Fatal(tc, err)
		}
	}
}
