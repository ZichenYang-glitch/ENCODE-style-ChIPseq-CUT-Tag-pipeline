package bundle

import (
	"slices"
	"strings"
	"testing"
)

func TestUnknownResultSchema(t *testing.T) {
	if (ResultSchema{Version: "unknown"}).QCFormat() != QCUnknown ||
		CheckContract([]byte(`{"schema_version":"unknown","roles":{},"formats":{},"metrics":{}}`)) == nil {
		t.Fatal("unknown contract admitted")
	}
}

func TestMeasurePerSample(t *testing.T) {
	raw := []byte(`{
		"schema_version":"1.1","tracks":[],"handoffs":[],
		"roles":{"stats":{"scope":"sample","cardinality":"one","format_profile":"table","artifact_role":null}},
		"formats":{"table":{"media_type":"text/tab-separated-values","encoding":"identity","visibility":"public",
			"entity_level":"sample","unit":"count","scaling":"none","reader":"tsv","columns":[
				{"name":"owner","type":"string","unit":"id"},{"name":"total","type":"integer","unit":"count"}]}},
		"metrics":{"total":{"scope":"sample","source_role":"stats","selector":"stats","quantity":"reads",
			"unit":"count","owner_column":"owner","value_column":"total","denominator":null,"missing_policy":"required"}}
	}`)
	root := newFixture(t).work
	table := func(id, owner, value string) Artifact {
		t.Helper()
		body := "owner\ttotal\n" + owner + "\t" + value + "\n"
		f, err := digest(strings.NewReader(body))
		if err != nil {
			t.Fatal(err)
		}
		if err := root.Write(id+".tsv", strings.NewReader(body), false); err != nil {
			t.Fatal(err)
		}
		return Artifact{PruneTarget: PruneTarget{ID: id, Role: "stats", Path: "results/" + id + ".tsv", File: f},
			Scope: Scope{"sample", owner}, Profile: "table", Media: "text/tab-separated-values",
			Encoding: "identity", Entity: "sample", Unit: "count", Scaling: "none"}
	}
	a, b := table("first", "A", "8"), table("second", "B", "9")
	samples, err := Plan(raw, []byte(`{"samples":["B","A","B"]}`))
	if err != nil {
		t.Fatal(err)
	}
	got, err := Measure(root, raw, []Artifact{b, a}, samples)
	if err != nil || len(got) != 2 {
		t.Fatal(got, err)
	}
	for i, src := range []Artifact{a, b} {
		if got[i].Scope != src.Scope || !slices.Equal(got[i].Sources, []string{src.ID}) || got[i].Value != []string{"8", "9"}[i] {
			t.Fatal(got)
		}
	}
	swappedA, swappedB := a, b
	swappedA.Scope, swappedB.Scope = b.Scope, a.Scope
	for name, set := range map[string][]Artifact{
		"wrong owner": {swappedA, swappedB}, "missing owner": {a},
		"duplicate owner": {a, b, table("another", "A", "8")}, "foreign owner": {a, b, table("third", "C", "0")},
	} {
		if _, err := Measure(root, raw, set, samples); err == nil {
			t.Fatalf("accepted %s", name)
		}
	}
}

func TestPlanMemberConflicts(t *testing.T) {
	const template = `{"schema_version":"1.2","required_anchors":["report.tsv"],"roles":{
		"detail":{"scope":"sample","glob":"stats/{sample}.tsv","cardinality":"one"},
		"summary":{"scope":"run","glob":"report.tsv","cardinality":"one"}}}`
	const samples = `{"samples":["B","A","B"],"owners":[
		{"sample_id":"B","execution_token":"s000001","experiment_id":"E1","reference_id":null},
		{"sample_id":"A","execution_token":"s000002","experiment_id":null,"reference_id":null}]}`
	p, err := Plan([]byte(template), []byte(samples))
	if _, e := Plan([]byte(template), []byte(strings.Replace(samples, `"sample_id"`, `"extra":null,"sample_id"`, 1))); e == nil {
		t.Fatal("accepted unknown owner field")
	}
	if err != nil || len(p.Members) != 3 || p.Members[0].Path != "stats/s000001.tsv" || p.Members[0].Owner != "B" {
		t.Fatal(p, err)
	}
	for _, edit := range [][2]string{
		{"report.tsv", "stats/s000002.tsv"}, {"report.tsv", "stats"},
		{"report.tsv", "results/x.tsv"}, {"report.tsv", "../other.tsv"},
		{"report.tsv", "*.tsv"}, {"report.tsv", strings.Repeat("d/", 32) + "x"},
		{"summary", "detail.s000001"}, {"sample", "experiment"},
		{`"scope":"run"`, `"scope":"run","owner_evidence_role":""`},
		{`"scope":"run"`, `"scope":"run","owner_evidence_role":null`},
	} {
		if _, err := Plan([]byte(strings.ReplaceAll(template, edit[0], edit[1])), []byte(samples)); err == nil {
			t.Fatal("accepted", edit)
		}
	}
}

func TestPreserveSharedEvidence(t *testing.T) {
	for _, version := range []string{"1.2", "1.3", "1.5"} {
		t.Run(version, func(t *testing.T) {
			var d dictionary
			raw := `{"schema_version":"` + version + `","roles":{"summary":{"scope":"run","format_profile":"table","owner_evidence_role":"stat"},"stat":{"scope":"sample","format_profile":"table"},"other":{"scope":"sample","format_profile":"opaque"}},"formats":{"table":{"reader":"tsv"},"opaque":{"reader":"bytes"}}}`
			if !decodeDocument([]byte(raw), &d) || d.prunable("summary") || d.prunable("stat") || !d.prunable("other") {
				t.Fatal("retention eligibility differs")
			}
		})
	}
}
