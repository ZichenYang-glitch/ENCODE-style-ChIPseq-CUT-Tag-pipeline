package bundle

import (
	"strings"
	"testing"
)

func TestSampleScoreContract(t *testing.T) {
	const source = `"internal_images":["STEP"]`
	const contract = `{"schema_version":"1.10",` + source + `,"required_anchors":[],"tracks":[],"handoffs":[],
	"roles":{
		"data":{"scope":"sample","cardinality":"one","glob":"{sample}.bin","format_profile":"bytes","process":"STEP","artifact_role":null},
		"stats":{"scope":"sample","cardinality":"one","glob":"{sample}.tsv","format_profile":"scores","process":"STEP","artifact_role":null}},
	"formats":{
		"bytes":{"reader":"bytes","media_type":"application/octet-stream","encoding":"identity","visibility":"public","columns":[]},
		"scores":{"reader":"tsv","media_type":"text/tab-separated-values","encoding":"identity","visibility":"public",
			"entity_level":"sample","unit":"row","scaling":"none","sample_file_role":"data",
			"columns":[{"name":"file","type":"string","unit":"id"},{"name":"value","type":"decimal","unit":"score","score_max":7}]}},
	"metrics":{"quality":{"scope":"sample","unit":"score","selector":"quality","source_role":"stats","quantity":"quality",
		"owner_column":"file","value_column":"value","missing_policy":"required","denominator":null}}}`
	if err := CheckContract([]byte(contract)); err != nil {
		t.Fatal(err)
	}
	for _, bad := range []string{
		strings.NewReplacer("1.10", "1.8", source, `"processes":{"STEP":"output"}`).Replace(contract),
		strings.Replace(contract, `"sample_file_role":"data",`, "", 1),
		strings.Replace(contract, `"sample_file_role":"data"`, `"sample_file_role":"stats"`, 1),
		strings.Replace(contract, `"sample_file_role":"data"`, `"sample_file_role":null`, 1),
		strings.Replace(contract, `"cardinality":"one"`, `"cardinality":"optional"`, 1),
		strings.Replace(contract, `"owner_column":"file"`, `"owner_column":"value"`, 1),
		strings.Replace(contract, `"score_max":7`, `"score_max":0`, 1),
		strings.Replace(contract, `,"score_max":7`, "", 1),
	} {
		if CheckContract([]byte(bad)) == nil {
			t.Fatalf("accepted invalid score contract %s", bad)
		}
	}
}

func TestBoundedScore(t *testing.T) {
	for raw, want := range map[string]string{
		"0.0": "0", "7.000": "7", "6.100e-02": "0.061", "0.00039984006397441024": "0.000399840064",
		"5.1234567890125": "5.123456789012", "5.1234567890135": "5.123456789014", "6.99999999999999": "7",
	} {
		if got, ok := boundedScore(raw, 7); !ok || got != want {
			t.Errorf("score %q = %q, want %q", raw, got, want)
		}
	}
	for _, v := range []string{"", "NaN", "Inf", "-1", "1/2", "7.00000000000001", "1e-13", "0e999", "0.01 "} {
		if _, ok := boundedScore(v, 7); ok {
			t.Fatal("invalid score accepted", v)
		}
	}
}
