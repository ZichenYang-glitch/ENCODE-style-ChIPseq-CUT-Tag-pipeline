package bundle

import (
	"reflect"
	"slices"
	"strings"
	"testing"
)

func TestTableIDColumns(t *testing.T) {
	for _, tc := range []struct {
		reader, entity, unit string
		allowed              []string
	}{
		{"matrix", "transcript", "tpm", []string{"transcript_id", "tx_id", "tx"}},
		{"matrix", "gene", "tpm", []string{"gene_id"}},
		{"matrix", "sample", "tpm", nil},
		{"tx2gene", "transcript", "id", []string{"transcript_id", "tx_id"}},
	} {
		for _, name := range []string{"gene_id", "transcript_id", "tx_id", "tx", "TX", "tx ", "transcript", ""} {
			f := format{Reader: tc.reader, Entity: tc.entity, Unit: tc.unit, Scaling: "none",
				Media: "text/tab-separated-values", Encoding: "identity", Visibility: "public",
				Columns: []column{{Name: name, Type: "string", Unit: "id"}}}
			if tc.reader == "tx2gene" {
				f.Columns = append(f.Columns, column{Name: "gene_id", Type: "string", Unit: "id"})
			}
			if f.validProfile() != slices.Contains(tc.allowed, name) {
				t.Errorf("unexpected %s/%s declaration for %q", tc.reader, tc.entity, name)
			}
		}
	}
}

func TestTranscriptMatrixReadback(t *testing.T) {
	const contract = `{
		"schema_version":"1.5","required_anchors":[],"tracks":[],"handoffs":[],"metrics":{},
		"validation":{"driver":"custom","validator_id":"helixweave-tables","validator_version":"1"},
		"roles":{"counts":{"scope":"run","cardinality":"one","glob":"counts.tsv","format_profile":"counts","artifact_role":null,"matrix":{}}},
		"formats":{"counts":{"media_type":"text/tab-separated-values","encoding":"identity","visibility":"public",
			"entity_level":"transcript","unit":"estimated_count","scaling":"none","reader":"matrix",
			"columns":[{"name":"ID","type":"string","unit":"id"},{"name":"gene_id","type":"string","unit":"id"}]}}
	}`
	const rows = `{"samples":["A","B"],"owners":[
		{"sample_id":"A","execution_token":"s000001","paired":false},
		{"sample_id":"B","execution_token":"s000002","paired":true}],
		"selection":{"references":{},"config":{},"members":[]}}`
	for _, declared := range []string{"tx", "tx_id", "transcript_id"} {
		raw := []byte(strings.Replace(contract, "ID", declared, 1))
		p, err := Plan(raw, []byte(rows))
		var d dictionary
		if err != nil || !d.decode(raw) {
			t.Fatal(declared, err)
		}
		for _, physical := range []string{"tx", "tx_id", "transcript_id"} {
			t.Run(declared+"/"+physical, func(t *testing.T) {
				root := newFixture(t).work
				if err := root.Mkdir("results"); err != nil {
					t.Fatal(err)
				}
				// Two distinct versions of one ID must survive unchanged.
				body := physical + "\tgene_id\ts000002\ts000001\nT.1\tG\t1\t2\nT.2\tG\t3\t4\n"
				for _, path := range []string{"counts.tsv", "results/counts.tsv"} {
					if err := root.Write(path, strings.NewReader(body), false); err != nil {
						t.Fatal(err)
					}
				}
				file, err := digest(strings.NewReader(body))
				if err != nil {
					t.Fatal(err)
				}
				files := []Artifact{{PruneTarget: PruneTarget{ID: "counts", Role: "counts", Path: "results/counts.tsv", File: file},
					Scope: Scope{Kind: "run"}, Profile: "counts", Media: "text/tab-separated-values", Encoding: "identity",
					Entity: "transcript", Unit: "estimated_count", Scaling: "none"}}
				live, publishErr := Analyze(root, raw, files, p)
				offline, verifyErr := d.inspect(root, ".", files, p, nil)
				if declared != physical {
					// Fail at the header, before a missing details record
					// could independently cause an offline rejection.
					if publishErr != errEvidence || verifyErr != errEvidence || len(live.Membership)+len(offline.Membership) != 0 {
						t.Fatal("accepted undeclared spelling", publishErr, verifyErr)
					}
					return
				}
				check := live.checks["counts"]
				if publishErr != nil || verifyErr != nil || !reflect.DeepEqual(live, offline) ||
					check.Rows != 2 || check.Header != traceDigest([]string{declared, "gene_id", "s000002", "s000001"}) ||
					len(live.Membership) != 1 || !slices.Equal(live.Membership[0].Published, []string{"B", "A"}) {
					t.Fatal(publishErr, verifyErr, live.Membership, offline.Membership)
				}
			})
		}
	}
}
