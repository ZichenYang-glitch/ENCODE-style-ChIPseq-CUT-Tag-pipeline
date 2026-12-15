package bundle

import (
	"compress/gzip"
	"reflect"
	"slices"
	"strings"
	"testing"
)

func TestIndexedCountReadback(t *testing.T) {
	const contract = `{
		"schema_version":"1.9","required_anchors":[],"tracks":[],"handoffs":[],
		"validation":{"driver":"custom","validator_id":"helixweave-tables","validator_version":"1","reference_required":false},
		"roles":{"pairs":{"scope":"sample","cardinality":"one","glob":"{sample}.gz","format_profile":"pair","artifact_role":"primary_result"},
			"report":{"scope":"run","cardinality":"one","glob":"report.tsv","format_profile":"table","artifact_role":"qc_report"}},
		"formats":{"pair":{"media_type":"application/octet-stream","encoding":"gzip","visibility":"public","reader":"bedpe",
				"score_min_param":"q","entity_level":"pair","unit":"record","scaling":"none","columns":[]},
			"table":{"media_type":"text/tab-separated-values","encoding":"identity","visibility":"public","reader":"tsv",
				"blank_sample_index":true,"entity_level":"sample","unit":"row","scaling":"none","columns":[
				{"name":"id","type":"string","unit":"id"},{"name":"N","type":"integer","unit":"count","header_integer":{"param":"q","prefix":"at","suffix":"+"}},
				{"name":"R","type":"decimal","unit":"fraction"}]}},
		"metrics":{"total":{"scope":"sample","source_role":"report","selector":"s","quantity":"pairs","record_count_role":"pairs",
			"unit":"count","owner_column":"id","value_column":"N","denominator":null,"missing_policy":"required"}}
	}`
	const samples = `{"samples":["A","B"],"owners":[
		{"sample_id":"A","execution_token":"s000001","paired":true},{"sample_id":"B","execution_token":"s000002","paired":true}],
		"selection":{"references":{},"reference_labels":{},"config":{"q":7},"members":[]}}`
	for _, edit := range [][2]string{
		{"1.9", "1.6"}, {`"blank_sample_index":true`, `"blank_sample_index":false`},
		{`"record_count_role":"pairs",`, ""}, {`"record_count_role":"pairs"`, `"record_count_role":"report"`},
		{`"prefix":"at"`, `"prefix":null`}, {`"required"`, `"optional"`},
	} {
		if CheckContract([]byte(strings.Replace(contract, edit[0], edit[1], 1))) == nil {
			t.Fatal("accepted", edit)
		}
	}
	raw := []byte(contract)
	p, err := Plan(raw, []byte(samples))
	var d dictionary
	if err != nil || !d.decode(raw) || d.prunable("pairs") || d.prunable("report") {
		t.Fatal("invalid count contract", err)
	}
	compress := func(body string) string {
		var b strings.Builder
		w := gzip.NewWriter(&b)
		if _, err := w.Write([]byte(body)); err != nil {
			t.Fatal(err)
		}
		if err := w.Close(); err != nil {
			t.Fatal(err)
		}
		return b.String()
	}
	const first = "\tat7+\tR\ns000001\t1\t1.0\n"
	const report = first + "s000002\t1\t0.7142857142857143\n"
	const columns = "c\t0\t1\td\t2\t3\t"
	const row = columns + "B\t7\t-\t+\n"
	pair := compress(row)
	other := compress(columns + "A\t8\t+\t+\n")
	for name, test := range map[string]struct{ summary, second string }{
		"valid":                    {report, pair},
		"repeated record":          {strings.Replace(report, "002\t1", "002\t2", 1), compress(row + row)},
		"equal counts wrong owner": {report, pair},
		"duplicate":                {strings.Replace(report, "002", "001", 1), pair},
		"unknown":                  {strings.Replace(report, "002", "003", 1), pair},
		"missing":                  {first, pair},
		"invalid decimal":          {strings.Replace(report, "1.0", "NaN", 1), pair},
		"decimal count":            {strings.Replace(report, "002\t1", "002\t1.0", 1), pair},
		"stale count":              {strings.Replace(report, "\t1", "\t2", 1), pair},
		"stale header":             {strings.Replace(report, "at7+", "at8+", 1), pair},
		"second blank":             {strings.Replace(report, "at7+", "", 1), pair},
		"width":                    {report, compress(row[:len(row)-3])},
		"plain":                    {report, row},
		"short gzip":               {report, pair[:len(pair)-2]},
		"empty":                    {report, compress("")},
		"interval":                 {report, compress(strings.Replace(row, "2", "3", 1))},
		"score":                    {report, compress(columns + "B\t6\t-\t+\n")},
		"strand":                   {report, compress(columns + "B\t7\t.\t+\n")},
	} {
		t.Run(name, func(t *testing.T) {
			root := newFixture(t).work
			if err := root.Mkdir("results"); err != nil {
				t.Fatal(err)
			}
			// Give every mutation its own correct digest on both read paths.
			bodies := map[string]string{"": test.summary, "A": other, "B": test.second}
			var files []Artifact
			for _, m := range p.Members {
				body := bodies[m.Owner]
				file, err := digest(strings.NewReader(body))
				if err != nil {
					t.Fatal(err)
				}
				for _, path := range []string{m.Path, "results/" + m.Path} {
					if err := root.Write(path, strings.NewReader(body), false); err != nil {
						t.Fatal(err)
					}
				}
				r := d.Roles[m.Role]
				f := d.Formats[r.Profile]
				files = append(files, Artifact{RoleMapping: r.RoleMapping, PruneTarget: PruneTarget{ID: m.ID, Role: m.Role, Path: "results/" + m.Path, File: file},
					Scope: Scope{m.Kind, m.Owner}, Profile: r.Profile, Media: f.Media, Entity: f.Entity, Encoding: f.Encoding, Unit: f.Unit, Scaling: f.Scaling})
			}
			if name == "equal counts wrong owner" {
				files[0].Scope, files[1].Scope = files[1].Scope, files[0].Scope
			}
			live, pubErr := Analyze(root, raw, files, p)
			offline, readErr := d.inspect(root, ".", files, p, nil)
			if name != "valid" && name != "repeated record" {
				if pubErr == nil || readErr == nil || pubErr != readErr {
					t.Fatal(pubErr, readErr)
				}
				return
			}
			want := "1"
			if name == "repeated record" {
				want = "2"
			}
			if pubErr != nil || readErr != nil || !reflect.DeepEqual(live, offline) || len(live.Metrics) != 2 || live.Metrics[1].Value != want ||
				!slices.Equal(live.Metrics[1].Sources, []string{"report"}) || live.checks["report"].Header != traceDigest([]string{"", "at7+", "R"}) {
				t.Fatal(pubErr, readErr, live.Metrics)
			}
		})
	}
}

func TestIndexedDecimalText(t *testing.T) {
	plain := format{Columns: []column{{Name: "id", Type: "string"}, {Name: "R", Type: "decimal"}}}
	indexed := plain
	indexed.BlankIndex = planField[bool]{value: true, present: true}
	for _, v := range []string{"1", "1.0", "0.0", "0.7142857142857143", "0.00039984006397441024", "3.333222225925803e-05"} {
		row, err := indexed.row("s\t" + v)
		if err != nil || row["R"] != v {
			t.Errorf("source %q read as %q: %v", v, row["R"], err)
		}
		if _, err := plain.row("s\t" + v); (err == nil) != (v == "1") {
			t.Errorf("unexpected ordinary TSV result for %q: %v", v, err)
		}
	}
	for _, v := range []string{"Inf", "1e-", "1.2.3", "0.5 "} {
		if _, err := indexed.row("s\t" + v); err == nil {
			t.Errorf("accepted invalid decimal %q", v)
		}
	}
}
