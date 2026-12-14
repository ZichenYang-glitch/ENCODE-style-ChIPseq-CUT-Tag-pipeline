package main

import (
	"encoding/json"
	"fmt"
	"maps"
	"reflect"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// Interleave reads and sample rows. Neither file order nor layout alone
// determines which identities are required.
const (
	groupA         = "\t10000\t5\t0.625\t0.000000\t-1.5\n"
	groupB         = "\t10001\t4.00\t0.500\tNA\t\n"
	groupedSummary = summaryHeader + "s000002 Read 1" + groupB +
		"s000003\t9999\tNA\t0.125\t0.5\t0\n" + "s000001 Read 2" + groupA +
		"s000002" + groupB + "s000002 Read 2" + groupB + "s000001" + groupA + "s000001 Read 1" + groupA
)

var swappedReads = strings.NewReplacer("s000002 Read 1", "s000001 Read 1", "s000001 Read 1", "s000002 Read 1").Replace(groupedSummary)

func summaryPack(grouped bool) func(*testing.T, map[string]string) (string, record, *pack.AST) {
	return func(t *testing.T, bodies map[string]string) (string, record, *pack.AST) {
		t.Helper()
		dir, c, _ := tablePack(t, bodies)
		decl := strings.NewReplacer(
			"path_columns: []", "path_columns: []\n    internal_columns: [layout]",
			"locked_params: {", fmt.Sprintf("locked_params: {include_reads: %t, ", grouped),
			"owner_evidence_role: stats", "owner_evidence_role: stats, read_groups: {when_config: {include_reads: true, unit: fragments}, read1_role: stats, read2_role: stats}",
		).Replace(readFixture(t, dir, "workflow.yaml"))
		writeFixture(t, dir, "workflow.yaml", decl)
		var params record
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "upstream/params.json")), &params))
		params["properties"].(record)["include_reads"] = record{"type": "boolean"}
		writeFixture(t, dir, "upstream/params.json", params)
		rows := c["inputs"].(record)["samples"].([]record)
		rows[0]["layout"], rows[1]["layout"], rows[2]["layout"] = "PE", "PE", "SE"
		writeFixture(t, dir, "fixtures/conformance.json", []record{c})
		a := lockInputPack(t, dir)
		requireOK(t, bundle.CheckContract(a.ResultContract()))
		return dir, c, a
	}
}

func checkGroupedCopies(t *testing.T, bin, src string) {
	t.Helper()
	checkTraceCopy(t, bin, src, nil)
	for _, edit := range []tableEdit{
		{"samples.json", `"include_reads":true`, `"include_reads":false`},
		{"samples.json", `"paired":true`, `"paired":false`},
		{"result-contract.json", `"include_reads":true`, `"include_reads":false`},
		{"lock.json", `"rows":7`, `"rows":3`},
	} {
		rejectTableEdits(t, bin, src, edit)
	}
	rejectTableCell(t, bin, src, "results/general_stats.tsv", "Read 1\t10001", "Read 1\t10000")
	rejectTableCell(t, bin, src, "results/general_stats.tsv", "s000002 Read 1", "s000001 Read 1")
}

func TestTableGroupedSummary(t *testing.T) {
	_, c, a := summaryPack(true)(t, tableBodies())
	_, _, off := summaryPack(false)(t, tableBodies())
	_, _, legacy := tablePack(t, tableBodies())
	in := c["inputs"].(record)
	b := tableBodies()
	baseline, err := analyzeTables(t, off, in, b)
	requireOK(t, err)
	omit := func(line string) string { return strings.Replace(groupedSummary, line, "", 1) }
	for _, tc := range []struct {
		name   string
		pack   *pack.AST
		body   string
		accept bool
	}{
		{"grouped", a, groupedSummary, true},
		{"ungrouped", off, b["general_stats.tsv"], true},
		{"legacy", legacy, b["general_stats.tsv"], true},
		{"legacy-extra", legacy, groupedSummary, false},
		{"unexpected", off, groupedSummary, false},
		{"samples-only", a, b["general_stats.tsv"], false},
		{"missing-read", a, omit("s000001 Read 2" + groupA), false},
		{"missing-sample", a, omit("s000002" + groupB), false},
		{"duplicate", a, groupedSummary + "s000001 Read 2" + groupA, false},
		{"duplicate-for-missing", a, strings.Replace(groupedSummary, "s000002 Read 1", "s000002 Read 2", 1), false},
		{"foreign", a, strings.Replace(groupedSummary, "s000002 Read 1", "s000004 Read 1", 1), false},
		{"swapped", a, swappedReads, false},
		{"single-end-extra", a, groupedSummary + "s000003 Read 1" + groupA, false},
		{"alias", a, strings.ReplaceAll(groupedSummary, " Read 1", "_1"), false},
		{"bad-read", a, strings.Replace(groupedSummary, "Read 1\t10001", "Read 1\tNaN", 1), false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			bodies := maps.Clone(b)
			bodies["general_stats.tsv"] = tc.body
			got, err := analyzeTables(t, tc.pack, in, bodies)
			if (err == nil) != tc.accept {
				t.Fatalf("accept=%t err=%v", tc.accept, err)
			}
			if tc.accept && (!reflect.DeepEqual(got.Metrics, baseline.Metrics) || !reflect.DeepEqual(got.Membership, baseline.Membership)) {
				t.Fatal("sample metrics, provenance or membership changed")
			}
		})
	}
}

// Give each read a distinct value, including one below the matrix threshold.
// A read must never replace its sample, even if it is the last row scanned.
func TestTableReadWitnesses(t *testing.T) {
	b := tableBodies()
	dir, c, shared := summaryPack(true)(t, b)
	in := c["inputs"].(record)
	b["general_stats.tsv"] = groupedSummary
	base, err := analyzeTables(t, shared, in, b)
	requireOK(t, err)
	var dict record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	formats := dict["formats"].(record)
	decl := readFixture(t, dir, "workflow.yaml")
	for _, n := range []string{"1", "2"} {
		role := "read" + n
		profile := maps.Clone(formats["stats"].(record))
		profile["entity_level"] = role
		formats[role] = profile
		decl = strings.Replace(decl, role+"_role: stats", role+"_role: "+role, 1)
		decl = strings.Replace(decl, "\nqc:", "\n    - {role: "+role+", glob: '{sample}/"+role+".tsv', scope: sample, cardinality: one, format_profile: "+role+"}\nqc:", 1)
		for i, original := range []string{"10000", "10001"} {
			token := fmt.Sprintf("s%06d", i+1)
			value := fmt.Sprint(i+1) + n
			b[token+"/"+role+".tsv"] = strings.Replace(b[token+"/stats.tsv"], original, value, 1)
			key := token + " Read " + n + "\t"
			b["general_stats.tsv"] = strings.Replace(b["general_stats.tsv"], key+original, key+value, 1)
		}
		b["s000003/"+role+".tsv"] = statHeader + "\t\t\t\t\t\t\t\n"
	}
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "dictionary.json", dict)
	a := lockInputPack(t, dir)
	requireOK(t, bundle.CheckContract(a.ResultContract()))
	got, err := analyzeTables(t, a, in, b)
	requireOK(t, err)
	if !reflect.DeepEqual(got.Metrics, base.Metrics) || !reflect.DeepEqual(got.Membership, base.Membership) {
		t.Fatal("read data leaked into sample projection")
	}
	for _, tc := range []struct{ name, file, from, to string }{
		{"wrong-mate", "general_stats.tsv", "Read 1\t11", "Read 1\t12"},
		{"wrong-sample", "general_stats.tsv", "Read 1\t11", "Read 1\t21"},
		{"sample-from-read", "general_stats.tsv", "s000001\t10000", "s000001\t11"},
		{"different-source", "s000001/read1.tsv", "11\t5", "12\t5"},
		{"single-end-observation", "s000003/read2.tsv", "\n\t", "\n0\t"},
		{"single-end-zero-pair", "s000003/read2.tsv", "\n\t\t\t", "\n\t0\t0\t"},
		{"single-end-numerator", "s000003/read1.tsv", "\n\t\t\t", "\n\t0\t\t"},
		{"single-end-denominator", "s000003/read1.tsv", "\n\t\t\t", "\n\t\t0\t"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			bad := maps.Clone(b)
			bad[tc.file] = strings.Replace(bad[tc.file], tc.from, tc.to, 1)
			if _, err := analyzeTables(t, a, in, bad); err == nil {
				t.Fatal("accepted inconsistent read evidence")
			}
		})
	}
	t.Run("grouping-disabled", func(t *testing.T) {
		writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "include_reads: true", "include_reads: false", 1))
		off := lockInputPack(t, dir)
		plain := tableBodies()
		for name := range b {
			if strings.HasSuffix(name, "/read1.tsv") || strings.HasSuffix(name, "/read2.tsv") {
				plain[name] = b["s000003/read2.tsv"]
			}
		}
		_, err := analyzeTables(t, off, in, plain)
		requireOK(t, err)
		plain["s000001/read2.tsv"] = statHeader + "\t0\t0\t\t\t\t\t\n"
		if _, err := analyzeTables(t, off, in, plain); err == nil {
			t.Fatal("inactive read has nonempty counters")
		}
	})
}

// A direct fraction and ratio need no division. The independent read and
// report agree even in the invalid cases, and the sample values stay valid.
func TestTableDirectReadValues(t *testing.T) {
	b := tableBodies()
	dir, c, _ := summaryPack(true)(t, b)
	decl := strings.NewReplacer(
		"read2_role: stats", "read2_role: read2",
		"\nqc:", "\n    - {role: read2, glob: '{sample}/read2.tsv', scope: sample, cardinality: one, format_profile: read2}\nqc:",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	var dict record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	formats := dict["formats"].(record)
	stats := formats["stats"].(record)
	cols := stats["columns"].([]any)
	stats["columns"] = append(cols[:3], record{"name": "Yield", "type": "decimal", "unit": "ratio"},
		record{"name": "FRiP", "type": "decimal", "unit": "fraction"}, cols[7])
	read := maps.Clone(stats)
	read["entity_level"] = "read2"
	formats["read2"] = read
	for _, key := range []string{"yield", "frip"} {
		dict["metrics"].(record)[key].(record)["denominator"] = nil
	}
	for _, col := range formats["general"].(record)["columns"].([]any)[3:5] {
		delete(col.(record), "numerator")
		delete(col.(record), "denominator")
	}
	writeFixture(t, dir, "dictionary.json", dict)
	a := lockInputPack(t, dir)
	const header = "Trimmed\tunique\tinput_reads\tYield\tFRiP\tRSC\n"
	b["s000001/stats.tsv"] = header + "10000\t5\t100\t0.625\t0\t-1.5\n"
	b["s000002/stats.tsv"] = header + "10001\t4\t100\t0.5\t\t\n"
	b["s000003/stats.tsv"] = header + "9999\t\t\t0.125\t0.5\t0\n"
	b["s000002/read2.tsv"] = b["s000002/stats.tsv"]
	b["s000003/read2.tsv"] = header + "\t\t\t\t\t\n"
	for _, tc := range []struct {
		fraction string
		valid    bool
	}{
		{"0", true}, {"0.999999999999", true}, {"1", true},
		{"1.000000000001", false}, {"1.25", false}, {"-0.01", false},
	} {
		t.Run(tc.fraction, func(t *testing.T) {
			b["s000001/read2.tsv"] = header + "10000\t5\t100\t1.25\t" + tc.fraction + "\t-1.5\n"
			b["general_stats.tsv"] = strings.Replace(groupedSummary, "s000001 Read 2"+groupA,
				"s000001 Read 2\t10000\t5\t1.25\t"+tc.fraction+"\t-1.5\n", 1)
			if _, err := analyzeTables(t, a, c["inputs"].(record), b); (err == nil) != tc.valid {
				t.Fatalf("read fraction %s, ratio 1.25, err=%v", tc.fraction, err)
			}
		})
	}
}

func TestTableGroupedContract(t *testing.T) {
	dir, c, a := summaryPack(true)(t, tableBodies())
	decl := readFixture(t, dir, "workflow.yaml")
	for _, tc := range []struct{ name, from, to string }{
		{"unknown", "include_reads: true, unit", "unknown: true, unit"},
		{"wrong-type", "include_reads: true, unit", "include_reads: 1, unit"},
		{"empty", "{include_reads: true, unit: fragments}", "{}"},
		{"missing-role", ", read1_role: stats", ""},
		{"conditional-file", "read_groups:", "when_config: {include_reads: true}, read_groups:"},
		{"no-owner", "owner_evidence_role: stats, ", ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, tc.from, tc.to, 1))
			root, err := openReference(dir)
			requireOK(t, err)
			defer func() { _ = root.Close() }()
			if _, err = pack.Compile(root); err == nil {
				t.Fatal("accepted invalid declaration")
			}
		})
	}
	contract := string(a.ResultContract())
	const declaration = `{"read1_role":"stats","read2_role":"stats","when_config":{"include_reads":true,"unit":"fragments"}}`
	for _, tc := range []struct{ name, from, to string }{
		{"foreign-witness", `"read1_role":"stats"`, `"read1_role":"unknown"`},
		{"wrong-level", `"read2_role":"stats"`, `"read2_role":"quant"`},
		{"null", declaration, "null"},
		{"no-criteria", declaration, `{"read1_role":"stats","read2_role":"stats","when_config":{}}`},
		{"notice", `"format_profile":"trim_notice"`, `"format_profile":"trim_notice","read_groups":{"read1_role":"stats","read2_role":"stats","when_config":{"include_reads":true}}`},
		{"bad-key", `"include_reads":true`, `"bad-key":true`},
		{"bad-value", `"include_reads":true`, `"include_reads":null`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			bad := strings.Replace(contract, tc.from, tc.to, 1)
			if bad == contract || bundle.CheckContract([]byte(bad)) == nil {
				t.Fatal("invalid contract was not rejected")
			}
		})
	}
	raw, err := json.Marshal(c["inputs"])
	requireOK(t, err)
	wire, err := pack.JSON(raw)
	requireOK(t, err)
	doc, err := a.SampleDocument(wire)
	requireOK(t, err)
	for _, replacement := range []string{"", `"include_reads":"true",`} {
		bad := strings.Replace(string(doc), `"include_reads":true,`, replacement, 1)
		if _, err = bundle.Plan(a.ResultContract(), []byte(bad)); err == nil {
			t.Fatal("missing or mistyped frozen selector")
		}
	}
}
