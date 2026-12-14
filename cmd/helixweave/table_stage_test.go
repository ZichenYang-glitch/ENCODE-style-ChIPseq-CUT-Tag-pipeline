package main

import (
	"slices"
	"strings"
	"testing"
)

// Vary the relative positions of the exact value, its displayed fraction,
// and the configured percentage. Both sides of the rounding interval matter.
func TestTableExactThreshold(t *testing.T) {
	for _, tc := range []struct {
		name, pair, percent, limit string
		warn, keep, valid          bool
	}{
		{"tie-published", "821\t16384", "5.0109863281", "5.010986328125", false, true, true},
		{"tie-false-notice", "821\t16384", "5.0109863281", "5.010986328125", true, true, false},
		{"tie-excluded", "821\t16384", "5.0109863281", "5.010986328125", true, false, false},
		{"tie-unexplained", "821\t16384", "5.0109863281", "5.010986328125", false, false, false},
		{"rounded-down", "1\t3", "33.3333333333", "33.33333333332", false, true, true},
		{"rounded-down-excluded", "1\t3", "33.3333333333", "33.33333333332", true, false, false},
		{"rounded-up", "2\t3", "66.6666666667", "66.66666666668", true, false, true},
		{"rounded-up-missing-notice", "2\t3", "66.6666666667", "66.66666666668", false, true, false},
		{"below", "1\t3", "33.3333333333", "34", true, false, true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			b := tableBodies()
			b["s000001/stats.tsv"] = statHeader + "10000\t90\t100\t5\t8\t0\t2\t-1.5\n"
			b["s000002/stats.tsv"] = statHeader + "10001\t" + tc.pair + "\t4\t8\t0\t0\t\n"
			b["general_stats.tsv"] = strings.NewReplacer("10000\t5\t", "10000\t90\t", "10001\t4.00\t", "10001\t"+tc.percent+"\t").Replace(b["general_stats.tsv"])
			b["mapped.tsv"] = "Sample\tMapped\n"
			if tc.warn {
				b["mapped.tsv"] += "s000002\t" + tc.percent + "\n"
			}
			want := []string{"A"}
			if tc.keep {
				b["tpm.tsv"] = "gene_id\ts000001\ts000002\ng\t0\t30\nh\t20\t40\n"
				want = append(want, "B")
			}
			dir, c, _ := tablePack(t, b)
			decl := strings.Replace(readFixture(t, dir, "workflow.yaml"), "min_percent: 5", "min_percent: "+tc.limit, 1)
			writeFixture(t, dir, "workflow.yaml", decl)
			got, err := analyzeTables(t, lockInputPack(t, dir), c["inputs"].(record), b)
			if (err == nil) != tc.valid {
				t.Fatalf("accepted=%v, expected=%v, membership=%v", err == nil, tc.valid, got.Membership)
			}
			if tc.valid && (len(got.Membership) != 2 || !slices.Equal(got.Membership[1].Published, want) || len(got.Membership[1].Mapping) != 2-len(want)) {
				t.Fatal(got.Membership)
			}
		})
	}
}

func TestTableQuotientDomain(t *testing.T) {
	_, c, a := tablePack(t, tableBodies())
	for _, tc := range []struct {
		name, counts, yield, frip string
		valid                     bool
	}{
		{"fraction-over-one", "5\t8\t10000000000001\t10000000000000", "0.625", "1", false},
		{"percent-over-one", "5\t8\t0\t2", "0.625", "0", false},
		{"ratio-rounds-to-one", "10000000000001\t10000000000000\t0\t2", "1", "0", true},
		{"ratio-above-one", "9\t8\t1\t1", "1.125", "1", true},
		{"true-zero", "5\t8\t0\t2", "0.625", "0", true},
		{"undefined", "5\t8\t0\t0", "0.625", "NA", true},
		{"nonzero-over-zero", "5\t8\t1\t0", "0.625", "NA", false},
		{"rounded-to-zero", "5\t8\t1\t10000000000000", "0.625", "0", false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			b := tableBodies()
			pair, percent := "5\t100", "5"
			if tc.name == "percent-over-one" {
				pair, percent = "10000000000001\t10000000000000", "100"
			}
			b["s000001/stats.tsv"] = statHeader + "10000\t" + pair + "\t" + tc.counts + "\t-1.5\n"
			b["general_stats.tsv"] = strings.Replace(b["general_stats.tsv"], "10000\t5\t0.625\t0.000000", "10000\t"+percent+"\t"+tc.yield+"\t"+tc.frip, 1)
			got, err := analyzeTables(t, a, c["inputs"].(record), b)
			if (err == nil) != tc.valid {
				t.Fatal(err, got.Metrics)
			}
		})
	}
}

func TestTableInactiveNotices(t *testing.T) {
	b := tableBodies()
	delete(b, "tpm.tsv")
	dir, c, _ := tablePack(t, b)
	decl := strings.Replace(readFixture(t, dir, "workflow.yaml"), ", mapping: {metric: mapped, threshold: min_percent, notice_role: mapped}", "", 1)
	decl = strings.Replace(decl, "role: tpm, glob:", "role: tpm, when_config: {min_reads: 20000}, glob:", 1)
	writeFixture(t, dir, "workflow.yaml", decl)
	a := lockInputPack(t, dir)
	for _, tc := range []struct {
		name, notice string
		valid        bool
	}{
		{"correct", "s000002\t4\n", true},
		{"missing", "", false},
		{"wrong-value", "s000002\t3\n", false},
		{"wrong-owner", "s000001\t99\n", false},
		{"extra-at-limit", "s000002\t4\ns000001\t5\n", false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			b["mapped.tsv"] = "Sample\tMapped\n" + tc.notice
			got, err := analyzeTables(t, a, c["inputs"].(record), b)
			if (err == nil) != tc.valid || tc.valid && (len(got.Membership) != 1 || got.Membership[0].Role != "counts") {
				t.Fatal(err, got.Membership)
			}
		})
	}
}
