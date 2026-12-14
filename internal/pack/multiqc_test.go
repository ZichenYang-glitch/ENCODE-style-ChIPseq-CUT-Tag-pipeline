package pack

import "testing"

func TestReportOwners(t *testing.T) {
	if n := len(reportExtensions) + len(reportCuts) + len(reportRemovals); n != 159 || len(reportTrims) != 26 {
		t.Fatal("MultiQC 1.33 rules changed", n)
	}
	for raw, want := range map[string]string{"A_raw_filtered.fastq.gz": "A", "B_val_1.fq.gz": "B", "runs_C_summary": "C", "D.trimmed": "D", "E_filtered_middle": "E_middle"} {
		if got := reportName(raw); got != want {
			t.Errorf("%s cleaned to %s, want %s", raw, got, want)
		}
	}
	a := &AST{}
	a.decl.Engine.OutputMode = "files"
	read := func(id, file string) object { return object{"sample": id, "fastq_1": file + ".fastq.gz"} }
	first := read("A", "lane1/R1")
	first["fastq_2"] = "lane1/R2.fastq.gz"
	second := read("B", "lane1/B1")
	lane := read("A", "lane2/R1")
	lane["fastq_2"] = "lane2/R2.fastq.gz"
	for _, rows := range [][]any{{first, second}, {second, first}, {first, lane, second}} {
		if !a.validReportOwners(rows) {
			t.Error("rejected distinct owners", rows)
		}
	}
	for _, row := range []object{read("A_1", "R3"), read("A Read 2", "R3"), read("B", "lane2/R1"), read("B", "R2"), read("B", "R3_raw"), read("B_raw", "R3"), read("s000001", "R3"), read("B", "A")} {
		if a.validReportOwners([]any{first, row}) {
			t.Error("accepted ambiguous owner", row)
		}
	}
}
