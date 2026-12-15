package main

import (
	"bytes"
	"encoding/json"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// Exercise the CLI with no engine executables on PATH. Edit only copies of
// the public fixture, including cases in which local hashes are recomputed.
func TestNextflowConformance(t *testing.T) {
	t.Setenv("PATH", t.TempDir())
	t.Setenv("HOME", t.TempDir())
	const fixtures = bulkDir + "/fixtures"
	check := func(t *testing.T, dir, issue string) {
		t.Helper()
		var buf bytes.Buffer
		status := run([]string{"pack", "conformance", bulkDir, "--fixtures", dir, "--json"}, &buf)
		var r suiteReport
		requireOK(t, json.Unmarshal(buf.Bytes(), &r))
		if len(r.Cases) != 6 || r.Cases[5].ID != "publication" {
			t.Fatal(buf.String())
		}
		if issue == "" {
			if status != 0 || !r.OK || slices.ContainsFunc(r.Cases, func(c caseResult) bool { return c.Status != "pass" || len(c.Issues) != 0 }) {
				t.Fatal(status, buf.String())
			}
			return
		}
		if status != 1 || r.OK || r.Cases[5].Status != "unverified" || !slices.ContainsFunc(r.Cases, func(c caseResult) bool {
			return slices.Contains(c.Issues, issue)
		}) {
			t.Fatal(status, buf.String())
		}
	}
	check(t, fixtures, "")
	for _, tc := range []struct{ edit, issue string }{
		{"no-publication", "no passing engine result fixture"},
		{"no-engine", "missing or invalid publication fixture"},
		{"no-recording", "missing Nextflow task evidence"},
		{"no-receipt", "recorded Nextflow receipt differs"},
		{"self-declared-success", "recorded Nextflow receipt differs"},
		{"missing-size", "recorded output missing or changed"},
		{"excess-size", "recorded output missing or changed"},
		{"no-trace", "missing Nextflow trace"},
		{"receipt-pin", "recorded Nextflow receipt differs"},
		{"same-sheet-new-owner", "recorded Nextflow inputs differ"},
		{"changed-parameters", "recorded Nextflow inputs differ"},
		{"changed-reference", "recorded Nextflow inputs differ"},
		{"mixed-references", "reference flags require a single revision"},
		{"pre-scan-swapped-reads", "recorded Nextflow inputs differ"},
		{"missing-output", "output does not belong to recorded task"},
		{"replaced-output", "recorded output missing or changed"},
		{"extra-output", "unclaimed recorded outputs"},
		{"aliased-golden", "recorded output missing or changed"},
		{"symlink-output", "invalid recorded output inventory"},
		{"golden-points-at-output", "expected independent golden file"},
		{"golden-bytes", "engine bytes differ from golden"},
		{"golden-metric", "qc result differs from golden"},
		{"golden-inventory", "extract result differs from golden"},
		{"foreign-session", "invalid Nextflow trace"},
		{"foreign-attempt", "recorded Nextflow receipt differs"},
		{"invalid-index", "invalid Nextflow task index"},
		{"invalid-trace-header", "invalid Nextflow trace"},
		{"missing-image", "incomplete recorded task images"},
		{"duplicate-tag", "recorded Nextflow tasks differ from plan"},
		{"wrong-process", "recorded Nextflow tasks differ from plan"},
		{"wrong-task", "recorded Nextflow task witness differs"},
		{"task-failed", "recorded Nextflow task witness differs"},
		{"no-exit", "recorded Nextflow task witness differs"},
		{"wrong-image", "recorded Nextflow task witness differs"},
		{"cache-without-parent", "recorded Nextflow task witness differs"},
		{"swapped-tags-and-witnesses", "output does not belong to recorded task"},
		{"swapped-quant-owners", "output does not belong to recorded task"},
		{"unknown-transcript", "qc: invalid result evidence"},
		{"unknown-gene", "qc: invalid result evidence"},
		{"swapped-report-rows", "qc: invalid result evidence"},
		{"foreign-column", "qc: invalid result evidence"},
		{"duplicate-column", "qc: invalid result evidence"},
		{"swapped-columns", "qc: invalid result evidence"},
		{"missing-at-threshold", "qc: invalid result evidence"},
		{"contradictory-mapping", "qc: invalid result evidence"},
	} {
		t.Run(tc.edit, func(t *testing.T) {
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(fixtures)))
			read := func(name string) string { return readFixture(t, dir, name) }
			write := func(name string, data any) { writeFixture(t, dir, name, data) }
			remove := func(name string) { requireOK(t, os.Remove(filepath.Join(dir, name))) }
			const cases, pub = "conformance.json", "publication.json"
			var expected, receipt record
			requireOK(t, json.Unmarshal([]byte(read(pub)), &expected))
			engine := expected["engine"].(record)
			results := expected["results"].(record)
			pin := engine["nextflow"].(record)
			base := "recording/" + pin["attempt_id"].(string) + "/"
			requireOK(t, json.Unmarshal([]byte(read(base+"receipt.json")), &receipt))
			tasks := receipt["tasks"].(record)
			find := func(process, tag string) (string, record) {
				t.Helper()
				for key, raw := range tasks {
					row := raw.(record)
					if row["process"] == process && row["tag"] == tag {
						return key, row
					}
				}
				t.Fatal("missing task", process, tag)
				return "", nil
			}
			hash, report := find("MULTIQC", "-")
			_, a := find("RSEQC_TIN", "s000001")
			_, b := find("RSEQC_TIN", "s000002")
			first := engine["outputs"].([]any)[0].(record)
			name, gold := first["output"].(string), first["golden"].(string)
			actual := base + "files/" + hash + "/" + name
			trace := read(base + "trace.tsv")
			index := []byte(read(base + "index.bin"))
			// Reseal only where needed. A changed task, claim or table must
			// fail even when the outer receipt is consistent with the edit.
			seal := func() {
				write(base+"trace.tsv", trace)
				write(base+"index.bin", string(index))
				receipt["trace_sha256"] = pack.Digest([]byte(trace))
				receipt["index_sha256"] = pack.Digest(index)
				write(base+"receipt.json", receipt)
				pin["receipt_sha256"] = pack.Digest([]byte(read(base + "receipt.json")))
			}
			// Change the original, the independent byte expectation and the
			// receipt together. A stale hash must not mask a table-reader defect.
			editTable := func(process, tag, path, id string, replacements ...string) {
				t.Helper()
				key, task := find(process, tag)
				src := base + "files/" + key + "/" + path
				before := read(src)
				raw := strings.NewReplacer(replacements...).Replace(before)
				if raw == before {
					t.Fatal("missing table mutation", id)
				}
				write(src, raw)
				write("golden/"+id+".tsv", raw)
				task["files"].(record)[path] = record{"sha256": pack.Digest([]byte(raw)), "size_bytes": len(raw)}
				seal()
			}
			editCounts := func(replacements ...string) {
				t.Helper()
				editTable("TXIMETA_TXIMPORT", "-", "star_salmon/salmon.merged.gene_counts.tsv", "salmon_gene_counts", replacements...)
			}
			switch tc.edit {
			case "no-publication":
				var data []record
				requireOK(t, json.Unmarshal([]byte(read(cases)), &data))
				delete(data[0], "publication")
				write(cases, data)
			case "no-engine":
				delete(expected, "engine")
			case "no-recording":
				delete(engine, "nextflow")
			case "no-receipt":
				remove(base + "receipt.json")
			case "self-declared-success":
				receipt["ok"] = true
				seal()
			case "missing-size":
				delete(report["files"].(record)[name].(record), "size_bytes")
				seal()
			case "excess-size":
				report["files"].(record)[name].(record)["size_bytes"] = (16 << 20) + 1
				seal()
			case "no-trace":
				remove(base + "trace.tsv")
			case "receipt-pin":
				write(base+"receipt.json", read(base+"receipt.json")+" ")
			case "same-sheet-new-owner":
				write(cases, strings.ReplaceAll(read(cases), `"sample_id": "B"`, `"sample_id": "X"`))
			case "changed-parameters":
				write(cases, strings.Replace(read(cases), "7.5", "7.6", 1))
			case "changed-reference", "mixed-references":
				var data []record
				requireOK(t, json.Unmarshal([]byte(read(cases)), &data))
				other := data[1]["reference"].(record)
				rows := data[0]["inputs"].(record)["samples"].([]any)
				if tc.edit == "mixed-references" {
					data[0]["references"] = []any{data[0]["reference"], other}
					delete(data[0], "reference")
					rows[2].(record)["reference_id"] = other["version"]
				} else {
					data[0]["reference"] = other
					for _, row := range rows {
						row.(record)["reference_id"] = other["version"]
					}
				}
				write(cases, data)
			case "pre-scan-swapped-reads":
				const x, y = "reads/L01/A_R1.fq.gz", "reads/L03/B_R1.fq.gz"
				one, two := read(x), read(y)
				write(x, two)
				write(y, one)
			case "missing-output":
				remove(actual)
			case "replaced-output":
				write(actual, strings.Replace(read(actual), "51", "52", 1))
			case "extra-output":
				write(actual+".extra", "other")
			case "aliased-golden":
				remove(gold)
				requireOK(t, os.Link(filepath.Join(dir, actual), filepath.Join(dir, gold)))
			case "symlink-output":
				remove(actual)
				requireOK(t, os.Symlink(filepath.Join(dir, gold), filepath.Join(dir, actual)))
			case "golden-points-at-output":
				first["golden"] = actual
			case "golden-bytes":
				write(gold, read(gold)+"\n")
			case "golden-metric":
				results["qc"].(record)["metrics"].([]any)[0].(record)["value"] = "99"
			case "golden-inventory":
				results["extract"].(record)["artifacts"].([]any)[0].(record)["output_type"] = "other"
			case "foreign-session":
				receipt["session_sha256"] = strings.Repeat("a", 64)
				seal()
			case "foreign-attempt":
				receipt["attempt_id"] = "foreign"
				seal()
			case "invalid-index":
				index[0] ^= 1
				seal()
			case "invalid-trace-header":
				trace = strings.Replace(trace, "task_id", "id", 1)
				seal()
			case "missing-image":
				delete(receipt["images"].(record), "MULTIQC")
				seal()
			case "duplicate-tag":
				trace = strings.Replace(trace, "\ts000001\t", "\ts000002\t", 1)
				seal()
			case "wrong-process":
				trace = strings.Replace(trace, "\tMULTIQC\t", "\tCUSTOM_TX2GENE\t", 1)
				seal()
			case "wrong-task":
				a["task_id"], b["task_id"] = b["task_id"], a["task_id"]
				seal()
			case "task-failed":
				report["exit"] = 1
				seal()
			case "no-exit":
				delete(report, "exit")
				seal()
			case "wrong-image":
				report["image"] = "other@sha256:" + strings.Repeat("1", 64)
				seal()
			case "cache-without-parent":
				trace = strings.ReplaceAll(trace, "COMPLETED", "CACHED")
				for i := 16; i < len(index); i += 17 {
					index[i] = 1
				}
				seal()
			case "swapped-tags-and-witnesses", "swapped-quant-owners":
				process := "RSEQC_TIN"
				if tc.edit == "swapped-quant-owners" {
					process = "SALMON_QUANT"
				}
				_, one := find(process, "s000001")
				_, two := find(process, "s000002")
				one["tag"], two["tag"] = two["tag"], one["tag"]
				swap := strings.NewReplacer("s000001", "s000002", "s000002", "s000001")
				lines := strings.Split(trace, "\n")
				for i, line := range lines {
					if strings.Contains(line, "\t"+process+"\t") {
						lines[i] = swap.Replace(line)
					}
				}
				trace = strings.Join(lines, "\n")
				seal()
			case "unknown-transcript":
				editTable("SALMON_QUANT", "s000001", "star_salmon/s000001/quant.sf", "salmon_quant_transcript.s000001", "T1\t", "XX\t")
			case "unknown-gene":
				editTable("SALMON_QUANT", "s000001", "star_salmon/s000001/quant.genes.sf", "salmon_quant_gene.s000001", "G1\t", "XX\t")
			case "swapped-report-rows":
				editTable("MULTIQC", "-", name, "multiqc_tin", "s000001", "s000002", "s000002", "s000001")
			case "foreign-column":
				editCounts("s000003", "s000006")
			case "duplicate-column":
				editCounts("s000003", "s000004")
			case "swapped-columns":
				editCounts("s000005\ts000004", "s000004\ts000005")
			case "missing-at-threshold":
				editCounts("\ts000003", "", "\t4.75", "")
			case "contradictory-mapping":
				editTable("STAR_ALIGN", "s000002", "star_salmon/s000002/mapping_counts.tsv", "star_counts.s000002", "2\t40", "3\t40")
			}
			write(pub, expected)
			check(t, dir, tc.issue)
		})
	}
}
