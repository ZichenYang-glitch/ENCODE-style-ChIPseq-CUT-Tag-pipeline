// Loaded into internal/bundle by check_prepare_pack.py --runner.
package bundle

import (
	"encoding/json"
	"fmt"
	"os"
	"path"
	"reflect"
	"slices"
	"strings"
	"testing"
)

// Give each mutation its own correct digest. Use the publication and offline
// readers on separate copies of exactly the same bytes.
func bulkReadback(t *testing.T, raw []byte, bodies map[string]string, accept bool) Analysis {
	t.Helper()
	var d dictionary
	if !d.decode(raw) {
		t.Fatal("invalid result declaration")
	}
	rows := `{"samples":["Z","A"],"owners":[{"sample_id":"Z","execution_token":"s000001"},{"sample_id":"A","execution_token":"s000002"}],
		"selection":{"references":{},"config":{},"members":[]}}`
	if d.tables() {
		rows = strings.ReplaceAll(rows, `"sample_id"`, `"paired":true,"sample_id"`)
	}
	p, err := Plan(raw, []byte(rows))
	if err != nil {
		t.Fatal(err)
	}
	root := newFixture(t).work
	var files []Artifact
	for _, m := range p.Members {
		body, ok := bodies[m.Path]
		r := d.Roles[m.Role]
		f := d.Formats[r.Profile]
		if !ok {
			if f.Reader != "bytes" {
				t.Fatal("missing synthetic table", m.Path)
			}
			body = "marker " + m.Path
		}
		file, err := digest(strings.NewReader(body))
		if err != nil {
			t.Fatal(err)
		}
		for _, name := range []string{m.Path, "results/" + m.Path} {
			if dir := path.Dir(name); dir != "." {
				if err := root.EnsureDir(dir); err != nil {
					t.Fatal(err)
				}
			}
			if err := root.Write(name, strings.NewReader(body), false); err != nil {
				t.Fatal(err)
			}
		}
		files = append(files, Artifact{PruneTarget: PruneTarget{ID: m.ID, Role: m.Role, Path: "results/" + m.Path, File: file},
			Scope: Scope{m.Kind, m.Owner}, Profile: r.Profile, Media: f.Media, Encoding: f.Encoding, Entity: f.Entity, Unit: f.Unit, Scaling: f.Scaling})
	}
	live, publishErr := Analyze(root, raw, files, p)
	offline, verifyErr := d.inspect(root, ".", files, p, nil)
	if accept {
		if publishErr != nil || verifyErr != nil || !reflect.DeepEqual(live, offline) {
			t.Fatal("readback mismatch", publishErr, verifyErr)
		}
		for _, a := range files {
			if a.Media != "text/tab-separated-values" {
				continue
			}
			data, err := read(root, a.Path, a.Size)
			if err != nil || string(data) != bodies[strings.TrimPrefix(a.Path, "results/")] {
				t.Fatal("original bytes changed", a.Path, err)
			}
			if a.Role == "counts" && (a.Unit != "estimated_count" || a.Scaling != "none") {
				t.Fatal("incorrect matrix unit or scaling", a.Unit, a.Scaling)
			}
		}
	} else if publishErr == nil || verifyErr == nil || len(live.Metrics)+len(offline.Metrics) != 0 {
		t.Fatal("unexpected acceptance", publishErr, verifyErr)
	}
	return live
}

func TestBulkTIN(t *testing.T) {
	raw, err := os.ReadFile(os.Getenv("BULK_RESULT_CONTRACT"))
	if err != nil {
		t.Fatal(err)
	}
	const header = "Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)\n"
	const first = "s000001.markdup.sorted.bam\t72.123456789012345\t74.500\t8.25\n"
	const second = "s000002.markdup.sorted.bam\t100.0\t0.0\t50.0\n"
	read := func(t *testing.T, a string, accept bool) Analysis {
		t.Helper()
		return bulkReadback(t, raw, map[string]string{"s000001.summary.txt": a, "s000002.summary.txt": header + second}, accept)
	}
	got := read(t, header+first, true)
	if len(got.Metrics) != 2 || len(got.Membership) != 0 {
		t.Fatal(got.Metrics, got.Membership)
	}
	for i, want := range []struct{ sample, source, value string }{
		{"A", "tin_summary.s000002", "0"}, {"Z", "tin_summary.s000001", "74.5"},
	} {
		m := got.Metrics[i]
		if m.Key != "rseqc.tin.median_score" || m.Quantity != "tin_median" || m.Unit != "score" ||
			m.Status != "measured" || m.Flag != "unclassified" || m.Scope != (Scope{"sample", want.sample}) ||
			!slices.Equal(m.Sources, []string{want.source}) || m.Value != want.value {
			t.Fatal(m)
		}
	}
	for name, body := range map[string]string{
		"other sample": header + second, "duplicate": header + first + first, "empty": header,
		"wrong header":  strings.Replace(header, "TIN(median)", "TIN(mean)", 1) + first,
		"bare token":    header + strings.Replace(first, ".markdup.sorted.bam", "", 1),
		"other file":    header + strings.Replace(first, ".markdup.sorted.bam", ".markdup.sorted.bam.bai", 1),
		"path":          header + "./" + first,
		"missing value": header + strings.Replace(first, "74.500", "", 1),
		"nonfinite":     header + strings.Replace(first, "74.500", "NaN", 1),
		"negative":      header + strings.Replace(first, "74.500", "-1", 1),
		"mean":          header + strings.Replace(first, "72.123456789012345", "101", 1),
		"median":        header + strings.Replace(first, "74.500", "100.0000000000001", 1),
		"stdev":         header + strings.Replace(first, "8.25", "50.0001", 1),
	} {
		t.Run(name, func(t *testing.T) { read(t, body, false) })
	}
}

// Keep this probe independent of the installed roles. The optional controls
// supply individual synthetic quant files and a two-column mapping, neither
// of which is independently witnessed by the ordinary execution Pack.
func TestBulkMatrix(t *testing.T) {
	raw, err := os.ReadFile(path.Join(os.Getenv("BULK_REVIEW_INPUTS"), "../dictionary.json"))
	var dict struct{ Formats map[string]json.RawMessage }
	if err != nil || json.Unmarshal(raw, &dict) != nil {
		t.Fatal("missing fixture formats", err)
	}
	for _, entity := range []string{"transcript", "gene"} {
		name := "salmon.merged." + entity + "_counts.tsv"
		annotations, feature, quant := "tx\tgene_id", "T.1\tG.2", "quant.sf"
		if entity == "gene" {
			annotations, feature, quant = "gene_id\tgene_name", "G.2\tLocus", "quant.genes.sf"
		}
		for _, witnessed := range []bool{false, true} {
			matrix, extra := "{}", ""
			if witnessed {
				matrix = `{"quant_role":"single"}`
				extra = fmt.Sprintf(`,"single":{"process":"QUANT","scope":"sample","glob":"{sample}/%s","cardinality":"one","format_profile":"single","artifact_role":null,"tx2gene_role":"mapping"},
					"mapping":{"process":"MAP","scope":"run","glob":"map.tsv","cardinality":"one","format_profile":"mapping","artifact_role":null}`, quant)
			}
			contract := fmt.Sprintf(`{"schema_version":"1.10","internal_images":["MERGE"],"required_anchors":[],"metrics":{},"tracks":[],"handoffs":[],
				"validation":{"driver":"nextflow","validator_id":"helixweave-tables","validator_version":"1"},
				"roles":{"counts":{"process":"MERGE","run_tag":"all_samples","scope":"run","glob":"%s","cardinality":"one","format_profile":"counts","artifact_role":null,"matrix":%s}%s},
				"formats":{"counts":%s,"single":%s,"mapping":%s}}`, name, matrix, extra, dict.Formats[entity+"_counts"], dict.Formats[entity+"s"], dict.Formats["mapping"])
			values := "Name\tLength\tEffectiveLength\tTPM\tNumReads\n" + strings.Split(feature, "\t")[0] + "\t200\t150\t1.5\t"
			for _, tc := range []struct {
				label, tokens, cells string
				accept               bool
			}{
				{"original", "s000001\ts000002", "12.500\t3.125", true},
				{"reordered", "s000002\ts000001", "3.125\t12.500", true},
				{"labels_only", "s000002\ts000001", "12.500\t3.125", !witnessed},
				{"values_only", "s000001\ts000002", "3.125\t12.500", !witnessed},
				{"changed_value", "s000001\ts000002", "12.501\t3.125", !witnessed},
				{"missing", "s000002", "3.125", false},
				{"duplicate", "s000001\ts000001", "12.500\t3.125", false},
				{"foreign", "s000001\ts000003", "12.500\t3.125", false},
				{"negative", "s000001\ts000002", "-1\t3.125", false},
				{"precision", "s000001\ts000002", "12.1234567890123\t3.125", false},
			} {
				t.Run(fmt.Sprintf("%s/quant=%t/%s", entity, witnessed, tc.label), func(t *testing.T) {
					body := annotations + "\t" + tc.tokens + "\n" + feature + "\t" + tc.cells + "\n"
					got := bulkReadback(t, []byte(contract), map[string]string{
						name: body, "map.tsv": "transcript_id\tgene_id\nT.1\tG.2\n",
						"s000001/" + quant: values + "12.500\n", "s000002/" + quant: values + "3.125\n",
					}, tc.accept)
					if tc.accept {
						want := []string{"Z", "A"}
						if strings.HasPrefix(tc.tokens, "s000002") {
							want = []string{"A", "Z"}
						}
						if len(got.Membership) != 1 || !slices.Equal(got.Membership[0].Published, want) ||
							got.checks["counts"].Rows != 1 || got.checks["counts"].Header != traceDigest(strings.Split(annotations+"\t"+tc.tokens, "\t")) {
							t.Fatal(got.Membership, got.checks)
						}
					}
				})
			}
		}
	}
}
