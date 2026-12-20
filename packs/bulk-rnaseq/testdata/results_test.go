// Loaded into internal/bundle by check_prepare_pack.py --runner.
package bundle

import (
	"encoding/json"
	"fmt"
	"maps"
	"os"
	"path"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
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
	if d.delivery() {
		owners := []string{"Z", "A"}
		if _, ok := bodies["s000002/quant.sf"]; !ok {
			owners = owners[:1]
		}
		var records []map[string]any
		for i, id := range owners {
			records = append(records, map[string]any{"sample_id": id, "execution_token": fmt.Sprintf("s%06d", i+1), "paired": true, "assay_protocol": nil, "reference_id": "ref2"})
		}
		doc, _ := json.Marshal(map[string]any{"samples": owners, "owners": records, "selection": map[string]any{
			"references": map[string]string{"ref2": strings.Repeat("a", 64)}, "reference_labels": map[string]any{"ref2": map[string]string{"name": "reference", "assembly": "test"}}, "config": map[string]any{}, "members": []any{}}})
		rows = string(doc)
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
		for _, name := range []string{m.Path, "sealed/results/" + m.Path} {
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
	offline, verifyErr := d.inspect(root, "sealed", files, p, nil)
	if accept {
		if publishErr != nil || verifyErr != nil || !reflect.DeepEqual(live, offline) {
			t.Fatal("readback mismatch", publishErr, verifyErr)
		}
		if d.delivery() && len(p.Owners) == 2 {
			verifySalmonFixture(t, root, raw, rows, p, files, live)
			h := header{Run: "run", Attempt: "first", Reference: json.RawMessage(`{"version":"ref2","closure_sha256":"` + strings.Repeat("a", 64) + `"}`)}
			ev, err := live.Bind(h.Run, h.Attempt, strings.Repeat("b", 64), strings.Repeat("c", 64), p, files)
			if err != nil {
				t.Fatal(err)
			}
			proof, _ := json.Marshal(ev)
			if !offline.verifyProofs(proof, h, p, files) {
				t.Fatal("failed to replay source evidence")
			}
			h.Attempt = "other"
			if offline.verifyProofs(proof, h, p, files) {
				t.Fatal("accepted another attempt")
			}
			for i, a := range files {
				if a.Entity != "gene" && a.Entity != "transcript" {
					continue
				}
				if !slices.Contains(live.Handoffs[0].Members, a.ID) || a.Scaling != "none" || len(ev.Proofs[i].Result) == 0 {
					t.Fatal("missing member, unit or proof", a.ID)
				}
				if a.Role == "salmon_quant_transcript" && !strings.Contains(string(a.Details), `"tx2gene_artifact_id":"tx2gene"`) {
					t.Fatal("missing mapping")
				}
				if strings.HasPrefix(a.Role, "salmon_") && a.Unit != "mixed" {
					want := "estimated_count"
					if strings.HasSuffix(a.Role, "_tpm") {
						want = "tpm"
					} else if strings.HasSuffix(a.Role, "_lengths") {
						want = "bp"
					}
					if a.Unit != want {
						t.Fatal("incorrect unit", a.Role, a.Unit)
					}
					bad := slices.Clone(files)
					bad[i].Details = json.RawMessage(`{}`)
					if _, err := d.inspect(root, "sealed", bad, p, nil); err == nil {
						t.Fatal("accepted missing column details")
					}
				}
			}
		}
		for _, a := range files {
			if a.Media != "text/tab-separated-values" {
				continue
			}
			data, err := read(root, "sealed/"+a.Path, a.Size)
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
// supply individual synthetic quant files and a two-column mapping, independent
// of the annotated three-column production contract.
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

func TestBulkSalmon(t *testing.T) {
	raw, err := os.ReadFile(os.Getenv("BULK_SALMON_CONTRACT"))
	if err != nil {
		t.Fatal(err)
	}
	for _, mutation := range [][2]string{
		{`"matrix":{"quant_role":"salmon_quant_transcript"}`, `"matrix":{}`},
		{`,"sum_by_gene":true`, ""},
		{`"published_directory":"{sample}"`, `"published_directory":"other"`},
		{`"salmon_quant_transcript","salmon_transcript_counts"`, `"salmon_transcript_counts"`},
		{`"salmon_transcript_tpm","tx2gene"]`, `"salmon_transcript_tpm"]`},
		{`"unit":"estimated_count"`, `"unit":"integer_count"`},
	} {
		bad := strings.Replace(string(raw), mutation[0], mutation[1], 1)
		if !json.Valid([]byte(bad)) || CheckContract([]byte(bad)) == nil {
			t.Fatal("invalid guard", mutation)
		}
	}
	const tin = "Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)\n"
	const quant = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
	const tx = "tx\tgene_id\ts000002\ts000001\n"
	const gene = "gene_id\tgene_name\ts000001\ts000002\n"
	const merged = "salmon.merged."
	tables := map[string]string{
		"s000001.summary.txt":             tin + "s000001.markdup.sorted.bam\t12\t12\t2\n",
		"s000002.summary.txt":             tin + "s000002.markdup.sorted.bam\t13\t13\t2\n",
		"s000001/quant.sf":                quant + "T1\t100\t60\t1.1\t0.1\nT2\t101\t61\t1.2\t0.2\n",
		"s000002/quant.sf":                quant + "T2\t101\t71\t2.2\t1.2\nT1\t100\t70\t2.1\t1.1\n",
		merged + "tx2gene.tsv":            "transcript_id\tgene_id\tgene_name\nT1\tG\tGene\nT2\tG\tGene\n",
		merged + "transcript_counts.tsv":  tx + "T1\tG\t1.1\t0.1\nT2\tG\t1.2\t0.2\n",
		merged + "transcript_tpm.tsv":     tx + "T1\tG\t2.1\t1.1\nT2\tG\t2.2\t1.2\n",
		merged + "transcript_lengths.tsv": tx + "T1\tG\t70\t60\nT2\tG\t71\t61\n",
		merged + "gene_counts.tsv":        gene + "G\tGene\t0.3\t2.3\n",
		merged + "gene_tpm.tsv":           gene + "G\tGene\t2.3\t4.3\n",
	}
	check := func(t *testing.T, bodies map[string]string, n int) {
		a := bulkReadback(t, raw, bodies, true)
		if len(a.Membership) != 5 || len(a.Metrics) != n || len(a.Handoffs) != 2 {
			t.Fatal("unexpected coverage")
		}
		for _, m := range a.Membership {
			want := []string{"Z", "A"}[:n]
			if n == 2 && strings.HasPrefix(m.Role, "salmon_transcript") {
				want = []string{"A", "Z"}
			}
			if m.ID == nil || !slices.Equal(m.Published, want) || len(m.Unknown)+len(m.Trim)+len(m.Mapping) != 0 {
				t.Fatal(m)
			}
		}
		ready, blocked := a.Handoffs[0], a.Handoffs[1]
		if ready.Profile != "salmon-matrices-v1" || ready.Status != "ready" || len(ready.Members) != 6+n || blocked.Profile != "rna-complete-v1" || blocked.Status != "blocked" || len(blocked.Members) != 0 || !slices.Equal(blocked.Reasons, []string{"MISSING_ROLE.assay_protocol", "MISSING_ROLE.salmon_gene_counts_length_scaled", "MISSING_ROLE.salmon_gene_counts_scaled", "MISSING_ROLE.salmon_gene_lengths"}) {
			t.Fatal(a.Handoffs)
		}
	}
	check(t, tables, 2)
	for _, tc := range []struct{ file, old, new string }{
		{"gene_counts", "0.3", "0.300000000001"}, {"gene_tpm", "2.3", "2.2999999999999"},
		{"gene_tpm", "Gene", "Other"}, {"tx2gene", "Gene", "Other"}, {"tx2gene", "T2", "T1"},
		{"transcript_tpm", "T2\tG", "T2\tX"}, {"transcript_lengths", "70\t60", "60\t70"},
		{"transcript_counts", "s000002\ts000001", "s000001\ts000002"},
		{"gene_counts", "s000002", "s000003"}, {"gene_counts", "s000002", "s000001"},
		{"gene_counts", "s000002\nG\tGene\t0.3\t2.3", "s000002\nG\tGene\t0.3"},
		{"gene_tpm", "\ts000002\nG\tGene\t2.3\t4.3", "\nG\tGene\t2.3"},
	} {
		bad := maps.Clone(tables)
		file := merged + tc.file + ".tsv"
		bad[file] = strings.Replace(bad[file], tc.old, tc.new, 1)
		bulkReadback(t, raw, bad, false)
	}
	// Optional local readback of already verified single-sample copies.
	// Only these seven files are inputs. TIN and non-table files stay synthetic.
	if dir := os.Getenv("BULK_SALMON_TABLES"); dir != "" {
		var prior string
		for _, mode := range []string{"cold", "resume"} {
			bodies := map[string]string{"s000001.summary.txt": tables["s000001.summary.txt"]}
			for name := range tables {
				if name != "s000001/quant.sf" && !strings.HasPrefix(name, merged) {
					continue
				}
				b, e := os.ReadFile(path.Join(dir, mode, name))
				if e != nil {
					t.Fatal("missing local table", name)
				}
				bodies[name] = string(b)
			}
			check(t, bodies, 1)
			if prior != "" && prior != bodies["s000001/quant.sf"] {
				bodies["s000001/quant.sf"] = prior
				bulkReadback(t, raw, bodies, false)
			}
			prior = bodies["s000001/quant.sf"]
			t.Log(mode, "seven originals, five exact matrix checks")
		}
	}
}

// Only the synthetic pair gets a synthetic task inventory and manifest.
func verifySalmonFixture(t *testing.T, root *safefs.Root, raw []byte, rows string, p OutputPlan, files []Artifact, live Analysis) {
	t.Helper()
	h, l := readbackLock(p.InternalImages...)
	l.Version, l.Generation, h.Pack.Tier = 7, "g1", "standard"
	h.Run, h.Attempt, h.Generation, h.Kind, h.Version = l.Run, l.Attempt, l.Generation, "BundleHandoff", "1.0"
	h.Reference = json.RawMessage(`{"assembly":"test","closure_sha256":"` + strings.Repeat("a", 64) + `","name":"reference","source_artifact_id":null,"version":"ref2"}`)
	l.Execution.Source = p.Source
	l.Execution.Cache.Keys = []string{}
	l.Validator, _ = json.Marshal(l.Pack)
	m := Manifest{Version: "1.0", Files: map[string]File{}, Tracks: json.RawMessage("[]")}
	for _, a := range files {
		m.Files[a.Path] = a.File
	}
	indices := map[[2]string]int{}
	for _, r := range p.Tasks {
		key := [2]string{r.Process, r.Tag}
		i, found := indices[key]
		if !found {
			i = len(l.Trace.Tasks)
			indices[key] = i
			l.Trace.Tasks = append(l.Trace.Tasks, task(fmt.Sprint(i+1), r.Process, r.Tag))
		}
		row := &l.Trace.Tasks[i]
		for _, a := range files {
			if a.Role == r.Role && a.Scope == r.Scope {
				row.Sources = append(row.Sources, a.ID)
			}
		}
	}
	for i := range l.Trace.Tasks {
		row := &l.Trace.Tasks[i]
		slices.Sort(row.Sources)
		row.Source = l.TaskSource(*row)
	}
	write := func(name string, v any) File {
		b, err := json.Marshal(v)
		if err != nil {
			t.Fatal(err)
		}
		data := string(b)
		file, err := digest(strings.NewReader(data))
		if err != nil {
			t.Fatal(err)
		}
		if err = root.Write("sealed/"+name, strings.NewReader(data), true); err != nil {
			t.Fatal(err)
		}
		return file
	}
	h.Documents = map[string]File{
		"samples.json":         write("samples.json", json.RawMessage(rows)),
		"result-contract.json": write("result-contract.json", json.RawMessage(raw)),
		"qc.json":              write("qc.json", map[string]any{"kind": "QC", "schema_version": "1.0", "metrics": live.Metrics}),
		"artifacts.json":       write("artifacts.json", map[string]any{"artifacts": files, "matrix_membership": live.Membership}),
	}
	maps.Copy(m.Files, h.Documents)
	l.Dictionary = h.Documents["result-contract.json"].SHA256
	var err error
	l.Evidence, err = live.Bind(l.Run, l.Attempt, l.Receipt(), l.Pack, p, files)
	if err != nil {
		t.Fatal(err)
	}
	check := func(want bool) {
		h.Handoffs, _ = json.Marshal(live.Handoffs)
		m.Files["bundle.json"] = write("bundle.json", h)
		l.Delivery = l.DeliveryDigest(m.Files["bundle.json"].SHA256, m.Tracks)
		m.Files["lock.json"] = write("lock.json", l)
		pin := write("manifest.json", m)
		got := (Verifier{ExpectedManifest: pin.SHA256}).inventory(root, "sealed", h.Run, h.Generation, nil)
		if got.OK != want {
			t.Fatal("handoff verification", want, got.Issues)
		}
	}
	check(true)
	original := live.Handoffs[0].Members
	live.Handoffs[0].Members = original[1:]
	check(false)
	live.Handoffs[0].Members = original
}
