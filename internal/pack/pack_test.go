package pack

import (
	"bytes"
	"encoding/json"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"io/fs"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func fixture(t *testing.T) (string, *safefs.Root) {
	t.Helper()
	dir := t.TempDir()
	if err := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); err != nil {
		t.Fatal(err)
	}
	r, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	t.Cleanup(func() { _ = r.Close() })
	return dir, r
}
func put(t *testing.T, dir, name string, b []byte) {
	t.Helper()
	if e := os.WriteFile(filepath.Join(dir, name), b, 0600); e != nil {
		t.Fatal(e)
	}
}
func TestCompileAndAdmission(t *testing.T) {
	dir, r := fixture(t)
	a, e := Compile(r)
	if e != nil {
		t.Fatal(e)
	}
	lock := a.Lock()
	a.Lock()[0] = 0
	if !bytes.Equal(lock, a.Lock()) {
		t.Fatal("mutable lock")
	}
	if _, e = Load(r, Digest(lock)); e != nil {
		t.Fatal(e)
	}
	raw, _ := fs.ReadFile(os.DirFS(dir), "workflow.yaml")
	for _, change := range []struct{ from, to string }{{"schema:\n", "schema:\n  unknown: null\n"}, {"name: Sample fragment count", "name: x\nname: y"}, {"name: Sample fragment count", "name: &ref y"}, {"name: Sample fragment count", "name: !other y"}, {"interpreter: python", "interpreter: sh"}, {"upstream/count.py", "../entry"}, {"unit: fragments", "executor: batch"}} {
		put(t, dir, "workflow.yaml", bytes.ReplaceAll(raw, []byte(change.from), []byte(change.to)))
		if _, e = Compile(r); e == nil {
			t.Fatalf("compiled %s", change.to)
		}
	}
	standard := strings.Split(string(raw), "hooks:\n")[0]
	standard = strings.Replace(standard, "qualification_tier: qualified", "qualification_tier: standard", 1)
	put(t, dir, "workflow.yaml", []byte(standard))
	if _, e = Compile(r); e != nil {
		t.Fatal(e)
	}
	if _, e = Load(r, Digest(lock)); e == nil {
		t.Fatal("accepted lock drift")
	}
	params := `{"$id":"https://example.test/native","$schema":"http://json-schema.org/draft-07/schema#","definitions":{"group":{"type":"object","properties":{"unit":{"const":"fragments","type":"string"}},"required":["unit"]}},"allOf":[{"$ref":"#/definitions/group"}]}`
	put(t, dir, "upstream/params.json", []byte(params))
	a7, e := Compile(r)
	if e != nil || !bytes.Equal(a7.Projection(), a.Projection()) {
		t.Fatal("native dialect projection", e)
	}
	for _, ref := range []string{"https://example.test/remote", "#/absent", "#"} {
		put(t, dir, "upstream/params.json", []byte(strings.Replace(params, "#/definitions/group", ref, 1)))
		if _, e = Compile(r); e == nil {
			t.Fatalf("compiled %s", ref)
		}
	}
}
func TestIntakeAdmission(t *testing.T) {
	dir, r := fixture(t)
	a, e := Compile(r)
	if e != nil {
		t.Fatal(e)
	}
	data := []byte("input\n")
	sha := Digest(data)
	put(t, dir, "reads", data)
	if e = os.Link(filepath.Join(dir, "reads"), filepath.Join(dir, "alias")); e != nil {
		t.Fatal(e)
	}
	ref := func(s string) *string { return &s }
	size := int64(len(data))
	b := Binding{ID: "b1", Kind: "local", Scope: "project", Root: ref("scan"), Path: ref("reads"), Size: &size, Checksum: Checksum{Status: "declared", Algorithm: "sha256", Digest: sha}, SHA: &sha}
	row := Row{ID: "row1", Sample: ref("S1"), Library: ref("L"), Lane: ref("1"), Layout: ref("SE"), R1: ref("b1"), Assay: ref("test"), Fields: object{}}
	d := IntakeDraftV1{Kind: "IntakeDraft", Version: "1.0", ID: "d1", Revision: 2, Pack: a.ID(), Source: object{"type": "manual", "snapshot_sha256": sha}, Bindings: []Binding{b}, Rows: []Row{row}, Issues: []DraftIssue{}}
	files := map[string]AdmittedFile{"b1": {r, "scan", "reads", sha, size}}
	check := func(rev int64, pass bool) {
		t.Helper()
		raw, e := json.Marshal(d)
		if e != nil {
			t.Fatal(e)
		}
		e = a.Confirm(raw, rev, files)
		if (e == nil) != pass {
			t.Fatalf("want %v, got %v", pass, e)
		}
	}
	check(2, true)
	d.Rows[0].Sample = ref("S 1 ")
	check(2, false)
	a.decl.Engine.OutputMode = "files"
	check(2, true)
	for _, bad := range []string{"   ", ".", "..", "A/B", "A\tB", strings.Repeat("a", 256)} {
		d.Rows[0].Sample = ref(bad)
		check(2, false)
	}
	a.decl.Engine.OutputMode = ""
	d.Rows[0] = row
	check(1, false)
	d.Rows[0].Layout = ref("PE")
	check(2, false)
	d.Rows[0] = row
	d.Rows[0].Control = ref("absent")
	check(2, false)
	d.Rows[0] = row
	b.ID = "b2"
	b.Path = ref("alias")
	row.ID = "row2"
	row.Lane = ref("2")
	row.R1 = ref("b2")
	d.Bindings = append(d.Bindings, b)
	d.Rows = append(d.Rows, row)
	files["b2"] = AdmittedFile{r, "scan", "alias", sha, size}
	check(2, false)
	d.Rows = d.Rows[:1]
	d.Bindings = d.Bindings[:1]
	put(t, dir, "reads", []byte("INPUT\n"))
	check(2, false)
	doc := map[string]FileDigest{}
	for _, n := range []string{"artifacts", "samples", "qc", "result-contract"} {
		doc[n+".json"] = FileDigest{1, sha}
	}
	h := BundleHandoff{Kind: "BundleHandoff", Version: "1.0", Run: "run1", Attempt: "a1", Generation: "g1", Pack: HandoffPack{a.ID(), a.Version(), "qualified", Digest(a.Projection()), Digest(a.Lock())}, Documents: doc, Handoffs: []Profile{{Profile: "summary", Status: "ready", Members: []string{"counts1"}}}}
	raw, e := json.Marshal(h)
	if e != nil {
		t.Fatal(e)
	}
	if _, e = ParseHandoff(raw, map[string]bool{"counts1": true}); e != nil {
		t.Fatal(e)
	}
	if _, e = ParseHandoff(raw, nil); e == nil {
		t.Fatal("unbound handoff member")
	}
}
func TestReferenceClosure(t *testing.T) {
	dir, r := fixture(t)
	raw, _ := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	put(t, dir, "workflow.yaml", bytes.Replace(raw, []byte("reference: null"), []byte("reference: {contract: ref-v1, bind_params: {index: assembly}}"), 1))
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"https://json-schema.org/draft/2020-12/schema","properties":{"assembly":{"type":"string"},"unit":{"type":"string"}}}`))
	a, e := Compile(r)
	if e != nil {
		t.Fatal(e)
	}
	put(t, dir, "index", []byte("v1"))
	m := ReferenceMember{Slot: "index", Path: "index", Size: 2, SHA: Digest([]byte("v1"))}
	b, e := canonical([]ReferenceMember{m})
	if e != nil {
		t.Fatal(e)
	}
	ref := Reference{Name: "build", Version: "1", Assembly: "test", Contract: "ref-v1", Members: []ReferenceMember{m}, ClosureSHA256: Digest(b)}
	if slots, e := a.BindReference(r, &ref); e != nil || slots["index"] != "index" {
		t.Fatal(slots, e)
	}
	put(t, dir, "index", []byte("v2"))
	if _, e = a.BindReference(r, &ref); e == nil {
		t.Fatal("equal-size replacement admitted")
	}
}

func TestProjectionClosesContainers(t *testing.T) {
	dir, root := fixture(t)
	decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	put(t, dir, "workflow.yaml", bytes.Replace(decl, []byte("sections: []"), []byte("sections: [{id: settings, title: Settings, expose: [field]}]"), 1))
	for _, tc := range []struct {
		shape  string
		closed bool
	}{
		{`{}`, false}, {`{"description":"value"}`, false},
		{`{"type":"array"}`, false}, {`{"type":"array","items":{}}`, false},
		{`{"type":"object","properties":{"label":{}}}`, false},
		{`{"type":["object","null"],"properties":{"label":{"type":"string"}}}`, true},
		{`{"type":"array","items":{"type":"object","properties":{"label":{"type":"string"}}}}`, true},
	} {
		params := `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"field":` + tc.shape + `,"unit":{"type":"string"}}}`
		put(t, dir, "upstream/params.json", []byte(params))
		a, err := Compile(root)
		if (err == nil) != tc.closed {
			t.Fatalf("%s: %v", tc.shape, err)
		}
		if err != nil {
			continue
		}
		for _, key := range []string{"label", "extra"} {
			var field any = object{key: "ok"}
			if strings.Contains(tc.shape, `"items"`) {
				field = []any{field}
			}
			inputs := object{"config": object{"field": field}, "samples": []any{object{"sample": "S", "fragments": 1}}, "options": object{}}
			if err := a.ValidateInputs(inputs); (err == nil) != (key == "label") {
				t.Fatal(tc.shape, key, err)
			}
		}
	}
}

func TestUnselectedNativeFields(t *testing.T) {
	for _, tc := range []struct {
		name, schema, selection, exposed string
	}{
		{"parameter", "upstream/params.json", "sections: []", "sections: [{id: notes, title: Notes, expose: [upstream_note]}]"},
		{"sample column", "upstream/sample.json", "expose_columns: [sample, fragments]", "expose_columns: [sample, fragments, upstream_note]"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir, root := fixture(t)
			native, err := os.ReadFile(filepath.Join(dir, tc.schema))
			if err != nil {
				t.Fatal(err)
			}
			setNote := func(shape string) {
				put(t, dir, tc.schema, bytes.Replace(native, []byte(`"properties": {`), []byte(`"properties": {"upstream_note":`+shape+","), 1))
			}
			setNote(`{"description":"Optional upstream note"}`)
			a, err := Compile(root)
			if err != nil {
				t.Fatal(err)
			}
			if bytes.Contains(a.Projection(), []byte("upstream_note")) {
				t.Fatal("unselected field in workbench schema")
			}

			setNote(`{"type":"invalid-native-type"}`)
			if _, err := Compile(root); err == nil {
				t.Fatal("invalid native schema accepted")
			}
			setNote(`{"description":"Optional upstream note"}`)
			decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
			if err != nil {
				t.Fatal(err)
			}
			put(t, dir, "workflow.yaml", bytes.Replace(decl, []byte(tc.selection), []byte(tc.exposed), 1))
			if _, err := Compile(root); err == nil {
				t.Fatal("untyped selected field accepted")
			}
		})
	}
}

func TestPlanParameterNumbers(t *testing.T) {
	dir, root := fixture(t)
	decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	put(t, dir, "workflow.yaml", bytes.Replace(decl, []byte("sections: []"), []byte("sections: [{id: settings, title: Settings, expose: [threshold, levels]}]"), 1))
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"unit":{"type":"string"},"threshold":{"type":"number"},"levels":{"type":"array","items":{"type":"number"}}}}`))
	a, err := Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	layout := PlanFiles{Parameters: "plan/params.json"}
	for _, tc := range []struct {
		admitted, planned, level string
		accept                   bool
	}{
		{"1.00", "1.0", "10e-1", true},
		{"-0e20", "0.000", "0", true},
		{"-123.450", "-12345e-2", "-1.2345e2", true},
		{"1E+12345678901234567890", "0.1e12345678901234567891", "10e12345678901234567889", true},
		{"9007199254740993", "9007199254740993.0", "9007199254740993e0", true},
		{"9007199254740993", "9007199254740992", "9007199254740993", false},
		{"1.00", "1.00", "1.00000000000000001", false},
		{"1.00", `"1.00"`, "1.00", false},
	} {
		inputs, err := JSON([]byte(`{"config":{"threshold":` + tc.admitted + `,"levels":[` + tc.admitted + `]},"samples":[{"sample":"S","fragments":2}],"options":{}}`))
		if err != nil {
			t.Fatal(err)
		}
		file := []byte(`{"unit":"fragments","threshold":` + tc.planned + `,"levels":[` + tc.level + `]}`)
		err = a.CheckPlanFiles(layout, inputs, nil, nil, map[string][]byte{layout.Parameters: file})
		if (err == nil) != tc.accept {
			t.Errorf("input %s, file %s: %v", tc.admitted, file, err)
		}
	}
}

func TestEqualJSONNativeNumbers(t *testing.T) {
	for _, tc := range []struct {
		native any
		wire   json.Number
		equal  bool
	}{
		{int(1), "1.00", true},
		{float32(2.5), "25e-1", true},
		{uint64(9007199254740993), "9007199254740993.0", true},
		{uint64(9007199254740993), "9007199254740992.0", false},
		{"2.5", "2.5", false},
	} {
		if EqualJSON(tc.native, tc.wire) != tc.equal || EqualJSON(tc.wire, tc.native) != tc.equal {
			t.Errorf("%T(%v) vs %s: want equal=%v", tc.native, tc.native, tc.wire, tc.equal)
		}
	}
}

func TestNamedOutputAdmission(t *testing.T) {
	dir, root := fixture(t)
	b, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	decl := strings.Replace(string(b), "driver: custom", "driver: custom\n  output_mode: files", 1)
	put(t, dir, "workflow.yaml", []byte(decl))
	a, err := Compile(root)
	if err != nil || !a.FileOutputs() {
		t.Fatal(err)
	}
	tokens, owners := a.tokens([]any{
		object{"sample": "A B "}, object{"sample": "A B"}, object{"sample": "A B "},
	})
	if len(owners) != 2 || tokens["A B "] != "s000001" || tokens["A B"] != "s000002" {
		t.Fatal(tokens, owners)
	}
	for _, edit := range [][2]string{
		{"driver: custom", "driver: nextflow"},
		{"glob: counts.tsv", "glob: '*.tsv'"},
		{"glob: counts.tsv", "glob: 'stats/{sample}.tsv'"},
		{"cardinality: one", "cardinality: optional"},
		{"scope: run", "scope: run, owner_evidence_role: counts"},
	} {
		put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, edit[0], edit[1], 1)))
		if _, err := Compile(root); err == nil {
			t.Fatal("accepted", edit)
		}
	}
}

func TestSnakemakeNamedAdmission(t *testing.T) {
	dir, root := fixture(t)
	legacy := strings.Replace(fixtureText(t, dir, "workflow.yaml"), "driver: custom", "driver: snakemake", 1)
	files := strings.Replace(legacy, "driver: snakemake", "driver: snakemake\n  output_mode: files", 1)
	for _, decl := range []string{legacy, strings.Replace(legacy, "resume_capability: none", "resume_capability: snakemake", 1), files} {
		put(t, dir, "workflow.yaml", []byte(decl))
		a, err := Compile(root)
		if err != nil || a.FileOutputs() != (decl == files) {
			t.Fatal("unexpected output mode", err)
		}
		if err := a.CheckPlanLayout(PlanFiles{SampleSheet: "plan/rows.tsv"}, nil); (err != nil) != a.FileOutputs() {
			t.Fatal("named launch needs --configfile", err)
		}
	}
	for _, change := range [][2]string{
		{"resume_capability: none", "resume_capability: snakemake"},
		{"resume_capability: none", "resume_capability: nextflow"},
		{"role: counts, glob", "role: counts, process: JOIN, glob"},
		{"role: counts, glob", "role: counts, artifact_role: primary_result, glob"},
		{"output_mode: files", "output_mode: files\n  processes: {JOIN: output}"},
	} {
		put(t, dir, "workflow.yaml", []byte(strings.Replace(files, change[0], change[1], 1)))
		if _, err := Compile(root); err == nil {
			t.Fatal("admitted", change[1])
		}
	}
}
