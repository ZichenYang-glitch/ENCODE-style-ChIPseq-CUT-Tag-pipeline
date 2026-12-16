package pack

import (
	"bytes"
	"fmt"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

func fixtureText(t *testing.T, dir, name string) string {
	t.Helper()
	b, e := os.ReadFile(filepath.Join(dir, name))
	if e != nil {
		t.Fatal(e)
	}
	return string(b)
}

func TestParameterOwnership(t *testing.T) {
	dir, r := fixture(t)
	decl := fixtureText(t, dir, "workflow.yaml")
	put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, "sections: []", "sections: [{id: tool, title: Tool, expose: [settings]}]", 1)))
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","properties":{"unit":{"type":"string"},"settings":{"type":"string"},"unused":{"mustBePresent":true}}}`))
	if _, err := Compile(r); err == nil {
		t.Fatal("unknown native assertion accepted")
	}
	for name, shape := range map[string]string{
		"nested":          `{"type":"object","properties":{"extra_args":{"type":"string"}}}`,
		"array":           `{"type":"array","items":{"type":"object","properties":{"Extra-Star_ARGS":{"type":"string"}}}}`,
		"local-reference": `{"$ref":"#/$defs/unsafe"}`,
		"file-reference":  `{"$ref":"nested.json#/$defs/unsafe"}`,
		"const":           `{"const":{"work_dir":"x"}}`,
		"enum":            `{"enum":[[{"-C":"x"}]]}`,
		"case-collision":  `{"type":"object","properties":{"foo_bar":{"type":"string"},"Foo-Bar":{"type":"string"}}}`,
		"nested-file":     `{"type":"array","items":{"type":"string","format":"file-path"}}`,
		"unbound-file":    `{"type":"string","format":"file-path","exists":true}`,
		"hidden":          `{"type":"boolean","hidden":"true"}`,
		"unknown":         `{"type":"string","mustExist":true}`,
		"unknown-format":  `{"type":"string","format":"custom-file"}`,
		"open":            `{"type":"object","additionalProperties":true}`,
	} {
		t.Run(name, func(t *testing.T) {
			def := `"$defs":{"unsafe":{"type":"object","properties":{"PrOfIlE":{"type":"string"}}}}`
			put(t, dir, "upstream/nested.json", []byte(`{"$schema":"`+draft+`",`+def+`}`))
			put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`",`+def+`,"properties":{"unit":{"type":"string"},"settings":`+shape+`}}`))
			if _, err := Compile(r); err == nil {
				t.Fatal("uncontrolled property accepted")
			}
		})
	}
	put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, "unit: fragments", "unit: {extra_args: x}", 1)))
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","properties":{"unit":{"type":"object","properties":{"extra_args":{"type":"string"}}}}}`))
	if _, err := Compile(r); err == nil {
		t.Fatal("locked parameter bypass")
	}
}

func TestUnboundOutputContract(t *testing.T) {
	dir, root := fixture(t)
	before, e := Compile(root)
	if e != nil {
		t.Fatal(e)
	}
	decl := strings.Replace(fixtureText(t, dir, "workflow.yaml"), "driver: custom", "driver: custom\n  output_mode: files", 1)
	put(t, dir, "workflow.yaml", []byte(decl))
	after, e := Compile(root)
	if e != nil || !bytes.Equal(before.Projection(), after.Projection()) || bytes.Equal(before.ResultContract(), after.ResultContract()) {
		t.Fatal("legacy input and result versions must remain independent", e)
	}
}

func TestOptionalIdentity(t *testing.T) {
	for _, tc := range []struct{ key, value string }{
		{"experiment_id", "E1"}, {"library_id", "Lib1"}, {"lane_id", "1"}, {"role", "treatment"}, {"layout", "SE"},
	} {
		t.Run(tc.key, func(t *testing.T) {
			dir, r := fixture(t)
			decl := strings.NewReplacer(
				"driver: custom", "driver: custom\n  output_mode: files",
				"format: tsv", "format: csv",
				"expose_columns: [sample, fragments]", "expose_columns: [sample, label, fragments]\n    column_map: {sample_id: sample, "+tc.key+": label}",
			).Replace(fixtureText(t, dir, "workflow.yaml"))
			put(t, dir, "workflow.yaml", []byte(decl))
			schema := `{"$schema":"` + draft + `","type":"object","additionalProperties":false,"required":["sample","fragments"],
		"properties":{"sample":{"type":"string"},"label":{"type":"string","minLength":1,"pattern":"^(` + tc.value + `)$"},"fragments":{"type":"integer"}}}`
			put(t, dir, "upstream/sample.json", []byte(schema))
			a, e := Compile(r)
			if e != nil {
				t.Fatal(e)
			}
			cells := map[string]string{"sample_id": "S", "fragments": "1"}
			blank, e := a.WorkbenchInputs(object{}, object{}, []WorkbenchRow{{ID: "r", Cells: cells}})
			if e != nil {
				t.Fatal(e)
			}
			absent := object{"config": object{}, "options": object{}, "samples": []any{object{"sample_id": "S", "fragments": 1}}}
			var digest string
			for _, inputs := range []object{absent, blank} {
				c, e := a.Admit(InputSources{}, inputs, nil)
				if e != nil || string(c.Sheet) != "sample,label,fragments\ns000001,,1\n" || c.Digest == "" || digest != "" && c.Digest != digest || !EqualJSON(c.Inputs, absent) {
					t.Fatalf("admission: %+v %v", c, e)
				}
				digest = c.Digest
				b, e := a.SampleSheet(inputs)
				if e != nil || !bytes.Equal(b, c.Sheet) {
					t.Fatalf("sheet %q: %v", b, e)
				}
				doc, e := a.SampleDocument(inputs)
				if e != nil || string(doc) != `{"owners":[{"execution_token":"s000001","experiment_id":null,"reference_id":null,"sample_id":"S"}],"samples":["S"]}` {
					t.Fatalf("owners %s: %v", doc, e)
				}
			}
			row := asObject(asArray(blank["samples"])[0])
			if row[tc.key] != "" || !a.SameInputs(blank, absent) {
				t.Fatal("editing cell lost or mismatched", blank)
			}
			row[tc.key] = tc.value
			if c, e := a.Admit(InputSources{}, blank, nil); e != nil || c.Digest == digest || a.SameInputs(blank, absent) || string(c.Sheet) != "sample,label,fragments\ns000001,"+tc.value+",1\n" {
				t.Fatal("nonempty identity ignored", c, e)
			}
			row[tc.key] = "other"
			if _, e := a.Admit(InputSources{}, blank, nil); e == nil {
				t.Fatal("native pattern bypassed")
			}
		})
	}
}

func TestMappedIdentity(t *testing.T) {
	dir, r := fixture(t)
	decl := strings.NewReplacer(
		"driver: custom", "driver: custom\n  output_mode: files",
		"expose_columns: [sample, fragments]", `expose_columns: [sample, experiment, control_sample, fragments]
    column_map: {sample_id: sample, experiment_id: experiment, control_sample_id: control_sample, role: null}
    internal_columns: [role, library_id, lane_id]`).Replace(fixtureText(t, dir, "workflow.yaml"))
	schema := `{"$schema":"` + draft + `","type":"array","maxItems":3,"items":{"type":"object","additionalProperties":false,"required":["sample","experiment","fragments"],"properties":{
        "sample":{"type":"string","pattern":"^s[0-9]{6}$"},
        "experiment":{"type":"string"},"control_sample":{"type":"string","pattern":"^s[0-9]{6}$"},
        "fragments":{"type":"integer","minimum":1},
        "control_bam":{"type":"string"},"bowtie2_index":{"type":"string"}
    }}}`
	put(t, dir, "workflow.yaml", []byte(decl))
	put(t, dir, "upstream/sample.json", []byte(schema))
	a, e := Compile(r)
	if e != nil {
		t.Fatal(e)
	}
	treatment := object{"sample_id": "A B", "experiment_id": "E1", "library_id": "L1", "lane_id": "1", "control_sample_id": "A B ", "role": "treatment", "fragments": 10}
	lane := maps.Clone(treatment)
	lane["lane_id"] = "2"
	control := object{"sample_id": "A B ", "experiment_id": "E1", "library_id": "L2", "lane_id": "1", "control_sample_id": "", "role": "control", "fragments": 5}
	inputs := object{"config": object{}, "options": object{}, "samples": []any{treatment, lane, control}}
	expected := "sample\texperiment\tcontrol_sample\tfragments\ns000001\tE1\ts000002\t10\ns000001\tE1\ts000002\t10\ns000002\tE1\t\t5\n"
	for range 2 {
		b, e := a.SampleSheet(inputs)
		if e != nil || string(b) != expected {
			t.Fatalf("%s: %v", b, e)
		}
		doc, e := a.SampleDocument(inputs)
		if e != nil || string(doc) != `{"owners":[{"execution_token":"s000001","experiment_id":"E1","reference_id":null,"sample_id":"A B"},{"execution_token":"s000002","experiment_id":"E1","reference_id":null,"sample_id":"A B "}],"samples":["A B","A B","A B "]}` {
			t.Fatalf("%s: %v", doc, e)
		}
	}
	for _, bad := range []object{{"experiment_id": "E2"}, {"lane_id": "1"}, {"role": "control"}, {"control_sample_id": "A B"}, {"control_sample_id": "other"}, {"control_sample": "A B "}, {"fragments": 0}} {
		l := maps.Clone(lane)
		maps.Copy(l, bad)
		inputs["samples"] = []any{treatment, l, control}
		if _, e := a.SampleSheet(inputs); e == nil {
			t.Fatal("accepted", bad)
		}
	}
	// A control link requires an explicit shared experiment even when
	// the native column is optional for unrelated rows.
	empty := maps.Clone(treatment)
	empty["experiment_id"] = ""
	delete(empty, "control_sample_id")
	inputs["samples"] = []any{empty}
	if _, e := a.SampleSheet(inputs); e == nil {
		t.Fatal("required experiment empty")
	}
	optional := strings.Replace(schema, `["sample","experiment","fragments"]`, `["sample","fragments"]`, 1)
	put(t, dir, "upstream/sample.json", []byte(optional))
	opt, e := Compile(r)
	if e != nil {
		t.Fatal(e)
	}
	empty["control_sample_id"] = treatment["control_sample_id"]
	noExperiment := maps.Clone(control)
	noExperiment["experiment_id"] = ""
	for _, pair := range [][]any{{empty, noExperiment}, {empty, control}, {treatment, noExperiment}} {
		inputs["samples"] = pair
		if _, e := opt.SampleSheet(inputs); e == nil {
			t.Fatal("control without shared experiment accepted", pair)
		}
	}
	delete(empty, "control_sample_id")
	second := maps.Clone(empty)
	second["lane_id"] = "2"
	delete(second, "experiment_id")
	second["control_sample_id"] = ""
	for _, order := range [][]any{{empty, second}, {second, empty}} {
		inputs["samples"] = order
		if _, e := opt.SampleSheet(inputs); e != nil {
			t.Fatal("blank and absent lane metadata differ", e)
		}
	}
	second["experiment_id"] = "E1"
	if _, e := opt.SampleSheet(inputs); e == nil {
		t.Fatal("cross-lane experiment change ignored")
	}
	put(t, dir, "upstream/sample.json", []byte(schema))
	more := maps.Clone(lane)
	more["lane_id"] = "3"
	inputs["samples"] = []any{treatment, lane, control, more}
	if _, e := a.SampleSheet(inputs); e == nil {
		t.Fatal("native maxItems ignored")
	}
	for _, edit := range [][2]string{
		{"sample_id: sample", "sample_id: missing"},
		{"role: null", "alias: null"},
		{"role: null", "other: sample"},
		{"role: null", "role: null, arbitrary: fragments"},
		{"role: null", "role: fragments"},
		{"control_sample_id: control_sample", "control_sample_id: experiment"},
		{"internal_columns: [role", "internal_columns: [role, sample_id"},
		{"internal_columns: [role", "internal_columns: [role, unknown"},
		{"role: null", "control_bam: fragments"},
		{"fragments]", "fragments, control_bam]"},
		{"fragments]", "fragments, bowtie2_index]"},
		{"path_columns: []", "path_columns: [experiment]"},
		{"control_sample_id: control_sample, ", ""},
	} {
		put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, edit[0], edit[1], 1)))
		if _, e := Compile(r); e == nil {
			t.Fatal("accepted", edit)
		}
	}
	put(t, dir, "workflow.yaml", []byte(decl))
	for _, key := range []string{`"unknown":1,`, `"exists":true,`, `"format":"file-path",`} {
		put(t, dir, "upstream/sample.json", []byte(strings.Replace(schema, `"sample":{`, `"sample":{`+key, 1)))
		if _, e := Compile(r); e == nil {
			t.Fatal("accepted", key)
		}
	}
}

func TestCompositeClosure(t *testing.T) {
	for _, suffix := range []string{"bt2", "bt2l"} {
		t.Run(suffix, func(t *testing.T) {
			dir, r := fixture(t)
			decl := strings.Replace(fixtureText(t, dir, "workflow.yaml"), "reference: null", "reference: {contract: ref, bind_params: {dir: index, prefix: prefix, seq: sequence}}", 1)
			put(t, dir, "workflow.yaml", []byte(decl))
			put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","properties":{
                "unit":{"type":"string"},"index":{"type":"string","format":"directory-path","exists":true},
                "prefix":{"type":"string","format":"path","exists":true},
                "sequence":{"type":"string","format":"file-path","mimetype":"text/plain"}}}`))
			a, e := Compile(r)
			if e != nil {
				t.Fatal(e)
			}
			ref := Reference{Name: "synthetic", Contract: "ref", Version: "v1", Assembly: "assembly", Slots: map[string]ReferenceSlot{"dir": {"directory", "data"}, "prefix": {"prefix", "idx"}, "seq": {"file", "seq"}}}
			if e = os.MkdirAll(filepath.Join(dir, "data", "sub"), 0700); e != nil {
				t.Fatal(e)
			}
			add := func(slot, path string) {
				b := []byte("test")
				put(t, dir, path, b)
				ref.Members = append(ref.Members, ReferenceMember{Slot: slot, Path: path, Size: 4, SHA: Digest(b)})
			}
			add("dir", "data/item")
			add("dir", "data/sub/item")
			for _, k := range []string{"1", "2", "3", "4", "rev.1", "rev.2"} {
				add("prefix", fmt.Sprintf("idx.%s.%s", k, suffix))
			}
			add("seq", "seq")
			seal := func(v *Reference) {
				b, e := canonical(v.Members)
				if e != nil {
					t.Fatal(e)
				}
				v.ClosureSHA256 = Digest(b)
			}
			seal(&ref)
			slots, e := a.BindReference(r, &ref)
			if e != nil || !maps.Equal(slots, map[string]string{"dir": "data", "prefix": "idx", "seq": "seq"}) {
				t.Fatal(slots, e)
			}
			// Only the primary file supplies the slot's text value. Explicit
			// companions are ordinary bytes, even when sorted before it.
			with := ref
			put(t, dir, "extra", []byte{0})
			with.Members = slices.Insert(slices.Clone(ref.Members), 8, ReferenceMember{
				Slot: "seq", Path: "extra", Size: 1, SHA: Digest([]byte{0}), Companion: true,
			})
			seal(&with)
			if got, err := a.BindReference(r, &with); err != nil || !maps.Equal(got, slots) {
				t.Fatal("companion changed primary slots", got, err)
			}
			for name, change := range map[string]func(*Reference){
				"implicit":   func(v *Reference) { v.Slots = nil },
				"unmarked":   func(v *Reference) { v.Members[8].Companion = false },
				"no-primary": func(v *Reference) { v.Members[9].Companion = true },
				"metadata":   func(v *Reference) { v.Members[8].Metadata = map[string]string{"x": "y"} },
				"directory":  func(v *Reference) { v.Members[0].Companion = true },
				"prefix":     func(v *Reference) { v.Members[2].Companion = true },
			} {
				bad := with
				bad.Members = slices.Clone(with.Members)
				change(&bad)
				seal(&bad)
				if _, err := a.BindReference(r, &bad); err == nil {
					t.Fatal("invalid companion", name)
				}
			}
			for name, edit := range map[string]func(*Reference){
				"missing-prefix": func(v *Reference) { v.Members = slices.Delete(v.Members, 4, 5) },
				"missing-dir":    func(v *Reference) { v.Members = v.Members[1:] },
				"reordered":      func(v *Reference) { v.Members[0], v.Members[1] = v.Members[1], v.Members[0] },
				"aliased": func(v *Reference) {
					v.Members[8].Path = "data/item"
					v.Slots["seq"] = ReferenceSlot{"file", "data/item"}
				},
				"wrong-root":       func(v *Reference) { v.Slots["dir"] = ReferenceSlot{"directory", "data/sub"} },
				"wrong-type":       func(v *Reference) { v.Slots["dir"] = ReferenceSlot{"file", "data/item"} },
				"different-prefix": func(v *Reference) { v.Members[3].Path = "idx2.2." + suffix },
				"version":          func(v *Reference) { v.Version = "" },
			} {
				v := ref
				v.Members = slices.Clone(v.Members)
				v.Slots = maps.Clone(v.Slots)
				edit(&v)
				seal(&v)
				if _, e = a.BindReference(r, &v); e == nil {
					t.Fatal("accepted", name)
				}
			}
			reject := func() {
				t.Helper()
				if _, e := a.BindReference(r, &ref); e == nil {
					t.Fatal("invalid closure accepted")
				}
			}
			put(t, dir, "data/extra", []byte("x"))
			reject()
			if e := os.Remove(filepath.Join(dir, "data/extra")); e != nil {
				t.Fatal(e)
			}
			if e := os.Symlink("item", filepath.Join(dir, "data/link")); e != nil {
				t.Fatal(e)
			}
			reject()
			if e := os.Remove(filepath.Join(dir, "data/link")); e != nil {
				t.Fatal(e)
			}
			other := "idx.1.bt2l"
			if suffix == "bt2l" {
				other = "idx.1.bt2"
			}
			put(t, dir, other, []byte("test"))
			reject()
			if e := os.Remove(filepath.Join(dir, other)); e != nil {
				t.Fatal(e)
			}
			put(t, dir, "seq", []byte("TEST"))
			reject()
			binary := bytes.Repeat([]byte{0}, 4)
			put(t, dir, "seq", binary)
			ref.Members[8].SHA = Digest(binary)
			seal(&ref)
			reject()
		})
	}
}
