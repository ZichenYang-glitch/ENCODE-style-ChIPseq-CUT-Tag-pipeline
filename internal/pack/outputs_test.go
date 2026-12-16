package pack

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestOutputPathDisjoint(t *testing.T) {
	const quant = "{sample}/quant.sf"
	for _, tc := range []struct {
		a, b string
		want bool
	}{
		{quant, "salmon.merged.tx2gene.tsv", true},
		{quant, "xalmon.merged.tx2gene.tsv", true},
		{quant, "s000000", true},
		{quant, "s000001", false},
		{quant, "s000001/quant.sf", false},
		{quant, "s002000", false},
		{quant, "s002000/quant.sf/child", false},
		{quant, "s002001", true},
		{quant, "s00001", true},
		{quant, "s0000001", true},
		{quant, "s000001.x", true},
		{quant, "s00000x", true},
		{quant, "s+00001", true},
		{quant, "s000001/other.sf", true},
		{quant, "{sample}.Log.final.out", true},
		{quant, "{sample}.txt", true},
		{quant, quant, false},
		{quant, "{sample}", false},
		{quant, "{sample}*", false},
		{quant, "{sample}/quant.sf/child", false},
		{"pre-{sample}.txt", "pre-{sample}.txt/more", false},
		{"{sample}.txt", "{sample}*.txt", false},
		{"{sample}.txt", "{experiment}", false},
		{"{sample}s000002", "s000001{sample}", false}, // different samples can collide
		{"{sample}{sample}", "{sample}s000001", false},
		{"{sample}{sample}", "{sample}s000001x", true},
		{quant, "s*/quant.sf", false},
		{quant, "{experiment}/quant.sf", false},
		{quant, "{sample}/*.txt", true},
		{quant, "*{sample}*/quant.sf", false},
		{"{sample}*.txt", "s000001-a.txt", false},
		{"{sample}*.txt", "s002001-a.txt", true},
		{"*{sample}.txt", "pre-s000001.txt", false},
		{"*{sample}.txt", "pre-salmon.txt", false}, // variable prefix, no proof
		{"pre-{sample}.txt", "pre-s001999.txt", false},
		{"pre-{sample}.txt", "pre-s000001.x.txt", true},
		{"{sample}-{sample}", "s000003-s000003", false},
		{"{sample}-{sample}", "s000003-s000004", true},
		{"{sample}/s000002", "s000001/{sample}", false},
	} {
		a, b := ArtifactRule{Glob: "out/" + tc.a}, ArtifactRule{Glob: "out/" + tc.b}
		if ab, ba := disjoint(a, b), disjoint(b, a); ab != tc.want || ba != tc.want {
			t.Errorf("disjoint(%q, %q) = %v, reverse = %v, want %v", a.Glob, b.Glob, ab, ba, tc.want)
		}
	}
}

func TestRunOutputPaths(t *testing.T) {
	dir, root := fixture(t)
	const inventory = "\n  processes: {'A:STEP': output, 'B:STEP': output}"
	decl := strings.NewReplacer(
		"driver: custom", "driver: nextflow\n  output_mode: files"+inventory,
		"resume_capability: none", "resume_capability: nextflow",
		"[counts.tsv]", "[A/counts.tsv, B/counts.tsv]",
		"role: counts, glob: counts.tsv", "role: counts, process: 'A:STEP', run_tag: shared, task_path: counts.tsv, glob: A/counts.tsv",
		"\nqc:", "\n    - {role: second, process: 'B:STEP', run_tag: shared, task_path: counts.tsv, glob: B/counts.tsv, scope: run, cardinality: one, format_profile: counts-v1}\nqc:",
	).Replace(fixtureText(t, dir, "workflow.yaml"))
	put(t, dir, "workflow.yaml", []byte(decl))
	a, err := Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	raw := string(a.ResultContract())
	if !strings.Contains(raw, `"schema_version":"1.8"`) || strings.Count(raw, `"task_path":"counts.tsv"`) != 2 ||
		strings.Count(raw, `"run_tag":"shared"`) != 2 || !a.Matches("counts", "A/counts.tsv", "") || a.Matches("counts", "counts.tsv", "") {
		t.Fatal(raw)
	}
	put(t, dir, "workflow.yaml", []byte(strings.ReplaceAll(decl, "run_tag: shared", "run_tag: "+strings.Repeat("x", 127))))
	if _, err := Compile(root); err != nil {
		t.Fatal(err)
	}
	for name, edit := range map[string][2]string{
		"missing-inventory":  {inventory, ""},
		"auxiliary":          {"'B:STEP': output", "'B:STEP': auxiliary"},
		"destination":        {"glob: B/counts.tsv", "glob: A/counts.tsv"},
		"destination-parent": {"glob: B/counts.tsv", "glob: A"},
		"tag-token":          {"run_tag: shared", "run_tag: '{sample}'"},
		"tag-directory":      {"run_tag: shared", "run_tag: " + strings.Repeat("x", 128)},
		"empty-tag":          {"run_tag: shared", "run_tag: ''"},
		"empty-source":       {"task_path: counts.tsv", "task_path: ''"},
		"hidden":             {"task_path: counts.tsv", "task_path: sub/.private"},
		"escape":             {"task_path: counts.tsv", "task_path: ../counts.tsv"},
		"source-glob":        {"task_path: counts.tsv", "task_path: '*.tsv'"},
		"destination-glob":   {"glob: B/counts.tsv", "glob: 'B/*.tsv'"},
		"many":               {"glob: B/counts.tsv, scope: run, cardinality: one", "glob: B/counts.tsv, scope: run, cardinality: many"},
		"sample":             {"task_path: counts.tsv, glob: B/counts.tsv, scope: run", "glob: 'B/{sample}.tsv', scope: sample"},
	} {
		t.Run(name, func(t *testing.T) {
			put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, edit[0], edit[1], 1)))
			if _, err := Compile(root); err == nil {
				t.Fatal("invalid run output admitted")
			}
		})
	}
	// Keep the inventory valid so only the two claims on one file conflict.
	one := strings.NewReplacer(", 'B:STEP': output", "", "process: 'B:STEP'", "process: 'A:STEP'").Replace(decl)
	put(t, dir, "workflow.yaml", []byte(one))
	if _, err := Compile(root); err == nil || !strings.Contains(err.Error(), "overlapping output rules") {
		t.Fatal("claimed the same task file twice", err)
	}
	put(t, dir, "workflow.yaml", []byte(strings.Replace(one, "run_tag: shared", "run_tag: separate", 1)))
	if _, err := Compile(root); err != nil {
		t.Fatal(err)
	}
}

func TestOutputConditions(t *testing.T) {
	dir, root := fixture(t)
	raw, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	head, _, _ := strings.Cut(string(raw), "hooks:")
	head = strings.NewReplacer("qualification_tier: qualified", "qualification_tier: standard", "driver: custom", "driver: custom\n  output_mode: files", "sections: []", "sections: [{id: settings, title: Settings, expose: [mode, enabled], defaults: {enabled: true}}]").Replace(head)
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","type":"object","properties":{"mode":{"type":"integer","maximum":2},"enabled":{"type":"boolean"},"unit":{"type":"string"}}}`))
	decl := strings.Replace(head, "\nqc:", `
    - {role: on_v1, glob: chosen.tsv, scope: run, cardinality: optional, format_profile: counts-v1, when_config: {enabled: true, unit: fragments, mode: 1}}
    - {role: on_v2, glob: chosen.tsv, scope: run, cardinality: one, format_profile: counts-v1, when_config: {enabled: true, mode: 2}}
    - {role: logs, glob: 'logs/{sample}/*.tsv', scope: sample, cardinality: many, format_profile: counts-v1}
qc:`, 1)
	put(t, dir, "workflow.yaml", []byte(decl))
	a, err := Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	v, err := JSON([]byte(`{"config":{},"options":{},"samples":[{"sample":"S","fragments":1}]}`))
	if err != nil {
		t.Fatal(err)
	}
	if _, err := a.SampleDocument(v); err == nil {
		t.Fatal("missing mode silently disabled rule")
	}
	asObject(asObject(v)["config"])["mode"] = 1
	doc, err := a.SampleDocument(v)
	if err != nil || !strings.Contains(string(doc), `"config":{"enabled":true,"mode":1,"unit":"fragments"}`) {
		t.Fatal(err, string(doc))
	}
	asObject(asObject(v)["config"])["mode"] = json.Number("-9007199254740993")
	if _, err := a.SampleDocument(v); err == nil {
		t.Fatal("rounded the route selector")
	}
	for label, delta := range map[string][2]string{
		"unprovable":    {"mode: 2", "mode: 1"},
		"unknown":       {"mode: 1", "other: 1"},
		"reserved":      {"mode: 1", "resume: false"},
		"mismatch":      {"mode: 1", "mode: '1'"},
		"range":         {"mode: 1", "mode: 3"},
		"empty":         {"{enabled: true, mode: 2}", "{}"},
		"nested":        {"mode: 1", "mode: {eq: 1}"},
		"predicate":     {"when_config:", "when:"},
		"qualified":     {"qualification_tier: standard", "qualification_tier: qualified"},
		"wrong-scope":   {"logs/{sample}", "logs/{experiment}"},
		"parent":        {"logs/{sample}", "chosen.tsv/{sample}"},
		"glob":          {"logs/{sample}/*.tsv", "logs/{sample}/**.tsv"},
		"same-language": {"logs/{sample}/*.tsv", "*{sample}*.tsv"},
	} {
		t.Run(label, func(t *testing.T) {
			change := strings.Replace(decl, delta[0], delta[1], 1)
			put(t, dir, "workflow.yaml", []byte(change))
			if _, e := Compile(root); e == nil {
				t.Fatal("accepted", change)
			}
		})
	}
}
