package pack

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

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
