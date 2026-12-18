package pack

import (
	"strings"
	"testing"
)

func lockedLaunchDirFixture(t *testing.T, locked string) (string, *AST, error) {
	t.Helper()
	dir, root := fixture(t)
	raw := fixtureText(t, dir, "workflow.yaml")
	head, _, _ := strings.Cut(raw, "hooks:")
	decl := strings.NewReplacer(
		"qualification_tier: qualified", "qualification_tier: standard",
		"driver: custom", "driver: nextflow\n  output_mode: files\n  internal_images: [COUNT]",
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: COUNT, run_tag: total, task_path: total.tsv, glob:",
	).Replace(head)
	decl = strings.Replace(decl, "locked_params: {unit: fragments}", "locked_params: {unit: fragments, "+locked+"}", 1)
	put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","type":"object","properties":{
        "unit":{"const":"fragments","type":"string"},
        "testdata":{"type":"string","minLength":1,"format":"directory-path"},
        "local_file":{"type":"string","format":"file-path"},
        "local_path":{"type":"string","format":"path"}},"required":["unit"],"additionalProperties":false}`))
	put(t, dir, "workflow.yaml", []byte(decl))
	a, err := Compile(root)
	return dir, a, err
}

func TestLockedLaunchDirectory(t *testing.T) {
	_, a, err := lockedLaunchDirFixture(t, `testdata: "."`)
	if err != nil {
		t.Fatal(err)
	}
	input, err := JSON([]byte(`{"config":{},"options":{},"samples":[{"sample":"A","fragments":1}]}`))
	if err != nil {
		t.Fatal(err)
	}
	params, err := a.Parameters(input, nil, nil)
	if err != nil || params["unit"] != "fragments" || params["testdata"] != "." {
		t.Fatalf("unexpected parameters: %+v, %v", params, err)
	}

	for _, tc := range []struct{ name, value string }{
		{"slash-dot", "./"},
		{"parent", ".."},
		{"named-relative", "plan"},
		{"absolute", "/somewhere"},
		{"url", "https://example.invalid/"},
		{"glob", "*"},
		{"leading-space", " ."},
		{"trailing-space", ". "},
	} {
		t.Run(tc.name, func(t *testing.T) {
			if _, _, err := lockedLaunchDirFixture(t, `testdata: "`+tc.value+`"`); err == nil ||
				!strings.Contains(err.Error(), "requires a bound slot") {
				t.Fatalf("accepted directory literal %q: %v", tc.value, err)
			}
		})
	}
	for _, tc := range []struct{ name, locked string }{
		{"file-path", `local_file: "."`},
		{"path", `local_path: "."`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			if _, _, err := lockedLaunchDirFixture(t, tc.locked); err == nil || !strings.Contains(err.Error(), "requires a bound slot") {
				t.Fatalf("accepted %s literal: %v", tc.name, err)
			}
		})
	}
	t.Run("exposed-default", func(t *testing.T) {
		dir, root := fixture(t)
		raw := fixtureText(t, dir, "workflow.yaml")
		head, _, _ := strings.Cut(raw, "hooks:")
		decl := strings.NewReplacer(
			"qualification_tier: qualified", "qualification_tier: standard",
			"driver: custom", "driver: nextflow\n  output_mode: files\n  internal_images: [COUNT]",
			"resume_capability: none", "resume_capability: nextflow",
			"role: counts, glob:", "role: counts, process: COUNT, run_tag: total, task_path: total.tsv, glob:",
			"sections: []", "sections: [{id: extra, title: Extra, expose: [testdata], defaults: {testdata: \".\"}}]",
		).Replace(head)
		put(t, dir, "workflow.yaml", []byte(decl))
		put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","type":"object","properties":{
            "unit":{"const":"fragments","type":"string"},
            "testdata":{"type":"string","minLength":1,"format":"directory-path"}},"required":["unit"],"additionalProperties":false}`))
		if _, err := Compile(root); err == nil || !strings.Contains(err.Error(), "requires a bound slot") {
			t.Fatalf("accepted exposed directory default: %v", err)
		}
	})
	t.Run("non-nextflow", func(t *testing.T) {
		dir, root := fixture(t)
		raw := fixtureText(t, dir, "workflow.yaml")
		head, _, _ := strings.Cut(raw, "hooks:")
		decl := strings.Replace(head, "locked_params: {unit: fragments}", `locked_params: {unit: fragments, testdata: "."}`, 1)
		put(t, dir, "workflow.yaml", []byte(decl))
		put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","type":"object","properties":{
            "unit":{"const":"fragments","type":"string"},
            "testdata":{"type":"string","minLength":1,"format":"directory-path"}},"required":["unit"],"additionalProperties":false}`))
		if _, err := Compile(root); err == nil || !strings.Contains(err.Error(), "requires a bound slot") {
			t.Fatalf("accepted custom driver directory literal: %v", err)
		}
	})
}
