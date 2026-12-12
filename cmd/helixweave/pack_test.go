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
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestConformanceAdmittedInputs(t *testing.T) {
	for _, tier := range []string{"standard", "qualified"} {
		t.Run(tier, func(t *testing.T) {
			dir := t.TempDir()
			if err := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); err != nil {
				t.Fatal(err)
			}
			write := func(name string, b []byte) {
				t.Helper()
				if err := os.WriteFile(filepath.Join(dir, name), b, 0600); err != nil {
					t.Fatal(err)
				}
			}
			read := func(name string) string {
				t.Helper()
				b, err := os.ReadFile(filepath.Join(dir, name))
				if err != nil {
					t.Fatal(err)
				}
				return string(b)
			}
			encode := func(v any) []byte {
				t.Helper()
				b, err := json.Marshal(v)
				if err != nil {
					t.Fatal(err)
				}
				return b
			}
			decl := strings.Replace(read("workflow.yaml"), "reference: null", "reference: {contract: ref-v1, bind_params: {index: assembly}}", 1)
			decl = strings.Replace(decl, "sections: []", "sections: [{id: settings, title: Settings, expose: [label]}]", 1)
			decl = strings.Split(decl, "hooks:\n")[0]
			if tier == "qualified" {
				decl += "hooks:\n  validate: {interpreter: python, entry: hooks/oneshot.py}\n  plan: {interpreter: python, entry: hooks/oneshot.py}\n"
			}
			write("workflow.yaml", []byte(strings.Replace(decl, "qualification_tier: qualified", "qualification_tier: "+tier, 1)))
			write("upstream/params.json", []byte(`{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"assembly":{"type":"string"},"label":{"type":"string"},"unit":{"type":"string"}},"required":["assembly","label","unit"]}`))
			member := map[string]any{"slot": "index", "relative_path": "index.bin", "size_bytes": 2, "sha256": pack.Digest([]byte("v1"))}
			members := []any{member}
			ref := map[string]any{"name": "build", "version": "1", "assembly": "test", "contract": "ref-v1", "members": members, "closure_sha256": pack.Digest(encode(members))}
			write("fixtures/index.bin", []byte("v1"))
			inputs := func(label string) map[string]any {
				return map[string]any{"config": map[string]string{"label": label}, "options": map[string]any{}, "samples": []any{map[string]any{"sample": "A", "fragments": 8}}}
			}
			c := map[string]any{"case_id": "bound-inputs", "expected": "pass", "inputs": inputs("  trim  "), "reference": ref}
			if tier == "qualified" {
				h := read("hooks/oneshot.py")
				h = strings.Replace(h, "    result = {}", "    payload['inputs']['config']['label'] = payload['inputs']['config']['label'].strip()\n    result = dict(normalized_inputs=payload['inputs'])", 1)
				start, end := strings.Index(h, "    table = io.StringIO()"), strings.Index(h, "    result = dict(command")
				h = h[:start] + `    body = json.dumps(dict(label=payload["inputs"]["config"]["label"], unit="fragments", assembly="index.bin")).encode()
    Path("plan/params.json").write_bytes(body)
` + h[end:]
				write("hooks/oneshot.py", []byte(strings.ReplaceAll(h, "plan/samples.tsv", "plan/params.json")))
				c["plan_files"] = map[string]string{"parameters": "plan/params.json"}
				c["results"] = map[string]any{
					"validate": map[string]any{"normalized_inputs": inputs("trim")},
					"plan": map[string]any{"command": map[string]any{"argv": []string{"python3", "upstream/count.py"}, "cwd": "work", "env": map[string]string{}},
						"writes": []any{map[string]string{"path": "plan/params.json", "sha256": pack.Digest([]byte(`{"label": "trim", "unit": "fragments", "assembly": "index.bin"}`))}}, "expected_outputs": []string{"counts.tsv"}},
				}
			}
			write("fixtures/conformance.json", encode([]any{c}))
			root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
			if err != nil {
				t.Fatal(err)
			}
			a, err := pack.Compile(root)
			_ = root.Close()
			if err != nil {
				t.Fatal(err)
			}
			write("pack.lock.json", a.Lock())
			write("workbench.schema.json", a.Projection())
			check := func(want int) {
				t.Helper()
				var out bytes.Buffer
				if code := run([]string{"pack", "conformance", dir, "--inputs-only", "--json"}, &out); code != want {
					t.Fatalf("exit=%d %s", code, out.String())
				}
			}
			check(0)
			write("fixtures/index.bin", []byte("v2"))
			check(1)
		})
	}
}

func TestConformanceNumericEquality(t *testing.T) {
	dir := t.TempDir()
	if err := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); err != nil {
		t.Fatal(err)
	}
	read := func(name string) []byte {
		t.Helper()
		b, err := os.ReadFile(name)
		if err != nil {
			t.Fatal(err)
		}
		return b
	}
	write := func(name string, b []byte) {
		t.Helper()
		if err := os.WriteFile(filepath.Join(dir, name), b, 0600); err != nil {
			t.Fatal(err)
		}
	}
	decl := string(read(filepath.Join(dir, "workflow.yaml")))
	decl, _, _ = strings.Cut(decl, "  extract:")
	decl = strings.Replace(decl, "sections: []", "sections: [{id: settings, title: Settings, expose: [mode, threshold]}]", 1)
	decl = strings.Replace(decl, "[sample, fragments]", "[sample, library_id, lane_id, biological_replicate, dose]", 1)
	write("workflow.yaml", []byte(decl))
	write("hooks/oneshot.py", read("testdata/numeric_hook.py"))
	write("upstream/sample.json", []byte(`{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{
		"sample":{"type":"string"},"library_id":{"type":"string"},"lane_id":{"type":"string"},"biological_replicate":{"type":"integer"},"dose":{"type":"number"}}}`))
	write("upstream/params.json", []byte(`{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{
		"mode":{"type":"string"},"threshold":{"type":"number"},"unit":{"type":"string"}}}`))
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	a, err := pack.Compile(root)
	_ = root.Close()
	if err != nil {
		t.Fatal(err)
	}
	write("pack.lock.json", a.Lock())
	write("workbench.schema.json", a.Projection())

	for _, tc := range []struct{ mode, dose, replicate, goldenThreshold, issue string }{
		{"sample-spelling", "2.50", "1", "3.0", ""},
		{"golden-spelling", "2.5", "1", "3.00", ""},
		{"replay-spelling", "2.5", "1", "3.0", ""},
		{"lane-spelling", "2.5", "1.0", "3.0", ""},
		{"sample-change", "2.5", "1", "3.0", "validate: normalized sample identity conflict"},
		{"lane-change", "2.5", "2", "3.0", "sample identity conflict"},
		{"golden-change", "2.5", "1", "3.00000000000000001", "validate result differs from golden"},
		{"replay-change", "2.5", "1", "3.0", "validate replay differs"},
		{"file-drift", "2.5", "1", "3.0", "plan replay differs"},
	} {
		t.Run(tc.mode, func(t *testing.T) {
			inputs := func(dose, threshold string) map[string]any {
				row := func(lane, rep string) map[string]any {
					return map[string]any{
						"sample": "S", "library_id": "lib", "lane_id": lane,
						"biological_replicate": json.Number(rep), "dose": json.Number(dose),
					}
				}
				return map[string]any{
					"config":  map[string]any{"mode": tc.mode, "threshold": json.Number(threshold)},
					"options": map[string]any{},
					"samples": []any{row("A", "1"), row("B", tc.replicate)},
				}
			}
			const name = "plan/params.json"
			body := []byte(`{"mode": "` + tc.mode + `", "threshold": 3.0, "unit": "fragments"}`)
			c := fixtureCase{
				ID: tc.mode, Expected: "pass", Inputs: inputs(tc.dose, "3.0"),
				PlanFiles: pack.PlanFiles{Parameters: name},
				Results: map[string]any{
					"validate": map[string]any{"normalized_inputs": inputs("2.5", tc.goldenThreshold)},
					"plan": map[string]any{
						"command":          map[string]any{"argv": []string{"python3", "upstream/count.py"}, "cwd": "work", "env": map[string]string{}},
						"writes":           []any{map[string]string{"path": name, "sha256": pack.Digest(body)}},
						"expected_outputs": []string{"counts.tsv"},
					},
				},
			}
			b, err := json.Marshal([]fixtureCase{c})
			if err != nil {
				t.Fatal(err)
			}
			if err := os.WriteFile(filepath.Join(dir, "fixtures/conformance.json"), b, 0600); err != nil {
				t.Fatal(err)
			}
			var stdout bytes.Buffer
			code := run([]string{"pack", "conformance", dir, "--inputs-only", "--json"}, &stdout)
			var report suiteReport
			if err := json.Unmarshal(stdout.Bytes(), &report); err != nil {
				t.Fatal(stdout.String(), err)
			}
			if (code == 0) != (tc.issue == "") || report.OK != (tc.issue == "") {
				t.Fatal(code, stdout.String())
			}
			for _, result := range report.Cases {
				if result.ID == tc.mode {
					if tc.issue == "" && result.Status != "pass" {
						t.Fatal(result)
					}
					if tc.issue != "" && (result.Status != "fail" || !slices.Contains(result.Issues, tc.issue)) {
						t.Fatal(result)
					}
					return
				}
			}
			t.Fatal("missing case", stdout.String())
		})
	}
}
