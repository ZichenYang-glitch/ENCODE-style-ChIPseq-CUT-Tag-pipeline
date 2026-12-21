package main

import (
	"bytes"
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

const hintParams = `{"$schema":"https://json-schema.org/draft/2020-12/schema",
  "allOf":[{"properties":{"input":{"$ref":"#/$defs/table"}}}],
  "$defs":{"table":{"type":"string","format":"file-path","schema":"assets/table.json"}}}`

func scaffoldHint(t *testing.T, src, params string, want any) string {
	t.Helper()
	out := filepath.Join(t.TempDir(), "draft")
	writeFixture(t, src, "nextflow_schema.json", params)
	var buf bytes.Buffer
	if run([]string{"pack", "scaffold", src, "--out", out, "--json"}, &buf) != 0 {
		t.Fatal(buf.String())
	}
	var report record
	requireOK(t, json.Unmarshal(buf.Bytes(), &report))
	if report["ready"] != false || !pack.EqualJSON(report["samplesheet_hint"], want) ||
		want == nil && !strings.Contains(report["hint"].(string), "手动") ||
		strings.Contains(buf.String(), src) || readFixture(t, out, "upstream/nextflow_schema.json") != params ||
		readFixture(t, out, "upstream/sample.json") != scaffoldSchema {
		t.Fatal(buf.String())
	}
	entries, err := os.ReadDir(filepath.Join(out, "upstream"))
	requireOK(t, err)
	decl := readFixture(t, out, "workflow.yaml")
	if len(entries) != 2 || !strings.Contains(decl, "expose_columns: []") || !strings.Contains(decl, "path_columns: []") ||
		strings.Contains(decl, "column_map") || strings.Contains(decl, "assets/") {
		t.Fatal(decl)
	}
	return out
}

func TestScaffoldSheetHint(t *testing.T) {
	src := t.TempDir()
	requireOK(t, os.Mkdir(filepath.Join(src, "assets"), 0700))
	const table = `{"$schema":"http://json-schema.org/draft-07/schema#","type":"array",
	  "items":{"properties":{"label":{"type":"string"},"document":{"$ref":"types.json#/definitions/file"}},
	    "required":["label","document"]}}`
	const types = `{"definitions":{"file":{"type":"string","format":"file-path","exists":true}}}`
	writeFixture(t, src, "assets/table.json", table)
	writeFixture(t, src, "assets/types.json", types)
	scaffoldHint(t, src, strings.Replace(hintParams, `,"schema":"assets/table.json"`, "", 1), nil)
	out := scaffoldHint(t, src, hintParams, record{"source": "assets/table.json",
		"columns": []any{"document", "label"}, "path_columns": []any{"document"}})
	if readFixture(t, src, "assets/table.json") != table || readFixture(t, src, "assets/types.json") != types {
		t.Fatal("changed the source schema")
	}

	// The author supplies the files, column order and bindings before compilation.
	requireOK(t, os.Mkdir(filepath.Join(out, "assets"), 0700))
	writeFixture(t, out, "assets/table.json", table)
	writeFixture(t, out, "assets/types.json", types)
	const entry = "# fixture, never executed"
	writeFixture(t, out, "main.nf", entry)
	decl := strings.NewReplacer(
		`id: ""`, "id: example", `name: ""`, "name: example", `version: ""`, "version: 1.0.0",
		`release: ""`, "release: 1.0.0", `revision: ""`, "revision: "+pack.Digest([]byte(entry)), `license: ""`, "license: MIT",
		`entrypoint: ""`, "entrypoint: main.nf", `runtime_profile: ""`, "runtime_profile: local-fixture",
		`format: ""`, "format: tsv", "upstream/sample.json", "assets/table.json",
		"expose_columns: []", "expose_columns: [label, document]", "path_columns: []", "path_columns: [document]",
		`role: ""`, "role: counts", `process: ""`, "process: COUNT", `glob: ""`, "glob: counts.tsv", `scope: ""`, "scope: run",
	).Replace(readFixture(t, out, "workflow.yaml"))
	writeFixture(t, out, "workflow.yaml", decl)
	// The file name no longer implies a read mate. "label" still needs a
	// sample identity mapping, and the file still needs a path declaration.
	if msg := compilePack(t, out, false); !strings.Contains(msg, "invalid sample identity") {
		t.Fatal(msg)
	}
	mapped := strings.Replace(decl, "schema:\n", "    column_map: {sample_id: label}\nschema:\n", 1)
	writeFixture(t, out, "workflow.yaml", mapped)
	compilePack(t, out, true)
	writeFixture(t, out, "workflow.yaml", strings.Replace(mapped, "path_columns: [document]", "path_columns: []", 1))
	if msg := compilePack(t, out, false); !strings.Contains(msg, "unbound or incompatible path column") {
		t.Fatal(msg)
	}
	writeFixture(t, out, "workflow.yaml", strings.Replace(decl, "schema:\n", "    column_map: {sample_id: label, fastq_1: document}\nschema:\n", 1))
	compilePack(t, out, true)
}

func TestScaffoldSheetVisibility(t *testing.T) {
	src := t.TempDir()
	requireOK(t, os.Mkdir(filepath.Join(src, "assets"), 0700))
	const table = `{"$schema":"https://json-schema.org/draft/2020-12/schema",
	  "$defs":{"secret":{"type":"string","format":"file-path","hidden":true}},
	  "allOf":[{"properties":{"part_id":{"type":"number"},"private":{"$ref":"#/$defs/secret"},
	    "file_path":{"type":"string"},"folder":{"type":"string","format":"directory-path"},
	    "asset":{"type":"string","format":"path"},"bad":{"type":"string","format":"file-path","exists":false}}},
	    {"hidden":true,"allOf":[{"properties":{"partId":{"type":"integer"},"nested":{"type":"string"}}}]}]}`
	writeFixture(t, src, "assets/table.json", table)
	scaffoldHint(t, src, hintParams, record{"source": "assets/table.json",
		"columns": []any{"asset", "file_path"}, "path_columns": []any{"asset"}})
	for _, params := range []string{
		strings.Replace(hintParams, `"allOf":[`, `"hidden":true,"allOf":[`, 1),
		strings.Replace(hintParams, `"input":`, `"in_put":{"type":"string"},"input":`, 1),
		strings.Replace(hintParams, `"table":{`, `"table":{"hidden":true,`, 1),
		strings.Replace(hintParams, "file-path", "directory-path", 1),
	} {
		scaffoldHint(t, src, params, nil)
	}
	writeFixture(t, src, "assets/table.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema",
	  "type":"array","items":{"properties":{"asset":{"type":"string","format":"file-path"}}},
	  "allOf":[{"items":{"properties":{"asset":{"hidden":true}}}}]}`)
	scaffoldHint(t, src, hintParams, nil)
}

func TestScaffoldSheetLocalOnly(t *testing.T) {
	base := t.TempDir()
	src := filepath.Join(base, "source")
	requireOK(t, os.Mkdir(src, 0700))
	const valid = `{"$schema":"https://json-schema.org/draft/2020-12/schema","properties":{"label":{"type":"string"}}}`
	writeFixture(t, src, "local.json", valid)
	scaffoldHint(t, src, strings.Replace(hintParams, "assets/table.json", "local.json", 1),
		record{"source": "local.json", "columns": []any{"label"}, "path_columns": []any{}})
	writeFixture(t, base, "outside.json", valid)
	writeFixture(t, src, "large.json", valid+strings.Repeat(" ", pack.MaxCompiledFile))
	writeFixture(t, src, "broken.json", strings.Replace(valid, `"type":"string"`, `"$ref":"https://example.invalid/schema"`, 1))
	requireOK(t, os.Symlink("../outside.json", filepath.Join(src, "link.json")))
	for _, name := range []string{"missing.json", "broken.json", "large.json", "link.json", "../outside.json", "https://example.invalid/table"} {
		scaffoldHint(t, src, strings.Replace(hintParams, "assets/table.json", name, 1), nil)
	}
}
