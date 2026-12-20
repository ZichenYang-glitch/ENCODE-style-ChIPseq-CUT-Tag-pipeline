package main

import (
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestScaffoldHelpBeforeSite(t *testing.T) {
	for _, args := range [][]string{{"--help"}, {"pack", "-h"}, {"pack", "scaffold", "--help"}, {"pack", "--help", "--json"}} {
		var b strings.Builder
		if run(args, &b) != 0 || !strings.Contains(b.String(), "pack scaffold report.py") ||
			!strings.Contains(b.String(), "pack install my-report") || args[len(args)-1] == "--json" && !json.Valid([]byte(b.String())) {
			t.Fatal(args, b.String())
		}
	}
}

func TestScaffoldAuthorDraft(t *testing.T) {
	const schema = `{
  "$schema": "http://json-schema.org/draft-07/schema#",
  "$id": "https://example.invalid/counts/nextflow_schema.json",
  "type": "object",
  "allOf": [{"$ref":"nextflow_schema.json#/definitions/counting"}],
  "definitions": {
    "counting": {
      "title":"Counting", "type":"object", "required":["limit","verbose"],
      "properties":{
        "limit":{"type":"integer","minimum":0,"default":0},
        "verbose":{"type":"boolean","default":false},
        "mode":{"type":"string","enum":["short","long"]},
        "private_path":{"type":"string","hidden":true,"default":"/private/unused"}
      }
    }
  }
}
`
	src, out := t.TempDir(), filepath.Join(t.TempDir(), "author draft")
	writeFixture(t, src, "nextflow_schema.json", schema)
	writeFixture(t, src, "params.json", `{"limit":5}`)
	writeFixture(t, src, "unrelated-result.tsv", "unrelated")
	const entry = "#!/bin/sh\ntouch \"$SCAFFOLD_MARKER\"\n"
	marker := filepath.Join(src, "executed")
	t.Setenv("SCAFFOLD_MARKER", marker)
	requireOK(t, os.WriteFile(filepath.Join(src, "main.nf"), []byte(entry), 0700))
	args := []string{src, "--out", out}
	result, err := command(append([]string{"pack", "scaffold"}, args...), true)
	requireOK(t, err)
	report := result.(record)
	digest := pack.Digest([]byte(schema))
	if report["ok"] != true || report["written"] != true || report["ready"] != false ||
		report["schema_source"] != "nextflow_schema.json" || report["schema_sha256"] != digest ||
		report["next"] != "helixweave pack compile '"+out+"'" {
		t.Fatal(report)
	}
	raw, err := json.Marshal(report)
	requireOK(t, err)
	decl := readFixture(t, out, "workflow.yaml")
	if !strings.Contains(decl, digest) || readFixture(t, out, "upstream/nextflow_schema.json") != schema || readFixture(t, src, "nextflow_schema.json") != schema {
		t.Fatal("missing or altered parameter source")
	}
	for _, private := range []string{src, "/private/unused", "unrelated-result.tsv"} {
		if strings.Contains(string(raw)+decl, private) {
			t.Fatalf("unexpected source content in report or declaration: %s", private)
		}
	}
	if _, err := packCommand([]string{"compile", out, "--write"}); err == nil {
		t.Fatal("compiled an unfinished draft")
	}
	for _, path := range []string{marker, filepath.Join(out, "main.nf"), filepath.Join(out, "pack.lock.json"), filepath.Join(out, "workbench.schema.json")} {
		if _, err := os.Lstat(path); !errors.Is(err, os.ErrNotExist) {
			t.Errorf("unexpected file %s", path)
		}
	}

	// An author selects the fields, pins an entry and declares ownership.
	writeFixture(t, out, "main.nf", entry)
	writeFixture(t, out, "upstream/sample.json", readFixture(t, "../../packs/sample-count", "upstream/sample.json"))
	decl = strings.NewReplacer(
		`id: ""`, "id: example-count",
		`version: ""`, `version: "1.0.0"`,
		`name: ""`, "name: example-count",
		`release: ""`, `release: "1.0.0"`,
		`revision: ""`, "revision: "+pack.Digest([]byte(entry)),
		`license: ""`, "license: MIT",
		`entrypoint: ""`, "entrypoint: main.nf",
		`runtime_profile: ""`, "runtime_profile: local-fixture",
		`format: ""`, "format: tsv",
		"expose_columns: []", "expose_columns: [sample, fragments]",
		"sections: []", "sections: [{id: count, title: Counting, expose: [limit, verbose, mode], defaults: {limit: 0, verbose: false}}]",
		`role: ""`, "role: counts",
		`process: ""`, "process: COUNT",
		`glob: ""`, `glob: "{sample}.tsv"`,
		`scope: ""`, "scope: sample",
	).Replace(decl)
	writeFixture(t, out, "workflow.yaml", decl)
	if _, err := scaffoldCommand(args); err == nil || readFixture(t, out, "workflow.yaml") != decl {
		t.Fatal("overwrote author edits")
	}
	_, err = packCommand([]string{"compile", out, "--write"})
	requireOK(t, err)
	root, err := openReference(out)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.PreviewInstalled(root)
	requireOK(t, err)
	if a.Tier() != "standard" || a.Driver() != "nextflow" || !strings.Contains(string(a.Lock()), digest) {
		t.Fatal("compiled Pack lost the native parameter schema or changed the template")
	}
	rule, found := a.Rule("counts")
	if !found || rule.Scope != "sample" || rule.Process != "COUNT" || rule.Cardinality != "one" || !a.Matches("counts", "s000001.tsv", "s000001") {
		t.Fatal("missing author-specified sample delivery")
	}
	var contract struct{ Roles, Metrics record }
	requireOK(t, json.Unmarshal(a.ResultContract(), &contract))
	if len(contract.Roles) != 1 || contract.Metrics == nil || len(contract.Metrics) != 0 {
		t.Fatal("unexpected delivery or structured QC")
	}
	inputs := record{"samples": []any{record{"sample": "A", "fragments": json.Number("0")}}, "config": record{}, "options": record{}}
	params, err := a.Parameters(inputs, nil, nil)
	requireOK(t, err)
	if !pack.EqualJSON(params, record{"limit": json.Number("0"), "verbose": false}) {
		t.Fatalf("changed defaults: %v", params)
	}
	for _, cfg := range []record{{"mode": "other"}, {"limit": json.Number("-1")}, {"private_path": "path"}} {
		inputs["config"] = cfg
		if _, err := a.Parameters(inputs, nil, nil); err == nil {
			t.Fatalf("accepted %v", cfg)
		}
	}
}

func TestScaffoldParameterSources(t *testing.T) {
	for _, name := range []string{"params.schema.json", "params.json", "values", "empty"} {
		t.Run(name, func(t *testing.T) {
			src, out := t.TempDir(), filepath.Join(t.TempDir(), "draft")
			const native = `{"$schema":"https://json-schema.org/draft/2020-12/schema","properties":{"x":{"type":"number","default":0.10000000000000001}}}`
			switch name {
			case "values":
				writeFixture(t, src, "params.json", `{"x":"private-value"}`)
			case "empty":
			default:
				writeFixture(t, src, name, native)
			}
			result, err := scaffoldCommand([]string{src, "--out", out})
			requireOK(t, err)
			source := result.(record)["schema_source"]
			data := readFixture(t, out, result.(record)["upstream_params"].(string))
			if name == "empty" || name == "values" {
				var template record
				requireOK(t, json.Unmarshal([]byte(data), &template))
				if source != "manual" || len(template["properties"].(record)) != 0 || strings.Contains(data, "private-value") {
					t.Fatal("expected blank manual schema")
				}
			} else if source != name || result.(record)["upstream_params"] != "upstream/"+name || data != native {
				t.Fatal("lost source or rounded a default")
			}
		})
	}
}

func TestScaffoldRejectsUnsafeWrites(t *testing.T) {
	src, parent := t.TempDir(), t.TempDir()
	out := filepath.Join(parent, "draft")
	alias := filepath.Join(parent, "alias")
	requireOK(t, os.Symlink(src, alias))
	for _, args := range [][]string{nil, {src}, {src, "--out", ""}, {src, "--other", out}, {src, "--out", out, "--write"},
		{src, "--out", parent}, {src, "--out", alias}, {src, "--out", filepath.Join(src, "draft")},
		{src, "--out", filepath.Join(alias, "draft")}, {alias, "--out", out}} {
		if _, err := scaffoldCommand(args); err == nil {
			t.Fatalf("accepted %v", args)
		}
	}
	for _, invalid := range []string{"{", `{"properties":{},"properties":{}}`, strings.Repeat(" ", pack.MaxCompiledFile+1)} {
		writeFixture(t, src, "nextflow_schema.json", invalid)
		if _, err := scaffoldCommand([]string{src, "--out", out}); err == nil {
			t.Fatal("ignored invalid schema")
		}
	}
	writeFixture(t, src, "nextflow_schema.json", "{}")
	writeFixture(t, parent, "outside.json", `{"properties":{"x":{"type":"boolean"}}}`)
	requireOK(t, os.Symlink(filepath.Join(parent, "outside.json"), filepath.Join(src, "params.json")))
	if _, err := scaffoldCommand([]string{src, "--out", out}); err == nil {
		t.Fatal("followed schema symlink")
	}
	for _, path := range []string{out, filepath.Join(src, "draft")} {
		if _, err := os.Lstat(path); !errors.Is(err, os.ErrNotExist) {
			t.Fatalf("unexpected write: %s", path)
		}
	}
}

func TestScaffoldScript(t *testing.T) {
	for name, driver := range map[string]string{"report.py": "custom", "Snakefile": "snakemake", "report.smk": "snakemake"} {
		t.Run(name, func(t *testing.T) {
			dir := t.TempDir()
			t.Chdir(dir)
			const script = "from pathlib import Path\nPath('executed').touch()\n"
			writeFixture(t, dir, name, script)
			writeFixture(t, dir, "params.json", "invalid sibling schema")
			const out = "my-report"
			args := []string{"pack", "scaffold", name, "--out", out}
			result, err := command(args, true)
			requireOK(t, err)
			report := result.(record)
			if report["ready"] != false || report["next"] != "helixweave pack install 'my-report' --profile local.json" {
				t.Fatal(report)
			}
			root, err := openReference(out)
			requireOK(t, err)
			defer func() { _ = root.Close() }()
			a, err := pack.PreviewInstalled(root)
			requireOK(t, err)
			requireOK(t, a.CheckEntryDigest(root))
			if a.ID() != out || a.Version() != "0.1.0" || a.Driver() != driver || !a.FileOutputs() || a.Tier() != "standard" ||
				readFixture(t, out, a.Entrypoint()) != script || readFixture(t, dir, name) != script {
				t.Fatal(a.Candidate())
			}
			if _, err := os.Stat("executed"); !errors.Is(err, os.ErrNotExist) {
				t.Fatal("executed source")
			}
			layout := pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
			inputs := record{"samples": []any{record{"sample": "A"}}, "config": record{}, "options": record{}}
			files, _, err := a.RenderPlan(layout, inputs, nil, nil)
			requireOK(t, err)
			if string(files[layout.SampleSheet]) != "sample\ns000001\n" || string(files[layout.Parameters]) != "{}" {
				t.Fatalf("unexpected plan: %q", files)
			}
			rule, ok := a.Rule("result")
			roles, metrics := a.DeclaredResults()
			if !ok || len(roles) != 1 || metrics != 0 || rule.Scope != "run" || rule.Glob != "result.txt" || rule.Cardinality != "one" || rule.Profile != "opaque" {
				t.Fatal(rule, roles, metrics)
			}
			writeFixture(t, out, "workflow.yaml", "author edits")
			if _, err := command(args, true); err == nil || readFixture(t, out, "workflow.yaml") != "author edits" {
				t.Fatal("overwrote author edits")
			}
		})
	}
}

func TestScaffoldScriptRejectsUnsafeInputs(t *testing.T) {
	dir := t.TempDir()
	t.Chdir(dir)
	writeFixture(t, dir, "report.py", "# original")
	writeFixture(t, dir, "other.sh", "# unsupported")
	requireOK(t, os.Symlink("report.py", "alias.py"))
	writeFixture(t, dir, "linked.py", "# shared inode")
	requireOK(t, os.Link("linked.py", "hard.py"))
	requireOK(t, os.Mkdir("empty", 0700))
	for _, pair := range [][2]string{
		{"alias.py", "draft"}, {"hard.py", "draft"}, {"other.sh", "draft"},
		{"report.py", "Bad ID"}, {"report.py", "empty"},
	} {
		if _, err := scaffoldCommand([]string{pair[0], "--out", pair[1]}); err == nil {
			t.Fatalf("accepted %v", pair)
		}
	}
	for _, name := range []string{"draft", "Bad ID", "empty/upstream"} {
		if _, err := os.Lstat(name); !errors.Is(err, os.ErrNotExist) {
			t.Fatalf("unexpected write: %s", name)
		}
	}
}
