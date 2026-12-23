// The test overlay adds this fixture to the existing CLI tests only.
package main

import (
	"bytes"
	"flag"
	"maps"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

const encodeDir = "../../packs/encode-chipseq"

// An extra projection uses only the fixture's admitted sample and reference bindings.
var encodeChoices = flag.String("encode-config", "", "preview a config object on synthetic ENCODE rows")

func TestEncodeReadOnly(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	candidate := filepath.Join(filepath.Dir(s.cfg), "candidate.json")
	digest := pack.Digest([]byte(readFixture(t, encodeDir, "pack.lock.json")))
	r := catalogCLI(t, s.cfg, "", "import", encodeDir, "--lock-sha256", digest, "--out", candidate)
	if !r.Written || r.Action != "add" || r.ID != "encode-chipseq" || r.Contract != "encode-preview-v1" {
		t.Fatal(r)
	}
	requireOK(t, os.Rename(candidate, s.cfg)) // Only this test's temporary deployment.
	s.restart()
	defer s.stop()
	list := s.cli("", "pack", "list")["workflows"].([]any)
	if len(list) != 2 {
		t.Fatal(list)
	}
	item := list[1].(record)
	if item["workflow_id"] != r.ID || item["ready"] != false || item["engine"] != "snakemake" ||
		!pack.EqualJSON(item["readiness_reasons"], []any{"PACK_READ_ONLY"}) {
		t.Fatal(item)
	}
	schema := s.cli("", "pack", "schema", r.ID)
	if !pack.EqualJSON(schema, s.request("GET", "workflows/"+r.ID+"/schema", nil, false, 200)) ||
		schema["config_schema"].(record)["properties"].(record)["use_control"] == nil ||
		schema["sample_schema"].(record)["items"].(record)["properties"].(record)["sample_id"] == nil {
		t.Fatal("catalog failed to expose the locked preview")
	}
	s.request("GET", "workflows/"+r.ID+"/intake-draft", nil, false, 404)
	t.Log(r.ID, item["version"], item["readiness_reasons"])
}

func TestEncodePreview(t *testing.T) {
	root, err := openReference(encodeDir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Load(root, pack.Digest([]byte(readFixture(t, encodeDir, "pack.lock.json"))))
	requireOK(t, err)
	contract, err := pack.JSON(a.ResultContract())
	requireOK(t, err)
	if a.Driver() != "snakemake" || !a.FileOutputs() || a.Entrypoint() != "workflow/Snakefile" ||
		len(a.Anchors()) != 0 || len(contract.(record)["roles"].(record)) != 1 ||
		a.EntrySHA256() != pack.Digest([]byte(readFixture(t, encodeDir, a.Entrypoint()))) {
		t.Fatal("unexpected execution or publication contract")
	}
	const dir = encodeDir + "/fixtures"
	fixtures, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = fixtures.Close() }()
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(fixtures, "conformance.json", &cases))
	if len(cases) != 2 || cases[0].ID != "chip-idr" || cases[1].ID != "cuttag" {
		t.Fatal("expected both preview cases")
	}
	layout := (pack.PlanFiles{}).ForDriver(a.Driver())
	for _, c := range cases {
		t.Run(c.ID, func(t *testing.T) {
			admitted, err := a.AdmitFixture(fixtures, c.Reference, nil, c.Inputs, c.EngineParams)
			requireOK(t, err)
			files, _, err := a.RenderPlan(layout, admitted.Inputs, admitted.Slots, c.EngineParams)
			requireOK(t, err)
			requireOK(t, a.CheckPlanFiles(layout, admitted.Inputs, admitted.Slots, c.EngineParams, files))
			sheet, params := files[layout.SampleSheet], files[layout.Parameters]
			expected, err := pack.JSON([]byte(readFixture(t, dir, c.ID+".json")))
			requireOK(t, err)
			actual, err := pack.JSON(params)
			requireOK(t, err)
			if !pack.EqualJSON(actual, expected) || string(sheet) != readFixture(t, dir, c.ID+".tsv") {
				t.Fatal("effective parameters or sample ownership differ")
			}
			again, _, err := a.RenderPlan(layout, admitted.Inputs, admitted.Slots, c.EngineParams)
			requireOK(t, err)
			if !maps.EqualFunc(files, again, bytes.Equal) {
				t.Fatal("plan changed on replay")
			}

			if !a.Matches("mito_fraction", "qc/s000001.mito_fraction.tsv", "s000001") ||
				a.Matches("mito_fraction", "qc/s000001.mito_fraction.tsv", "s000002") {
				t.Fatal("ambiguous named output")
			}
			if c.ID == "chip-idr" {
				files[layout.Parameters] = bytes.Replace(params, []byte(`"mapq":0`), []byte(`"mapq":30`), 1)
				if bytes.Equal(files[layout.Parameters], params) {
					t.Fatal("missing explicit zero in plan")
				}
				if a.CheckPlanFiles(layout, admitted.Inputs, admitted.Slots, c.EngineParams, files) == nil {
					t.Fatal("explicit zero replaced by default")
				}
				checkEncodeRejections(t, a, admitted.Inputs)
			}
			if *encodeChoices != "" {
				trial := maps.Clone(admitted.Inputs)
				trial["config"], err = pack.JSON([]byte(*encodeChoices))
				requireOK(t, err)
				preview, _, err := a.RenderPlan(layout, trial, admitted.Slots, c.EngineParams)
				requireOK(t, err)
				params = preview[layout.Parameters]
			}
			t.Logf("Input preview only (no native group checks or execution)\n%s\n%s", params, sheet)
		})
	}
}

func checkEncodeRejections(t *testing.T, a *pack.AST, inputs record) {
	t.Helper()
	rows := inputs["samples"].([]any)
	for key, value := range (record{
		"control_bam": "external.bam", "bowtie2_index": "other", "control_sample_id": "S1",
		"sample_id": "S1", "experiment_id": "E2", "layout": "PE", "reference_id": "other",
		"fastq_1": rows[1].(record)["fastq_1"], "biological_replicate": 0,
	}) {
		row := maps.Clone(rows[0].(record))
		row[key] = value
		if key == "layout" {
			row["fastq_2"] = "reads/2_R2.fq" // Valid PE row, incompatible SE control.
		}
		bad := maps.Clone(inputs)
		bad["samples"] = append([]any{row}, rows[1:]...)
		if a.ValidateInputs(bad) == nil {
			t.Errorf("accepted invalid %s", key)
		}
	}
	for key, value := range (record{
		"cuttag":          record{"seacr": record{"enabled": true}},
		"tool_parameters": record{"macs3": record{"extra_args": "--override"}},
		"samples":         "other.tsv", "outdir": "other", "genome_resources": record{},
		"reference_mode": "legacy", "mapq": -1,
	}) {
		bad := maps.Clone(inputs)
		bad["config"] = record{key: value}
		if a.ValidateInputs(bad) == nil {
			t.Errorf("accepted forbidden %s", key)
		}
	}
}

func TestEncodeNamedOutputGap(t *testing.T) {
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(encodeDir)))
	decl := readFixture(t, dir, "workflow.yaml")
	for _, tc := range []struct{ from, to, issue string }{
		{"format_profile: mito_v2", "format_profile: frip", "invalid public output pattern"},
		{"format_profile: mito_v2", "format_profile: manifest", "invalid public output pattern"},
		{"role: mito_fraction, glob:", "role: mito_fraction, inventory_id: mito_fraction, manifest_output_type: mito_fraction, glob:", "structured tables and mapped delivery require custom or Nextflow"},
	} {
		writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, tc.from, tc.to, 1))
		if _, err := packCommand([]string{"compile", dir}); err == nil || !strings.HasPrefix(err.Error(), tc.issue) {
			t.Fatalf("expected %s: %v", tc.issue, err)
		}
	}
}
