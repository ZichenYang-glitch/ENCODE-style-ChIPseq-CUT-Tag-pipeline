// The test overlay adds this fixture to the existing CLI tests only.
package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"maps"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// TestEncodePublication feeds the prepared Snakemake result fixture through
// the same plan, source inventory, table reader and observation checks as
// conformance, without changing the Pack declaration or driver.
func TestEncodePublication(t *testing.T) {
	root, err := openReference(encodeDir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Load(root, pack.Digest([]byte(readFixture(t, encodeDir, "pack.lock.json"))))
	requireOK(t, err)
	if a.Driver() != "snakemake" || !a.FileOutputs() || a.Entrypoint() != "workflow/Snakefile" {
		t.Fatal("unexpected ENCODE execution declaration")
	}
	fr, err := openReference(encodeDir + "/fixtures")
	requireOK(t, err)
	defer func() { _ = fr.Close() }()
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(fr, "conformance.json", &cases))
	var definition fixtureCase
	for _, c := range cases {
		if c.ID == "chip-idr" {
			definition = c
		}
	}
	if definition.ID != "chip-idr" || len(cases) != 2 {
		t.Fatal("expected chip-idr publication case")
	}
	var publication fixturePublication
	requireOK(t, readFixtureJSON(fr, "publication.json", &publication))
	if publication.Engine == nil || len(publication.Engine.Outputs) != 4 ||
		publication.Engine.fixtureOutput != (fixtureOutput{}) {
		t.Fatal("unexpected publication fixture")
	}

	t.Run("strict-fixture-json", func(t *testing.T) {
		raw := readFixture(t, encodeDir+"/fixtures", "publication.json")
		for name, edited := range map[string]string{
			"top":    strings.Replace(raw, `"engine":`, "\"bogus_top\": true,\n  \"engine\":", 1),
			"nested": strings.Replace(raw, `"output": "qc/s000001.mito_fraction.tsv"`, `"bogus_nested": true, "output": "qc/s000001.mito_fraction.tsv"`, 1),
		} {
			if edited == raw {
				t.Fatal("missing edit", name)
			}
			dir := t.TempDir()
			writeFixture(t, dir, "publication.json", edited)
			probe, err := openReference(dir)
			requireOK(t, err)
			var parsed fixturePublication
			err = readFixtureJSON(probe, "publication.json", &parsed)
			_ = probe.Close()
			if err == nil {
				t.Fatalf("accepted unknown %s fixture field", name)
			}
		}
	})

	plan, call := encodePublicationCall(t, a, fr, definition)
	outputs := publication.Engine.Outputs
	names := encodeOutputNames(outputs)

	t.Run("published-results", func(t *testing.T) {
		work, sources := stageEncodeGoldens(t, fr, plan, outputs)
		for _, file := range []bool{false, true} {
			obs, err := observeEncode(t, a, work, sources, plan, call, file)
			if err != nil {
				t.Fatalf("observe transport %v: %v", file, err)
			}
			if !pack.EqualJSON(obs.Extract, publication.Results["extract"]) ||
				!pack.EqualJSON(obs.QC, publication.Results["qc"]) ||
				len(obs.Artifacts) != len(outputs) || len(obs.Proofs.Proofs) != len(outputs) {
				t.Fatal("observed publication differs from fixture expectations")
			}
		}
	})

	t.Run("missing-result", func(t *testing.T) {
		if _, err := lifecycle.ExpectedSources(plan, names[1:]); !errors.Is(err, bundle.ErrInventory) {
			t.Fatalf("accepted a missing result table: %v", err)
		}
	})
	t.Run("undeclared-file", func(t *testing.T) {
		extra := append(slices.Clone(names), "qc/unlisted.mito_fraction.tsv")
		if _, err := lifecycle.ExpectedSources(plan, extra); !errors.Is(err, bundle.ErrInventory) {
			t.Fatalf("accepted an undeclared result file: %v", err)
		}
	})

	t.Run("swapped-owner", func(t *testing.T) {
		work, sources := stageEncodeGoldens(t, fr, plan, outputs)
		rewriteEncodeSource(t, work, sources, "qc/s000001.mito_fraction.tsv", true, func(data []byte) []byte {
			return bytes.Replace(data, []byte("\n2\ts000001\t"), []byte("\n2\ts000002\t"), 1)
		})
		obs, err := observeEncode(t, a, work, sources, plan, call, false)
		if obs.Phase != "qc" || err == nil || err.Error() != "invalid result evidence" {
			t.Fatalf("expected qc invalid result evidence, got phase %q error %v", obs.Phase, err)
		}
	})
	t.Run("missing-measurement", func(t *testing.T) {
		work, sources := stageEncodeGoldens(t, fr, plan, outputs)
		rewriteEncodeSource(t, work, sources, "qc/s000001.mito_fraction.tsv", true, func(data []byte) []byte {
			return bytes.Replace(data, []byte("\t2\t20\t0.100000\t"), []byte("\t2\t\t0.100000\t"), 1)
		})
		obs, err := observeEncode(t, a, work, sources, plan, call, false)
		if obs.Phase != "qc" || err == nil || err.Error() != "required measurement missing" {
			t.Fatalf("expected qc required measurement missing, got phase %q error %v", obs.Phase, err)
		}
	})
	t.Run("golden-bytes", func(t *testing.T) {
		work, sources := stageEncodeGoldens(t, fr, plan, outputs)
		rewriteEncodeSource(t, work, sources, "qc/s000001.mito_fraction.tsv", false, func(data []byte) []byte {
			return bytes.Replace(data, []byte("0.100000"), []byte("0.100001"), 1)
		})
		obs, err := observeEncode(t, a, work, sources, plan, call, false)
		if obs.Phase != "qc" || err == nil || err.Error() != "invalid result evidence" {
			t.Fatalf("expected qc invalid result evidence, got phase %q error %v", obs.Phase, err)
		}
	})
	t.Run("changed-expectation", func(t *testing.T) {
		work, sources := stageEncodeGoldens(t, fr, plan, outputs)
		obs, err := observeEncode(t, a, work, sources, plan, call, false)
		requireOK(t, err)
		changed := maps.Clone(publication.Results)
		qc := maps.Clone(changed["qc"].(map[string]any))
		metrics := slices.Clone(qc["metrics"].([]any))
		metric := maps.Clone(metrics[0].(map[string]any))
		metric["value"] = "99"
		metrics[0] = metric
		qc["metrics"] = metrics
		changed["qc"] = qc
		if pack.EqualJSON(obs.QC, changed["qc"]) {
			t.Fatal("accepted a changed QC expectation")
		}
	})
}

func encodePublicationCall(t *testing.T, a *pack.AST, fr *safefs.Root, c fixtureCase) (bundle.OutputPlan, hook.Call) {
	t.Helper()
	confirmed, err := a.AdmitFixture(fr, c.Reference, c.References, c.Inputs, c.EngineParams)
	requireOK(t, err)
	sheet, slots := confirmed.Sheet, confirmed.Slots
	again, err := a.SampleSheet(confirmed.Inputs)
	if err != nil || !bytes.Equal(sheet, again) || c.SheetSHA != "" && c.SheetSHA != pack.Digest(sheet) {
		t.Fatal("sample sheet differs")
	}
	layout := c.PlanFiles.ForDriver(a.Driver())
	call := hook.Call{Inputs: confirmed.Inputs, Reference: slots, PlanFiles: layout, Engine: c.EngineParams,
		Argv: []string{"python3", a.Entrypoint()}}
	site, err := fixtureSite(a)
	requireOK(t, err)
	prepared, err := site.Plan(t.Context(), a, call)
	requireOK(t, err)
	replay, err := site.Plan(t.Context(), a, call)
	if err != nil || !maps.EqualFunc(prepared.Files, replay.Files, bytes.Equal) {
		t.Fatal("plan replay differs")
	}
	if _, ok := prepared.Files[layout.SampleSheet]; !ok {
		t.Fatal("missing engine sample sheet")
	}
	doc, err := a.PlanDocument(call.Inputs, confirmed.References, prepared.Object["members"])
	requireOK(t, err)
	plan, err := bundle.Plan(a.ResultContract(), doc)
	requireOK(t, err)
	return plan, call
}

func encodeOutputNames(outputs []fixtureOutput) []string {
	names := make([]string, len(outputs))
	for i, output := range outputs {
		names[i] = output.Output
	}
	return names
}

func stageEncodeGoldens(t *testing.T, fr *safefs.Root, plan bundle.OutputPlan, outputs []fixtureOutput) (*safefs.Root, []pack.EvidenceSource) {
	t.Helper()
	sources, err := lifecycle.ExpectedSources(plan, encodeOutputNames(outputs))
	requireOK(t, err)
	if len(sources) != len(outputs) {
		t.Fatal("incomplete fixture inventory")
	}
	work, err := safefs.Open(safefs.Work, t.TempDir(), safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	t.Cleanup(func() { _ = work.Close() })
	for i, output := range outputs {
		s := &sources[i]
		if output.Output != s.Path || output.Role != s.Role || output.ArtifactID != s.ID {
			t.Fatal("fixture differs from admitted engine output")
		}
		out, err := pack.Read(fr, output.Golden, 16<<20)
		requireOK(t, err)
		if base := filepath.Dir(s.Path); base != "." {
			requireOK(t, work.EnsureDir(base))
		}
		requireOK(t, work.Write(s.Path, bytes.NewReader(out), false))
		s.Size, s.SHA = int64(len(out)), pack.Digest(out)
	}
	return work, sources
}

func rewriteEncodeSource(t *testing.T, work *safefs.Root, sources []pack.EvidenceSource, path string, update bool, edit func([]byte) []byte) {
	t.Helper()
	index := slices.IndexFunc(sources, func(s pack.EvidenceSource) bool { return s.Path == path })
	if index < 0 {
		t.Fatal("missing source", path)
	}
	raw, err := pack.Read(work, path, 16<<20)
	requireOK(t, err)
	changed := edit(raw)
	if bytes.Equal(raw, changed) {
		t.Fatal("source edit changed nothing", path)
	}
	requireOK(t, work.Write(path, bytes.NewReader(changed), true))
	if update {
		sources[index].Size, sources[index].SHA = int64(len(changed)), pack.Digest(changed)
	}
}

func observeEncode(t *testing.T, a *pack.AST, work *safefs.Root, sources []pack.EvidenceSource, plan bundle.OutputPlan, call hook.Call, file bool) (lifecycle.Observation, error) {
	t.Helper()
	call.Root, call.Sources = work, sources
	call.FileRequest, call.FileResponse = file, file
	raw, err := json.Marshal(sources)
	requireOK(t, err)
	call.Receipt = pack.Digest(raw)
	site, err := fixtureSite(a)
	requireOK(t, err)
	return lifecycle.Observe(t.Context(), a, site, call, plan, lifecycle.Publication{Run: "fixture", Attempt: "attempt"}, nil)
}
