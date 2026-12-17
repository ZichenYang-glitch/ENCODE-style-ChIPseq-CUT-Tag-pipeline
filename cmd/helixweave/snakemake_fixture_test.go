package main

import (
	"bytes"
	"encoding/json"
	"maps"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// TestSnakemakePublicationGap pins the IRENE-488 contract boundary. The
// existing {engine,results} shape has no pinned inputs_sha256, independent
// original bytes or Snakemake completion witness, so accepting it as
// publication=pass would lower the evidence required by supported drivers.
// Keep Snakemake file-result publication unverified until a protocol is
// approved.
func TestSnakemakePublicationGap(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	const snake = "# synthetic Snakemake entrypoint\nrule all:\n    input: \"results/counts.tsv\"\n"
	writeFixture(t, dir, "upstream/Snakefile", snake)
	decl := strings.NewReplacer(
		"driver: custom", "driver: snakemake\n  output_mode: files",
		"entrypoint: upstream/count.py", "entrypoint: upstream/Snakefile",
		pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(snake)),
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	a := lockInputPack(t, dir)
	if a.Driver() != "snakemake" || !a.FileOutputs() {
		t.Fatal("unexpected Snakemake declaration")
	}
	var cases []record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "fixtures/conformance.json")), &cases))
	c := cases[0]
	engine := c["engine"].(record)
	outputs := []any{record{
		"output": engine["output"], "role": engine["role"],
		"artifact_id": engine["artifact_id"], "golden": engine["golden"],
	}}
	results := c["results"].(record)
	publication := record{
		"engine":  record{"outputs": outputs},
		"results": record{"extract": results["extract"], "qc": results["qc"]},
	}
	writeFixture(t, dir, "fixtures/publication.json", publication)
	delete(c, "plan_files")
	delete(c, "engine")
	delete(c, "results")
	check := func(t *testing.T, dir string) (int, suiteReport) {
		t.Helper()
		var out bytes.Buffer
		status := run([]string{"pack", "conformance", dir, "--json"}, &out)
		var report suiteReport
		requireOK(t, json.Unmarshal(out.Bytes(), &report))
		return status, report
	}
	t.Run("input-only", func(t *testing.T) {
		writeFixture(t, dir, "fixtures/conformance.json", []record{c})
		status, report := check(t, dir)
		if status != 1 || report.OK || len(report.Cases) != 3 ||
			report.Cases[2].ID != "publication" || report.Cases[2].Status != "unverified" ||
			!slices.Equal(report.Cases[2].Issues, []string{"no passing engine result fixture"}) {
			t.Fatalf("unexpected result: exit %d %+v", status, report)
		}
	})
	external := maps.Clone(c)
	external["publication"] = "publication.json"
	t.Run("external-publication", func(t *testing.T) {
		writeFixture(t, dir, "fixtures/conformance.json", []record{external})
		status, report := check(t, dir)
		if status != 1 || report.OK || len(report.Cases) != 2 ||
			report.Cases[1].ID != "two-samples" || report.Cases[1].Status != "fail" ||
			!slices.Equal(report.Cases[1].Issues, []string{"invalid publication fixture reference"}) {
			t.Fatalf("unexpected result: exit %d %+v", status, report)
		}
	})
	inline := maps.Clone(c)
	inline["engine"] = record{"outputs": outputs}
	inline["results"] = record{"extract": results["extract"], "qc": results["qc"]}
	t.Run("inline-result", func(t *testing.T) {
		writeFixture(t, dir, "fixtures/conformance.json", []record{inline})
		status, report := check(t, dir)
		if status != 1 || report.OK || len(report.Cases) != 2 ||
			report.Cases[1].ID != "two-samples" || report.Cases[1].Status != "fail" ||
			!slices.Equal(report.Cases[1].Issues, []string{"unsupported fixture driver"}) {
			t.Fatalf("unexpected result: exit %d %+v", status, report)
		}
	})
}
