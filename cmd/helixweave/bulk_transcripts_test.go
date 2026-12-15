package main

import (
	"bytes"
	"encoding/json"
	"fmt"
	"maps"
	"os"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
)

type bulkTranscript struct {
	unit      string
	published []string
	excluded  []bundle.Exclusion
}

const bulkGeneFixtureVersion = "1.0.0-alpha.3"

// Keep the original version at exactly five matrices and 28 files. A new
// declaration must bring all three transcript tables and a distinct version.
func bulkTranscripts(a *pack.AST) map[string]bulkTranscript {
	if _, declared := a.Rule("salmon_transcript_counts"); !declared || a.Version() == bulkGeneFixtureVersion {
		return nil
	}
	return map[string]bulkTranscript{
		"salmon_transcript_counts": {
			"estimated_count", []string{"C", "A", "E", "D"},
			[]bundle.Exclusion{{Sample: "B", Evidence: []string{"star_mapping", "star_counts.s000002"}}},
		},
		"salmon_transcript_tpm": {"tpm", []string{"D", "B", "C", "E", "A"}, []bundle.Exclusion{}},
		"salmon_transcript_lengths": {
			"bp", []string{"E", "C", "B", "D"},
			[]bundle.Exclusion{{Sample: "A", Evidence: []string{"star_mapping", "star_counts.s000001"}}},
		},
	}
}

// Compile the three staged declarations together, only in a scratch copy.
// The pinned 28-file recording must fail before it can attest to this plan.
func testStagedBulkTranscripts(t *testing.T) {
	t.Helper()
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir)))
	const stage = "fixtures/transcripts/"
	wf := readFixture(t, dir, "workflow.yaml")
	rules := readFixture(t, dir, stage+"artifacts.yaml")
	const version = bulkGeneFixtureVersion + ".tx-test"
	wf = strings.Replace(wf, bulkGeneFixtureVersion, version, 1)
	writeFixture(t, dir, "workflow.yaml", strings.Replace(wf, "\nqc:\n", "\n"+rules+"qc:\n", 1))
	var dict, extra record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, stage+"formats.json")), &extra))
	dict["version"] = version
	maps.Copy(dict["formats"].(record), extra)
	writeFixture(t, dir, "dictionary.json", dict)
	preview := compilePack(t, dir, true)
	if compilePack(t, dir, true, "--write") != preview {
		t.Fatal("preview and written transcript declarations differ")
	}
	var out bytes.Buffer
	status := run([]string{"pack", "conformance", dir, "--json"}, &out)
	var report suiteReport
	requireOK(t, json.Unmarshal(out.Bytes(), &report))
	if status != 1 || report.OK || len(report.Cases) != 6 || report.Cases[0].Status != "pass" ||
		!slices.Equal(report.Cases[1].Issues, []string{"recorded Nextflow inputs differ"}) ||
		report.Cases[5].ID != "publication" || report.Cases[5].Status != "unverified" {
		t.Fatal("expected a new recording to be required", out.String())
	}
	a, plan, outputs, names := bulkOutputPlan(t, dir)
	if len(outputs) != 28 || len(plan.Members) != 31 {
		t.Fatal("unexpected recorded or staged inventory", len(outputs), len(plan.Members))
	}
	if _, err := plan.Select(names); err == nil {
		t.Fatal("accepted the old inventory without transcript matrices")
	}
	// Extend only the independent goldens, never the recording.
	for role := range bulkTranscripts(a) {
		path := "star_salmon/salmon.merged." + strings.TrimPrefix(role, "salmon_") + ".tsv"
		outputs = append(outputs, fixtureOutput{Output: path, Role: role, ArtifactID: role, Golden: "transcripts/" + path})
		names = append(names, path)
	}
	slices.SortFunc(outputs, func(x, y fixtureOutput) int { return strings.Compare(x.ArtifactID, y.ArtifactID) })
	checkBulkMatrices(t, a, plan, outputs, names)
}

func checkBulkTranscript(t *testing.T, tc bulkTranscript, item bundle.Artifact) {
	t.Helper()
	var columns []any
	for _, owner := range tc.published {
		columns = append(columns, record{"column": fmt.Sprintf("s%06d", owner[0]-'A'+1), "sample_id": owner})
	}
	var details record
	requireOK(t, json.Unmarshal(item.Details, &details))
	profile := strings.TrimPrefix(item.Role, "salmon_")
	if item.Profile != profile || item.Path != "results/star_salmon/salmon.merged."+profile+".tsv" ||
		item.Entity != "transcript" || item.Unit != tc.unit || item.Scaling != "none" ||
		!pack.EqualJSON(details, record{"id_column": "tx", "feature_id_policy": "preserve", "annotation_columns": []any{"tx", "gene_id"}, "sample_columns": columns}) {
		t.Fatal(item.Role, item.Unit, details)
	}
}

func checkBulkTranscriptEdits(t *testing.T, outputs []fixtureOutput, write func(int, string), observe func() (lifecycle.Observation, error)) {
	t.Helper()
	reject := func(role, defect string) lifecycle.Observation {
		t.Helper()
		o, err := observe()
		if err == nil || err.Error() != "invalid result evidence" || o.Phase != "qc" || len(o.Proofs.Proofs) != 0 || o.Proofs.Tables != nil {
			t.Fatal(role, defect, "expected QC rejection before sealing", err, o.Phase)
		}
		return o
	}
	for i, output := range outputs {
		if !strings.HasPrefix(output.Role, "salmon_transcript_") {
			continue
		}
		body := readFixture(t, bulkDir+"/fixtures", output.Golden)
		for _, edit := range []struct{ from, to string }{
			{"tx\t", "tx_id\t"}, {"T1\t", "T1.1\t"}, {"s000003", "s000006"},
		} {
			write(i, strings.Replace(body, edit.from, edit.to, 1))
			reject(output.Role, edit.to)
		}
		if output.Role == "salmon_transcript_counts" {
			const cases = bulkDir + "/fixtures/transcripts/cases"
			write(i, readFixture(t, cases, "reordered-counts.tsv"))
			reordered, err := observe()
			requireOK(t, err)
			checkTranscriptCounts(t, reordered, []string{"D", "E", "C", "A"}, nil)
			write(i, strings.NewReplacer("s000003", "s000004", "s000004", "s000003").Replace(body))
			reject(output.Role, "swapped labels")
			write(i, readFixture(t, cases, "missing-at-threshold.tsv"))
			checkTranscriptCounts(t, reject(output.Role, "missing C"), []string{"A", "E", "D"}, []string{"C"})
		}
		write(i, body)
	}
}

func checkTranscriptCounts(t *testing.T, obs lifecycle.Observation, published, unknown []string) {
	t.Helper()
	for _, m := range obs.Membership {
		if m.Role == "salmon_transcript_counts" && m.ID != nil && *m.ID == m.Role && slices.Equal(m.Published, published) && slices.Equal(m.Unknown, unknown) &&
			len(m.Trim) == 0 && len(m.Mapping) == 1 && m.Mapping[0].Sample == "B" && slices.Equal(m.Mapping[0].Evidence, []string{"star_mapping", "star_counts.s000002"}) {
			return
		}
	}
	t.Fatal("unexpected transcript counts membership", obs.Membership)
}
