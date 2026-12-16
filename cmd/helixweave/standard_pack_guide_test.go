package main

import (
	"encoding/json"
	"os"
	"os/exec"
	"reflect"
	"regexp"
	"strings"
	"testing"
)

// Replay the author's commands, including the compiler's opt-in file writes.
// The in-process compiler used by observationPack would bypass that step.
func TestStandardPackGuide(t *testing.T) {
	guide := readFixture(t, "../../docs/development", "first-standard-pack.md")
	blocks := regexp.MustCompile("(?ms)^```sh\n(.*?)^```$").FindAllStringSubmatch(guide, -1)
	if len(blocks) != 2 {
		t.Fatalf("expected the example and its negative control, got %d shell blocks", len(blocks))
	}
	t.Setenv("TMPDIR", t.TempDir())
	runBlock := func(index, exit int) string {
		t.Helper()
		cmd := exec.CommandContext(t.Context(), "sh", "-ec", blocks[index][1])
		cmd.Dir = "../.."
		cmd.Stderr = os.Stderr
		out, err := cmd.Output()
		if cmd.ProcessState == nil || cmd.ProcessState.ExitCode() != exit {
			t.Fatalf("block %d: want exit %d, got %v\n%s", index+1, exit, err, out)
		}
		return string(out)
	}
	work, positive, found := strings.Cut(runBlock(0, 0), "\n")
	if !found || work == "" {
		t.Fatal("missing temporary directory")
	}
	const example = "../../examples/first-count"
	decl := readFixture(t, work, "first-count/workflow.yaml")
	good := readFixture(t, work, "first-count/fixtures/conformance.json")
	if decl != readFixture(t, example, "workflow.yaml") || good != readFixture(t, example, "fixtures/conformance.json") {
		t.Fatal("the guide must use the standard declaration and expected results unchanged")
	}
	if !strings.Contains(decl, "qualification_tier: standard\n") || strings.Contains(decl, "\nhooks:") {
		t.Fatal("guide did not produce a standard Pack without hooks")
	}
	var cases []fixtureCase
	requireOK(t, decodeManifest([]byte(good), &cases))
	wantInputs := record{"config": record{}, "options": record{}, "samples": []any{
		record{"sample": "A", "fragments": json.Number("8")},
		record{"sample": "B", "fragments": json.Number("9")},
	}}
	if len(cases) != 1 || !reflect.DeepEqual(cases[0].Inputs, wantInputs) {
		t.Fatal("expected the two native sample rows A=8 and B=9")
	}
	t.Setenv("work", work)
	negative := runBlock(1, 1)
	golden := readFixture(t, "../../packs/sample-count", "fixtures/counts.tsv")
	if readFixture(t, work, "first-count/fixtures/counts.tsv") != golden || readFixture(t, work, "wrong/counts.tsv") != golden {
		t.Fatal("both cases must use the independent sample-count golden")
	}
	bad := readFixture(t, work, "wrong/conformance.json")
	if good == bad || strings.Replace(good, `"value": "17"`, `"value": "99"`, 1) != bad {
		t.Fatal("the negative control must change only the expected 17 to 99")
	}

	check := func(raw string, ok bool, result caseResult) {
		t.Helper()
		var report struct {
			suiteReport
			OK *bool `json:"ok"`
		}
		requireOK(t, json.Unmarshal([]byte(raw), &report))
		want := []caseResult{{ID: "locked-compile", Status: "pass", Issues: []string{}}, result}
		if report.Pack != "first-count" || report.OK == nil || *report.OK != ok || !reflect.DeepEqual(report.Cases, want) {
			t.Fatal(raw)
		}
	}
	check(positive, true, caseResult{ID: "two-samples", Status: "pass", Issues: []string{}})
	check(negative, false, caseResult{ID: "two-samples", Status: "fail", Issues: []string{"qc result differs from golden"}})
}
