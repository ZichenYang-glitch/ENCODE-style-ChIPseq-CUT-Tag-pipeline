package main

import (
	"bytes"
	"encoding/json"
	"os"
	"strings"
	"testing"
)

func TestConformanceFixtureFields(t *testing.T) {
	dir := t.TempDir()
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	for _, tc := range []struct{ name, doc, first, second string }{
		{"sample", `[{@}]`, `"inputs":{"sample":"X"}`, `"INPUTS":{"sample":"B"}`},
		{"plan", `[{"plan_files":{@}}]`, `"parameters":"other"`, `"PARAMETERS":"plan/params.json"`},
		{"reference", `[{"reference":{@}}]`, `"Name":"a"`, `"name":"b"`},
		{"member", `[{"references":[{"members":[{@}]}]}]`, `"sha256":"a"`, `"SHA256":"b"`},
		{"metadata", `[{"reference":{"members":[{@}]}}]`, `"metadata":{"kind":"a"}`, `"Metadata":{"kind":"b"}`},
		{"slot", `[{"reference":{"slots":{"X":{@}}}}]`, `"kind":"file"`, `"Kind":"prefix"`},
		{"sidecar", `[{@}]`, `"publication":"missing"`, `"PUBLICATION":"pub.json"`},
		{"inline", `[{@}]`, `"results":{"qc":{}}`, `"RESULTS":{"plan":{}}`},
		{"custom", `[{"engine":{@}}]`, `"role":"a"`, `"ROLE":"b"`},
		{"attempt", `{"engine":{"nextflow":{@}}}`, `"attempt_id":"x"`, `"ATTEMPT_ID":"y"`},
		{"receipt", `{"engine":{"nextflow":{@}}}`, `"receipt_sha256":"a"`, `"RECEIPT_SHA256":"b"`},
		{"output", `{"engine":{"outputs":[{@}]}}`, `"artifact_id":"a"`, `"ARTIFACT_ID":"b"`},
		{"golden", `{"engine":{"outputs":[{@}]}}`, `"golden":"a"`, `"GOLDEN":"b"`},
		{"expected", `{@}`, `"results":{"qc":{"value":99}}`, `"RESULTS":{"qc":{"value":12}}`},
		{"escaped", `{@}`, `"engine":{}`, `"\u0045ngine":{}`},
		{"identical", `[{@}]`, `"case_id":"x"`, `"Case_ID":"x"`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			check := func(fields string, valid bool) {
				t.Helper()
				var dst any = new(fixturePublication)
				if tc.doc[0] == '[' {
					dst = new([]fixtureCase)
				}
				writeFixture(t, dir, "fixture.json", strings.Replace(tc.doc, "@", fields, 1))
				if err := readFixtureJSON(root, "fixture.json", dst); (err == nil) != valid {
					t.Fatalf("fields %s, expected valid=%t, got %v", fields, valid, err)
				}
			}
			check(tc.first, true)
			check(tc.second, true)
			check(tc.first+","+tc.second, false)
			check(tc.second+","+tc.first, false)
		})
	}
}

func TestConformanceFixtureData(t *testing.T) {
	dir := t.TempDir()
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	const file = "conformance.json"
	writeFixture(t, dir, file, `[{
		"inputs":{"A":9007199254740993,"a":3.00000000000000001},
		"engine_params":{"Key":1e-1000,"key":1e1000},
		"results":{"qc":{"Rate":2.50,"rate":2.5}},
		"references":[{"Name":"first","Members":[]},{"name":"second","members":[]}]
	}]`)
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(root, file, &cases))
	c := cases[0]
	if c.References[0].Name != "first" || c.References[1].Name != "second" {
		t.Fatal(c.References)
	}
	for _, tc := range []struct {
		data      any
		key, a, b string
	}{
		{c.Inputs, "A", "9007199254740993", "3.00000000000000001"},
		{c.EngineParams, "Key", "1e-1000", "1e1000"},
		{c.Results["qc"], "Rate", "2.50", "2.5"},
	} {
		data := tc.data.(record)
		if len(data) != 2 || data[tc.key] != json.Number(tc.a) || data[strings.ToLower(tc.key)] != json.Number(tc.b) {
			t.Fatal("altered data keys or number", data)
		}
	}
	for _, invalid := range []string{
		`[{"caseid":"x"}]`, `[{"case-id":"x"}]`, `[{"inputs":{"x":1,"x":2}}]`,
		`[{"inputs":` + strings.Repeat("[", 101) + strings.Repeat("]", 101) + `}]`,
	} {
		writeFixture(t, dir, file, invalid)
		if readFixtureJSON(root, file, &cases) == nil {
			t.Fatal("accepted invalid document", invalid)
		}
	}
}

func TestConformanceUnknownResult(t *testing.T) {
	for _, tc := range []struct{ pack, file, verb string }{
		{bulkDir, "publication.json", "QC"},
		{"../../packs/sample-count", "conformance.json", "not_a_verb"},
	} {
		t.Run(tc.verb, func(t *testing.T) {
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(tc.pack+"/fixtures")))
			var doc any
			requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, tc.file)), &doc))
			entry := doc
			if cases, ok := doc.([]any); ok {
				entry = cases[0]
			}
			entry.(record)["results"].(record)[tc.verb] = false
			writeFixture(t, dir, tc.file, doc)
			var out bytes.Buffer
			status := run([]string{"pack", "conformance", tc.pack, "--fixtures", dir, "--json"}, &out)
			var report suiteReport
			requireOK(t, json.Unmarshal(out.Bytes(), &report))
			if status != 1 || report.OK || !strings.Contains(out.String(), "unknown fixture result verb") {
				t.Fatal(status, out.String())
			}
		})
	}
}

func TestReferenceDeployment(t *testing.T) {
	dir := t.TempDir()
	file := dir + "/deployment.json"
	var original, restored deployment
	original.Hooks.Processes.Grace = 123456789
	writeFixture(t, dir, "deployment.json", original)
	requireOK(t, loadConfig(file, &restored))
	if restored.Hooks.Processes.Grace != original.Hooks.Processes.Grace {
		t.Fatal("changed process grace period")
	}
	for _, raw := range []string{
		`{"Reference":{},"reference":{}}`,
		`{"References":[{"members":[{"metadata":{"key":"A"},"Metadata":{"key":"B"}}]}]}`,
		`{"Reference":{"members":[{"metadata":{"key":"A","key":"B"}}]}}`,
		`{"Reference":{"derived_params":{"enabled":true}}}`,
	} {
		writeFixture(t, dir, "deployment.json", raw)
		if loadConfig(file, &deployment{}) == nil {
			t.Fatal("accepted conflicting reference", raw)
		}
	}
}
