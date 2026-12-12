package bundle

import (
	"encoding/json"
	"slices"
	"strings"
	"testing"
)

const selectedRules = `{"schema_version":"1.3","required_anchors":["note.txt"],"roles":{
"raw":{"scope":"sample","glob":"{sample}/chosen","cardinality":"one","when_config":{"filter":false}},
"filtered":{"scope":"sample","glob":"{sample}/chosen","cardinality":"one","when_config":{"filter":true}},
"lane":{"scope":"sample","glob":"{sample}/lane-*.bin","cardinality":"many"},
"note":{"scope":"run","glob":"note.txt","cardinality":"optional"},
"extra":{"scope":"experiment","glob":"exp/{experiment}.out*","cardinality":"optional"}
}}`

const selectedRows = `{"samples":["S","S","S1"],"owners":[
{"sample_id":"S","execution_token":"s000001","experiment_id":"E","reference_id":null},
{"sample_id":"S1","execution_token":"s000002","experiment_id":"E1","reference_id":null}],
"selection":{"references":{},"config":{"filter":true},"members":[
{"role":"lane","scope":"sample","owner":"S1","route_id":"lane","relative_path":"s000002/lane-2.bin"}]}}`

func TestOutputSelection(t *testing.T) {
	p, err := Plan([]byte(selectedRules), []byte(selectedRows))
	if err != nil || len(p.Members) != 4 || p.Members[0].Role != "filtered" {
		t.Fatal(p, err)
	}
	required := []string{"note.txt", "s000002/lane-2.bin", "s000002/chosen", "s000001/chosen"}
	selected, err := p.Select(required)
	if err != nil || !slices.Equal(selected, p.Members) {
		t.Fatal(selected, err)
	}
	extra := []string{"exp/E1.out1", "s000002/lane-1.bin", "exp/E.out1"}
	all := slices.Concat(required, extra)
	selected, err = p.Select(all)
	if err != nil || len(selected) != 7 || selected[0].Owner != "E" || selected[1].Owner != "E1" || selected[4].ID == selected[5].ID {
		t.Fatal(selected, err)
	}
	slices.Reverse(all)
	again, err := p.Select(all)
	if err != nil || !slices.Equal(selected, again) {
		t.Fatal(again, err)
	}
	for i := range required {
		if _, e := p.Select(slices.Delete(slices.Clone(required), i, i+1)); e == nil {
			t.Fatal("missing", i)
		}
	}
	for _, bad := range []string{"exp/E1.out2", "exp/unknown.out1", "s000001/lane-x/y.bin", "s000001/chosen", "s000003/chosen", "foreign", "../escape", "s000002/lane-*.bin"} {
		if _, e := p.Select(append(all, bad)); e == nil {
			t.Fatal("extra or duplicate", bad)
		}
	}
}

func TestSelectionClosed(t *testing.T) {
	numeric := strings.NewReplacer(`"filter":false`, `"filter":0`, `"filter":true`, `"filter":9007199254740992`).Replace(selectedRules)
	if _, err := Plan([]byte(numeric), []byte(strings.Replace(selectedRows, `"filter":true`, `"filter":9007199254740993`, 1))); err == nil {
		t.Fatal("rounded selector matched a different integer")
	}
	for name, change := range map[string][2]string{
		"missing-config":    {`"filter":true`, ``},
		"unknown-config":    {`"filter":true`, `"filter":true,"hidden":false`},
		"type":              {`"filter":true`, `"filter":"true"`},
		"route":             {`"route_id":"lane"`, `"route_id":"raw"`},
		"role":              {`"role":"lane"`, `"role":"note"`},
		"scope":             {`"scope":"sample"`, `"scope":"experiment"`},
		"owner":             {`"owner":"S1"`, `"owner":"S"`},
		"path":              {`s000002/lane`, `s000001/lane`},
		"missing-reference": {`"reference_id":null`, `"reference_id":"v1"`},
		"foreign-reference": {`"references":{}`, `"references":{"id":"unused"}`},
		"extra":             {`"references":{}`, `"references":{},"untrusted":null`},
		"selection-null":    {`"selection":`, `"selection":null,"x":`},
	} {
		t.Run(name, func(t *testing.T) {
			if _, err := Plan([]byte(selectedRules), []byte(strings.Replace(selectedRows, change[0], change[1], 1))); err == nil {
				t.Fatal("accepted invalid selection")
			}
		})
	}
	for name, change := range map[string][2]string{
		"file-prefix":     {"note.txt", "s000001"},
		"ambiguous-rule":  {"lane-*.bin", "*"},
		"same-condition":  {`"filter":false`, `"filter":true`},
		"unknown-field":   {`"filter":false`, `"filter":false,"other":123`},
		"empty-condition": {`"filter":false`, ``},
		"wrong-version":   {`"1.3"`, `"1.2"`},
	} {
		t.Run(name, func(t *testing.T) {
			if _, err := Plan([]byte(strings.ReplaceAll(selectedRules, change[0], change[1])), []byte(selectedRows)); err == nil {
				t.Fatal("accepted invalid rules")
			}
		})
	}
	// The same candidate would match E and E1. Never pick the first.
	p, err := Plan([]byte(strings.Replace(selectedRules, "{experiment}.out*", "{experiment}*", 1)), []byte(selectedRows))
	if err != nil {
		t.Fatal(err)
	}
	if _, e := p.Select([]string{"note.txt", "s000002/lane-2.bin", "s000002/chosen", "s000001/chosen", "exp/E1.out"}); e == nil {
		t.Fatal("ambiguous prefix")
	}
}

func TestSelectionVersionIsolation(t *testing.T) {
	for _, v := range []string{"1.0", "1.1", "1.2"} {
		d := `{"schema_version":"` + v + `","roles":{"x":{"scope":"run","cardinality":"one"`
		rows := `{"samples":["A"]`
		if v == "1.2" {
			d += `,"glob":"x"`
			rows += `,"owners":[{"sample_id":"A","execution_token":"s000001","experiment_id":null,"reference_id":null}]`
		}
		d += "}}"
		if v == "1.2" {
			d += `,"required_anchors":[]`
		}
		d += "}"
		if _, e := Plan([]byte(d), []byte(rows+"}")); e != nil {
			t.Fatal(v, e)
		}
		for _, val := range []string{"null", "{}", `{"filter":true}`} {
			if _, e := Plan([]byte(d), []byte(rows+`,"selection":`+val+"}")); e == nil {
				t.Fatal(v, val)
			}
			if _, e := Plan([]byte(strings.Replace(d, `"scope":`, `"when_config":`+val+`,"scope":`, 1)), []byte(rows+"}")); e == nil {
				t.Fatal(v, val)
			}
		}
	}
	var doc map[string]any
	if json.Unmarshal([]byte(selectedRows), &doc) != nil {
		t.Fatal("fixture")
	}
	selection := doc["selection"].(map[string]any)
	members := selection["members"].([]any)
	selection["members"] = slices.Concat(members, members)
	b, _ := json.Marshal(doc)
	if _, e := Plan([]byte(selectedRules), b); e == nil {
		t.Fatal("duplicate supplement")
	}
}

func TestSelectionLaneProof(t *testing.T) {
	// All variants have exactly the same ordered distinct owners.
	const original = `["S","S","S1"]`
	plan := func(rows string) OutputPlan {
		t.Helper()
		p, err := Plan([]byte(selectedRules), []byte(strings.Replace(selectedRows, original, rows, 1)))
		if err != nil {
			t.Fatal(err)
		}
		return p
	}
	h := header{Run: "run", Attempt: "attempt", Reference: json.RawMessage("null")}
	id := strings.Repeat("a", 64)
	e, err := BindEvidence(h.Run, h.Attempt, id, id, plan(original), nil)
	if err != nil {
		t.Fatal(err)
	}
	b, err := json.Marshal(e)
	if err != nil || !verifyProofs(b, h, plan(original), nil) {
		t.Fatal("legitimate repeated lane rejected", err)
	}
	for _, rows := range []string{`["S","S1"]`, `["S","S1","S"]`, `["S","S","S1","S"]`} {
		if verifyProofs(b, h, plan(rows), nil) {
			t.Fatal("unbound sample row sequence", rows)
		}
	}
}
