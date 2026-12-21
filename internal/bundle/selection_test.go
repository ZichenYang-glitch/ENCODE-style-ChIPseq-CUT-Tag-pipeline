package bundle

import (
	"encoding/json"
	"errors"
	"fmt"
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

func TestOptionalOutputParent(t *testing.T) {
	rules := strings.Replace(selectedRules, "exp/{experiment}.out*", "idr/{experiment}.out", 1)
	p, err := Plan([]byte(rules), []byte(selectedRows))
	if err != nil {
		t.Fatal(err)
	}
	// The watcher starts before a short rule can write its first file.
	if got := p.OutputParents(); !slices.Equal(got, []string{".", "idr", "s000001", "s000002"}) {
		t.Fatal("missing or duplicate result parents", got)
	}
	// Pre-arming the parent neither requires the output nor attests to it.
	if entries, err := p.Select([]string{"note.txt", "s000002/lane-2.bin", "s000002/chosen", "s000001/chosen"}); err != nil || len(entries) != 4 {
		t.Fatal("optional file became mandatory", entries, err)
	}
}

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

func TestRuleCardinality(t *testing.T) {
	const lane = "s000002/lane-2.bin"
	const suffix = "bae3e1f4fd8d71b3" // first eight SHA-256 bytes of lane
	const id = "lanes.s000002." + suffix
	const rows = `{"samples":["S","S1","S"],"owners":[
		{"sample_id":"S","execution_token":"s000001","experiment_id":"E","reference_id":null},
		{"sample_id":"S1","execution_token":"s000002","experiment_id":"` + suffix + `","reference_id":null}],
		"selection":{"config":{},"references":{},"members":[]}}`
	for _, tc := range []struct {
		name, role, scope, glob string
		anchors                 []string
		valid                   bool
	}{
		{"missing-run", id, "run", "required-*.bin", []string{lane}, false},
		{"missing-experiment", "lanes.s000002", "experiment", "{experiment}/required-*.bin", []string{lane, "E/required-A.bin"}, false},
		{"duplicate-id", id, "run", "required-*.bin", []string{lane, "required-A.bin"}, false},
		{"too-many", "needed", "run", "required-*.bin", []string{"required-A.bin", "required-B.bin"}, false},
		{"one-only", id, "run", "required-*.bin", []string{"required-A.bin"}, true},
		{"distinct-ids", "needed", "run", "required-*.bin", []string{lane, "required-A.bin"}, true},
		{"each-owner", "needed", "experiment", "{experiment}/required-*.bin", []string{lane, "E/required-A.bin", suffix + "/required-B.bin"}, true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			anchors, err := json.Marshal(tc.anchors)
			if err != nil {
				t.Fatal(err)
			}
			rules := fmt.Sprintf(`{"schema_version":"1.3","required_anchors":%s,"roles":{
				"lanes":{"scope":"sample","glob":"{sample}/lane-*.bin","cardinality":"many"},
				%q:{"scope":%q,"glob":%q,"cardinality":"one"}}}`, anchors, tc.role, tc.scope, tc.glob)
			plan, err := Plan([]byte(rules), []byte(rows))
			if !tc.valid {
				if !errors.Is(err, ErrInventory) {
					t.Fatalf("expected inventory rejection, got %v, members %+v", err, plan.Members)
				}
				return
			}
			if err != nil || len(plan.Members) != len(tc.anchors) {
				t.Fatal(err, plan.Members)
			}
			if got, err := plan.Select(tc.anchors); err != nil || !slices.Equal(got, plan.Members) {
				t.Fatal(err, got)
			}
			if tc.role == id {
				// Another lane may appear at extraction only if its ID is distinct.
				if _, err := plan.Select([]string{"required-A.bin", "s000002/lane-1.bin"}); err != nil {
					t.Fatal(err)
				}
				if _, err := plan.Select([]string{"required-A.bin", lane}); !errors.Is(err, ErrInventory) {
					t.Fatal("accepted duplicate final ID", err)
				}
			}
		})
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
			for _, field := range []string{"when_config", "read_groups"} {
				if _, e := Plan([]byte(strings.Replace(d, `"scope":`, `"`+field+`":`+val+`,"scope":`, 1)), []byte(rows+"}")); e == nil {
					t.Fatal(v, field, val)
				}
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
	e, err := (Analysis{}).Bind(h.Run, h.Attempt, id, id, plan(original), nil)
	if err != nil {
		t.Fatal(err)
	}
	b, err := json.Marshal(e)
	if err != nil || !(Analysis{}).verifyProofs(b, h, plan(original), nil) {
		t.Fatal("legitimate repeated lane rejected", err)
	}
	for _, rows := range []string{`["S","S1"]`, `["S","S1","S"]`, `["S","S","S1","S"]`} {
		if (Analysis{}).verifyProofs(b, h, plan(rows), nil) {
			t.Fatal("unbound sample row sequence", rows)
		}
	}
}

func TestProcessSelectionIsVersioned(t *testing.T) {
	const field = `"process":"PIPE:COUNT",`
	v14 := strings.Replace(selectedRules, "1.3", "1.4", 1)
	rules := strings.ReplaceAll(v14, `{"scope":`, "{"+field+`"scope":`)
	p, e := Plan([]byte(rules), []byte(selectedRows))
	if e != nil || len(p.Tasks) != 7 {
		t.Fatal(p.Tasks, e)
	}
	for _, r := range p.Tasks {
		if r.Process != "PIPE:COUNT" || r.Role == "raw" || r.Scope.Kind == "sample" && r.Tag != "s000001" && r.Tag != "s000002" || r.Scope.Kind == "experiment" && r.Tag != r.Scope.ID || r.Scope.Kind == "run" && r.Tag != "-" {
			t.Fatal(r)
		}
	}
	for _, bad := range []string{v14, strings.Replace(rules, field, "", 1), strings.Replace(rules, "1.4", "1.3", 1), strings.Replace(selectedRules, `{"scope":`, `{"process":null,"scope":`, 1), strings.Replace(rules, "PIPE:COUNT", "PIPE:.*", 1)} {
		if _, e := Plan([]byte(bad), []byte(selectedRows)); e == nil {
			t.Fatal("admitted invalid selector", bad)
		}
	}
}

func readbackLock(processes ...string) (header, TraceLock) {
	sum := traceDigest("fixture")
	var h header
	h.Pack.Lock = sum
	l := TraceLock{Version: 6, Pack: sum, Run: "run", Attempt: "now"}
	e, tr := &l.Execution, &l.Trace
	e.Engine, e.Version, e.Session, e.Mode, e.Executor, e.Site, e.Profile = "nextflow", "test", sum, "local", "local", "test", sum
	e.Isolation, e.Scope, e.Cleanup, e.Complete, e.Jobs = "subreaper_pgid", "local_controller", "drained", true, []string{}
	e.Cache.Envelope, e.Cache.Parent, e.Cache.Trace = sum, "prior", traceDigest("prior")
	tr.Runtime, tr.SHA, tr.Index, tr.Drain = "docker", sum, sum, sum
	for _, name := range processes {
		tr.Images = append(tr.Images, ProcessImage{name, sum})
	}
	return h, l
}

func task(id, process, tag string) Task {
	return Task{ProcessImage: ProcessImage{process, traceDigest("fixture")}, ID: id, Tag: tag, Hash: traceDigest(id)[:32],
		Status: "COMPLETED", Origin: "now", Exit: new(int), Attempt: 1, Sources: []string{}}
}

func TestRunOutputReadback(t *testing.T) {
	const contract = `{"schema_version":"1.8","required_anchors":[],"processes":{"A:STEP":"output","B:STEP":"output"},"roles":{
		"a":{"process":"A:STEP","scope":"run","run_tag":"s000001","task_path":"counts.tsv","glob":"A/counts.tsv","cardinality":"one"},
		"b":{"process":"B:STEP","scope":"run","run_tag":"s000001","task_path":"counts.tsv","glob":"B/counts.tsv","cardinality":"one"}}}`
	const rows = `{"samples":["S"],"owners":[{"sample_id":"S","execution_token":"s000001"}],"selection":{"references":{},"config":{},"members":[]}}`
	var d dictionary
	p, err := Plan([]byte(contract), []byte(rows))
	if err != nil || !d.decode([]byte(contract)) || len(p.Tasks) != 2 || len(p.Members) != 2 {
		t.Fatal(p, err)
	}
	h, l := readbackLock("A:STEP", "B:STEP")
	h.Run, h.Attempt, h.Reference = l.Run, l.Attempt, json.RawMessage("null")
	var files []Artifact
	for i, r := range p.Tasks {
		if r.Tag != "s000001" || r.Scope != (Scope{Kind: "run"}) || r.TaskPath != "counts.tsv" || r.Pattern != p.Members[i].Path || r.Pattern != r.Process[:1]+"/counts.tsv" {
			t.Fatal(r)
		}
		files = append(files, Artifact{Scope: r.Scope, PruneTarget: PruneTarget{Role: r.Role, ID: r.Role, Path: "results/" + r.Pattern, File: File{SHA256: traceDigest(r.Role), Size: 1}}})
	}
	a, b := task("1", "A:STEP", "s000001"), task("2", "B:STEP", "s000001")
	a.Sources, b.Sources = []string{"a"}, []string{"b"}
	a.Status, a.Origin = "CACHED", "prior"
	l.Execution.Cache.Keys = []string{l.ReuseKey(a, map[string]File{"a": files[0].File})}
	check := func(want bool) {
		t.Helper()
		l.Trace.Tasks = []Task{b, a}
		l.Evidence, err = (Analysis{}).Bind(l.Run, l.Attempt, l.Receipt(), h.Pack.Lock, p, files)
		raw, e := json.Marshal(l)
		if err != nil || e != nil || d.verifyTrace(raw, h, p, files, Manifest{}) != want {
			t.Fatal("unexpected task ownership", l.Trace.Tasks, err, e)
		}
	}
	check(true)
	native := l.Trace.Index
	l.Trace.IndexSource = "trace"
	check(false)
	l.Trace.Index = ""
	check(true)
	l.Trace.IndexSource = ""
	check(false)
	l.Trace.Index = native

	evidence, err := json.Marshal(l.Evidence)
	if err != nil || !(Analysis{}).verifyProofs(evidence, h, p, files) {
		t.Fatal("original proof", err)
	}
	changed, err := Plan([]byte(strings.Replace(contract, `"counts.tsv"`, `"other.tsv"`, 1)), []byte(rows))
	if err != nil || (Analysis{}).verifyProofs(evidence, h, changed, files) {
		t.Fatal("source not frozen", err)
	}
	a.Sources, b.Sources = b.Sources, a.Sources
	check(false)
	a.Sources, b.Sources = b.Sources, a.Sources
	b.Tag = "-"
	check(false)
	b.Tag = a.Tag
	a.Origin = "other"
	check(false)
	a.Origin = "prior"
	l.Version = 5
	check(false)
	// Each option is independent. Missing task_path follows the destination,
	// and a missing run_tag retains the untagged selector.
	mixed := strings.Replace(contract, `"run_tag":"s000001",`, "", 1)
	mixed = strings.Replace(mixed, `"task_path":"counts.tsv","glob":"B/counts.tsv"`, `"glob":"B/counts.tsv"`, 1)
	defaults, err := Plan([]byte(mixed), []byte(rows))
	if err != nil || len(defaults.Tasks) != 2 || defaults.Tasks[0].Tag != "-" || defaults.Tasks[0].TaskPath != "counts.tsv" ||
		defaults.Tasks[1].Tag != "s000001" || defaults.Tasks[1].TaskPath != "" {
		t.Fatal(defaults.Tasks, err)
	}
	if _, err := Plan([]byte(strings.ReplaceAll(contract, "s000001", strings.Repeat("x", 127))), []byte(rows)); err != nil {
		t.Fatal(err)
	}
	for _, edit := range [][2]string{
		{`"counts.tsv"`, `null`}, {`"counts.tsv"`, `".hidden/file"`}, {`"counts.tsv"`, `"*.tsv"`},
		{`"s000001"`, `null`}, {`"s000001"`, `"{sample}"`}, {"A/counts.tsv", "B/counts.tsv"},
		{"s000001", strings.Repeat("x", 128)},
		{`"1.8","required_anchors":[],"processes":{"A:STEP":"output","B:STEP":"output"}`, `"1.4","required_anchors":[]`},
	} {
		if _, err := Plan([]byte(strings.Replace(contract, edit[0], edit[1], 1)), []byte(rows)); err == nil {
			t.Fatal("accepted", edit)
		}
	}
	single := strings.NewReplacer(`,"B:STEP":"output"`, "", `"process":"B:STEP"`, `"process":"A:STEP"`).Replace(contract)
	const second = `"scope":"run","run_tag":"s000001","task_path":"counts.tsv","glob":"B/counts.tsv"`
	for _, other := range []string{
		second,
		`"scope":"run","run_tag":"s000001","glob":"*.tsv/child"`,
		`"scope":"sample","glob":"{sample}.tsv"`,
	} {
		rules := strings.Replace(single, second, other, 1)
		if _, err := Plan([]byte(rules), []byte(rows)); err == nil {
			t.Fatal("ambiguous task accepted", other)
		}
	}
}

func TestTaggedAuxiliaryReadback(t *testing.T) {
	const contract = `{"schema_version":"1.8","required_anchors":[],"processes":{
		"JOIN":"output","PREP":{"auxiliary_tag":"s000001"},"A:STEP":{"auxiliary_tag":"{sample}","when_config":{"filter":true}},
		"B:STEP":{"auxiliary_tag":"{sample}","when_config":{"filter":false}}},
		"roles":{"note":{"process":"JOIN","scope":"run","glob":"note.txt","cardinality":"optional"}}}`
	var d dictionary
	var s samples
	if !d.decode([]byte(contract)) || !decodeDocument([]byte(selectedRows), &s) {
		t.Fatal("bad test inputs")
	}
	s.Selection.value.Members = []Member{}
	p, err := d.plan(s)
	if err != nil {
		t.Fatal(err)
	}
	h, l := readbackLock("JOIN", "PREP", "A:STEP", "B:STEP")
	e, tr := &l.Execution, &l.Trace
	out, fixed := task("1", "JOIN", "-"), task("2", "PREP", "s000001")
	a, b := task("3", "A:STEP", "s000001"), task("4", "A:STEP", "s000002")
	a.Status, a.Origin = "CACHED", "prior"
	e.Cache.Keys = []string{l.ReuseKey(a, map[string]File{})}
	check := func(want bool, rows ...Task) {
		t.Helper()
		tr.Tasks = rows
		l.Evidence.Receipt = l.Receipt()
		raw, err := json.Marshal(l)
		if err != nil || d.verifyTrace(raw, h, p, nil, Manifest{}) != want {
			t.Fatalf("expected acceptance %t for %v: %v", want, rows, err)
		}
	}
	check(true, out, fixed, b, a)
	check(true, out, a, b, fixed)
	check(true, out, a)
	check(false, fixed, a)
	check(false, out, a, task("5", a.Process, a.Tag))
	check(false, out, a, task("5", "B:STEP", b.Tag))
	check(false, out, a, task("5", "PREP", "-"))
	check(false, out, a, task("5", b.Process, "s000003"))
	fixed.Sources = []string{"note"}
	check(false, out, a, fixed)
	e.Cache.Parent = "another"
	check(false, out, a)
	e.Cache.Parent = "prior"
	a.Process = fixed.Process // Same tag and image, different declaring process.
	check(false, out, a)
	a.Process = b.Process
	a.Tag = b.Tag // A valid token, but the reuse key binds the original one.
	check(false, out, a)
}

func TestTraceInventoryExcludesHiddenMembers(t *testing.T) {
	rules := strings.NewReplacer("1.3", "1.4", `{"scope":`, `{"process":"COUNT","scope":`, "lane-*.bin", "*.bin").Replace(selectedRules)
	p, e := Plan([]byte(rules), []byte(selectedRows))
	if e != nil {
		t.Fatal(e)
	}
	names := []string{"note.txt", "s000002/lane-2.bin", "s000002/chosen", "s000001/chosen"}
	if _, err := p.Select(append(names, "s000001/also.bin")); err != nil {
		t.Fatal(err)
	}
	if _, err := p.Select(append(names, "s000001/.command.bin")); err == nil {
		t.Fatal("wildcard accepted hidden file")
	}
	for _, bad := range []string{".command.sh", ".command.*", "sub/.private/note.txt"} {
		if _, err := Plan([]byte(strings.ReplaceAll(rules, "note.txt", bad)), []byte(selectedRows)); err == nil {
			t.Fatal(bad)
		}
	}
}

// A valid experiment ID must fit even when the role and separator carry
// the combined ID over the wire limit. Keep the original scope and path.
func TestLongExperimentArtifactID(t *testing.T) {
	const role = "idr_reproducibility_summary"
	rules := []byte(strings.Replace(selectedRules, `"extra"`, `"`+role+`"`, 1))
	for _, size := range []int{100, 101, 128} {
		exp := strings.Repeat("E", size)
		rows := []byte(strings.Replace(selectedRows, `"E1"`, `"`+exp+`"`, 1))
		name := "exp/" + exp + ".out1"
		selectFiles := func() string {
			t.Helper()
			p, err := Plan(rules, rows)
			if err != nil {
				t.Fatalf("plan for %d-byte experiment: %v", size, err)
			}
			all, err := p.Select([]string{"note.txt", "s000002/lane-2.bin", "s000002/chosen", "s000001/chosen", "exp/E.out1", name})
			if err != nil {
				t.Fatal(err)
			}
			for _, f := range all {
				if f.Path == name && f.Owner == exp && f.Role == role && f.Kind == "experiment" && artifactID.MatchString(f.ID) {
					return f.ID
				}
			}
			t.Fatal("lost experiment identity")
			return ""
		}
		id := selectFiles()
		if id != selectFiles() || size == 100 && id != role+"."+exp {
			t.Fatal("unstable artifact ID", size, id)
		}
	}
}
