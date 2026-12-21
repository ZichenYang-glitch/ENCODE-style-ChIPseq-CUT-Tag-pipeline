package bundle

import (
	"encoding/json"
	"fmt"
	"maps"
	"slices"
	"strings"
	"testing"
)

const internalContract = `{"schema_version":"1.10","internal_images":["COUNT","POOL"],"required_anchors":["total.tsv"],
"roles":{
  "item":{"scope":"sample","process":"COUNT","glob":"{sample}.tsv","cardinality":"one","format_profile":"value","artifact_role":null},
  "sum":{"scope":"run","process":"JOIN","run_tag":"batch","task_path":"value.tsv","glob":"total.tsv","cardinality":"one","format_profile":"value","artifact_role":null},
  "off":{"scope":"run","process":"INACTIVE","glob":"off.tsv","cardinality":"one","when_config":{"extra":true},"format_profile":"value","artifact_role":null}},
"formats":{"value":{"media_type":"text/tab-separated-values","encoding":"identity","visibility":"public","entity_level":"record",
  "unit":"count","scaling":"none","reader":"tsv","columns":[{"name":"owner","type":"string","unit":"id"},{"name":"n","type":"integer","unit":"count"}]}},
"metrics":{
  "per_sample":{"scope":"sample","source_role":"item","selector":"item","quantity":"count","unit":"count","owner_column":"owner","value_column":"n","missing_policy":"required"},
  "total":{"scope":"run","source_role":"sum","selector":"sum","quantity":"count","unit":"count","owner_column":null,"value_column":"n","missing_policy":"required"}},
"tracks":[],"handoffs":[]}`

const internalRows = `{"samples":["A","B"],"owners":[{"sample_id":"A","execution_token":"s000001"},{"sample_id":"B","execution_token":"s000002"}],
"selection":{"references":{},"config":{"extra":false},"members":[]}}`

func TestInternalImageContract(t *testing.T) {
	plan := func(raw string) OutputPlan {
		t.Helper()
		p, err := Plan([]byte(raw), []byte(internalRows))
		if err != nil {
			t.Fatal(err)
		}
		return p
	}
	p := plan(internalContract)
	want := map[string]string{"COUNT": "output", "INACTIVE": "output", "JOIN": "output", "POOL": "internal"}
	if !maps.Equal(p.Processes, want) || !slices.Equal(p.InternalImages, []string{"COUNT", "POOL"}) ||
		p.ProcessesSHA != traceDigest(want) || len(p.Tasks) != 3 || p.Tasks[2].Tag != "batch" || p.Tasks[2].TaskPath != "value.tsv" {
		t.Fatal(p)
	}
	const images = `"internal_images":["COUNT","POOL"],`
	for _, bad := range []string{"", `"internal_images":null,`, `"internal_images":[],`, `"internal_images":["COUNT","COUNT"],`,
		`"internal_images":["bad-name"],`, `"internal_images":["FILE:key"],`, images + `"processes":null,`, images + `"processes":{"COUNT":"output"},`} {
		if CheckContract([]byte(strings.Replace(internalContract, images, bad, 1))) == nil {
			t.Errorf("accepted declaration %q", bad)
		}
	}
	legacy := strings.Replace(internalContract, "1.10", "1.8", 1)
	processes := `"processes":{"COUNT":"output","JOIN":"output","INACTIVE":"output","POOL":"image_only"},`
	for _, bad := range []string{legacy, strings.Replace(legacy, images, processes+images, 1),
		strings.Replace(legacy, images, strings.Replace(processes, "image_only", "internal", 1), 1)} {
		if CheckContract([]byte(bad)) == nil {
			t.Error("legacy contract acquired internal task semantics")
		}
	}
	keys := []string{"COUNT", "JOIN", "INACTIVE"}
	for i := 0; i < 4093; i++ {
		keys = append(keys, fmt.Sprintf("K%d", i))
	}
	replaceKeys := func() string {
		raw, _ := json.Marshal(keys)
		return strings.Replace(internalContract, `["COUNT","POOL"]`, string(raw), 1)
	}
	if len(plan(replaceKeys()).Processes) != 4096 {
		t.Fatal("binding limit")
	}
	keys[0] = "NEW"
	if CheckContract([]byte(replaceKeys())) == nil {
		t.Fatal("union exceeds 4096")
	}
}

func TestInternalImageDeliveryContract(t *testing.T) {
	const validation = `"validation":{"driver":"nextflow","validator_id":"helixweave-tables","validator_version":"1","reference_required":false},`
	decl := "{" + validation + strings.Replace(internalContract[1:], `"artifact_role":null`, `"artifact_role":"primary_result"`, 1)
	rows := strings.NewReplacer(`"sample_id"`, `"paired":false,"sample_id"`, `"references":{}`, `"reference_labels":{},"references":{}`).Replace(internalRows)
	var d dictionary
	if !d.decode([]byte(decl)) || !d.tables() || !d.delivery() || !d.traced() {
		t.Fatal("lost table or handoff contract")
	}
	if _, err := Plan([]byte(decl), []byte(rows)); err != nil {
		t.Fatal(err)
	}
	for _, bad := range []string{
		strings.Replace(decl, "nextflow", "custom", 1),
		strings.Replace(decl, `"driver"`, `"qc_hook_sha256":"`+traceDigest("hook")+`","driver"`, 1),
	} {
		if CheckContract([]byte(bad)) == nil {
			t.Fatal("accepted non-standard validation")
		}
	}
}

func TestInternalImageReadback(t *testing.T) {
	p, err := Plan([]byte(internalContract), []byte(internalRows))
	if err != nil {
		t.Fatal(err)
	}
	h, l := readbackLock("COUNT", "JOIN", "POOL", "INACTIVE")
	l.Version, l.Generation, h.Pack.Tier = 7, "g1", "standard"
	h.Run, h.Attempt, h.Generation, h.Kind, h.Version = l.Run, l.Attempt, l.Generation, "BundleHandoff", "1.0"
	h.Reference = json.RawMessage("null")
	h.Documents = map[string]File{}
	l.Trace.Images[1].Image = traceDigest("join")
	l.Trace.Images[2].Image = traceDigest("pool")
	a, b, total := task("1", "COUNT", "s000001"), task("2", "COUNT", "s000002"), task("3", "JOIN", "batch")
	total.Image = l.Trace.Images[1].Image
	a.Sources, b.Sources, total.Sources = []string{"item.s000001"}, []string{"item.s000002"}, []string{"sum"}
	first, second, pool := task("4", "NEW:STEP", "-"), task("5", "NEW:STEP", "-"), task("6", "POOL", "-")
	pool.Image = l.Trace.Images[2].Image
	second.Status, second.Origin = "CACHED", "prior"
	l.Execution.Cache.Keys = []string{l.ReuseKey(second, map[string]File{})}
	root := newFixture(t).work
	if err := root.EnsureDir("results"); err != nil {
		t.Fatal(err)
	}
	m := Manifest{Version: "1.0", Files: map[string]File{}, Tracks: json.RawMessage("[]")}
	write := func(name string, data string) File {
		t.Helper()
		file, err := digest(strings.NewReader(data))
		if err != nil {
			t.Fatal(err)
		}
		if err := root.Write(name, strings.NewReader(data), true); err != nil {
			t.Fatal(err)
		}
		m.Files[name] = file
		return file
	}
	encode := func(v any) string {
		t.Helper()
		raw, err := json.Marshal(v)
		if err != nil {
			t.Fatal(err)
		}
		return string(raw)
	}
	var files []Artifact
	for i, item := range p.Members {
		name := "results/" + item.Path
		f := write(name, "owner\tn\n"+[]string{"s000001\t8", "s000002\t9", "batch\t17"}[i]+"\n")
		files = append(files, Artifact{PruneTarget: PruneTarget{ID: item.ID, Role: item.Role, Path: name, File: f}, Scope: Scope{item.Kind, item.Owner},
			Profile: "value", Media: "text/tab-separated-values", Encoding: "identity", Entity: "record", Unit: "count", Scaling: "none"})
	}
	setContract := func(raw string) {
		h.Documents["result-contract.json"] = write("result-contract.json", raw)
		l.Dictionary = h.Documents["result-contract.json"].SHA256
	}
	setContract(internalContract)
	h.Documents["samples.json"] = write("samples.json", internalRows)
	h.Documents["artifacts.json"] = write("artifacts.json", encode(map[string]any{"artifacts": files}))
	var d dictionary
	if !d.decode([]byte(internalContract)) {
		t.Fatal("dictionary")
	}
	metrics, err := d.measure(root, ".", files, p, nil, &Analysis{})
	if err != nil || len(metrics) != 3 || metrics[0].Value != "8" || metrics[1].Value != "9" || metrics[2].Value != "17" {
		t.Fatal(metrics, err)
	}
	// Reseal each mutation so failures exercise attribution, not stale digests.
	check := func(want bool, rows ...Task) {
		t.Helper()
		l.Trace.Tasks = rows
		for i := range rows {
			rows[i].Source = l.TaskSource(rows[i])
		}
		l.Evidence, err = (Analysis{}).Bind(l.Run, l.Attempt, l.Receipt(), l.Pack, p, files)
		if err != nil {
			t.Fatal(err)
		}
		h.Documents["qc.json"] = write("qc.json", encode(map[string]any{"kind": "QC", "schema_version": "1.0", "metrics": metrics}))
		write("bundle.json", encode(h))
		write("lock.json", encode(l))
		if err := root.Write("manifest.json", strings.NewReader(encode(m)), true); err != nil {
			t.Fatal(err)
		}
		result := (Verifier{ExpectedManifest: traceDigest(m)}).Verify(root)
		if result.OK != want {
			t.Fatalf("want %t for %+v: %v", want, rows, result.Issues)
		}
	}
	check(true, second, a, first, b, pool, total)
	check(true, b, a, total, second)
	check(false, a, b, second)
	check(false, a, total, second)
	check(false, a, b, total, second, task("7", "COUNT", "s000003"))
	check(false, a, b, total, second, task("7", "COUNT", a.Tag))
	check(false, a, b, total, second, task("7", "INACTIVE", "-"))
	check(false, a, b, total, second, task("7", "POOL", "-"))
	a.Sources, b.Sources = b.Sources, a.Sources
	check(false, a, b, total, second)
	a.Sources, b.Sources = b.Sources, a.Sources
	for _, change := range []func(*Task){
		func(row *Task) { row.Image = total.Image }, func(row *Task) { row.Image = traceDigest("unknown") },
		func(row *Task) { row.Process = "bad-name" }, func(row *Task) { row.Tag = "sample" },
		func(row *Task) { row.Sources = nil }, func(row *Task) { row.Sources = a.Sources },
		func(row *Task) { row.ID = a.ID }, func(row *Task) { row.Hash = a.Hash },
	} {
		row := first
		change(&row)
		check(false, a, b, total, second, row)
	}
	second.Origin = "other"
	check(false, a, b, total, second)
	second.Origin = "prior"
	l.Execution.Cache.Keys = []string{}
	check(false, a, b, total, second)
	l.Execution.Cache.Parent, l.Execution.Cache.Trace = "", ""
	check(true, a, b, total, first, pool)
	check(true, a, b, total)
	first.Image = pool.Image
	check(true, first, a, b, total)
	// Removing permission to share COUNT leaves every image and mode in
	// place. The original frozen plan must still detect the difference.
	changed := strings.Replace(internalContract, `["COUNT","POOL"]`, `["POOL"]`, 1)
	setContract(changed)
	check(false, a, b, total)
	setContract(internalContract)
	l.Version = 6
	check(false, a, b, total)
	l.Version = 7
	h.Pack.Tier = "qualified"
	check(false, a, b, total)
	h.Pack.Tier = "standard"
	metrics[2].Value = "99"
	check(false, a, b, total)
	metrics[2].Value = "17"

	// Optional source identity still binds every task with lock 7.
	l.Execution.Source = &SourceIdentity{Commit: strings.Repeat("a", 40), Entry: traceDigest("entry")}
	withSource := `{"source":` + encode(l.Execution.Source) + "," + internalContract[1:]
	setContract(withSource)
	p, err = Plan([]byte(withSource), []byte(internalRows))
	if err != nil {
		t.Fatal(err)
	}
	check(true, first, a, b, total)
	l.Execution.Source.Entry = traceDigest("wrong")
	check(false, first, a, b, total)

	// A historical image-only binding never permits a task to appear.
	legacy := strings.NewReplacer("1.10", "1.8", `"internal_images":["COUNT","POOL"]`,
		`"processes":{"COUNT":"output","JOIN":"output","INACTIVE":"output","POOL":"image_only"}`).Replace(internalContract)
	setContract(legacy)
	p, err = Plan([]byte(legacy), []byte(internalRows))
	if err != nil {
		t.Fatal(err)
	}
	l.Version, l.Execution.Source = 6, nil
	check(true, a, b, total)
	check(false, a, b, total, pool)
}
