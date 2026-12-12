//go:build faultinject

package fault_test

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Use the ordinary driver to produce a drained Attempt, including in the
// superseding-generation fixture, which has no equivalent G1 UI action.
func (f *fixture) observe(t *testing.T, sheet string, source pack.EvidenceSource) (run.Publication, error) {
	t.Helper()
	ctx := t.Context()
	i := f.publicationAttempt(t)
	must(t, f.local.Materialize(i, map[string][]byte{"samples.tsv": []byte(sheet)}))
	must(t, f.svc.ClaimAttempt(ctx, i, "worker", time.Now().Add(time.Minute)))
	must(t, f.svc.Launch(ctx, i, "worker"))
	for until := time.Now().Add(20 * time.Second); time.Now().Before(until); {
		must(t, f.svc.Reconcile(ctx, i.Run))
		st := f.state(t)
		if st.Phase == "verifying" {
			p := run.Publication{Run: i.Run, Attempt: i.Attempt, ID: "g1", Previous: st.Generation, Revision: st.Revision, Epoch: i.Epoch}
			v := run.VerificationInput{Pack: f.ast, Hooks: f.worker.Hooks, Tier: f.ast.Tier(), Anchors: []string{source.Path}, Outputs: []runner.TraceOutput{{Evidence: source}}, Samples: []byte(`{"samples":["A"]}`)}
			if f.ast.FileOutputs() {
				v.Anchors, v.Outputs = nil, nil
				samples, err := f.ast.SampleDocument(object{"samples": []any{object{"sample": "A"}}})
				must(t, err)
				v.Samples = samples
			}
			return f.svc.VerifyAndFreeze(ctx, f.disk, f.local, p, v)
		}
		time.Sleep(15 * time.Millisecond)
	}
	t.Fatal(f.state(t))
	return run.Publication{}, nil
}

func (f *fixture) changePack(t *testing.T, edits map[string][][2]string) {
	t.Helper()
	dir := t.TempDir()
	must(t, os.CopyFS(dir, os.DirFS("../../packs/sample-count")))
	for path, changes := range edits {
		name := filepath.Join(dir, path)
		b, err := os.ReadFile(name)
		must(t, err)
		text := string(b)
		if path == "workflow.yaml" {
			text, _, _ = strings.Cut(text, "hooks:\n")
		}
		for _, change := range changes {
			if !strings.Contains(text, change[0]) {
				t.Fatal(change)
			}
			text = strings.Replace(text, change[0], change[1], 1)
		}
		must(t, os.WriteFile(name, []byte(text), 0600))
	}
	old, err := os.ReadFile("../../packs/sample-count/upstream/count.py")
	must(t, err)
	script, err := os.ReadFile(filepath.Join(dir, "upstream/count.py"))
	must(t, err)
	decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	must(t, err)
	must(t, os.WriteFile(filepath.Join(dir, "workflow.yaml"), []byte(strings.Replace(string(decl), pack.Digest(old), pack.Digest(script), 1)), 0600))
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	must(t, err)
	defer root.Close()
	f.ast, err = pack.Compile(root)
	must(t, err)
	f.local.Site.Entry = filepath.Join(dir, f.ast.Entrypoint())
	f.local.FileOutputs = f.ast.FileOutputs()
}

func TestC3RejectedEvidencePreservesCurrent(t *testing.T) {
	for _, tc := range []struct{ name, reply string }{
		{"empty", `{"metrics": []}`}, {"wrong-value", `{"metrics": [dict(metrics[0], value="99")]}`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			f := newFixture(t)
			f.planCount(t, 17)
			g0 := f.frozen(t, "g0")
			must(t, f.svc.Publish(t.Context(), f.disk, g0))
			f.changePack(t, map[string][][2]string{"hooks/oneshot.py": {{`{"metrics": metrics}`, tc.reply}}})
			h := f.handler(t, nil)
			p, err := f.observe(t, "sample\tfragments\nA\t17\n", pack.EvidenceSource{ID: "counts", Role: "counts", Path: "counts.tsv"})
			if err == nil || p.Digest != "" || f.state(t).Attempt.Failure != "qc" || f.pointer(t) != "g0" || f.state(t).Generation != "g0" {
				t.Fatal(p, err, f.state(t))
			}
			for _, table := range []string{"run_generations", "run_artifacts", "run_qc_metrics"} {
				if f.count(t, "SELECT count(*) FROM "+table+" WHERE generation!='g0'") != 0 {
					t.Fatal("published", table)
				}
			}
			rec := response(h, f.request(t.Context(), "GET", "runs/"+p.Run+"/artifacts/counts/download?generation_id=g0", nil))
			checkResponse(t, rec, 200, "")
			w := rec.Body.String()
			if w != "g0-counts\n" {
				t.Fatalf("old bytes changed %q", w)
			}
		})
	}
}

func TestC6SampleMetrics(t *testing.T) {
	f := newFixture(t)
	engine := `print("owner\tfragments\toptional")
row, = rows
print(row["sample"], row["fragments"], "", sep="\t")
`
	f.changePack(t, map[string][][2]string{
		"upstream/count.py": {{`print("fragments")
print(sum(int(row["fragments"]) for row in rows))`, engine}},
		"workflow.yaml": {{"qualification_tier: qualified", "qualification_tier: standard"}, {"scope: run", "scope: sample"}},
		"dictionary.json": {
			{`"columns": [`, `"columns": [{"name":"owner","type":"string","unit":"id"},`},
			{`"unit": "count"}]`, `"unit": "count"},{"name":"optional","type":"integer","unit":"count"}]`},
			{`"owner_column": null`, `"owner_column":"owner"`},
			{`"scope": "run"`, `"scope":"sample"`},
			{`"metrics": {`, `"metrics": {"optional":{"source_role":"counts","selector":"counts","owner_column":"owner","value_column":"optional","quantity":"fragments","scope":"sample","unit":"count","denominator":null,"missing_policy":"missing"},`},
		},
	})
	f.planCount(t, 17)
	h := f.handler(t, nil)
	p, err := f.observe(t, "sample\tfragments\nA\t17\n", pack.EvidenceSource{ID: "table", Role: "counts", Path: "counts.tsv", Sample: "A"})
	must(t, err)
	must(t, f.svc.Publish(t.Context(), f.disk, p))
	verify := func() {
		t.Helper()
		metrics := f.api(t, h, "GET", "runs/"+p.Run+"/qc-metrics?generation_id=g1", nil)["metrics"].([]any)
		if len(metrics) != 2 {
			t.Fatal(metrics)
		}
		measured, missing := metrics[0].(object), metrics[1].(object)
		if measured["sample_id"] != "A" || measured["value"] != "17" || measured["source_artifact_id"] != "table" || missing["sample_id"] != "A" || missing["status"] != "missing" || missing["reason_code"] != "NOT_MEASURED" || missing["value"] != nil {
			t.Fatal(metrics)
		}
		if f.count(t, "SELECT count(*) FROM run_qc_metrics") != 1 || f.count(t, "SELECT count(*) FROM run_qc_metrics WHERE metric_id='sample/A/fragments' AND value_text='17' AND source_artifact_id='table'") != 1 {
			t.Fatal("projection changed owner or manufactured a value")
		}
	}
	verify()
	f.exec(t, "DELETE FROM run_qc_metrics")
	b, err := f.bundles(p.Run)
	must(t, err)
	for range 2 {
		must(t, f.db.Reindex(t.Context(), p.Run, p.ID, func(p run.Publication, pruned map[string]string) (run.Generation, error) {
			pin, e := b.Pin(p.ID)
			if e != nil {
				return run.Generation{}, e
			}
			defer pin.Close()
			return run.RetainedProjection(f.disk.Results, p, pin, pruned)
		}))
		verify()
	}
}
