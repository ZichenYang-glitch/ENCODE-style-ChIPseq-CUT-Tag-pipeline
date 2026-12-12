//go:build faultinject

package fault_test

import (
	"bytes"
	"encoding/json"
	"errors"
	"io/fs"
	"os"
	"path/filepath"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Change the stored plan on either side of Reserve. No engine may see it.
func TestC3FrozenOwners(t *testing.T) {
	for _, target := range []string{"samples", "sheet", "references", "added", "missing", "renamed", "params", "anchor-added", "anchor-missing", "anchor-replaced", "anchor-duplicate", "argv", "whitespace", "site"} {
		t.Run(target, func(t *testing.T) {
			f := newFixture(t)
			f.changePack(t, map[string][][2]string{"workflow.yaml": {
				{"driver: custom", "driver: custom\n  output_mode: files"},
				{"qualification_tier: qualified", "qualification_tier: standard"},
				{"required_anchors: [counts.tsv]", "required_anchors: [counts.tsv, other.tsv]"},
				{"  artifacts:", "  artifacts:\n    - {role: other, glob: other.tsv, scope: run, cardinality: one, format_profile: counts-v1}"},
			}})
			f.handler(t, nil)
			f.worker.Local.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/site.json"}
			f.planned(t)
			id, ctx := f.start.Run, t.Context()
			path := "locks/" + id + "/plan.json"
			raw, err := pack.Read(f.local.DB, path, 16<<20)
			must(t, err)
			var p run.Plan
			must(t, json.Unmarshal(raw, &p))
			alter := func(b []byte) []byte { return bytes.ReplaceAll(b, []byte("s000001"), []byte("s000002")) }
			switch target {
			case "argv":
				p.Argv = append(p.Argv, "--extra")
			case "whitespace":
				p.Inputs["site.json"] = append(p.Inputs["site.json"], ' ')
			case "added":
				p.Inputs["undeclared.tsv"] = []byte("unapproved")
			case "missing":
				delete(p.Inputs, "site.json")
			case "renamed":
				p.Inputs["other.json"] = p.Inputs["site.json"]
				delete(p.Inputs, "site.json")
			case "params":
				p.Inputs["site.json"] = []byte("{}")
			case "anchor-added":
				p.Anchors = append(p.Anchors, "extra.tsv")
			case "anchor-missing":
				p.Anchors = p.Anchors[:1]
			case "anchor-replaced":
				p.Anchors[1] = "extra.tsv"
			case "anchor-duplicate":
				p.Anchors[1] = p.Anchors[0]
			case "samples":
				p.Samples = alter(p.Samples)
			case "sheet":
				p.Inputs["samples.tsv"] = alter(p.Inputs["samples.tsv"])
			case "references":
				p.References = []byte("[{}]")
			}
			write := func(b []byte) { must(t, f.disk.Control.Write(path, bytes.NewReader(b), true)) }
			start := func() (run.Intent, error) {
				return f.worker.Start(ctx, f.user, id, "start", "", "", f.start.Revision)
			}
			program := f.local.Site.Program
			drift := func() {
				if target == "site" {
					// The public command stays unchanged across site revisions.
					f.local.Site.Program = "/replacement" + program
				} else {
					write(encoded(t, p))
				}
			}
			drift()
			if _, err := start(); !errors.Is(err, run.ErrStale) || f.count(t, "SELECT count(*) FROM run_attempts") != 0 || f.pointer(t) != "" {
				t.Fatal("accepted before reserve", err)
			}
			if dir, err := f.local.Work.Directory("runs/" + id + "/cache"); !errors.Is(err, fs.ErrNotExist) {
				if dir != nil {
					_ = dir.Close()
				}
				t.Fatal("execution cache before reserve", err)
			}
			f.local.Site.Program = program
			write(raw)
			first, err := start()
			must(t, err)
			drift()
			if replay, err := start(); err != nil || replay != first || f.count(t, "SELECT count(*) FROM run_attempts") != 1 {
				t.Fatal("start replay changed", err, replay)
			}
			if err := f.worker.Step(ctx, id); !errors.Is(err, run.ErrStale) || f.state(t).Attempt.Failure != "materialize" {
				t.Fatal("accepted after reserve", err, f.state(t))
			}
		})
	}
}

// A failed replacement must not reserve a publication or disturb a readable
// predecessor, including after the controller reopens the same database.
func TestC3RejectedSelection(t *testing.T) {
	for _, tc := range []struct{ name, output string }{
		{"inactive", `emit("off.tsv")`},
		{"missing", `(root/"on.tsv").unlink()`},
		{"wrong-owner", `(root/"s000001.tsv").rename(root/"s000002.tsv")`},
		{"optional-overflow", `emit("item1.tsv");emit("item2.tsv")`},
		{"unknown", `emit("extra.tsv")`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			f := newFixture(t)
			f.planCount(t, 17)
			g0 := f.frozen(t, "g0")
			must(t, f.svc.Publish(t.Context(), f.disk, g0))
			f.changePack(t, map[string][][2]string{
				"workflow.yaml": {
					{"driver: custom", "driver: custom\n  output_mode: files"},
					{"qualification_tier: qualified", "qualification_tier: standard"},
					{"required_anchors: [counts.tsv]", "required_anchors: []"},
					{"  artifacts:", `  artifacts:
    - {role: enabled, glob: on.tsv, scope: run, cardinality: one, format_profile: counts-v1, when_config: {unit: fragments}}
    - {role: disabled, glob: off.tsv, scope: run, cardinality: optional, format_profile: counts-v1, when_config: {unit: reads}}
    - {role: bysample, glob: '{sample}.tsv', scope: sample, cardinality: one, format_profile: counts-v1}
    - {role: item, glob: 'item*.tsv', scope: run, cardinality: optional, format_profile: counts-v1}`},
				},
				"upstream/params.json": {{`"const": "fragments", `, ``}},
				"upstream/count.py": {{`print("fragments")`, `from pathlib import Path
root = Path("results")
root.mkdir()
def emit(name):
    (root/name).write_text("fragments\n17\n")
emit("counts.tsv")
emit("on.tsv")
emit("s000001.tsv")
` + tc.output}},
			})
			f.handler(t, nil)
			p, err := f.observe(t, "sample\tfragments\ns000001\t17\n", pack.EvidenceSource{})
			if err == nil || p.Digest != "" || f.state(t).Attempt.Failure != "extract" {
				t.Fatal(p, err, f.state(t))
			}
			f.reopenWorker(t)
			must(t, f.worker.Poll(t.Context()))
			f.checkPrevious(t, p.Run)
		})
	}
}

func (f *fixture) checkPrevious(t *testing.T, id string) {
	t.Helper()
	if f.pointer(t) != "g0" || f.state(t).Generation != "g0" {
		t.Fatal(f.state(t))
	}
	for _, table := range []string{"run_generations", "run_artifacts", "run_qc_metrics"} {
		if f.count(t, "SELECT count(*) FROM "+table+" WHERE generation!='g0'") != 0 {
			t.Fatal(table)
		}
	}
	rec := response(f.handler(t, nil), f.request(t.Context(), "GET", "runs/"+id+"/artifacts/counts/download?generation_id=g0", nil))
	checkResponse(t, rec, 200, "")
	if rec.Body.String() != "g0-counts\n" {
		t.Fatal("predecessor changed")
	}
}

// Simulate drift from outside the read-only mount, after a successful drain.
// Verification must reopen both views, including after a restart and retry.
func TestC3PlanAfterDrain(t *testing.T) {
	for _, location := range []string{"plan", "config"} {
		for _, change := range []string{"extra", "rewrite", "delete", "replace"} {
			t.Run(location+"/"+change, func(t *testing.T) {
				f := newFixture(t)
				ctx := t.Context()
				f.planCount(t, 17)
				must(t, f.svc.Publish(ctx, f.disk, f.frozen(t, "g0")))
				f.changePack(t, map[string][][2]string{
					"workflow.yaml": {
						{"driver: custom", "driver: custom\n  output_mode: files"},
						{"qualification_tier: qualified", "qualification_tier: standard"},
					},
					"upstream/count.py": {{"print(\"fragments\")", `from pathlib import Path
Path("results").mkdir()
sys.stdout = open("results/counts.tsv","w")
print("fragments")`}},
				})
				f.local.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/options.json"}
				f.handler(t, nil)
				i := f.publicationAttempt(t)
				body := []byte(`{"unit":"fragments"}`)
				must(t, f.local.Materialize(i, map[string][]byte{"samples.tsv": []byte("sample\tfragments\ns000001\t17\n"), "options.json": body}))
				must(t, f.svc.ClaimAttempt(ctx, i, "worker", time.Now().Add(time.Minute)))
				must(t, f.svc.Launch(ctx, i, "worker"))
				for until := time.Now().Add(20 * time.Second); f.state(t).Phase != "verifying"; {
					if time.Now().After(until) {
						t.Fatal(f.state(t))
					}
					must(t, f.svc.Reconcile(ctx, i.Run))
					time.Sleep(15 * time.Millisecond)
				}
				root := filepath.Join(f.root, string(safefs.Work), "runs", i.Run, "cache")
				dir := filepath.Join(root, "config")
				if location == "plan" {
					dir = filepath.Join(root, "launch", i.Attempt, "plan")
				}
				name := filepath.Join(dir, "options.json")
				original, err := os.Stat(name)
				must(t, err)
				switch change {
				case "extra":
					must(t, os.WriteFile(filepath.Join(dir, "extra.json"), body, 0600))
				case "rewrite":
					must(t, os.WriteFile(name, []byte("{}"), 0600))
				case "delete":
					must(t, os.Remove(name))
				case "replace":
					// Equal bytes and mtime must not hide a replacement.
					fresh := filepath.Join(root, "replacement")
					must(t, os.WriteFile(fresh, body, 0600))
					must(t, os.Chtimes(fresh, original.ModTime(), original.ModTime()))
					must(t, os.Rename(fresh, name))
				}
				doc, err := f.ast.SampleDocument(object{"samples": []any{object{"sample": "A"}}})
				must(t, err)
				for round := range 2 {
					f.reopenWorker(t)
					if round > 0 {
						must(t, f.svc.Verification(ctx, i, f.state(t).Revision, "retry"))
					}
					p := run.Publication{Run: i.Run, Attempt: i.Attempt, Epoch: i.Epoch, Revision: f.state(t).Revision, ID: "g1", Previous: "g0"}
					v := run.VerificationInput{Pack: f.ast, Hooks: f.worker.Hooks, Tier: f.ast.Tier(), Anchors: f.ast.Anchors(), Samples: doc}
					got, err := f.svc.VerifyAndFreeze(ctx, f.disk, f.local, p, v)
					if err == nil || got.Digest != "" || f.state(t).Attempt.Failure != "extract" {
						t.Fatal("accepted modified plan", got, err)
					}
					if _, e := os.Stat(filepath.Join(filepath.Dir(root), "frozen", i.Attempt, "g1")); !os.IsNotExist(e) {
						t.Fatal("started freezing before checking plan", e)
					}
					f.checkPrevious(t, i.Run)
				}
			})
		}
	}
}
