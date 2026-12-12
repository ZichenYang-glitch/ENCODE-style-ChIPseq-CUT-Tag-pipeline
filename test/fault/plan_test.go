//go:build faultinject

package fault_test

import (
	"bytes"
	"encoding/json"
	"errors"
	"io/fs"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

// Change the stored plan on either side of Reserve. No engine may see it.
func TestC3FrozenOwners(t *testing.T) {
	for _, target := range []string{"samples", "sheet", "references", "added", "missing", "renamed", "params", "anchor-added", "anchor-missing", "anchor-replaced", "anchor-duplicate"} {
		t.Run(target, func(t *testing.T) {
			f := newFixture(t)
			f.changePack(t, map[string][][2]string{"workflow.yaml": {
				{"driver: custom", "driver: custom\n  output_mode: files"},
				{"qualification_tier: qualified", "qualification_tier: standard"},
				{"required_anchors: [counts.tsv]", "required_anchors: [counts.tsv, other.tsv]"},
				{"  artifacts:", "  artifacts:\n    - {role: other, glob: other.tsv, scope: run, cardinality: one, format_profile: counts-v1}"},
			}})
			f.handler(t, nil)
			f.worker.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/site.json"}
			f.planned(t)
			id, ctx := f.start.Run, t.Context()
			path := "locks/" + id + "/plan.json"
			raw, err := pack.Read(f.local.DB, path, 16<<20)
			must(t, err)
			var p run.Plan
			must(t, json.Unmarshal(raw, &p))
			alter := func(b []byte) []byte { return bytes.ReplaceAll(b, []byte("s000001"), []byte("s000002")) }
			switch target {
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
			write(encoded(t, p))
			if _, err := start(); !errors.Is(err, run.ErrStale) || f.count(t, "SELECT count(*) FROM run_attempts") != 0 || f.pointer(t) != "" {
				t.Fatal("accepted before reserve", err)
			}
			if dir, err := f.local.Work.Directory("runs/" + id + "/cache"); !errors.Is(err, fs.ErrNotExist) {
				if dir != nil {
					_ = dir.Close()
				}
				t.Fatal("execution cache before reserve", err)
			}
			write(raw)
			first, err := start()
			must(t, err)
			write(encoded(t, p))
			if replay, err := start(); err != nil || replay != first || f.count(t, "SELECT count(*) FROM run_attempts") != 1 {
				t.Fatal("start replay changed", err, replay)
			}
			if err := f.worker.Step(ctx, id); !errors.Is(err, run.ErrStale) || f.state(t).Attempt.Failure != "materialize" {
				t.Fatal("accepted after reserve", err, f.state(t))
			}
		})
	}
}
