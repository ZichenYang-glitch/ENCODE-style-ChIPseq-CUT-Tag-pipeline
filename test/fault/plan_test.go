//go:build faultinject

package fault_test

import (
	"bytes"
	"encoding/json"
	"errors"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

// Change the stored plan on either side of Reserve. No engine may see it.
func TestC3FrozenOwners(t *testing.T) {
	for _, target := range []string{"samples", "sheet", "references"} {
		t.Run(target, func(t *testing.T) {
			f := newFixture(t)
			f.changePack(t, map[string][][2]string{"workflow.yaml": {
				{"driver: custom", "driver: custom\n  output_mode: files"},
				{"qualification_tier: qualified", "qualification_tier: standard"},
			}})
			f.handler(t, nil)
			f.planned(t)
			id, ctx := f.start.Run, t.Context()
			path := "locks/" + id + "/plan.json"
			raw, err := pack.Read(f.local.DB, path, 16<<20)
			must(t, err)
			var p run.Plan
			must(t, json.Unmarshal(raw, &p))
			alter := func(b []byte) []byte { return bytes.ReplaceAll(b, []byte("s000001"), []byte("s000002")) }
			switch target {
			case "samples":
				p.Samples = alter(p.Samples)
			case "sheet":
				p.Inputs["samples.tsv"] = alter(p.Inputs["samples.tsv"])
			case "references":
				p.References = []byte("[{}]")
			}
			write := func(b []byte) { must(t, f.disk.Control.Write(path, bytes.NewReader(b), true)) }
			start := func() error {
				_, err := f.worker.Start(ctx, f.user, id, "start", "", "", f.start.Revision)
				return err
			}
			write(encoded(t, p))
			if err := start(); !errors.Is(err, run.ErrStale) || f.count(t, "SELECT count(*) FROM run_attempts") != 0 {
				t.Fatal("accepted before reserve", err)
			}
			write(raw)
			must(t, start())
			write(encoded(t, p))
			if err := f.worker.Step(ctx, id); !errors.Is(err, run.ErrStale) || f.state(t).Attempt.Failure != "materialize" {
				t.Fatal("accepted after reserve", err, f.state(t))
			}
		})
	}
}
