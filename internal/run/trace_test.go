package run

import (
	"bytes"
	"encoding/json"
	"slices"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

func TestInternalTaskProjection(t *testing.T) {
	plan := bundle.OutputPlan{
		Processes:      map[string]string{"COUNT": "output", "POOL": "internal"},
		InternalImages: []string{"COUNT", "POOL"},
	}
	var a Attempt
	a.Intent.Run, a.Intent.Attempt, a.Intent.Parent = "run", "child", "parent"
	old := runner.TaskEvidence{Process: "ADDED", ID: "1", Tag: "/private/old", Hash: "hash", Origin: "parent", Status: "COMPLETED", Attempt: 1}
	current := old
	current.ID, current.Tag, current.Status = "2", "/private/new", "CACHED"
	report := runner.TraceReport{
		Source: pack.GitSource{Commit: "revision", EntrySHA256: "entry"},
		Tasks:  []runner.TaskEvidence{current, {Process: "POOL"}, {Process: "COUNT", Tag: "s000001"}},
		Reused: []runner.TaskEvidence{old},
	}
	lock := traceLock("gen", &pack.AST{}, plan, a, runner.Site{}, nil, report)
	raw, err := json.Marshal(lock)
	if err != nil || lock.Version != 7 || bytes.Contains(raw, []byte("private")) || lock.Trace.Tasks[2].Tag != "s000001" {
		t.Fatalf("incorrect public projection: %s (%v)", raw, err)
	}
	for _, row := range lock.Trace.Tasks[:2] {
		if row.Tag != "-" || row.Sources == nil || len(row.Sources) != 0 || !bytes.Equal(row.Source, lock.TaskSource(row)) {
			t.Fatal(row)
		}
	}
	if !slices.Equal(lock.Execution.Cache.Keys, []string{lock.ReuseKey(lock.Trace.Tasks[0], map[string]bundle.File{})}) {
		t.Fatal("parent and child projected different reuse keys")
	}
	if report.Tasks[0].Tag != current.Tag || report.Reused[0].Tag != old.Tag {
		t.Fatal("private observations changed")
	}
	plan.InternalImages = nil
	plan.Processes = map[string]string{"ADDED": "tagged_auxiliary"}
	lock = traceLock("gen", &pack.AST{}, plan, a, runner.Site{}, nil, report)
	if lock.Version != 6 || lock.Trace.Tasks[0].Tag != current.Tag {
		t.Fatal("legacy tag changed")
	}
}
