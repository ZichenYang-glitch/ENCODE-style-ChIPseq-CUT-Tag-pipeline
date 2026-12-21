package runner

import (
	"encoding/hex"
	"os"
	"path/filepath"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestPublishedDirectoryWitness(t *testing.T) {
	d, i, root := setup(t, "nextflow", "apptainer")
	plan := TracePlan{InternalImages: []string{"REPORT"}, Processes: pack.ProcessInventory{"REPORT": "output"}}
	var rows []TaskEvidence
	var links, targets []string
	for n, tag := range []string{"s000001", "s000002"} {
		owner := []string{"A", "B"}[n]
		rule := TraceRule{Process: "REPORT", Tag: tag, Kind: "sample", Owner: owner, Role: "report",
			Pattern: tag + "/report.txt", PublishedDirectory: tag, Cardinality: "one"}
		plan.Rules = append(plan.Rules, rule)
		row := TaskEvidence{ID: []string{"1", "2"}[n], Process: rule.Process, Tag: tag, Hash: pack.Digest([]byte(tag))[:32]}
		row.workdir = filepath.Join(root, row.dir(i.Run))
		putTrace(t, d.Work, row.dir(i.Run)+"/"+rule.Pattern, owner)
		putTrace(t, d.Work, row.dir(i.Run)+"/"+tag+"/extra.txt", "not declared")
		dir := filepath.Join(root, "runs", i.Run, "attempts", i.Attempt, "outputs", row.Process, hex.EncodeToString([]byte(tag)))
		traceOK(t, os.MkdirAll(dir, 0700))
		links = append(links, filepath.Join(dir, tag))
		targets = append(targets, filepath.Join(row.workdir, tag))
		traceOK(t, os.Symlink(targets[n], links[n]))
		rows = append(rows, row)
	}
	bind := func(want bool) TraceReport {
		t.Helper()
		v := TraceReport{Intent: i, Tasks: []TaskEvidence{rows[1], rows[0]}}
		for j := range v.Tasks {
			v.Tasks[j].Files = map[string]Member{}
		}
		if err := d.bindOutputs(&v, plan, nil); (err == nil) != want {
			t.Fatalf("want success %t, got %v", want, err)
		}
		return v
	}
	v := bind(true)
	sources := v.Sources()
	if len(sources) != 2 {
		t.Fatal(sources)
	}
	for n, rule := range plan.Rules {
		out := sources[rule.Pattern]
		if v.Tasks[1-n].Sample != rule.Owner || out.TaskID != rows[n].ID || out.Member != rows[n].dir(i.Run)+"/"+rule.Pattern ||
			out.Evidence.SHA != pack.Digest([]byte(rule.Owner)) {
			t.Fatal(out)
		}
	}

	// Keep the expected file intact. Even an identical copy in a different
	// task or a different directory of this task must fail the link check.
	relink := func(n int, target string) {
		t.Helper()
		traceOK(t, os.Remove(links[n]))
		traceOK(t, os.Symlink(target, links[n]))
	}
	relink(0, targets[1])
	relink(1, targets[0])
	bind(false)
	relink(1, targets[1])
	putTrace(t, d.Work, rows[1].dir(i.Run)+"/s000001/report.txt", "A")
	putTrace(t, d.Work, rows[0].dir(i.Run)+"/other/report.txt", "A")
	relink(0, rows[1].workdir+"/s000001")
	bind(false)
	relink(0, rows[0].workdir+"/other")
	bind(false)
	traceOK(t, os.Remove(links[0]))
	bind(false)
	traceOK(t, os.Symlink(targets[0], links[0]))
	bind(true)
	file := targets[0] + "/report.txt"
	traceOK(t, os.Remove(file))
	bind(false)
	outside := filepath.Join(t.TempDir(), "report.txt")
	traceOK(t, os.WriteFile(outside, []byte("A"), 0600))
	traceOK(t, os.Symlink(outside, file))
	bind(false)
}
