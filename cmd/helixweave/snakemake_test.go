package main

import (
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Use an installed engine when requested. The default test exercises the
// same supervisor, working directory and receipt with a synthetic job.
const snakeSimulator = `#!/usr/bin/python3
import base64, json, sys
from pathlib import Path
def arg(name):
    return Path(sys.argv[sys.argv.index(name)+1])
assert arg("--directory") == Path.cwd() and "--rerun-incomplete" not in sys.argv
assert arg("--configfile") == Path.cwd() / "plan/options.json"
assert json.loads(arg("--configfile").read_bytes())["unit"] == "fragments"
if Path("../fail").exists():
    sys.exit(7)
outputs = ["results/s000001/counts.tsv"]
if Path("../extra").exists():
    outputs.append("results/extra.tsv")
if Path("../stale").exists():
    outputs = ["done"]
    old = Path("results/s000001/counts.tsv")
    old.parent.mkdir(parents=True)
    old.write_bytes((Path("../previous")/old).read_bytes())
meta = Path(".snakemake/metadata")
meta.mkdir(parents=True)
for out in outputs:
    Path(out).parent.mkdir(parents=True,exist_ok=True)
    Path(out).write_bytes(Path("plan/rows.tsv").read_bytes())
    (meta/base64.urlsafe_b64encode(out.encode()).decode()).write_text(json.dumps(
        dict(record_format_version=5,rule="count",job_hash=7,incomplete=False)))
`

func TestSnakemakeNamedOutputs(t *testing.T) {
	const rule = `from pathlib import Path
files = ["results/s000001/counts.tsv"]
if Path("../extra").exists():
    files.append("results/extra.tsv")
rule count:
    input: "plan/rows.tsv"
    output: "done" if Path("../stale").exists() else files
    params: label=config["unit"]
    shell:
        """
        test ! -f ../fail
        test {params.label} = fragments
        for target in {output}; do cp {input} "$target"; done
        if test -f ../stale; then
            cp -r ../previous/results .
        fi
        """
`
	dir, _, _ := observationPack(t, "zero")
	writeFixture(t, dir, "upstream/Snakefile", rule)
	writeFixture(t, dir, "workflow.yaml", strings.NewReplacer(
		"driver: custom", "driver: snakemake\n  output_mode: files",
		"upstream/count.py", "upstream/Snakefile",
		pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(rule)),
		"required_anchors: [counts.tsv]", "required_anchors: []",
		"glob: counts.tsv, scope: run", "glob: '{sample}/counts.tsv', scope: sample",
	).Replace(readFixture(t, dir, "workflow.yaml")))
	writeFixture(t, dir, "dictionary.json", strings.NewReplacer(
		`"run"`, `"sample"`, `"owner_column": null`, `"owner_column": "sample"`,
		`"columns": [`, `"columns": [{"name":"sample","type":"string","unit":"id"},`,
	).Replace(readFixture(t, dir, "dictionary.json")))
	a := lockInputPack(t, dir)
	bin := buildService(t)
	program := os.Getenv("HELIXWEAVE_TEST_SNAKEMAKE")
	version := "fixture"
	if program == "" {
		program = filepath.Join(dir, "simulator")
		requireOK(t, os.WriteFile(program, []byte(snakeSimulator), 0700))
	} else {
		out, err := exec.CommandContext(t.Context(), program, "--version").Output()
		requireOK(t, err)
		version = strings.TrimSpace(string(out))
	}
	t.Log("Snakemake", version)
	for _, tc := range []struct{ mode, want string }{
		{"fresh", "succeeded"}, {"stale", "verification_failed"}, {"extra", "verification_failed"}, {"fail", "failed"},
	} {
		t.Run(tc.mode, func(t *testing.T) {
			s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
				var site runner.Site
				requireOK(t, loadConfig(d.SiteProfile, &site))
				site.Engine, site.Program, site.Version = "snakemake", program, version
				writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
				d.PlanFiles = pack.PlanFiles{Parameters: "plan/options.json", SampleSheet: "plan/rows.tsv"}
			})
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			r := counterRun{wf: a.ID(), lock: a.LockDigest(), count: 17}
			r.plan(t, s, false)
			base := "runs/" + r.id + "/"
			launch := filepath.Join(s.volumes[safefs.Work], base, "cache/launch")
			const output = "results/s000001/counts.tsv"
			for _, previous := range []string{"previous/results/s000001", "results/s000001", "s000001"} {
				requireOK(t, os.MkdirAll(filepath.Join(launch, previous), 0700))
				writeFixture(t, launch, previous+"/counts.tsv", "sample\tfragments\ns000001\t99\n")
			}
			writeFixture(t, launch, tc.mode, "")
			s.request("POST", base+"start", initialTrace(), false, 200)
			st := waitTrace(t, s, r.id, tc.want)
			attempt := st["last_attempt_id"].(string)
			exit := readFixture(t, s.volumes[safefs.Database], "locks/"+r.id+"/executions/"+attempt+"/exit")
			var receipt runner.Reconciliation
			requireOK(t, json.Unmarshal([]byte(exit), &receipt))
			if receipt.Exit == nil || (*receipt.Exit != 0) != (tc.mode == "fail") || !receipt.Drained || !receipt.InventoryComplete {
				t.Fatal("unexpected drain", receipt)
			}
			t.Log("state", st["state"], "exit", *receipt.Exit, "recorded outputs", len(receipt.Snakemake))
			if tc.mode != "fresh" {
				if tc.mode == "stale" && readFixture(t, launch, attempt+"/"+output) != "sample\tfragments\ns000001\t99\n" {
					t.Fatal("missing stale file in this Attempt")
				}
				if tc.mode == "extra" && len(receipt.Snakemake) != 2 {
					t.Fatal("expected two native outputs before checking the Pack")
				}
				if st["current_generation_id"] != nil || st["resume_eligible"] != false {
					t.Fatal(st)
				}
				db := serviceDB(t, s.volumes[safefs.Database])
				defer func() { _ = db.Close() }()
				ctrl := controlSQL{db, t}
				if ctrl.count("SELECT count(*) FROM run_artifacts") != 0 || ctrl.count("SELECT count(*) FROM run_generations") != 0 {
					t.Fatal("published stale output")
				}
				return
			}
			gen := st["current_generation_id"].(string)
			g := filepath.Join(s.volumes[safefs.Bundle], base, "generations", gen)
			body := readFixture(t, g, output)
			if body != "sample\tfragments\ns000001\t17\n" || readManifest(t, g).Files[output].SHA256 != pack.Digest([]byte(body)) {
				t.Fatal("incorrect result bytes or digest")
			}
			var lock struct{ Evidence bundle.Evidence }
			requireOK(t, json.Unmarshal([]byte(readFixture(t, g, "lock.json")), &lock))
			if len(lock.Evidence.Proofs) != 1 || lock.Evidence.Receipt != pack.Digest([]byte(strings.TrimSpace(exit))) {
				t.Fatal("wrong drain receipt")
			}
			p := lock.Evidence.Proofs[0]
			if p.Run != r.id || p.Attempt != attempt || p.Path != output || p.ID != "counts.s000001" || p.Scope != (bundle.Scope{Kind: "sample", ID: "A"}) {
				t.Fatal(p)
			}
			view := s.request("GET", base+"qc-metrics?generation_id="+gen, nil, false, 200)["metrics"].([]any)
			if len(view) != 1 || view[0].(record)["value"] != "17" || view[0].(record)["source_artifact_id"] != p.ID {
				t.Fatal(view)
			}
			requireOK(t, exec.CommandContext(t.Context(), bin, "bundle", "verify", g, "--json").Run())
			t.Log("verified", p.ID, p.Scope, p.Path, p.SHA256)
		})
	}
}
