package main

import (
	"encoding/base64"
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Use an installed engine when requested. The default test exercises the
// same supervisor, working directory and receipt with a synthetic job.
const snakeSimulator = `#!/usr/bin/python3
import base64, json, shutil, sys, time
from pathlib import Path
def arg(name):
    return Path(sys.argv[sys.argv.index(name)+1])
assert arg("--directory") == Path.cwd() and "--rerun-incomplete" not in sys.argv
assert arg("--configfile") == Path.cwd() / "plan/options.json"
assert json.loads(arg("--configfile").read_bytes())["unit"] == "fragments"
assert Path("results/s000001").is_dir()
if Path("../fail").exists():
    sys.exit(7)
result = Path("results/s000001/counts.tsv")
outputs = [result]
if Path("../extra").exists():
    outputs.append(Path("results/extra.tsv"))
meta = Path(".snakemake/metadata")
pending = Path(".snakemake/incomplete")
if Path("../stale").exists() or Path("../pair").exists():
    outputs = [Path("done")]
    shutil.copytree("../previous/results", "results", dirs_exist_ok=True)
    if Path("../pair").exists():
        shutil.copytree(Path("../previous")/meta, meta, dirs_exist_ok=True)
for out in outputs:
    key = base64.urlsafe_b64encode(bytes(out)).decode()
    (pending/key).write_text("{}")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_bytes(Path("plan/rows.tsv").read_bytes())
    (meta/key).write_text(json.dumps(
        dict(record_format_version=6,rule="count",job_hash=7,incomplete=False,
             starttime=time.time(),endtime=out.stat().st_mtime)))
    (pending/key).unlink()
if any(Path("../"+flag).exists() for flag in ("finish", "overwrite", "retime")):
    shutil.copy2(result, "done")
    if not Path("../finish").exists():
        time.sleep(0.02)  # separate the two jobs even on a coarse filesystem clock
        shutil.copyfile(Path("../previous")/result, result)
        if Path("../retime").exists():
            shutil.copystat("done", result)
if __name__ == "__main__":` + swapResult

// Run after native completion in both drivers. Swap a same-sized file
// without changing mtime, or waiting for the filesystem clock to tick.
const swapResult = `
    if Path("../swap").exists():
        import shutil
        dest = Path("results/s000001/counts.tsv")
        shutil.copy2(dest, "done")
        tmp = Path("staged")
        shutil.copyfile(Path("../previous") / dest, tmp)
        shutil.copystat(dest, tmp)
        tmp.replace(dest)
`

func TestSnakemakeNamedOutputs(t *testing.T) {
	const rule = `from pathlib import Path
files = ["results/s000001/counts.tsv"]
if Path("../extra").exists():
    files.append("results/extra.tsv")
if any(Path("../"+flag).exists() for flag in ("finish", "overwrite", "retime")):
    rule finish:
        input: files[0]
        output: "done"
        shell:
            """
            cp -p {input} {output}
            if test -f ../overwrite || test -f ../retime; then
                cp ../previous/{input} {input}
                if test -f ../retime; then touch -r {output} {input}; fi
            fi
            """
rule count:
    input: "plan/rows.tsv"
    output: "done" if Path("../stale").exists() or Path("../pair").exists() else files
    params: label=config["unit"]
    shell:
        """
        test ! -f ../fail
        test {params.label} = fragments
        for target in {output}; do cp {input} "$target"; done
        if test -f ../stale || test -f ../pair; then
            cp -r ../previous/results .
            if test -f ../pair; then cp -r ../previous/.snakemake/metadata .snakemake/; fi
        fi
        """
onsuccess:` + swapResult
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
	const output = "results/s000001/counts.tsv"
	const old = "sample\tfragments\ns000001\t99\n"
	const current = "sample\tfragments\ns000001\t17\n"
	meta := ".snakemake/metadata/" + base64.URLEncoding.EncodeToString([]byte(output))
	plan := func(t *testing.T, count int) (serviceTest, string, string) {
		t.Helper()
		s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
			var site runner.Site
			requireOK(t, loadConfig(d.SiteProfile, &site))
			site.Engine, site.Program, site.Version = "snakemake", program, version
			writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
			d.PlanFiles = pack.PlanFiles{Parameters: "plan/options.json", SampleSheet: "plan/rows.tsv"}
		})
		t.Cleanup(s.stop)
		s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
		r := counterRun{wf: a.ID(), lock: a.LockDigest(), count: count}
		r.plan(t, s, false)
		return s, r.id, filepath.Join(s.volumes[safefs.Work], "runs", r.id, "cache/launch")
	}
	for _, tc := range []struct{ mode, want string }{
		{"fresh", "succeeded"}, {"finish", "succeeded"},
		{"stale", "verification_failed"}, {"pair", "verification_failed"},
		{"overwrite", "verification_failed"}, {"retime", "verification_failed"},
		{"swap", "verification_failed"}, {"extra", "verification_failed"}, {"fail", "failed"},
	} {
		t.Run(tc.mode, func(t *testing.T) {
			s, id, launch := plan(t, 17)
			base := "runs/" + id + "/"
			var previousRecord string
			for _, previous := range []string{"previous/results/s000001", "results/s000001", "s000001"} {
				requireOK(t, os.MkdirAll(filepath.Join(launch, previous), 0700))
				writeFixture(t, launch, previous+"/counts.tsv", old)
			}
			if tc.mode == "pair" {
				// The new rule will copy both files during execution.
				prior, run, src := plan(t, 99)
				prior.request("POST", "runs/"+run+"/start", initialTrace(), false, 200)
				st := waitTrace(t, prior, run, "succeeded")
				src = filepath.Join(src, st["last_attempt_id"].(string))
				previousRecord = readFixture(t, src, meta)
				requireOK(t, os.MkdirAll(filepath.Join(launch, "previous", filepath.Dir(meta)), 0700))
				writeFixture(t, launch, "previous/"+meta, previousRecord)
				writeFixture(t, launch, "previous/"+output, readFixture(t, src, output))
			}
			writeFixture(t, launch, tc.mode, "")
			s.request("POST", base+"start", initialTrace(), false, 200)
			st := waitTrace(t, s, id, tc.want)
			attempt := st["last_attempt_id"].(string)
			exit := readFixture(t, s.volumes[safefs.Database], "locks/"+id+"/executions/"+attempt+"/exit")
			var receipt runner.Reconciliation
			requireOK(t, json.Unmarshal([]byte(exit), &receipt))
			if receipt.Exit == nil || (*receipt.Exit != 0) != (tc.mode == "fail") || !receipt.Drained || !receipt.InventoryComplete {
				t.Fatal("unexpected drain", receipt)
			}
			if *receipt.Exit == 0 && (receipt.SnakemakeStartedAt.IsZero() || !receipt.SnakemakeStartedAt.Before(receipt.ObservedAt)) {
				t.Fatal("missing execution window")
			}
			t.Log("state", st["state"], "exit", *receipt.Exit, "recorded outputs", len(receipt.Snakemake))
			file := func(name string) string { return readFixture(t, launch, attempt+"/"+name) }
			if tc.mode == "pair" || tc.mode == "overwrite" || tc.mode == "retime" || tc.mode == "swap" {
				var task struct {
					End float64 `json:"endtime"`
				}
				requireOK(t, json.Unmarshal([]byte(file(meta)), &task))
				seconds := func(v time.Time) float64 { return float64(v.Unix()) + float64(v.Nanosecond())/1e9 }
				start := seconds(receipt.SnakemakeStartedAt)
				if tc.mode == "pair" {
					if file(meta) != previousRecord || task.End <= 0 || task.End >= start {
						t.Fatal("expected the unchanged previous completion record")
					}
				} else {
					f, err := os.Stat(filepath.Join(launch, attempt, output))
					requireOK(t, err)
					if task.End < start || task.End > seconds(receipt.ObservedAt) || (seconds(f.ModTime()) == task.End) != (tc.mode == "retime" || tc.mode == "swap") {
						t.Fatal("expected a current completion followed by replacement")
					}
				}
			}
			if tc.mode == "finish" && file("done") != current {
				t.Fatal("missing current result in finish")
			}
			if tc.want != "succeeded" {
				switch tc.mode {
				case "stale", "pair", "overwrite", "retime", "swap":
					if file("done") != current || file(output) != old || len(receipt.Snakemake) != 0 {
						t.Fatal("expected done=17 and rejected result=99")
					}
					t.Log("current done=17, rejected result=99")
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
				artifacts := ctrl.count("SELECT count(*) FROM run_artifacts")
				generations := ctrl.count("SELECT count(*) FROM run_generations")
				metrics := ctrl.count("SELECT count(*) FROM run_qc_metrics")
				t.Log("artifacts", artifacts, "generations", generations, "QC", metrics)
				if artifacts != 0 || generations != 0 || metrics != 0 {
					t.Fatal("published stale output")
				}
				return
			}
			gen := st["current_generation_id"].(string)
			g := filepath.Join(s.volumes[safefs.Bundle], base, "generations", gen)
			body := readFixture(t, g, output)
			if body != current || readManifest(t, g).Files[output].SHA256 != pack.Digest([]byte(body)) {
				t.Fatal("incorrect result bytes or digest")
			}
			var lock struct{ Evidence bundle.Evidence }
			requireOK(t, json.Unmarshal([]byte(readFixture(t, g, "lock.json")), &lock))
			if len(lock.Evidence.Proofs) != 1 || lock.Evidence.Receipt != pack.Digest([]byte(strings.TrimSpace(exit))) {
				t.Fatal("wrong drain receipt")
			}
			p := lock.Evidence.Proofs[0]
			if p.Run != id || p.Attempt != attempt || p.Path != output || p.ID != "counts.s000001" || p.Scope != (bundle.Scope{Kind: "sample", ID: "A"}) {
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
