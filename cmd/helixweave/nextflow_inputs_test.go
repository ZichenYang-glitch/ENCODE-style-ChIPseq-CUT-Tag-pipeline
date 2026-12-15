package main

import (
	"maps"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Run inside the real supervisor. Exercise both a top-level file and a
// subtree. chmod would succeed for the owner on a merely mode-0400 copy.
const inspectInputs = `
import csv,errno,json
params=json.loads(Path(arg('-params-file')).read_text())
rows=list(csv.DictReader(Path("plan/sheet.csv").open()))
assert len(rows)==1 and rows[0]['sample']=='s000001'
inputs=[rows[0]['fastq_1'],rows[0]['fastq_2'],params['fasta']]
assert inputs==['lane/S_R1.fq','lane/S_R2.fq','v1.fa']
assert sorted(str(p) for p in Path("lane").iterdir())==inputs[:2]
assert not set(['other','v2.fa','private','envelope','nextflow.config']) & set(os.listdir())
assert sorted(os.listdir("plan"))==["options.json","sheet.csv"]
def denied(action):
 try: action()
 except OSError as e:
  assert e.errno in (errno.EROFS,errno.EACCES,errno.EBUSY)
 else: raise AssertionError("mutable input")
for name,want in zip(inputs,['one','two','fixture v1\n']):
 p=Path(name)
 assert p.is_file() and not p.is_symlink() and p.read_text()==want
 denied(lambda: p.chmod(0o600))
 denied(lambda: p.write_text('changed'))
 denied(lambda: p.unlink())
denied(lambda: Path("lane/other").touch())
Path("results").mkdir(exist_ok=True)
Path("results",arg('-name')).write_text("checked")
`

func TestNextflowSelectedInputs(t *testing.T) {
	dir, _ := inputPack(t, false)
	decl := strings.NewReplacer(
		"driver: custom", "driver: nextflow\n  output_mode: files",
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: JOIN, glob:",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	lockInputPack(t, dir)
	reads := t.TempDir()
	requireOK(t, os.Mkdir(filepath.Join(reads, "lane"), 0700))
	writeFixture(t, reads, "lane/S_R1.fq", "one")
	writeFixture(t, reads, "lane/S_R2.fq", "two")
	writeFixture(t, reads, "lane/private", "not selected")
	writeFixture(t, reads, "other", "not selected")

	// Keep the existing simulator's private history, trace and index format.
	// The first attempt interrupts a single marker task, the second completes.
	head, _, ok := strings.Cut(simulated, " total=0")
	if !ok {
		t.Fatal("missing simulator task boundary")
	}
	probe := strings.NewReplacer(
		`assert "trace.raw=true" in conf and Path(arg('-params-file')).read_text()=='{"enabled":true,"unit":"fragments"}'`, inspectInputs,
		`failed=Path('interrupt').exists() or fault=="partial"`, `failed='-resume' not in sys.argv`,
	).Replace(head) + ` task(1,'JOIN','-','counts.tsv','fragments\n17\n',failed)
sys.exit(42 if failed else 0)
`
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		var site runner.Site
		requireOK(t, loadConfig(d.SiteProfile, &site))
		site.Engine, site.Runtime, site.Program = "nextflow", "apptainer", filepath.Join(dir, "probe")
		writeFixture(t, dir, "probe", probe)
		requireOK(t, os.Chmod(site.Program, 0700))
		writeFixture(t, dir, "test.sif", "marker")
		site.TaskImages = map[string]runner.TaskImage{"JOIN": {Image: filepath.Join(dir, "test.sif"), SHA256: pack.Digest([]byte("marker"))}}
		writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
		d.ScanRoots["intake"] = reads
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/sheet.csv", Parameters: "plan/options.json"}
		ref := d.Volumes[safefs.Reference]
		requireOK(t, os.Mkdir(filepath.Join(ref, "lane"), 0700))
		d.References = []*pack.Reference{sequenceRef(t, ref, "v2"), sequenceRef(t, ref, "v1"), namedSequenceRef(t, ref, "conflict", "lane/S_R1.fq")}
		writeFixture(t, ref, "private", "not selected")
	})
	defer s.stop()
	plan := selectedInputPlanner(t, s)
	id := plan("v1", 200)
	api := "runs/" + id + "/"
	s.request("POST", api+"start", initialTrace(), false, 200)
	first := waitTrace(t, s, id, "retryable")
	// Each source is valid alone. This newer draft overlaps a read and
	// cannot preflight. Resuming the earlier run must keep its own v1.
	plan("conflict", 409)
	launch := filepath.Join(s.volumes[safefs.Work], api, "cache/launch")
	stamps := func() map[string]string {
		m := map[string]string{}
		for _, name := range []string{"lane/S_R1.fq", "lane/S_R2.fq", "v1.fa", "plan/sheet.csv", "plan/options.json"} {
			st, err := os.Stat(filepath.Join(launch, name))
			requireOK(t, err)
			m[name] = pack.FileStamp(st)
		}
		return m
	}
	before := stamps()
	s.restart()
	resume := func(key string, status int) {
		s.request("POST", api+"start", record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": first["revision"], "operation_key": key, "parent_attempt_id": first["last_attempt_id"], "cache_envelope_sha256": first["cache_envelope_sha256"]}, false, status)
	}
	writeFixture(t, launch, "extra", "not selected")
	resume("unexpected", 409)
	requireOK(t, os.Remove(filepath.Join(launch, "extra")))
	resume("resume", 200)
	last := waitTrace(t, s, id, "succeeded")
	checks, err := os.ReadDir(filepath.Join(launch, "results"))
	requireOK(t, err)
	if len(checks) != 2 || !maps.Equal(before, stamps()) || last["cache_envelope_sha256"] != first["cache_envelope_sha256"] {
		t.Fatal("expected two probes with identical staged inputs, plan and envelope")
	}
	if readFixture(t, reads, "lane/S_R1.fq") != "one" || readFixture(t, reads, "lane/S_R2.fq") != "two" || readFixture(t, s.volumes[safefs.Reference], "v1.fa") != "fixture v1\n" {
		t.Fatal("source modified")
	}
}

// Exercise the same authorized scan, pairing and snapshot path for both drivers.
func selectedInputPlanner(t *testing.T, s serviceTest) func(string, int) string {
	t.Helper()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	d := s.request("GET", countAPI+"intake-draft", nil, true, 200)
	p := s.request("POST", "intake-scans", record{"root_id": "intake", "prefix": "lane"}, true, 200)["pairing_proposal"].(record)
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": p["proposal_id"], "proposal_digest": p["proposal_digest"]}}
	d = s.request("PUT", countAPI+"intake-draft", put, true, 200)
	return func(revision string, status int) string {
		t.Helper()
		row := d["sample_rows"].([]any)[0].(record)["cells"].(record)
		row["library_id"], row["lane_id"], row["reference_id"], row["strandedness"], row["percent_mapped"] = "L", "1", revision, "auto", "25"
		put := editing(d)
		put["sample_rows"] = d["sample_rows"]
		d = s.request("PUT", countAPI+"intake-draft", put, true, 200)
		req := editing(d)
		sample := maps.Clone(row)
		sample["percent_mapped"] = 25
		req["samples"], req["mode"] = []record{sample}, "issue_snapshot"
		snap := s.request("POST", countAPI+"validate", req, true, 200)
		if snap["valid"] != true {
			t.Fatal("invalid synthetic snapshot", snap["issues"])
		}
		id := s.request("POST", countAPI+"runs", record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": revision}, false, 200)["run"].(record)["run_id"].(string)
		s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, status)
		return id
	}
}
