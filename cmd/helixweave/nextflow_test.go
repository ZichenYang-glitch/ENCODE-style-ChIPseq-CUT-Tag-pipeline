package main

import (
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// The failpoint belongs to the fixture, outside the plan and the inputs.
// Both Runs consume the same two rows and the same Pack and deployment.
const nfScript = `process COUNT {
 tag "$sample"
 input: tuple val(sample), val(value)
 output: path "${sample}.txt"
 script:
 """
 echo $value > ${sample}.txt
 """
}
process JOIN {
 input: path parts
 output: path "counts.tsv"
 script:
 def interrupt = file("${workflow.launchDir}/interrupt").exists()
 """
 if [ "$interrupt" = true ]; then exit 42; fi
 echo fragments > counts.tsv
 awk '{sum+=\$1} END {print sum}' *.txt >> counts.tsv
 """
}
workflow {
 Channel.fromPath('plan/samples.tsv').splitCsv(header:true,sep:'\t').map { row -> tuple(row.sample,row.fragments) } | COUNT
 JOIN(COUNT.out.collect())
}
`

// Run the same service test in CI with a deterministic engine simulator.
// The simulator writes engine-owned bytes only, never DB or bundle receipts.
const simulated = `#!/usr/bin/python3
from pathlib import Path
import sys,os,hashlib,uuid,re
def arg(k): return sys.argv[sys.argv.index(k)+1]
work=Path(arg('-work-dir'))
conf=Path(arg('-C')).read_text()
assert "trace.raw=true" in conf and Path(arg('-params-file')).read_text()=='{"enabled":true,"unit":"fragments"}'
fields=re.search("trace.fields='(.*)'",conf)[1]
images=dict(re.findall("withName: '([^']+)' .*container = '([^']+)'",conf))
meta=Path(os.environ['NXF_CACHE_DIR'])
session=arg('-resume') if '-resume' in sys.argv else str(uuid.uuid4())
name=arg('-name')
Path(arg('-log')).write_text("Session UUID: "+session+"\n")
script=Path(arg('run')).read_text()
idx=meta/'cache'/session
db=idx/'db'
db.mkdir(parents=True,exist_ok=True)
(db/'CURRENT').write_text('MANIFEST-000002\n')
(db/'MANIFEST-000002').write_text('fixture')
(db/'000003.log').write_text(name)
(db/'LOCK').touch()
fault=Path('fault').read_text() if Path('fault').exists() else ""
if fault=="partial-no-db":
 db.rename(idx/'db.saved')
 fault="partial"
failed=Path('interrupt').exists() or fault=="partial" or fault=="image-only-failed"
with (meta/'history').open('a') as f:
 print('date','1s',name,'ERR' if failed else 'OK','-',session,'cmd',sep='\t',file=f)
with Path(arg('-with-trace')).open('x') as f:
 print(fields.replace(',','\t'),file=f)
 def task(i,process,tag,output,data,stop=False,slot=''):
  hit=process in ('COUNT','PREP','WORK') and '-resume' in sys.argv
  h=hashlib.sha256((session+process+tag+slot+(name if stop else '')).encode()).hexdigest()[:32]
  d=work/h[:2]/h[2:]
  if not hit:
   d.mkdir(parents=True)
   if not stop and output: (d/output).write_text(data)
   (d/'.exitcode').write_text('42' if stop else '0')
  if i==1:
   if fault=="branch": process="INACTIVE"
   if fault=="image": images[process]=images['JOIN']
   if fault=="reused": hit=True
   if fault=="missing": return
   if fault=="owner": tag='s000003'
  if not stop and output:
   publish=Path(os.environ['HW_OUTPUTS'])/process/tag.encode().hex()/output
   publish.parent.mkdir(parents=True,exist_ok=True)
   publish.symlink_to(d/output)
   if process=="JOIN" and "stageAs:" in script:
    (d/"in").mkdir()
    (d/"in"/"s000001.txt").write_text("8\n")
    (d/"other.txt").write_text("8\n")
    if "path 'other.txt'" in script:
     (publish.parent/"other.txt").symlink_to(d/"other.txt")
  if fault=='orphan' and process=='JOIN': return
  print(i,h[:2]+'/'+h[2:8],4091,process,tag,'private-name','FAILED' if stop else 'CACHED' if hit else 'COMPLETED',42 if stop else 0,100,103,120,20,12,0.2,0,0,1234,5678,123,400,images[process],1,d,sep='\t',file=f)
 total=0
 for i,row in enumerate(Path('plan/samples.tsv').read_text().splitlines()[1:],1):
  token,val=row.split('\t')
  total+=int(val)
  task(i,'COUNT',token,token+'.txt',val+'\n',fault=="partial" and i==2)
 if 'PREP' in images and fault!='no-prep':
  i+=1
  proc='UNKNOWN' if fault=='unknown' else 'PREP'
  images[proc]=images['JOIN' if fault=='aux-image' else 'COUNT']
  task(i,proc,'s000001' if fault=='aux-tag' else '-',None,None)
 if fault.startswith('image-only'):
  i+=1
  task(i,'VERIFY','s000001' if fault=='image-only-tag' else '-',None,None,fault=='image-only-failed')
 if 'TOOLS' in images:
  # Only the image key is in the Pack. The engine can reorder or omit
  # internal tasks, even when they have indistinguishable display tags.
  images['WORK']=images['JOIN' if fault=='outside' else 'TOOLS']
  for slot in ('21' if '-resume' in sys.argv else '123'):
   i+=1
   task(i,'WORK','-' if slot=='3' else 'private/seed.txt',None,None,slot=slot)
  if fault in ('duplicate','extra'):
   i+=1
   task(i,'COUNT','s000001' if fault=='duplicate' else 's000003',None,None,slot='extra')
 if fault!="partial":
  task(i+1,'JOIN','-','counts.tsv',f'fragments\n{total}\n',failed)
sys.exit(42 if failed else 0)
`

func traceService(t *testing.T, bin string) (serviceTest, record) {
	t.Helper()
	return traceVariant(t, bin, "")
}
func traceVariant(t *testing.T, bin, variant string) (serviceTest, record) {
	t.Helper()
	return tracePack(t, bin, variant, nil)
}

func tracePack(t *testing.T, bin, variant string, configure func(string)) (serviceTest, record) {
	t.Helper()
	dir, c, _ := observationPack(t, "zero")
	decl := readFixture(t, dir, "workflow.yaml")
	script, simulator := nfScript, simulated
	var extra string
	switch variant {
	case "upstream":
		decl = strings.Replace(decl, "driver: custom", "driver: custom\n  internal_images: [TOOLS]", 1)
		if os.Getenv("HELIXWEAVE_TEST_NEXTFLOW") != "" {
			// WORK uses an approved image without its own site mapping.
			script = `process WORK {
 tag 'private/seed.txt'
 container '` + os.Getenv("HELIXWEAVE_TEST_NEXTFLOW_COUNT") + `'
 input: tuple val(sample), val(value)
 output: tuple val(sample), val(value), path('intermediate.txt')
 script:
 """
 echo $value > intermediate.txt
 """
}
` + strings.Replace(script, " | COUNT", " | WORK\n WORK.out.map { sample, value, temp -> tuple(sample, value) } | COUNT", 1)
		}
	case "inventory":
		decl = strings.Replace(decl, "driver: custom", "driver: custom\n  processes: "+processInventory, 1)
	case "matrix":
		decl = strings.Replace(decl, "format_profile: counts-v1}", "format_profile: counts-v1, matrix: {}}", 1)
		decl = strings.Replace(decl, "sources: [{role: counts, reader: tsv, selector: counts}]", "sources: []", 1)
		script = strings.Replace(script, `echo fragments > counts.tsv
 awk '{sum+=\$1} END {print sum}' *.txt >> counts.tsv`, `printf 'gene_id\\ts000002\\ts000001\\ng\\t%s\\t%s\\n' "\$(cat s000002.txt)" "\$(cat s000001.txt)" > counts.tsv`, 1)
		simulator = strings.Replace(simulator, `f'fragments\n{total}\n'`, `'gene_id\ts000002\ts000001\ng\t9\t8\n'`, 1)
	case "private":
		extra = ".command.sh"
	case "private-glob":
		extra = ".command.*"
	case "staged", "undeclared", "multi":
		script = strings.NewReplacer("input: path parts", "stageInMode 'copy'\n input: path parts, stageAs: 'in/*'", " *.txt >> counts.tsv", " in/*.txt >> counts.tsv\n cp in/s000001.txt other.txt").Replace(script)
		extra = "other.txt"
		if variant == "staged" {
			extra = "in/s000001.txt"
		}
		if variant == "multi" {
			script = strings.Replace(script, "output: path \"counts.tsv\"", "output: path \"counts.tsv\"\n path 'other.txt'", 1)
		}
	}
	if extra != "" {
		decl = strings.Replace(decl, "\nqc:", "\n    - {role: extra, process: JOIN, glob: '"+extra+"', scope: run, cardinality: one, format_profile: opaque}\nqc:", 1)
	}
	decl = strings.NewReplacer(
		"driver: custom", "driver: nextflow\n  output_mode: files",
		"resume_capability: none", "resume_capability: nextflow",
		"upstream/count.py", "upstream/main.nf",
		pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(script)),
		"role: counts, glob:", "role: counts, process: JOIN, glob:",
		"sections: []", "sections: [{id: switches, title: Switches, expose: [enabled]}]",
		"\nqc:", `
    - {role: item, process: COUNT, glob: '{sample}.txt', scope: sample, cardinality: one, format_profile: opaque, when_config: {enabled: true}}
    - {role: other, process: INACTIVE, glob: '{sample}.txt', scope: sample, cardinality: one, format_profile: opaque, when_config: {enabled: false}}
qc:`,
	).Replace(decl)
	const schema = "upstream/params.json"
	writeFixture(t, dir, schema, strings.Replace(readFixture(t, dir, schema), `"properties": {`, `"properties": {"enabled":{"type":"boolean"},`, 1))
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "upstream/main.nf", script)
	var dict record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	dict["formats"].(record)["opaque"] = record{"media_type": "application/octet-stream", "encoding": "identity", "entity_level": "owner", "unit": "bytes", "scaling": "none", "reader": "bytes", "visibility": "public", "columns": []string{}}
	if variant == "matrix" {
		dict["metrics"] = record{}
		dict["formats"].(record)["counts-v1"] = record{"media_type": "text/tab-separated-values", "encoding": "identity", "entity_level": "gene", "unit": "integer_count", "scaling": "none", "reader": "matrix", "visibility": "public", "columns": []record{{"name": "gene_id", "type": "string", "unit": "id"}}}
	}
	writeFixture(t, dir, "dictionary.json", dict)
	if configure != nil {
		configure(dir)
	}
	lockInputPack(t, dir)
	ctx, cancel := context.WithTimeout(t.Context(), 2*time.Minute)
	t.Cleanup(cancel)
	s := startService(t, ctx, bin, dir, 0, func(d *deployment) {
		var site runner.Site
		requireOK(t, loadConfig(d.SiteProfile, &site))
		site.Engine = "nextflow"
		site.TaskImages = map[string]runner.TaskImage{}
		prog := os.Getenv("HELIXWEAVE_TEST_NEXTFLOW")
		if prog == "" {
			site.Version, site.Runtime, site.Program = "fixture", "apptainer", filepath.Join(dir, "simulator")
			writeFixture(t, dir, "simulator", simulator)
			requireOK(t, os.Chmod(site.Program, 0700))
			for _, name := range []string{"COUNT", "JOIN"} {
				writeFixture(t, dir, name+".sif", name)
				site.TaskImages[name] = runner.TaskImage{Image: filepath.Join(dir, name+".sif"), SHA256: pack.Digest([]byte(name))}
			}
		} else {
			site.Runtime, site.Program, site.Version = "docker", prog, os.Getenv("HELIXWEAVE_TEST_NEXTFLOW_VERSION")
			if path := os.Getenv("HELIXWEAVE_TEST_APPTAINER"); path != "" {
				site.Runtime, site.ApptainerPath = "apptainer", path
			}
			for _, name := range []string{"COUNT", "JOIN"} {
				key := "HELIXWEAVE_TEST_NEXTFLOW_" + name
				image := os.Getenv(key)
				_, sha, _ := strings.Cut(image, "@sha256:")
				if site.Runtime == "apptainer" {
					sha = os.Getenv(key + "_SHA256")
				}
				site.TaskImages[name] = runner.TaskImage{Image: image, SHA256: sha}
			}
		}
		site.TaskImages["INACTIVE"] = site.TaskImages["COUNT"]
		if variant == "upstream" {
			site.TaskImages["TOOLS"] = site.TaskImages["COUNT"]
		}
		if variant == "inventory" {
			site.TaskImages["PREP"] = site.TaskImages["COUNT"]
			site.TaskImages["UNUSED"] = site.TaskImages["JOIN"]
			site.TaskImages["VERIFY"] = site.TaskImages["COUNT"]
		}
		writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
		if variant == "matrix" {
			tableSite(t, bin)(d)
		}
	})
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	d := s.request("GET", countAPI+"intake-draft", nil, true, 200)
	rows := []record{{"row_id": "first", "cells": record{"sample": "A", "fragments": "8"}}, {"row_id": "second", "cells": record{"sample": "B", "fragments": "9"}}}
	d = s.request("PUT", countAPI+"intake-draft", record{"base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": record{"enabled": true}, "options": record{}, "sample_rows": rows}, true, 200)
	inputs := c["inputs"].(record)
	inputs["config"] = record{"enabled": true}
	inputs["draft_id"], inputs["base_revision"], inputs["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
	return s, inputs
}

func waitTrace(t *testing.T, s serviceTest, id, want string) record {
	work := s.volumes[safefs.Work]
	t.Helper()
	for end := time.Now().Add(50 * time.Second); ; {
		st := s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
		state := st["state"].(string)
		if state == want {
			return st
		}
		if slices.Contains([]string{"failed", "retryable", "verification_failed", "succeeded"}, state) || time.Now().After(end) {
			for _, pattern := range []string{work + "/runs/" + id + "/cache/nfmeta/history", work + "/runs/" + id + "/attempts/*/trace.tsv", work + "/runs/" + id + "/attempts/*/stderr", work + "/runs/" + id + "/attempts/*/stdout", s.volumes[safefs.Database] + "/locks/" + id + "/executions/*/exit"} {
				paths, _ := filepath.Glob(pattern)
				for _, p := range paths {
					raw, _ := os.ReadFile(p)
					t.Log(filepath.Base(p), len(raw), pack.Digest(raw))
				}
			}
			t.Fatalf("expected %s: %v", want, st)
		}
		time.Sleep(50 * time.Millisecond)
	}
}

func planTrace(t *testing.T, s serviceTest, inputs record, key string, status int) string {
	t.Helper()
	snap := s.cli("", "validate", "sample-count", "--file", s.write(inputs), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", inputs["contract_sha256"].(string))
	req := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": key}
	id := s.request("POST", countAPI+"runs", req, false, 200)["run"].(record)["run_id"].(string)
	s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, status)
	return id
}

func initialTrace() record {
	return record{"schema_version": "run-start-v1", "mode": "initial", "expected_run_revision": 3, "operation_key": "first", "parent_attempt_id": nil, "cache_envelope_sha256": nil}
}

func startTrace(t *testing.T, s serviceTest, inputs record, key, fault, want string) (string, record) {
	t.Helper()
	work := s.volumes[safefs.Work]
	id := planTrace(t, s, inputs, key, 200)
	if fault != "" {
		launch := filepath.Join(work, "runs", id, "cache/launch")
		requireOK(t, os.MkdirAll(launch, 0700))
		if fault == "interrupt" {
			writeFixture(t, launch, "interrupt", "")
		} else {
			writeFixture(t, launch, "fault", fault)
		}
	}
	s.request("POST", "runs/"+id+"/start", initialTrace(), false, 200)
	return id, waitTrace(t, s, id, want)
}

func TestNextflowTraceDelivery(t *testing.T) {
	bin := buildService(t)
	s, inputs := traceService(t, bin)
	defer s.stop()
	work := s.volumes[safefs.Work]
	clock := time.Now()
	cold, complete := startTrace(t, s, inputs, "cold", "", "succeeded")
	t.Log("cold", time.Since(clock))
	clock = time.Now()
	id, first := startTrace(t, s, inputs, "interrupted", "interrupt", "retryable")
	t.Log("interrupted", time.Since(clock))
	if first["resume_eligible"] != true || first["current_generation_id"] != nil {
		t.Fatal(first)
	}
	firstID := first["last_attempt_id"].(string)
	path := "runs/" + id + "/"
	launch := filepath.Join(work, path, "cache/launch")
	requireOK(t, os.Remove(filepath.Join(launch, "interrupt")))
	writeFixture(t, filepath.Join(work, path, "cache/out"), "counts.tsv", "stale")
	s.restart()
	resume := func(st record, key string, code int) {
		s.request("POST", path+"start", record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": st["revision"], "operation_key": key, "parent_attempt_id": st["last_attempt_id"], "cache_envelope_sha256": st["cache_envelope_sha256"]}, false, code)
	}
	// Each stale request must fail before reservation. Reuse the very
	// same revision and parent once the original evidence is restored.
	for key, file := range map[string]string{
		"raw":        filepath.Join(work, path, "attempts", firstID, "trace.tsv"),
		"session":    filepath.Join(work, path, "cache/nfmeta/history"),
		"deployment": filepath.Join(s.volumes[safefs.Database], "locks", id, "trace-plan.json"),
	} {
		data, err := os.ReadFile(file)
		requireOK(t, err)
		requireOK(t, os.WriteFile(file, []byte("stale"), 0600))
		resume(first, "tamper-"+key, 409)
		requireOK(t, os.WriteFile(file, data, 0600))
	}
	clock = time.Now()
	resume(first, "resume", 200)
	last := waitTrace(t, s, id, "succeeded")
	t.Log("resumed", time.Since(clock))
	resume(last, "after-publish", 409)
	s.restart()
	if got := s.cli("", "run", "get", id)["run"].(record); got["state"] != "succeeded" || got["current_generation_id"] != last["current_generation_id"] {
		t.Fatal(got)
	}
	lastID := last["last_attempt_id"].(string)
	for _, a := range []string{firstID, lastID} {
		resp := s.request("GET", path+"task-evidence?attempt_id="+a, nil, false, 200)
		raw, _ := json.Marshal(resp)
		if !strings.Contains(string(raw), "image_sha256") || strings.Contains(string(raw), work) || strings.Contains(string(raw), "private-name") || strings.Contains(string(raw), ".sif") {
			t.Fatal(string(raw))
		}
		items := resp["items"].([]any)
		if len(items) != 3 || resp["complete"] != true {
			t.Fatal(resp)
		}
		for _, v := range items {
			task := v.(record)
			if task["process"] == "COUNT" {
				want := "SUCCEEDED"
				if a == lastID {
					want = "CACHED"
				}
				if task["execution"] != want || task["produced_by_attempt_id"] != firstID || task["sample_id"] == nil {
					t.Fatal(task)
				}
			} else if a == lastID && task["execution"] != "SUCCEEDED" || a == firstID && task["execution"] != "FAILED" {
				t.Fatal(task)
			}
		}
	}
	// Keep the receipt independently of the two copies. These have the
	// same output bytes but belong to different executions.
	generation := last["current_generation_id"].(string)
	expected := s.request("GET", path+"generations/"+generation+"/handoff", nil, false, 200)
	digest := expected["manifest_sha256"].(string)
	s.stop()
	gen := func(run string, st record) string {
		return filepath.Join(s.volumes[safefs.Bundle], "runs", run, "generations", st["current_generation_id"].(string))
	}
	src, control := gen(id, last), gen(cold, complete)
	for _, verb := range []string{"verify", "inspect"} {
		got := offlineDelivery(t, bin, src, verb, true, "--manifest-sha256", digest)
		if got["run_id"] != id || got["attempt_id"] != lastID || got["generation_id"] != generation || got["manifest_sha256"] != digest {
			t.Errorf("%s did not identify the resumed handoff", verb)
		}
		if verb == "inspect" && got["bundle"].(record)["attempt_id"] != lastID {
			t.Fatal("inspection changed attempt")
		}
		rejected := offlineDelivery(t, bin, control, verb, false, "--manifest-sha256", digest)
		if !pack.EqualJSON(rejected["issues"], []any{"digest mismatch manifest.json"}) || rejected["bundle"] != nil || rejected["manifest_sha256"] != nil {
			t.Errorf("%s returned a receipt or an inspection for a different run", verb)
		}
	}
	for _, file := range []string{"results/s000001.txt", "results/s000002.txt", "results/counts.tsv", "artifacts.json", "qc.json", "samples.json"} {
		if readFixture(t, src, file) != readFixture(t, control, file) {
			t.Fatal("differs from cold", file)
		}
	}
	if readFixture(t, src, "results/counts.tsv") != "fragments\n17\n" {
		t.Fatal("wrong result")
	}
	var l bundle.TraceLock
	lock := readFixture(t, src, "lock.json")
	requireOK(t, json.Unmarshal([]byte(lock), &l))
	if strings.Contains(lock, work) || strings.Contains(lock, ".sif") || strings.Contains(lock, "private-name") || len(l.Execution.Cache.Keys) != 2 || l.Execution.Cache.Parent != firstID {
		t.Fatal(lock)
	}
	var coldLock bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, control, "lock.json")), &coldLock))
	if coldLock.Execution.Session == l.Execution.Session || l.Execution.Cache.Envelope != coldLock.Execution.Cache.Envelope || len(coldLock.Execution.Cache.Keys) != 0 {
		t.Fatal("cold and resumed sessions or inputs do not match the controls")
	}
	for _, v := range []bundle.TraceLock{coldLock, l} {
		if v.Trace.IndexSource != "trace" || v.Trace.Index != "" {
			t.Fatal("incorrect trace index attribution")
		}
		if os.Getenv("HELIXWEAVE_TEST_APPTAINER") != "" && v.Trace.Runtime != "apptainer" {
			t.Fatalf("expected Apptainer trace, got %q", v.Trace.Runtime)
		}
		if len(v.Trace.Images) != 3 || len(v.Trace.Tasks) != 3 {
			t.Fatal("wrong deployment or task count")
		}
		for _, row := range v.Trace.Tasks {
			if row.Process == "INACTIVE" || len(row.Sources) != 1 {
				t.Fatal(row)
			}
			if v.Attempt == coldLock.Attempt && (row.Status != "COMPLETED" || row.Origin != coldLock.Attempt) {
				t.Fatal("false cold hit")
			}
			t.Logf("task %s %s %s %s %s %s %s %s", v.Attempt, row.Process, row.Tag, row.Status, row.Hash, row.Image, row.Origin, row.Sources[0])
		}
	}
	for _, a := range []string{firstID, lastID} {
		raw := readFixture(t, work, path+"attempts/"+a+"/trace.tsv")
		sha := pack.Digest([]byte(raw))
		if !strings.Contains(raw, work) || !strings.Contains(lock, sha) {
			t.Fatal("trace binding", a)
		}
		t.Logf("attempt %s trace %d bytes %s", a, len(raw), sha)
	}
	for _, source := range []string{src, control} {
		checkTraceCopy(t, bin, source, nil)
	}
	for _, bad := range []string{"missing", "task", "image", "origin", "hash", "role", "parent", "reuse", "session", "source", "extra", "downgrade", "no-exit", "branch", "raw-swap", "id-swap", "both-indexes", "unknown-index", "missing-index"} {
		t.Run(bad, func(t *testing.T) {
			checkTraceCopy(t, bin, src, func(d string) {
				var v bundle.TraceLock
				requireOK(t, json.Unmarshal([]byte(lock), &v))
				ts := v.Trace.Tasks
				switch bad {
				case "missing":
					v.Trace.Tasks = ts[:2]
				case "both-indexes":
					v.Trace.Index = strings.Repeat("a", 64)
				case "unknown-index":
					v.Trace.IndexSource = "other"
				case "missing-index":
					v.Trace.IndexSource = ""
				case "raw-swap":
					v.Trace.SHA = strings.Repeat("a", 64)
					writeFixture(t, d, "lock.json", v)
					return
				case "id-swap":
					ts[0].ID = "99"
					writeFixture(t, d, "lock.json", v)
					return
				case "no-exit":
					ts[0].Exit = nil
				case "branch":
					ts[0].Process = "INACTIVE"
				case "task":
					ts[0].Process = "WRONG"
				case "image":
					ts[0].Image = strings.Repeat("a", 64)
				case "origin":
					ts[0].Origin = lastID
				case "hash":
					ts[0].Hash = strings.Repeat("f", 32)
				case "role":
					ts[0].Tag = ts[1].Tag
				case "parent":
					v.Execution.Cache.Parent = ""
				case "reuse":
					ts[0].Status = "COMPLETED"
				case "session":
					v.Execution.Session = strings.Repeat("a", 64)
				case "source":
					ts[0].Sources = ts[1].Sources
				case "extra":
					writeFixture(t, d, "lock.json", strings.Replace(lock, `"trace":{`, `"trace":{"workdir":"secret",`, 1))
					return
				case "downgrade":
					v.Version = 1
				}
				// Reseal the public receipts too, so malformed task links
				// have to fail the semantic checks.
				raw, err := json.Marshal(v)
				requireOK(t, err)
				writeFixture(t, d, "lock.json", strings.ReplaceAll(string(raw), v.Evidence.Receipt, v.Receipt()))
			})
		})
	}
}

func checkTraceCopy(t *testing.T, bin, src string, edit func(string)) {
	t.Helper()
	dst := t.TempDir()
	requireOK(t, os.CopyFS(dst, os.DirFS(src)))
	if edit != nil {
		edit(dst)
		resealCopy(t, dst, readManifest(t, dst))
	}
	cmd := exec.CommandContext(t.Context(), "unshare", "-Urn", bin, "bundle", "verify", dst, "--json")
	cmd.Dir = t.TempDir()
	cmd.Env = []string{"HOME=" + cmd.Dir, "PATH=/usr/bin:/bin"}
	raw, err := cmd.CombinedOutput()
	var v bundle.Verification
	if json.Unmarshal(raw, &v) != nil || (err == nil) != (edit == nil) || v.OK != (edit == nil) || edit != nil && !slices.Contains(v.Issues, "invalid result evidence") {
		t.Fatal(fmt.Sprint(err), string(raw))
	}
}

func TestNextflowRejectsBadTraceBeforePublication(t *testing.T) {
	t.Setenv("HELIXWEAVE_TEST_NEXTFLOW", "")
	bin := buildService(t)
	for _, bad := range []string{"missing", "branch", "owner", "image", "reused"} {
		t.Run(bad, func(t *testing.T) {
			s, inputs := traceService(t, bin)
			defer s.stop()
			id, st := startTrace(t, s, inputs, bad, bad, "verification_failed")
			if st["current_generation_id"] != nil || st["resume_eligible"] == true {
				t.Fatal(st)
			}
			s.restart()
			got := s.request("GET", "runs/"+id+"/task-evidence", nil, false, 200)
			if got["complete"] != false || len(got["items"].([]any)) != 0 || !strings.Contains(fmt.Sprint(got["issues"]), "TRACE_UNAVAILABLE") {
				t.Fatal(got)
			}
			s.stop()
			db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			ctrl := controlSQL{db, t}
			if ctrl.count("SELECT count(*) FROM run_attempts WHERE failure_phase='trace'") != 1 || ctrl.count("SELECT count(*) FROM run_generations") != 0 {
				t.Fatal("trace failure not isolated")
			}
		})
	}
}
