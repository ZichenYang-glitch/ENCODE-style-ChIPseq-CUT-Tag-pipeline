package main

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
)

// Plain text markers only. Run inside the real supervisor and use the paths
// from both plan files. Mode 0400 alone would let the owner chmod or unlink.
const snakeInputProbe = `#!/usr/bin/python3
import base64, csv, errno, json, sys, time
from pathlib import Path
def arg(key):
    return Path(sys.argv[sys.argv.index(key)+1])
assert arg("--directory") == Path.cwd() and "--rerun-incomplete" not in sys.argv
assert arg("--configfile") == Path.cwd() / "plan/options.json"
row, = csv.DictReader(Path("plan/sheet.csv").open())
assert row["sample"] == "s000001"
reads = [Path(row[k]) for k in ("fastq_1","fastq_2")]
prefix = json.loads(arg("--configfile").read_text())["fasta"]
refs = [Path(prefix+"."+i+".bt2") for i in ("1","2","3","4","rev.1","rev.2")]
assert reads == [Path("lane/S_R1.fq"),Path("lane/S_R2.fq")] and prefix == "refs/item"
assert set(Path("lane").iterdir()) == set(reads) and set(Path("refs").iterdir()) == set(refs)
assert {p.name for p in Path.cwd().iterdir()} == {"plan","lane","refs","results",".snakemake"}
assert {p.name for p in Path("plan").iterdir()} == {"options.json","sheet.csv"}
assert [p.read_text() for p in refs] == [p.name for p in refs]
def denied(action):
    try: action()
    except OSError as e:
        assert e.errno in (errno.EROFS,errno.EACCES,errno.EBUSY)
    else: raise AssertionError("mutable input")
for p in reads + refs:
    assert p.is_file() and not p.is_symlink()
    denied(lambda: p.chmod(0o600))
    denied(lambda: p.write_text("changed"))
    denied(p.unlink)
    denied(lambda: (p.parent / "other").touch())
value = sum(int(p.read_text()) for p in reads)
out = Path("results/counts.tsv")
assert [p.read_text() for p in reads] == ["12","8"] and not out.exists()
print(f"selected=2+6 read-only, no siblings, current={value}")
# A workflow can keep private intermediates outside its declared results.
scratch = Path("private-job") / "counts.tsv"
scratch.parent.mkdir()
scratch.write_text("fragments\n%d\n" % value)
key = base64.urlsafe_b64encode(bytes(out)).decode()
marker = Path(".snakemake/incomplete") / key
marker.write_text("{}")
out.write_bytes(scratch.read_bytes())
if not Path("../omit-record").exists():
    (Path(".snakemake/metadata") / key).write_text(json.dumps(
        dict(record_format_version=6,rule="marker",job_hash=1,incomplete=False,
             starttime=time.time(),endtime=out.stat().st_mtime)))
    marker.unlink()
`

func TestSnakemakeSelectedInputs(t *testing.T) {
	dir, _ := inputPack(t, false)
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "driver: custom", "driver: snakemake\n  output_mode: files", 1))
	writeFixture(t, dir, "upstream/params.json", strings.Replace(readFixture(t, dir, "upstream/params.json"), `"file-path"`, `"path"`, 1))
	lockInputPack(t, dir)
	reads := t.TempDir()
	requireOK(t, os.Mkdir(filepath.Join(reads, "lane"), 0700))
	stamps := map[string]string{}
	marker := func(root, name, data string) {
		t.Helper()
		writeFixture(t, root, name, data)
		info, err := os.Stat(filepath.Join(root, name))
		requireOK(t, err)
		stamps[name] = pack.FileStamp(info)
	}
	marker(reads, "lane/S_R1.fq", "12")
	marker(reads, "lane/S_R2.fq", "8")
	writeFixture(t, reads, "lane/private", "not selected")
	writeFixture(t, reads, "other", "not selected")
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		var site runner.Site
		requireOK(t, loadConfig(d.SiteProfile, &site))
		site.Engine, site.Program = "snakemake", filepath.Join(t.TempDir(), "probe")
		requireOK(t, os.WriteFile(site.Program, []byte(snakeInputProbe), 0700))
		writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
		d.ScanRoots["intake"] = reads
		d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/sheet.csv", Parameters: "plan/options.json"}
		root := d.Volumes[safefs.Reference]
		requireOK(t, os.Mkdir(filepath.Join(root, "refs"), 0700))
		requireOK(t, os.Mkdir(filepath.Join(root, "lane"), 0700))
		writeFixture(t, root, "refs/private", "not selected")
		ref := &pack.Reference{Name: "marker", Version: "v1", Assembly: "synthetic", Contract: "ref-v1",
			Slots: map[string]pack.ReferenceSlot{"sequence": {Kind: "prefix", Path: "refs/item"}}}
		for _, suffix := range []string{"1", "2", "3", "4", "rev.1", "rev.2"} {
			name := "item." + suffix + ".bt2"
			marker(root, "refs/"+name, name)
			ref.Members = append(ref.Members, pack.ReferenceMember{Slot: "sequence", Path: "refs/" + name, Size: int64(len(name)), SHA: pack.Digest([]byte(name))})
		}
		raw, err := json.Marshal(ref.Members)
		requireOK(t, err)
		raw, err = jcs.Transform(raw)
		requireOK(t, err)
		ref.ClosureSHA256 = pack.Digest(raw)
		other := *ref
		other.Version = "unproven"
		d.References = []*pack.Reference{ref, &other, sequenceRef(t, root, "v2"), sequenceRef(t, root, "v3"), namedSequenceRef(t, root, "conflict", "lane/S_R1.fq")}
	})
	defer s.stop()
	plan := selectedInputPlanner(t, s)
	id := plan("v1", 200)
	unproven := plan("unproven", 200)
	replaced, missing := plan("v2", 200), plan("v3", 200)
	plan("conflict", 409) // the current draft now points at another revision
	db := serviceDB(t, s.volumes[safefs.Database])
	defer func() { _ = db.Close() }()
	ctrl := controlSQL{db, t}
	launch := func(run string) string { return filepath.Join(s.volumes[safefs.Work], "runs", run, "cache/launch") }
	if _, err := os.Stat(launch(id)); !os.IsNotExist(err) || ctrl.count("SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("preflight staged files or started an attempt")
	}
	t.Log("preflight rejected conflicting paths, zero attempts and no launch directory")
	refs := s.volumes[safefs.Reference]
	v2 := filepath.Join(refs, "v2.fa")
	stat, err := os.Stat(v2)
	requireOK(t, err)
	requireOK(t, os.Rename(v2, v2+".old"))
	writeFixture(t, refs, "v2.fa", "fixture v2\n")
	requireOK(t, os.Chtimes(v2, stat.ModTime(), stat.ModTime()))
	requireOK(t, os.Remove(filepath.Join(refs, "v3.fa")))
	for _, run := range []string{replaced, missing} {
		if s.request("POST", "runs/"+run+"/start", initialTrace(), false, 409)["code"] != "SNAPSHOT_STALE" {
			t.Fatal("source drift did not invalidate approval")
		}
	}
	if ctrl.count("SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("reserved after drift")
	}
	requireOK(t, os.MkdirAll(launch(unproven), 0700))
	writeFixture(t, launch(unproven), "omit-record", "")
	s.request("POST", "runs/"+unproven+"/start", initialTrace(), false, 200)
	failed := waitTrace(t, s, unproven, "verification_failed")
	if failed["current_generation_id"] != nil || failed["resume_eligible"] != false || ctrl.count("SELECT count(*) FROM run_generations") != 0 {
		t.Fatal("published or allowed resume without completion evidence")
	}
	t.Log("missing or replaced source prevented reservation, missing completion record yielded zero generations")
	for _, name := range []string{"lane/S_R1.fq", "refs/item.1.bt2", "results/counts.tsv"} {
		requireOK(t, os.MkdirAll(filepath.Join(launch(id), filepath.Dir(name)), 0700))
		writeFixture(t, launch(id), name, "99")
	}
	api := "runs/" + id + "/"
	s.request("POST", api+"start", initialTrace(), false, 200)
	st := waitTrace(t, s, id, "succeeded")
	attempt, gen := st["last_attempt_id"].(string), st["current_generation_id"].(string)
	t.Log(strings.TrimSpace(readFixture(t, s.volumes[safefs.Work], api+"attempts/"+attempt+"/stdout")))
	if st["resume_eligible"] != false || readFixture(t, s.volumes[safefs.Bundle], api+"generations/"+gen+"/results/counts.tsv") != "fragments\n20\n" ||
		readFixture(t, launch(id), "results/counts.tsv") != "99" || ctrl.count("SELECT count(*) FROM run_generations") != 1 {
		t.Fatal("wrong generation or reused a previous result")
	}
	metrics := s.request("GET", api+"qc-metrics?generation_id="+gen, nil, false, 200)["metrics"].([]any)
	if len(metrics) != 1 || metrics[0].(record)["value"] != "20" || metrics[0].(record)["source_artifact_id"] != "counts" {
		t.Fatal("incorrect QC attribution", metrics)
	}
	for name, stamp := range stamps {
		root := reads
		if strings.HasPrefix(name, "refs/") {
			root = refs
		}
		source, err := os.Stat(filepath.Join(root, name))
		requireOK(t, err)
		staged, err := os.Stat(filepath.Join(launch(id), attempt, name))
		requireOK(t, err)
		if pack.FileStamp(source) != stamp || os.SameFile(source, staged) || staged.Mode().Perm() != 0400 ||
			readFixture(t, root, name) != readFixture(t, launch(id), attempt+"/"+name) {
			t.Fatal("unexpected source or staged file", name)
		}
	}
	t.Log("published only 20, QC 20 from counts, sibling 99 intact, sources unchanged, independent copies, no resume")
}
