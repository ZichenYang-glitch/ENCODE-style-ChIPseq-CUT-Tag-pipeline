package main

import (
	"context"
	"encoding/json"
	"errors"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"syscall"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Exercise the Pack's actual preparation command. Leave a decoy and a
// missing file at the old absolute paths, outside the selected revision.
func memberDraft(t *testing.T, source string) (*pack.AST, fixtureCase) {
	t.Helper()
	kit, original := t.TempDir(), t.TempDir()
	draft := filepath.Join(t.TempDir(), "test")
	bulk := filepath.Join(kit, "packs/bulk-rnaseq")
	requireOK(t, os.CopyFS(bulk, os.DirFS(bulkDir)))
	requireOK(t, os.Symlink(buildService(t), filepath.Join(kit, "helixweave")))
	writeFixture(t, kit, "start-site", readFixture(t, "../../packaging/linux", "start-site"))
	runCLI := func(args ...string) {
		t.Helper()
		if out, err := exec.CommandContext(t.Context(), args[0], args[1:]...).CombinedOutput(); err != nil {
			t.Fatalf("%v: %s", err, out)
		}
	}
	runCLI("python3", "-I", filepath.Join(kit, "start-site"), "--prepare", draft, "--bulk-test")
	dir := filepath.Join(draft, "pack")
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Compile(root)
	requireOK(t, err)
	args := []string{"--name", "marker", "--assembly", "synthetic", "--version", "test1", "--metadata", "annotation_style=gencode"}
	for slot, name := range map[string]string{
		"additional_fasta": "a.fa", "bbsplit_fasta_list": "list.csv", "fasta": "f.fa", "gff": "f.gff",
		"gtf": "f.gtf", "hisat2_index": "h.idx", "salmon_index": "s.idx", "transcript_fasta": "t.fa",
	} {
		data := slot + "\n"
		if slot == "bbsplit_fasta_list" {
			data = "blue," + original + "/chosen/one.fa\ngreen," + original + "/chosen/two.fa\n"
		}
		writeFixture(t, original, name, data)
		args = append(args, "--file", slot+"="+name)
	}
	ref := referenceCLI(t, dir, original, args...)
	var site record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, draft, "site.json")), &site))
	site["Reference"], site["ReferenceRevisions"] = ref, []string{"test1"}
	site["Volumes"] = record{"reference_root": original}
	writeFixture(t, draft, "site.json", site)
	requireOK(t, os.Mkdir(filepath.Join(original, "chosen"), 0700))
	targets := record{}
	for short, item := range map[string][2]string{"blue": {"chosen/one.fa", "AAA"}, "green": {"chosen/two.fa", "BBB"}} {
		writeFixture(t, original, item[0], item[1])
		targets[short] = record{"relative_path": item[0], "size_bytes": len(item[1]), "sha256": pack.Digest([]byte(item[1]))}
	}
	writeFixture(t, original, "chosen/third.fa", "unselected")
	writeFixture(t, draft, "proof.json", record{"candidate_lock_sha256": a.LockDigest(), "reference": ref, "targets": targets})
	runCLI(filepath.Join(bulk, "site/test/check-members"), draft, "--reference-root", original,
		"--evidence", filepath.Join(draft, "proof.json"), "--selected", "chosen/two.fa", "--selected", "chosen/one.fa", "--prepare-revision", "test2")

	requireOK(t, os.CopyFS(source, os.DirFS(original)))
	writeFixture(t, original, "chosen/one.fa", "XXX")
	requireOK(t, os.Remove(filepath.Join(original, "chosen/two.fa")))
	writeFixture(t, source, "members-test2.csv", readFixture(t, draft, "members-test2/members-test2.csv"))
	site["Reference"] = json.RawMessage(readFixture(t, draft, "members-test2/reference.json"))
	site["ReferenceRevisions"] = []string{"test2"}
	site["Volumes"] = record{"reference_root": source}
	writeFixture(t, draft, "candidate.json", site)
	var candidate deployment
	requireOK(t, loadConfig(filepath.Join(draft, "candidate.json"), &candidate))
	if candidate.PackLockSHA256 != "<independent-test-pack-lock-sha256>" {
		t.Fatal("draft approval changed")
	}
	requireOK(t, os.CopyFS(filepath.Join(source, "reads"), os.DirFS(bulkDir+"/fixtures/reads")))
	var cases []fixtureCase
	requireOK(t, decodeManifest([]byte(readFixture(t, bulkDir, "fixtures/conformance.json")), &cases))
	c := cases[0]
	c.Reference, c.PlanFiles, c.EngineParams = candidate.Reference, candidate.PlanFiles, candidate.EngineParams
	c.Inputs.(record)["config"] = record{}
	for _, row := range c.Inputs.(record)["samples"].([]any) {
		row.(record)["reference_id"] = candidate.ReferenceRevisions[0]
	}
	return a, c
}

// This is the engine process under the real supervisor, after read-only mounts.
// Follow only the list supplied by the native parameter file, from launch cwd.
const inspectMemberList = `
import csv,errno,json
params=json.loads(Path(arg('-params-file')).read_text())
table=Path(params['bbsplit_fasta_list'])
assert table==Path('members-test2.csv')
rows=list(csv.reader(table.open()))
assert rows==[['blue','chosen/one.fa'],['green','chosen/two.fa']]
assert sorted(str(p) for p in Path('chosen').iterdir())==[row[1] for row in rows]
assert not Path('list.csv').exists()
assert [Path(name).read_bytes() for _,name in rows]==[b'AAA',b'BBB']
for p in [table]+[Path(name) for _,name in rows]:
 assert not p.is_symlink() and p.resolve().is_relative_to(Path.cwd())
 try: p.chmod(0o600)
 except OSError as e: assert e.errno in (errno.EROFS, errno.EACCES)
 else: raise AssertionError("mutable input")
`

func TestBulkTestSelectedMembers(t *testing.T) {
	source, work, db, bin := t.TempDir(), t.TempDir(), t.TempDir(), t.TempDir()
	a, c := memberDraft(t, source)
	open := func(role safefs.Role, path string) *safefs.Root {
		r, err := safefs.Open(role, path, safefs.Options{TemporaryCI: true})
		requireOK(t, err)
		t.Cleanup(func() { _ = r.Close() })
		return r
	}
	root := open(safefs.Reference, source)
	admit := func() (pack.FixtureInput, error) {
		return a.AdmitFixture(root, c.Reference, nil, c.Inputs, c.EngineParams)
	}
	in, err := admit()
	requireOK(t, err)
	if len(in.Files) != 11+8+2 {
		t.Fatal("unexpected launch file count", len(in.Files))
	}
	selection, err := runner.SelectFiles(a.Driver(), in.Files)
	requireOK(t, err)
	rendered, _, err := a.RenderPlan(c.PlanFiles, in.Inputs, in.Slots, c.EngineParams)
	requireOK(t, err)
	files := map[string][]byte{}
	for path, data := range rendered {
		files[filepath.Base(path)] = data
	}

	// Reuse the interrupted marker simulator. No site, account, engine or
	// container is installed or approved by this fixture.
	head, _, ok := strings.Cut(simulated, " total=0")
	if !ok {
		t.Fatal("missing simulator task boundary")
	}
	probe := strings.NewReplacer(
		`assert "trace.raw=true" in conf and Path(arg('-params-file')).read_text()=='{"enabled":true,"unit":"fragments"}'`, inspectMemberList,
		`failed=Path('interrupt').exists() or fault=="partial"`, `failed='-resume' not in sys.argv`,
	).Replace(head) + ` task(1,'JOIN','-','marker.txt','ok',failed)
sys.exit(42 if failed else 0)
`
	writeFixture(t, bin, "probe", probe)
	writeFixture(t, bin, "main.nf", "marker")
	writeFixture(t, bin, "test.sif", "marker")
	marker := pack.Digest([]byte("marker"))
	site := runner.Site{Engine: a.Driver(), Version: "fixture", Endpoint: "test", Runtime: "apptainer", Profile: marker,
		Config: proctree.Config{AllowSubreaper: true}, Entry: filepath.Join(bin, "main.nf"), Program: filepath.Join(bin, "probe"),
		TaskImages: map[string]runner.TaskImage{"JOIN": {Image: filepath.Join(bin, "test.sif"), SHA256: marker}}}
	requireOK(t, os.Chmod(site.Program, 0700))
	raw, err := json.Marshal(site)
	requireOK(t, err)
	requireOK(t, os.MkdirAll(filepath.Join(db, "locks/run"), 0700))
	writeFixture(t, db, "locks/run/trace-plan.json", runner.TracePlan{Entry: marker, Launcher: pack.Digest([]byte(probe)), Site: pack.Digest(raw),
		Rules: []runner.TraceRule{{Process: "JOIN", Tag: "-", Role: "marker", Pattern: "marker.txt", Kind: "run", Cardinality: "one"}}})
	permit := func(context.Context, runner.LaunchIntent) error { return nil }
	d := runner.Local{DB: open(safefs.Database, db), Work: open(safefs.Work, work), Site: site, PlanFiles: c.PlanFiles, Permit: permit, CheckMaterialize: permit}
	local := d.WithFiles(selection)
	plan := runner.Plan{PackLock: a.LockDigest(), Digest: in.Digest, References: in.References, Inputs: files}
	envelope, err := plan.Envelope(site.Engine+"/"+site.Version, site.Profile, marker, pack.GitSource{}, true)
	requireOK(t, err)
	i := runner.LaunchIntent{CleanupScope: runner.CleanupScope{Run: "run", Endpoint: site.Endpoint, Attempt: "a1", Epoch: 1}, Operation: "start",
		Mode: "local", Isolation: "subreaper_pgid", Engine: site.Engine, Version: site.Version, Profile: site.Profile, Envelope: envelope, Number: 1}
	attempt := func(code int) string {
		t.Helper()
		requireOK(t, local.Materialize(i, files))
		h, err := local.Launch(t.Context(), i)
		requireOK(t, err)
		for end := time.Now().Add(15 * time.Second); time.Now().Before(end); time.Sleep(10 * time.Millisecond) {
			r, err := local.Reconcile(t.Context(), i, &h)
			if err != nil && !errors.Is(err, syscall.EWOULDBLOCK) {
				t.Fatal(err)
			}
			if err == nil && r.Drained {
				if r.Exit == nil || *r.Exit != code || r.Session == "" {
					t.Fatalf("probe failed: %+v %s", r, readFixture(t, work, "runs/run/attempts/"+i.Attempt+"/stderr"))
				}
				t.Log(i.Attempt, "read AAA, BBB from launch cwd, hidden third file, read-only list and targets")
				return r.Session
			}
		}
		t.Fatal("member probe did not drain")
		return ""
	}
	session := attempt(42)
	requireOK(t, local.CheckResume(i, session))
	short := slices.DeleteFunc(slices.Clone(in.Files), func(f pack.LaunchFile) bool { return f.Path == "chosen/two.fa" })
	partial, err := runner.SelectFiles(a.Driver(), short)
	requireOK(t, err)
	if d.WithFiles(partial).CheckResume(i, session) == nil {
		t.Fatal("cache accepted selection missing the second target")
	}
	t.Log("same selection allowed to resume, omission of second target rejected")
	i.Parent, i.Attempt, i.Number, i.Epoch, i.Session = i.Attempt, "a2", 2, 2, session
	if attempt(0) != session {
		t.Fatal("resume switched sessions")
	}
	requireOK(t, local.Materialize(i, files))
	reject := func(reason string) {
		t.Helper()
		if _, err := admit(); err == nil {
			t.Fatal("old reference accepted", reason)
		}
		if local.Materialize(i, files) == nil {
			t.Fatal("old launch view reused after", reason)
		}
		t.Log("registration and sealed replay rejected", reason)
	}
	writeFixture(t, source, "chosen/two.fa", "BBX")
	reject("same-size replacement")
	requireOK(t, os.Remove(filepath.Join(source, "chosen/two.fa")))
	reject("missing target")
}
