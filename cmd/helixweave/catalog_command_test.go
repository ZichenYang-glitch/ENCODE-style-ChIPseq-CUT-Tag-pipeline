package main

import (
	"bytes"
	"encoding/json"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func catalogCLI(t *testing.T, site, code string, args ...string) catalogChange {
	t.Helper()
	read := func() []byte { b, err := os.ReadFile(site); requireOK(t, err); return b }
	before := read()
	var out bytes.Buffer
	rc := run(append(append([]string{"pack"}, args...), "--config", site, "--json"), &out)
	var r catalogChange
	requireOK(t, json.Unmarshal(out.Bytes(), &r))
	if r.Code != code || (rc == 0) != (code == "") || r.OK != (rc == 0) || r.Code != "" && (r.Written || r.Hint == "") || strings.Contains(out.String(), filepath.Dir(site)) || !bytes.Equal(before, read()) {
		t.Fatalf("expected %q and unchanged source, got %d %s", code, rc, &out)
	}
	return r
}

func awaitCatalog(t *testing.T, s serviceTest, version string) {
	t.Helper()
	for end := time.Now().Add(5 * time.Second); ; {
		list := s.request("GET", "workflows/", nil, true, 200)["workflows"].([]any)
		if version == "" && len(list) == 1 || version != "" && len(list) == 2 && list[1].(record)["version"] == version {
			return
		}
		if time.Now().After(end) {
			t.Fatal("catalog did not refresh", version)
		}
		time.Sleep(10 * time.Millisecond)
	}
}

func TestCatalogImport(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s, draft := startCatalogService(t, dir)
	defer s.stop()
	extra := extraPack(t)
	candidate := filepath.Join(t.TempDir(), "next.json")
	apply := func(want string) {
		t.Helper()
		requireOK(t, os.Rename(candidate, s.cfg))
		s.hup()
		awaitCatalog(t, s, want)
		if !pack.EqualJSON(s.request("GET", countAPI+"intake-draft", nil, true, 200), draft) {
			t.Fatal("catalog change modified the original draft")
		}
	}
	stage := func(p localPack, code string, out ...string) catalogChange {
		return catalogCLI(t, s.cfg, code, append([]string{"import", p.PackDir, "--lock-sha256", p.PackLockSHA256}, out...)...)
	}
	preview := stage(extra, "")
	if preview.Candidates != nil || preview.Written || preview.Action != "add" || preview.Apply != "reload" || preview.ID != "extra-count" {
		t.Fatal(preview)
	}
	if r := stage(extra, "REFERENCE_INVALID", "--check-reference", "v1", "--out", candidate); !strings.Contains(r.Hint, "Omit --check-reference") {
		t.Fatal(r)
	}
	stage(extra, "OUTPUT_UNAVAILABLE", "--out", s.cfg)
	if got := stage(extra, "", "--out", candidate); !got.Written {
		t.Fatal(got)
	}
	apply("2.0.0")
	if r := stage(extra, "", "--out", candidate); r.Action != "unchanged" || r.Written {
		t.Fatal(r)
	}
	s.request("GET", "workflows/extra-count/intake-draft", nil, true, 404)
	next := extraPack(t)
	decl := strings.Replace(readFixture(t, next.PackDir, "workflow.yaml"), "Extra count", "Other name", 1)
	writeFixture(t, next.PackDir, "workflow.yaml", decl)
	next.PackLockSHA256 = lockInputPack(t, next.PackDir).LockDigest()
	stage(next, "VERSION_CONFLICT", "--out", candidate)
	writeFixture(t, next.PackDir, "workflow.yaml", strings.Replace(decl, "2.0.0", "3.0.0", 1))
	next.PackLockSHA256 = lockInputPack(t, next.PackDir).LockDigest()
	tmp := t.TempDir()
	missing := []string{"upstream/params.json", "workbench.schema.json"}
	for _, n := range missing {
		requireOK(t, os.Rename(filepath.Join(next.PackDir, n), filepath.Join(tmp, filepath.Base(n))))
	}
	got := stage(next, "MISSING_FILES", "--out", candidate)
	if !slices.Equal(got.Missing, missing) {
		t.Fatal(got)
	}
	if _, e := os.Stat(candidate); !os.IsNotExist(e) {
		t.Fatal("failed import or no-op created output")
	}
	awaitCatalog(t, s, "2.0.0")
	for _, n := range missing {
		requireOK(t, os.Rename(filepath.Join(tmp, filepath.Base(n)), filepath.Join(next.PackDir, n)))
	}
	if r := stage(next, "", "--out", candidate); r.Action != "replace" || !r.Written {
		t.Fatal(r)
	}
	apply("3.0.0")
	catalogCLI(t, s.cfg, "DEFAULT_PACK", "disable", "sample-count", "--out", candidate)
	catalogCLI(t, s.cfg, "OUTPUT_UNAVAILABLE", "disable", "extra-count", "--out", filepath.Join(next.PackDir, "preview.json"))
	if r := catalogCLI(t, s.cfg, "", "disable", "extra-count", "--out", candidate); r.Action != "remove" || !r.Written || r.Apply != "reload" {
		t.Fatal(r)
	}
	apply("")
	catalogCLI(t, s.cfg, "PACK_NOT_FOUND", "disable", "extra-count")
}

func TestCatalogReferenceDiscovery(t *testing.T) {
	s, d := referencePair(t)
	p := d.ExecutionPacks[0]
	d.ExecutionPacks = nil
	root := s.volumes[safefs.Reference]
	one, two := sequenceRef(t, root, "v1"), sequenceRef(t, root, "v2")
	two.Name = one.Name
	two.Slots = map[string]pack.ReferenceSlot{"sequence": {Kind: "file", Path: "v2.fa"}}
	other, wrong := *one, *two
	other.Version, other.Contract = "v3", "different"
	wrong.Version, wrong.Slots = "v4", map[string]pack.ReferenceSlot{"elsewhere": {Kind: "file", Path: "v2.fa"}}
	requireOK(t, os.Remove(filepath.Join(root, "v2.fa")))
	args := []string{"import", p.PackDir, "--lock-sha256", p.PackLockSHA256}
	preview := func() catalogChange { return catalogCLI(t, s.write(d), "", args...) }
	out := filepath.Join(t.TempDir(), "checked.json")
	reject := func(id, guidance string) {
		t.Helper()
		c := catalogCLI(t, s.write(d), "REFERENCE_INVALID", append(args, "--check-reference", id, "--out", out)...)
		if c.Checked != "" || !strings.Contains(c.Hint, guidance) || strings.Contains(c.Hint, root) || strings.Contains(c.Hint, "v2.fa") {
			t.Fatal(id, c)
		}
		if _, err := os.Stat(out); !os.IsNotExist(err) {
			t.Fatal("failed reference check created output")
		}
	}
	d.References = []*pack.Reference{two, &other, &wrong, one}
	want := []pack.ReferenceCandidate{{Name: one.Name, Revision: "v2"}, {Name: one.Name, Revision: "v1"}}
	r := preview()
	if !slices.Equal(r.Candidates, want) || r.Written || r.Checked != "" {
		t.Fatal(r)
	}
	if c := catalogCLI(t, s.write(d), "", append(args, "--check-reference", "v1")...); c.Checked != "v1" {
		t.Fatal(c)
	}
	reject("v2", "Restore")
	writeFixture(t, root, "v2.fa", "fixture v1\n")
	reject("v2", "content verification")
	reject("v3", "reference_candidates")
	reject("v4", "reference_candidates")
	d.References = []*pack.Reference{&other}
	if r = preview(); r.Candidates == nil || len(r.Candidates) > 0 {
		t.Fatal(r)
	}
	reject("v3", "contract and slots")
	d.Reference, d.References = one, nil
	delete(d.Volumes, safefs.Reference)
	if r = preview(); !slices.Equal(r.Candidates, want[1:]) {
		t.Fatal(r)
	}
	reject("absent", "reference_candidates")
	reject("v1", "reference_root")
	d.Volumes[safefs.Reference] = filepath.Join(root, "unmounted")
	reject("v1", "reference_root")
	d.References = []*pack.Reference{two}
	if r = preview(); r.Hint == "" || r.Candidates != nil {
		t.Fatal(r)
	}
	reject("v1", "reference registry")
	d.Reference, d.References = nil, []*pack.Reference{one, one}
	if r = preview(); r.Hint == "" || r.Candidates != nil {
		t.Fatal(r)
	}
	reject("v1", "unique")
}

func TestCatalogReferenceCheck(t *testing.T) {
	s, d := referencePair(t)
	entry := d.ExecutionPacks[0]
	d.ExecutionPacks = nil
	root := s.volumes[safefs.Reference]
	d.References = []*pack.Reference{sequenceRef(t, root, "v1"), sequenceRef(t, root, "v2")}
	d.ReferenceRevisions = []string{"v1"}
	site := s.write(d)
	out := filepath.Join(t.TempDir(), "checked.json")
	args := []string{"import", entry.PackDir, "--lock-sha256", entry.PackLockSHA256, "--out", out}
	check := func(id, code string) catalogChange {
		return catalogCLI(t, site, code, append(args, "--check-reference", id)...)
	}
	nested := filepath.Join(root, "group")
	requireOK(t, os.Mkdir(nested, 0700))
	for _, dir := range []string{entry.PackDir, filepath.Join(d.PackDir, "upstream"), nested, d.Volumes[safefs.Bundle], d.ScanRoots["intake"]} {
		args[len(args)-1] = filepath.Join(dir, "preview.json")
		check("v1", "OUTPUT_UNAVAILABLE")
		if _, err := os.Stat(args[len(args)-1]); !os.IsNotExist(err) {
			t.Fatal("modified protected directory")
		}
	}
	args[len(args)-1] = out
	check("absent", "REFERENCE_INVALID")
	writeFixture(t, root, "v2.fa", "different bytes")
	if r := check("v2", "REFERENCE_INVALID"); r.Checked != "" || !strings.Contains(r.Hint, "Restore") {
		t.Fatal(r)
	}
	r := check("v1", "")
	if r.Contract != "ref-v1" || !slices.Equal(r.Slots, []string{"sequence"}) || r.Checked != "v1" || !r.Written {
		t.Fatal(r)
	}
	var updated deployment
	requireOK(t, loadConfig(out, &updated))
	if len(updated.ReadOnlyPacks) != 1 {
		t.Fatal("missing read-only entry")
	}
	updated.ReadOnlyPacks = nil
	if !reflect.DeepEqual(d, updated) {
		t.Fatal("reference check changed site settings")
	}
}

func TestCatalogDisableKeepsRun(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	extra := extraPack(t)
	second := counterExecutionPack(t, s, d, extra)
	second.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
	d.ExecutionPacks = []executionPack{second}
	requireOK(t, os.Rename(s.write(d), s.cfg))
	s.restart()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	old := counterRun{wf: "extra-count", lock: extra.PackLockSHA256, count: 19}
	old.plan(t, s, true)
	out := filepath.Join(t.TempDir(), "next.json")
	r := catalogCLI(t, s.cfg, "", "disable", "extra-count", "--out", out)
	if r.Action != "recovery_only" || r.Apply != "restart" || !r.Written {
		t.Fatal(r)
	}
	if again := catalogCLI(t, out, "", "disable", "extra-count"); again.Action != "unchanged" {
		t.Fatal(again)
	}
	var staged deployment
	requireOK(t, loadConfig(out, &staged))
	d.ExecutionPacks[0].RecoveryOnly = true
	if !reflect.DeepEqual(d, staged) {
		t.Fatal("execution settings changed on retirement")
	}
	s.stop()
	requireOK(t, os.Rename(out, s.cfg))
	s.restart()
	s.request("GET", "workflows/extra-count/schema", nil, false, 404)
	s.request("GET", countAPI+"schema", nil, false, 200)
	s.request("POST", "runs/"+old.id+"/start", initialTrace(), false, 200)
	waitTrace(t, s, old.id, "succeeded")
}

func TestCatalogCandidateKeepsUnrelatedFields(t *testing.T) {
	extra := extraPack(t)
	dir, _, _ := observationPack(t, "zero")
	mainLock := lockInputPack(t, dir).LockDigest()
	saved := record{
		"PackDir": dir, "PackLockSHA256": mainLock, "ReferenceRevisions": []string{},
		"executionpacks": []record{{
			"PackDir": extra.PackDir, "PackLockSHA256": extra.PackLockSHA256, "recoveryonly": false,
			"EngineParams":       record{"keep": json.Number("98765432109876543210987654"), "zero": 0, "no": false},
			"ReferenceRevisions": []string{"v1"},
		}},
	}
	work := t.TempDir()
	writeFixture(t, work, "original.json", saved)
	site := filepath.Join(work, "original.json")
	next := filepath.Join(work, "candidate.json")
	catalogCLI(t, site, "", "disable", "extra-count", "--out", next)
	info, err := os.Stat(next)
	requireOK(t, err)
	if info.Mode().Perm()&0077 != 0 {
		t.Fatal("candidate visible outside its owner")
	}
	saved["executionpacks"].([]record)[0]["recoveryonly"] = true
	want, err := json.Marshal(saved)
	requireOK(t, err)
	got, err := pack.JSON([]byte(readFixture(t, work, "candidate.json")))
	requireOK(t, err)
	expected, err := pack.JSON(want)
	requireOK(t, err)
	if !reflect.DeepEqual(got, expected) {
		t.Fatal("unrelated site fields changed")
	}
	if again := catalogCLI(t, next, "", "disable", "extra-count"); again.Action != "unchanged" {
		t.Fatal(again)
	}
	other := extraPack(t)
	writeFixture(t, other.PackDir, "workflow.yaml", strings.Replace(readFixture(t, other.PackDir, "workflow.yaml"), "2.0.0", "3.0.0", 1))
	other.PackLockSHA256 = lockInputPack(t, other.PackDir).LockDigest()
	catalogCLI(t, site, "ACTIVE_PACK", "import", other.PackDir, "--lock-sha256", other.PackLockSHA256)
	historical := saved["executionpacks"].([]record)[0]
	active := record{"PackDir": other.PackDir, "PackLockSHA256": other.PackLockSHA256}
	for _, order := range [][]record{{historical, active}, {active, historical}} {
		saved["executionpacks"] = order
		writeFixture(t, work, "mixed.json", saved)
		r := catalogCLI(t, filepath.Join(work, "mixed.json"), "", "import", extra.PackDir, "--lock-sha256", extra.PackLockSHA256, "--out", next)
		if r.Action != "unchanged" || r.Apply != "none" || r.Written {
			t.Fatal(r)
		}
	}
}

func TestCatalogRejectsUnapprovedOrMalformedInputs(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	root := t.TempDir()
	site := filepath.Join(root, "site.json")
	out := filepath.Join(root, "staged.json")
	writeFixture(t, root, "site.json", localPack{dir, lockInputPack(t, dir).LockDigest()})
	path := t.TempDir()
	add := func(approved, code string) catalogChange {
		return catalogCLI(t, site, code, "import", path, "--lock-sha256", approved, "--out", out)
	}
	catalogCLI(t, site, "INVALID_ARGUMENTS", "import", path)
	if r := add(strings.Repeat("0", 64), "MISSING_FILES"); !slices.Equal(r.Missing, []string{"pack.lock.json"}) {
		t.Fatal(r)
	}
	for _, content := range []string{"{}", "null", "{", "[]"} {
		writeFixture(t, path, "pack.lock.json", content)
		add(pack.Digest([]byte(content)), "LOCK_INVALID")
	}
	other := extraPack(t)
	path = other.PackDir
	catalogCLI(t, site, "INVALID_ARGUMENTS", "import", path, "--lock-sha256", other.PackLockSHA256, "--check-reference", "", "--out", out)
	writeFixture(t, path, "upstream/params.json", "{}")
	if r := add("invalid-lock-never-echo", "LOCK_INVALID"); r.Lock != "" || len(r.Missing) > 0 {
		t.Fatal("unapproved input echoed")
	}
	add(other.PackLockSHA256, "INVALID_PACK")
	writeFixture(t, root, "site.json", `{"ReadOnlyPacks":[], "readonlypacks":[]}`)
	add(other.PackLockSHA256, "INVALID_SITE")
	if _, err := os.Stat(out); !os.IsNotExist(err) {
		t.Fatal("invalid input created a candidate")
	}
}
