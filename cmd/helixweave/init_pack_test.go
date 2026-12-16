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

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func initFixture(t *testing.T) (deployment, runner.Site, string) {
	t.Helper()
	dir, _ := inputPack(t, true)
	decl := strings.NewReplacer(
		"driver: custom", "driver: nextflow\n  output_mode: files\n  processes: {JOIN: output, COUNT: auxiliary}",
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: JOIN, glob:",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	a := lockInputPack(t, dir)
	site := t.TempDir()
	writeFixture(t, site, "approved.lock.json", string(a.Lock()))
	profile := runner.Site{
		Program: filepath.Join(site, "offline"), Engine: "nextflow", Runtime: "docker", Version: "fixture",
		Entry: "previous", Profile: pack.Digest([]byte("profile")), Endpoint: "local",
		TaskImages: map[string]runner.TaskImage{},
	}
	writeFixture(t, site, "offline", "#!/bin/sh\nexit 42\n")
	requireOK(t, os.Chmod(profile.Program, 0700))
	profile.Config.AllowSubreaper = true
	for _, name := range []string{"COUNT", "JOIN", "OLD"} {
		sha := pack.Digest([]byte(name))
		profile.TaskImages[name] = runner.TaskImage{Image: "example.invalid/count@sha256:" + sha, SHA256: sha}
	}
	refs := t.TempDir()
	a1, a2 := sequenceRef(t, refs, "v1"), sequenceRef(t, refs, "v2")
	a2.Name = a1.Name
	d := deployment{
		Volumes:    map[safefs.Role]string{safefs.Reference: refs, safefs.Database: t.TempDir(), safefs.Work: t.TempDir(), safefs.Bundle: t.TempDir()},
		ScanRoots:  map[string]string{"intake": t.TempDir(), "private": t.TempDir()},
		References: []*pack.Reference{a1, a2},
		SlotID:     "old-slot",
	}
	d.SiteProfile = filepath.Join(site, "current.json")
	d.PackDir, d.PackLockSHA256 = t.TempDir(), pack.Digest([]byte("previous"))
	d.ReferenceRevisions = []string{"v1"}
	d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.csv", Parameters: "plan/params.json"}
	d.EngineParams = record{"input": d.PlanFiles.SampleSheet, "outdir": "results"}
	d.ExecutionPacks = []executionPack{{executionSettings: d.executionSettings, RecoveryOnly: true}}
	writeFixture(t, site, "current.json", profile)
	writeFixture(t, site, "site.json", d)
	return d, profile, dir
}

func initCLI(t *testing.T, want []string, args ...string) siteDraft {
	t.Helper()
	var out bytes.Buffer
	rc := run(append([]string{"init"}, args...), &out)
	var r siteDraft
	requireOK(t, json.Unmarshal(out.Bytes(), &r))
	if (rc == 0) != (want == nil) || r.OK != (rc == 0) || r.Ready || r.ServiceChecked || r.Next == "" || !slices.Equal(r.Missing, want) || rc != 0 && r.Written {
		t.Fatalf("want missing %v, exit %d: %s", want, rc, &out)
	}
	return r
}

func TestInitPackReuse(t *testing.T) {
	d, profile, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	before, env := readFixture(t, base, "site.json"), readFixture(t, base, "current.json")
	writeFixture(t, d.Volumes[safefs.Bundle], "history", "unchanged")
	const target = "first 'site'"
	args := []string{target, "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json", "--json"}
	choice := initCLI(t, []string{"ReferenceRevisions"}, args...)
	if len(choice.Candidates) != 2 || len(choice.Revisions) != 0 || !strings.Contains(choice.Next, "--reference") {
		t.Fatal("silently selected the old reference")
	}
	newIntake := t.TempDir()
	writeFixture(t, base, "changes.json", record{"Endpoint": "other"})
	image := "example.invalid/new@sha256:" + pack.Digest([]byte("override"))
	args = append(args, "--reference", "v2", "--input-dir", newIntake, "--profile", "changes.json", "--image", "COUNT="+image)
	preview := initCLI(t, nil, args...)
	if _, err := os.Stat(target); !os.IsNotExist(err) || preview.Written || !strings.Contains(preview.Next, "--write") {
		t.Fatal("preview wrote files or lacks confirmation")
	}
	if preview.Filled.Endpoint != "other" || preview.Filled.TaskImages["JOIN"] != profile.TaskImages["JOIN"] || len(preview.Filled.TaskImages) != 2 || preview.Filled.TaskImages["COUNT"].Image != image {
		t.Fatalf("wrong profile %+v", preview.Filled)
	}
	written := initCLI(t, nil, append(args, "--write")...)
	if !written.Written || !strings.Contains(written.Next, "doctor") || !reflect.DeepEqual(written.Filled, preview.Filled) {
		t.Fatal("preview does not match draft")
	}
	var got deployment
	var gotProfile runner.Site
	requireOK(t, loadConfig(written.Site, &got))
	requireOK(t, loadConfig(got.SiteProfile, &gotProfile))
	if !reflect.DeepEqual(gotProfile, preview.Filled) || got.PackDir != dir || got.PackLockSHA256 != pack.Digest([]byte(readFixture(t, base, "approved.lock.json"))) || gotProfile.Entry != filepath.Join(dir, "upstream/count.py") ||
		!slices.Equal(got.ReferenceRevisions, []string{"v2"}) || !reflect.DeepEqual(got.Reference, d.References[1]) || got.References != nil || !reflect.DeepEqual(got.ScanRoots, map[string]string{"intake": newIntake}) ||
		got.SlotID != "" || len(got.ExecutionPacks) != 0 || got.SiteProfile == d.SiteProfile {
		t.Fatalf("unexpected deployment %+v", got)
	}
	roots, err := safefs.OpenVolumes(got.Volumes, safefs.Options{})
	requireOK(t, err)
	for role, root := range roots {
		requireOK(t, root.Close())
		if role != safefs.Reference && got.Volumes[role] != filepath.Join(base, target, string(role)) {
			t.Fatalf("not a new private volume: %s", role)
		}
	}
	src, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = src.Close() }()
	wf, err := pack.Load(src, got.PackLockSHA256)
	requireOK(t, err)
	requireOK(t, got.checkEntry(src, wf, gotProfile))
	requireOK(t, wf.CheckPlanLayout(got.PlanFiles, got.EngineParams))
	requireOK(t, new(catalogChange).checkReferences(got, wf, got.ReferenceRevisions))
	// Exercise the actual plan consumer, including the revision in the native arguments.
	inputFiles(t, got.Volumes[safefs.Reference])
	root, err := openReference(got.Volumes[safefs.Reference])
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	row := record{"sample_id": "S", "library_id": "b", "lane_id": "1", "layout": "PE", "reference_id": "v2", "strandedness": "auto", "percent_mapped": 25, "fastq_1": "S_R1.fq", "fastq_2": "S_R2.fq"}
	inputs := record{"config": record{"min_mapped_reads": 5}, "samples": []any{row}, "options": record{}}
	confirmed, err := wf.AdmitFixture(root, got.Reference, nil, inputs, got.EngineParams)
	requireOK(t, err)
	files, _, err := wf.RenderPlan(got.PlanFiles, confirmed.Inputs, confirmed.Slots, got.EngineParams)
	requireOK(t, err)
	var params record
	requireOK(t, json.Unmarshal(files[got.PlanFiles.Parameters], &params))
	if params["input"] != got.PlanFiles.SampleSheet || params["outdir"] != "results" || params["fasta"] != "v2.fa" || !bytes.Contains(files[got.PlanFiles.SampleSheet], []byte("S_R1.fq")) {
		t.Fatalf("draft produced a different plan: %s", files)
	}
	row["reference_id"] = "v1"
	if _, err := wf.AdmitFixture(root, got.Reference, nil, inputs, got.EngineParams); err == nil {
		t.Fatal("an old sample row was silently rebound")
	}
	initCLI(t, []string{"DIR"}, append(args, "--write")...)
	if readFixture(t, base, "site.json") != before || readFixture(t, base, "current.json") != env || readFixture(t, d.Volumes[safefs.Bundle], "history") != "unchanged" {
		t.Fatal("changed original site")
	}
}

func TestInitPackIncompatibleRevision(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	d.References[1].Contract = "other"
	writeFixture(t, base, "site.json", d)
	writeFixture(t, base, "v2.json", d.References[1])
	args := []string{"new", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json", "--write"}
	for _, result := range []siteDraft{
		initCLI(t, []string{"ReferenceRevisions"}, append(args, "--reference", "v2")...),
		initCLI(t, []string{"Reference"}, append(args, "--reference-file", "v2.json")...),
	} {
		if len(result.Revisions) != 0 || strings.Contains(result.Next, "--reference v1") ||
			!strings.Contains(result.Next, "v2") || !strings.Contains(result.Next, "ref-v1") || !strings.Contains(result.Next, "--reference-file") {
			t.Errorf("misleading advice for v2: %s", result.Next)
		}
	}
	if _, err := os.Stat("new"); !os.IsNotExist(err) {
		t.Fatal("incompatible selection created a draft")
	}
}

func TestInitPackReplaceMissingRoots(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	input, refs := d.ScanRoots["intake"], d.Volumes[safefs.Reference]
	d.ScanRoots["intake"], d.Volumes[safefs.Reference] = filepath.Join(base, "old-input"), filepath.Join(base, "old-refs")
	writeFixture(t, base, "site.json", d)
	args := []string{"new", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json", "--reference", "v2", "--write"}
	args = append(args, "--input-dir", input)
	initCLI(t, []string{"Volumes.reference_root"}, args...)
	args = append(args, "--reference-dir", refs)
	for _, target := range []string{"old-input", "old-refs", filepath.Join(input, "new"), filepath.Join(refs, "new")} {
		initCLI(t, []string{"DIR"}, append([]string{target}, args[1:]...)...)
	}
	written := initCLI(t, nil, args...)
	var got deployment
	requireOK(t, loadConfig(written.Site, &got))
	if got.ScanRoots["intake"] != input || got.Volumes[safefs.Reference] != refs {
		t.Fatal("discarded explicitly chosen roots")
	}
}

func TestInitPackGaps(t *testing.T) {
	d, profile, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	args := []string{"first", "--pack", dir, "--config", "site.json", "--reference", "v2", "--write"}
	approval := "approved.lock.json"
	lock := filepath.Join(dir, "pack.lock.json")
	requireOK(t, os.Symlink(lock, "link"))
	requireOK(t, os.Link(lock, "alias"))
	for _, path := range []string{"", lock, "link", "alias"} {
		initCLI(t, []string{"approval"}, append(args, "--approval", path)...)
	}
	writeFixture(t, base, "wrong.lock", "{}")
	bad := initCLI(t, []string{}, append(args, "--approval", "wrong.lock")...)
	if bad.Code != "LOCK_INVALID" {
		t.Fatal(bad.Code)
	}
	args = append(args, "--approval", approval)
	for _, root := range []string{dir, d.Volumes[safefs.Bundle], d.ScanRoots["intake"], d.Volumes[safefs.Reference]} {
		initCLI(t, []string{"DIR"}, append([]string{filepath.Join(root, "draft")}, args[1:]...)...)
	}
	writeFixture(t, base, "changes.json", record{"Profile": "bad"})
	initCLI(t, []string{"Profile"}, append(args, "--profile", "changes.json")...)
	initCLI(t, []string{"ReferenceRevisions"}, append(args, "--reference", "v3")...)
	initCLI(t, []string{"TaskImages.JOIN"}, append(args, "--image", "JOIN=example.invalid/test:latest")...)
	delete(profile.TaskImages, "COUNT")
	writeFixture(t, base, "current.json", profile)
	r := initCLI(t, []string{"TaskImages.COUNT"}, args...)
	if !strings.Contains(r.Next, "--image COUNT=") || r.Filled.TaskImages["JOIN"] != profile.TaskImages["JOIN"] {
		t.Fatal("missing actionable image hint")
	}
	if _, err := os.Stat("first"); !os.IsNotExist(err) {
		t.Fatal("created incomplete draft")
	}
	image := "example.invalid/test@sha256:" + pack.Digest([]byte("new"))
	args = append(args, "--image", "COUNT="+image)
	writeFixture(t, d.Volumes[safefs.Reference], "v2.fa", "stale")
	initCLI(t, []string{"Reference"}, args...)
	sequenceRef(t, d.Volumes[safefs.Reference], "v2")
	initCLI(t, nil, args...)
}

func TestInitPackReferenceFile(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	d.References = nil
	d.ReferenceRevisions = nil
	writeFixture(t, base, "site.json", d)
	args := []string{"first", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json"}
	need := initCLI(t, []string{"Reference"}, args...)
	if !strings.Contains(need.Next, "--reference-file") {
		t.Fatal(need.Next)
	}
	other := t.TempDir()
	ref := sequenceRef(t, other, "v3")
	writeFixture(t, base, "revision.json", ref)
	written := initCLI(t, nil, append(args, "--reference-file", "revision.json", "--reference-dir", other, "--write")...)
	var draft deployment
	requireOK(t, loadConfig(written.Site, &draft))
	if !reflect.DeepEqual(draft.Reference, ref) || draft.Volumes[safefs.Reference] != other || !slices.Equal(draft.ReferenceRevisions, []string{"v3"}) || draft.ScanRoots["intake"] != d.ScanRoots["intake"] {
		t.Fatal("lost declared resources", draft)
	}
	// Same approved pack and only one explicit grant: reuse without guessing.
	preview := initCLI(t, nil, "second", "--pack", dir, "--config", written.Site, "--approval", "approved.lock.json")
	if !slices.Equal(preview.Revisions, []string{"v3"}) || preview.ReferenceDir != other {
		t.Fatal(preview)
	}
}

func TestInitPackOverrides(t *testing.T) {
	d, profile, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	args := []string{"first", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json", "--reference", "v2"}
	initCLI(t, []string{"ScanRoots.intake"}, append(args, "--input-dir", d.Volumes[safefs.Bundle])...)
	initCLI(t, []string{"Volumes.reference_root"}, append(args, "--reference-dir", d.Volumes[safefs.Database])...)
	initCLI(t, []string{"NextflowProfile"}, append(args, "--nextflow-profile", "a,b")...)
	initCLI(t, []string{"IncludeNextflowConfig"}, append(args, "--nextflow-profile", "test")...)
	initCLI(t, []string{"TaskImages.COUNT"}, append(args, "--image", "COUNT=Invalid@sha256:"+profile.TaskImages["COUNT"].SHA256)...)
	initCLI(t, []string{"Runtime"}, append(args, "--runtime", "apptainer")...)
	profile.Engine = ""
	writeFixture(t, base, "current.json", profile)
	initCLI(t, []string{"Engine"}, args...)
	writeFixture(t, base, "changes.json", record{"Engine": "nextflow"})
	if initCLI(t, nil, append(args, "--profile", "changes.json")...).Filled.Engine != "nextflow" {
		t.Fatal("missing engine setting was not filled")
	}
	profile.Engine = "nextflow"
	profile.Endpoint = ""
	writeFixture(t, base, "current.json", profile)
	initCLI(t, []string{"Endpoint"}, args...)
	writeFixture(t, base, "changes.json", `{"endpoint":"new","Endpoint":"other"}`)
	initCLI(t, []string{"SiteProfile"}, append(args, "--profile", "changes.json")...)
	writeFixture(t, base, "changes.json", record{"endpoint": "new", "Config": record{"AllowSubreaper": false}})
	r := initCLI(t, nil, append(args, "--profile", "changes.json", "--runtime", "docker", "--write")...)
	if r.Filled.Endpoint != "new" || r.Filled.Config.AllowSubreaper || !strings.Contains(r.Next, "--require-cgroup-v2") {
		t.Fatalf("lost explicit settings %+v", r)
	}
}

func TestInitPackNoReference(t *testing.T) {
	d, _, _ := initFixture(t)
	dir, _, _ := observationPack(t, "zero")
	decl := strings.NewReplacer("driver: custom", "driver: nextflow\n  output_mode: files",
		"role: counts, glob:", "role: counts, process: JOIN, glob:",
		"resume_capability: none", "resume_capability: nextflow").Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	base := filepath.Dir(d.SiteProfile)
	writeFixture(t, base, "other.lock", string(lockInputPack(t, dir).Lock()))
	t.Chdir(base)
	written := initCLI(t, nil, "new", "--pack", dir, "--config", "site.json", "--approval", "other.lock", "--write")
	var got deployment
	requireOK(t, loadConfig(written.Site, &got))
	if got.Reference != nil || got.References != nil || got.ReferenceRevisions == nil || len(got.ReferenceRevisions) != 0 || len(got.ScanRoots) != 0 || len(got.EngineParams) != 0 || len(written.Filled.TaskImages) != 1 || got.Volumes[safefs.Reference] != filepath.Join(base, "new", "reference_root") {
		t.Fatal("granted unrelated bindings")
	}
}
