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
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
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

func initConfirmation(t *testing.T, args []string, preview siteDraft) []string {
	t.Helper()
	_, digest, ok := strings.Cut(preview.Next, "'--write' '--preview-sha256' '")
	digest = strings.TrimSuffix(digest, "'")
	if !ok || !runner.SHA.MatchString(digest) || preview.Written {
		t.Fatalf("invalid confirmation command: %s", preview.Next)
	}
	return append(slices.Clone(args), "--write", "--preview-sha256", digest)
}

func writeInitPreview(t *testing.T, args ...string) siteDraft {
	t.Helper()
	preview := initCLI(t, nil, args...)
	written := initCLI(t, nil, initConfirmation(t, args, preview)...)
	if !written.Written {
		t.Fatal("confirmation did not write the draft")
	}
	return written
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
	confirm := initConfirmation(t, args, preview)
	initCLI(t, []string{}, confirm...)
	confirm = slices.DeleteFunc(confirm, func(a string) bool { return a == "--json" })
	written := initCLI(t, nil, confirm...)
	if !written.Written || !strings.Contains(written.Next, "doctor") || !reflect.DeepEqual(written.Filled, preview.Filled) {
		t.Fatal("preview does not match draft")
	}
	var got deployment
	var gotProfile runner.Site
	requireOK(t, loadConfig(written.Site, &got))
	requireOK(t, loadConfig(got.SiteProfile, &gotProfile))
	if !got.ManagedSite || !preview.Managed || !reflect.DeepEqual(gotProfile, preview.Filled) || got.PackDir != dir || got.PackLockSHA256 != pack.Digest([]byte(readFixture(t, base, "approved.lock.json"))) || gotProfile.Entry != filepath.Join(dir, "upstream/count.py") ||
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
	initCLI(t, []string{"DIR"}, confirm...)
	if readFixture(t, base, "site.json") != before || readFixture(t, base, "current.json") != env || readFixture(t, d.Volumes[safefs.Bundle], "history") != "unchanged" {
		t.Fatal("changed original site")
	}
}

func TestInitPackCandidate(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	d.PackLockSHA256 = pack.Digest([]byte(readFixture(t, base, "approved.lock.json")))
	writeFixture(t, base, "site.json", d)
	args := []string{"draft", "--pack", dir, "--config", "site.json", "--reference", "v2"}
	inspect := func() pack.Candidate {
		t.Helper()
		r := initCLI(t, []string{"approval"}, args[:3]...)
		if r.Candidate == nil || r.Lock != "" || r.Site != "" || r.Filled.Entry != "" || strings.Contains(r.Next, "--write") {
			t.Fatalf("expected only an unapproved candidate: %+v", r)
		}
		return *r.Candidate
	}
	first := inspect()
	if first.ID != "sample-count" || first.Version != "1.0.0" || first.Lock != d.PackLockSHA256 || first.ReviewOnly ||
		first.Upstream != "sample-count-fixture" || first.Entrypoint != "upstream/count.py" || !runner.SHA.MatchString(first.Revision) {
		t.Fatalf("wrong candidate: %+v", first)
	}
	// A new lab has no site yet. Plain init leaves Reference.members as a
	// placeholder until the administrator supplies a reference manifest.
	writeFixture(t, base, "blank.json", `{"Reference":{"members":"<approved-member-list>"}}`)
	blank := []string{"draft", "--pack", dir, "--config", "blank.json"}
	initCLI(t, []string{"config"}, blank...)
	for _, cmd := range [][]string{args[:3], append(blank, "--local-admin=false")} {
		r := initCLI(t, []string{"approval"}, cmd...)
		if r.Candidate == nil || *r.Candidate != first || r.Lock != "" || strings.Contains(r.Next, "--write") {
			t.Fatal("inspection required a configured site or suggested a write")
		}
		withLock := append(slices.Clone(cmd), "--approval", "approved.lock.json")
		for _, call := range [][]string{withLock, append(withLock, "--write")} {
			if r := initCLI(t, []string{"config"}, call...); r.Candidate != nil || r.Lock != "" {
				t.Fatal("missing or incomplete template accepted with approval")
			}
		}
	}
	approved := append(slices.Clone(args), "--approval", "approved.lock.json")
	preview := initCLI(t, nil, approved...)
	if preview.Candidate != nil || preview.Version != first.Version || preview.Lock != first.Lock {
		t.Fatal("approved preview differs from candidate")
	}
	// Even a valid write digest and a matching template cannot supply approval.
	initCLI(t, []string{"approval"}, initConfirmation(t, args, preview)...)
	confirm := initConfirmation(t, approved, preview)
	entry := readFixture(t, dir, first.Entrypoint)
	writeFixture(t, dir, first.Entrypoint, "x"+entry[1:])
	if r := initCLI(t, []string{"Pack"}, args[:3]...); r.Candidate != nil {
		t.Fatal("presented a replaced entry")
	}
	requireOK(t, os.Remove(filepath.Join(dir, first.Entrypoint)))
	if r := initCLI(t, []string{"Pack"}, args[:3]...); r.Candidate != nil {
		t.Fatal("presented a missing entry")
	}
	if r := initCLI(t, []string{"Entry"}, args...); r.Candidate != nil || strings.Contains(r.Next, "--write") {
		t.Fatal("offered a draft with a missing entry")
	}
	writeFixture(t, dir, first.Entrypoint, entry)
	decl := readFixture(t, dir, "workflow.yaml")
	writeFixture(t, dir, "workflow.yaml", decl+"\n")
	if r := initCLI(t, []string{"Pack"}, args[:3]...); r.Candidate != nil {
		t.Fatal("presented a stale lock")
	}
	updated := lockInputPack(t, dir)
	if second := inspect(); second.Version != first.Version || second.Lock == first.Lock || second.Lock != updated.LockDigest() {
		t.Fatal("same-version replacement reused the previous identity")
	}
	if r := initCLI(t, []string{}, confirm...); r.Code != "LOCK_INVALID" || r.Candidate != nil {
		t.Fatal("fell back from an explicit approval mismatch")
	}
	writeFixture(t, base, "approved.lock.json", string(updated.Lock()))
	if r := initCLI(t, []string{}, confirm...); r.Code != "PREVIEW_CHANGED" {
		t.Fatal("accepted a stale confirmation after lock replacement")
	}
	writeFixture(t, dir, "workbench.schema.json", "{}")
	if r := initCLI(t, []string{"Pack"}, args[:3]...); r.Candidate != nil {
		t.Fatal("presented an inconsistent installed schema")
	}
	if _, err := os.Stat("draft"); !os.IsNotExist(err) {
		t.Fatal("inspection or stale confirmation created a draft")
	}
}

func TestInitPackAdminIdentity(t *testing.T) {
	const admin = 1203
	st := unix.Stat_t{Mode: 0644}
	if !assignedAdmin(st, []byte("1203\n"), admin, admin) {
		t.Fatal("rejected designated UID")
	}
	if assignedAdmin(st, []byte("1203"), 1204, 1204) || assignedAdmin(st, []byte("1203"), admin, 1204) ||
		assignedAdmin(st, []byte("1203"), 1204, admin) || assignedAdmin(st, []byte("0"), 0, 0) ||
		assignedAdmin(st, []byte("1203\n1204"), admin, admin) {
		t.Fatal("accepted a different caller or ambiguous UID")
	}
	for _, bad := range []unix.Stat_t{{Uid: admin, Mode: 0600}, {Mode: 0664}, {Mode: 0646}} {
		if assignedAdmin(bad, []byte("1203"), admin, admin) {
			t.Fatal("accepted a user-controlled designation")
		}
	}
}

func TestInitPackLocalAdmin(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	args := []string{"draft", "--pack", dir, "--config", "site.json", "--reference", "v2"}
	local := append(slices.Clone(args), "--local-admin")
	r := initCLI(t, nil, local...)
	implicit := initCLI(t, nil, append(slices.Clone(args), "--json")...)
	if !reflect.DeepEqual(implicit, r) || strings.Count(implicit.Next, "--local-admin") != 1 {
		t.Fatal("default and explicit local previews must produce the same confirmation command")
	}
	initCLI(t, []string{"approval"}, append(slices.Clone(args), "--local-admin=false")...)
	c := r.Candidate
	if r.Written || c == nil || c.Lock != pack.Digest([]byte(readFixture(t, base, "approved.lock.json"))) ||
		c.ID != r.ID || c.Version != r.Version || c.Lock != r.Lock || c.Upstream == "" || c.Revision == "" ||
		!slices.Equal(r.Revisions, []string{"v2"}) || len(r.Filled.TaskImages) != 2 || !strings.Contains(r.Next, "--local-admin") {
		t.Fatalf("incomplete preview: %+v", r)
	}
	initCLI(t, []string{"approval"}, initConfirmation(t, args, r)...)
	initCLI(t, []string{"approval"}, append(local, "--approval", "wrong.lock")...)
	initCLI(t, []string{"approval"}, append(args, "--approval", "bad", "--approval", "approved.lock.json")...)
	if got := initCLI(t, []string{}, append(local, "--write")...); got.Code != "PREVIEW_REQUIRED" {
		t.Fatal("ordinary save supplied approval")
	}
	initCLI(t, []string{}, append(initConfirmation(t, local, r), "--json")...)
	withFile := append(slices.Clone(args), "--approval", "approved.lock.json")
	if got := initCLI(t, []string{}, initConfirmation(t, withFile, r)...); got.Code != "PREVIEW_CHANGED" {
		t.Fatal("reused local confirmation in a different mode")
	}
	writeFixture(t, dir, c.Entrypoint, "changed")
	if got := initCLI(t, []string{"Entry"}, local...); got.Candidate != nil {
		t.Fatal("showed a candidate after its entry changed")
	}
	if _, err := os.Stat("draft"); !os.IsNotExist(err) {
		t.Fatal("wrote without interactive approval")
	}
}

// The official test identity must not impose a second authorization on a Standard Pack.
func TestInitPackStandardApproval(t *testing.T) {
	d, _, dir := initFixture(t)
	t.Chdir(filepath.Dir(d.SiteProfile))
	const id = "bulk-rnaseq-test"
	const version = "1.0.0-alpha.4.test.1.execution.1"
	decl := strings.NewReplacer(
		"id: sample-count", "id: "+id,
		`version: "1.0.0"`, `version: "`+version+`"`,
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	wf := lockInputPack(t, dir)
	args := []string{"new", "--pack", dir, "--config", "site.json", "--reference", "v2"}
	initCLI(t, []string{"approval"}, args[:3]...)
	local := initCLI(t, nil, args...)
	if !reflect.DeepEqual(local, initCLI(t, nil, append(args, "--local-admin")...)) {
		t.Fatal("official test must use the default local preview")
	}
	if local.ID != id || local.Version != version || local.Lock != wf.LockDigest() || local.Written || strings.Contains(local.Next, "--approval") {
		t.Fatal("expected a local preview without a separate approval file")
	}
	if other := initCLI(t, []string{}, append(args, "--approval", "approved.lock.json")...); other.Code != "LOCK_INVALID" {
		t.Fatal("accepted the lock of another Pack")
	}
	writeFixture(t, filepath.Dir(d.SiteProfile), "test.lock", string(wf.Lock()))
	saved := writeInitPreview(t, append(args, "--approval", "test.lock")...)
	if saved.Lock != local.Lock || saved.Ready || saved.ServiceChecked {
		t.Fatal("both paths must select the same lock without certifying readiness")
	}
}

func TestInitPackReviewOnly(t *testing.T) {
	d, _, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	writeFixture(t, dir, "workflow.yaml", "review_only: true\n"+readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, base, "review.lock", string(lockInputPack(t, dir).Lock()))
	t.Chdir(base)
	args := []string{"new", "--pack", dir, "--config", "site.json"}
	if r := initCLI(t, []string{"Pack"}, args[:3]...); r.Candidate == nil || !r.Candidate.ReviewOnly || !strings.Contains(r.Next, "review_only") {
		t.Fatal("inspection did not identify a review-only Pack")
	}
	for _, call := range [][]string{args, append(args, "--local-admin")} {
		if r := initCLI(t, []string{"Pack"}, call...); !strings.Contains(r.Next, "review_only") || strings.Contains(r.Next, "--write") {
			t.Fatal("local approval offered for a review-only Pack")
		}
	}
	args = append(args, "--approval", "review.lock", "--reference", "v2")
	for _, call := range [][]string{args, append(args, "--write", "--preview-sha256", pack.Digest(nil))} {
		result := initCLI(t, []string{"Pack"}, call...)
		if _, err := os.Stat("new"); !os.IsNotExist(err) || !strings.Contains(result.Next, "review_only") {
			t.Fatal("review-only Pack offered as an execution draft")
		}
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
	args := []string{"new", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json", "--reference", "v2"}
	args = append(args, "--input-dir", input)
	initCLI(t, []string{"Volumes.reference_root"}, append(args, "--write")...)
	args = append(args, "--reference-dir", refs)
	for _, target := range []string{"old-input", "old-refs", filepath.Join(input, "new"), filepath.Join(refs, "new")} {
		initCLI(t, []string{"DIR"}, append([]string{target, "--write"}, args[1:]...)...)
	}
	written := writeInitPreview(t, args...)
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
	writeInitPreview(t, slices.DeleteFunc(args, func(arg string) bool { return arg == "--write" })...)
}

func TestInitPackImageProfile(t *testing.T) {
	d, profile, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	images := profile.TaskImages
	override := images["OLD"]
	delete(images, "OLD")
	profile.TaskImages = nil
	writeFixture(t, base, "current.json", profile)
	args := []string{"draft", "--pack", dir, "--config", "site.json", "--reference", "v2"}
	if r := initCLI(t, []string{"approval"}, args[:3]...); !strings.Contains(r.Next, "--approval") {
		t.Fatal(r.Next)
	}
	local := initCLI(t, []string{"TaskImages.COUNT", "TaskImages.JOIN"}, args...)
	args = append(args, "--approval", "approved.lock.json")
	gaps := initCLI(t, []string{"TaskImages.COUNT", "TaskImages.JOIN"}, args...)
	if local.Next != gaps.Next || local.Written {
		t.Fatal("default preview should show the missing images without requiring an approval file")
	}
	for _, field := range []string{"--profile", "TaskImages", " Image", "SHA256", "--image COUNT="} {
		if !strings.Contains(gaps.Next, field) {
			t.Fatalf("missing %s in image guidance: %s", field, gaps.Next)
		}
	}

	writeFixture(t, base, "changes.json", record{"TaskImages": images})
	args = append(args, "--profile", "changes.json")
	preview := initCLI(t, nil, args...)
	if _, err := os.Stat("draft"); !os.IsNotExist(err) || preview.Written || !reflect.DeepEqual(preview.Filled.TaskImages, images) {
		t.Fatalf("expected both images in a read-only preview: %+v", preview)
	}
	written := writeInitPreview(t, append(args, "--image", "COUNT="+override.Image)...)
	var got runner.Site
	requireOK(t, loadConfig(filepath.Join(filepath.Dir(written.Site), "profile.json"), &got))
	if got.TaskImages["COUNT"] != override || got.TaskImages["JOIN"] != images["JOIN"] || got.Endpoint != profile.Endpoint {
		t.Fatalf("lost image override, profile mapping or template default: %+v", got)
	}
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
	written := writeInitPreview(t, append(args, "--reference-file", "revision.json", "--reference-dir", other)...)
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
	r := writeInitPreview(t, append(args, "--profile", "changes.json", "--runtime", "docker")...)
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
	written := writeInitPreview(t, "new", "--pack", dir, "--config", "site.json", "--approval", "other.lock")
	var got deployment
	requireOK(t, loadConfig(written.Site, &got))
	if got.Reference != nil || got.References != nil || got.ReferenceRevisions == nil || len(got.ReferenceRevisions) != 0 || len(got.ScanRoots) != 0 || len(got.EngineParams) != 0 || len(written.Filled.TaskImages) != 1 || got.Volumes[safefs.Reference] != filepath.Join(base, "new", "reference_root") {
		t.Fatal("granted unrelated bindings")
	}
}

func TestInitPackConfirmation(t *testing.T) {
	d, profile, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	t.Chdir(base)
	d.PackLockSHA256 = pack.Digest([]byte(readFixture(t, base, "approved.lock.json")))
	d.ReferenceRevisions = []string{"v2"}
	writeFixture(t, base, "site.json", d)
	args := []string{"draft", "--pack", dir, "--config", "site.json", "--approval", "approved.lock.json"}
	preview := initCLI(t, nil, args...)
	confirm := initConfirmation(t, args, preview)
	join := profile.TaskImages["JOIN"]
	pinned := append(slices.Clone(args), "--reference", "v2", "--image", "JOIN="+join.Image)
	pinned[0] = "explicit"
	explicit := initConfirmation(t, pinned, initCLI(t, nil, pinned...))
	reject := func(code string, cmd []string) {
		t.Helper()
		r := initCLI(t, []string{}, cmd...)
		if _, err := os.Stat(cmd[0]); !os.IsNotExist(err) || r.Code != code || !strings.Contains(r.Next, "重新预览") {
			t.Fatalf("expected %s and no draft: %+v", code, r)
		}
	}
	reject("PREVIEW_REQUIRED", append(args, "--write"))
	reject("PREVIEW_REQUIRED", append(args, "--write", "--preview-sha256="))
	reject("PREVIEW_CHANGED", append([]string{"other"}, confirm[1:]...))
	reject("PREVIEW_CHANGED", append(confirm, "--input-dir", t.TempDir()))
	writeFixture(t, base, "delta.json", record{"Endpoint": "other"})
	reject("PREVIEW_CHANGED", append(confirm, "--profile", "delta.json"))

	// Re-read actual members first, and also bind a valid replacement manifest
	// even when its revision and display name have not changed.
	refs := d.Volumes[safefs.Reference]
	v2 := d.References[1]
	writeFixture(t, refs, "v2.fa", readFixture(t, refs, "v1.fa"))
	initCLI(t, []string{"Reference"}, confirm...)
	sequenceRef(t, refs, "v2")
	d.References[1] = namedSequenceRef(t, refs, "v2", "another.fa")
	d.References[1].Name = v2.Name
	writeFixture(t, base, "site.json", d)
	reject("PREVIEW_CHANGED", confirm)
	d.References[1] = v2
	writeFixture(t, base, "site.json", d)

	profile.TaskImages["JOIN"] = profile.TaskImages["COUNT"]
	writeFixture(t, base, "current.json", profile)
	reject("PREVIEW_CHANGED", confirm)
	profile.TaskImages["JOIN"] = join
	writeFixture(t, base, "current.json", profile)
	d.ReferenceRevisions = []string{"v1"}
	writeFixture(t, base, "site.json", d)
	reject("PREVIEW_CHANGED", confirm)

	// Fresh confirmation accepts the new selection. Explicit choices still
	// match the old preview even after both template defaults have changed.
	fresh := writeInitPreview(t, args...)
	if !fresh.Written || !slices.Equal(fresh.Revisions, []string{"v1"}) {
		t.Fatal("new preview did not select v1")
	}
	profile.TaskImages["JOIN"] = profile.TaskImages["COUNT"]
	delete(profile.TaskImages, "OLD")
	writeFixture(t, base, "current.json", profile)
	got := initCLI(t, nil, explicit...)
	if !got.Written || !slices.Equal(got.Revisions, []string{"v2"}) || !reflect.DeepEqual(got.Filled, preview.Filled) {
		t.Fatal("lost explicit choices")
	}
}

func TestInitPackIncludeNextflowConfigAndOldDraft(t *testing.T) {
	d, _, dir := initFixture(t)
	_, _, plain := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	// Convert the fixture Pack into a Git-backed Pack with nextflow.config.
	up := filepath.Join(dir, "upstream")
	writeFixture(t, up, "nextflow.config", "params.example = 1\n")
	gitFixture(t, up, "init", "-q", "-b", "fixture")
	gitFixture(t, up, "add", ".")
	gitFixture(t, up, "commit", "-qm", "synthetic")
	commit := gitFixture(t, up, "rev-parse", "HEAD")
	decl := readFixture(t, dir, "workflow.yaml")
	oldRev := pack.Digest([]byte(readFixture(t, up, "count.py")))
	decl = strings.NewReplacer(
		"revision: "+oldRev, "git_root: upstream\n  revision: "+commit,
		"entrypoint: upstream/count.py", "entrypoint: count.py",
	).Replace(decl)
	writeFixture(t, dir, "workflow.yaml", decl)
	wf := lockInputPack(t, dir)
	writeFixture(t, base, "approved.lock.json", string(wf.Lock()))

	// Simulate an old Bulk draft whose PackDir and Config.CgroupParent are still
	// uncreated template placeholders, with valid Reference and ScanRoots.
	var oldEnv runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &oldEnv))
	oldEnv.Config.CgroupParent = "<delegated-cgroup>"
	writeFixture(t, base, "current.json", oldEnv)
	writeFixture(t, base, "clear-cfg.json", record{"Config": record{"AllowSubreaper": true}})
	d.PackDir = "<approved-bulk-pack-directory>"
	d.PackLockSHA256 = "<approved-pack-lock-sha256>"
	d.ExecutionPacks = nil
	writeFixture(t, base, "site.json", d)
	t.Chdir(base)

	args := []string{"bulk-draft", "--pack", dir, "--config", "site.json", "--reference", "v2", "--approval", "approved.lock.json", "--profile", "clear-cfg.json"}
	// Without --include-nextflow-config, a new lock keeps IncludeNextflowConfig false.
	off := initCLI(t, nil, args...)
	if off.Filled.IncludeNextflowConfig || off.Filled.NextflowProfile != "" {
		t.Fatalf("unexpected default IncludeNextflowConfig: %+v", off.Filled)
	}
	// Contradictory flags must fail closed.
	initCLI(t, []string{"IncludeNextflowConfig"}, append(slices.Clone(args), "--include-nextflow-config=false", "--nextflow-profile", "test")...)
	// Explicit --include-nextflow-config enables upstream/nextflow.config without naming a profile.
	onArgs := append(slices.Clone(args), "--include-nextflow-config")
	written := writeInitPreview(t, onArgs...)
	var got runner.Site
	requireOK(t, loadConfig(filepath.Join(filepath.Dir(written.Site), "profile.json"), &got))
	if !got.IncludeNextflowConfig || got.NextflowProfile != "" || got.Entry != filepath.Join(dir, "upstream/count.py") {
		t.Fatalf("unexpected profile: %+v", got)
	}
	// A Pack without upstream.git_root must reject --include-nextflow-config.
	initCLI(t, []string{"IncludeNextflowConfig"}, "plain-draft", "--pack", plain, "--config", "site.json", "--reference", "v2", "--profile", "clear-cfg.json", "--include-nextflow-config")
	// Keeping the placeholder explicitly in --profile or omitting Config must still fail.
	writeFixture(t, base, "keep-placeholder.json", record{"Config": record{"CgroupParent": "<delegated-cgroup>", "AllowSubreaper": true}})
	initCLI(t, []string{"Config"}, "bad-placeholder", "--pack", dir, "--config", "site.json", "--reference", "v2", "--profile", "keep-placeholder.json")
	writeFixture(t, base, "no-cfg.json", record{"IncludeNextflowConfig": true})
	initCLI(t, []string{"Config"}, "missing-cfg", "--pack", dir, "--config", "site.json", "--reference", "v2", "--profile", "no-cfg.json")
}

func TestInitAndInstallConfigFieldMerge(t *testing.T) {
	d, cfg := countSite(t)
	dir := filepath.Dir(cfg)
	var site runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &site))
	site.Config.CgroupParent = "/review/isolated"
	site.Config.Grace = 5 * time.Second
	site.Config.AllowSubreaper = true
	writeFixture(t, dir, filepath.Base(d.SiteProfile), site)
	target, _ := installCounter(t, "extra-count", "1.0.0")

	cases := []struct {
		name  string
		patch record
		want  runner.Site
	}{
		{
			name:  "grace_only",
			patch: record{"Grace": int64(7 * time.Second)},
			want:  runner.Site{Config: site.Config},
		},
		{
			name:  "subreaper_zero",
			patch: record{"AllowSubreaper": false},
			want:  runner.Site{Config: site.Config},
		},
		{
			name:  "cgroup_zero",
			patch: record{"CgroupParent": ""},
			want:  runner.Site{Config: site.Config},
		},
		{
			name:  "grace_zero",
			patch: record{"Grace": 0},
			want:  runner.Site{Config: site.Config},
		},
	}
	cases[0].want.Config.Grace = 7 * time.Second
	cases[1].want.Config.AllowSubreaper = false
	cases[2].want.Config.CgroupParent = ""
	cases[3].want.Config.Grace = 0

	for _, tc := range cases {
		writeFixture(t, dir, "delta.json", record{"Config": tc.patch})
		args := []string{target.PackDir, "--config", cfg, "--profile", filepath.Join(dir, "delta.json"), "--reference", "v2"}
		t.Run(tc.name+"/init", func(t *testing.T) {
			r := initCLI(t, nil, append([]string{filepath.Join(dir, "draft"), "--pack"}, args...)...)
			if r.Written || r.Filled.Config != tc.want.Config {
				t.Errorf("written=%v got %+v, want %+v", r.Written, r.Filled.Config, tc.want.Config)
			}
		})
		t.Run(tc.name+"/install", func(t *testing.T) {
			r := packInstall(t, true, args...)
			if r.Written || r.Filled.Config != tc.want.Config {
				t.Errorf("written=%v got %+v, want %+v", r.Written, r.Filled.Config, tc.want.Config)
			}
		})
	}

	// A non-placeholder invalid CgroupParent must never be silently cleared.
	site.Config.CgroupParent = "relative/cgroup"
	writeFixture(t, dir, filepath.Base(d.SiteProfile), site)
	writeFixture(t, dir, "delta.json", record{"Config": record{"AllowSubreaper": true}})
	args := []string{target.PackDir, "--config", cfg, "--profile", filepath.Join(dir, "delta.json"), "--reference", "v2"}
	initCLI(t, []string{"Config"}, append([]string{filepath.Join(dir, "bad-draft"), "--pack"}, args...)...)
	if r := packInstall(t, false, args...); !slices.Contains(r.Missing, "Config") {
		t.Fatalf("expected Config error for non-placeholder invalid parent, got %+v", r)
	}
}

func TestInitApptainerFirstInstall(t *testing.T) {
	d, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	base := filepath.Dir(cfg)
	var site runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &site))
	site.Runtime = "apptainer"
	site.ApptainerPath = filepath.Join(base, "apptainer")
	writeFixture(t, base, "apptainer", "#!/bin/sh\nexit 42\n")
	requireOK(t, os.Chmod(site.ApptainerPath, 0700))
	writeFixture(t, base, "current.json", site)
	image := func(name string) runner.TaskImage {
		writeFixture(t, base, name, name)
		return runner.TaskImage{Image: filepath.Join(base, name), SHA256: pack.Digest([]byte(name))}
	}
	join, count := image("join.sif"), image("count.sif")
	pins := map[string]runner.TaskImage{"PREP": count, "JOIN": join}
	patch := filepath.Join(base, "changes.json")
	save := func() { writeFixture(t, base, "changes.json", record{"TaskImages": pins}) }
	save()
	out := filepath.Join(t.TempDir(), "first")
	args := []string{out, "--pack", dir, "--config", cfg, "--reference", "v1", "--profile", patch}
	f := newDockerFixture(t)
	if r := f.run(false, true, false, args...); !slices.Equal(r.Missing, []string{"TaskImages.STAGE:COUNT"}) || !strings.Contains(r.Next, "SIF") {
		t.Fatal(r)
	}
	pins["STAGE:COUNT"] = image("other.sif")
	save()
	f.run(false, true, false, args...)
	pins["STAGE:COUNT"], pins["JOIN"] = count, count
	save()
	f.run(false, true, false, args...)
	pins["JOIN"], pins["EXTRA"] = join, join
	save()
	f.run(false, true, false, args...)
	delete(pins, "EXTRA")
	pins["JOIN"] = runner.DockerPin(fixturePin(joinTag))
	save()
	f.run(false, true, false, args...)
	pins["JOIN"] = join
	save()
	f.run(false, true, false, append(args, "--image", "JOIN="+fixturePin(joinTag))...)
	f.run(false, true, false, append(args, "--online")...)
	tty := &installTerminal{Reader: strings.NewReader("\n")}
	session := installSession{admin: func() bool { return true }, terminal: tty}
	cancel, _ := session.run(args, false, false)
	if cancel.Code != "NOT_CONFIRMED" || !strings.Contains(tty.String(), join.Image+"  sha256:"+join.SHA256) ||
		strings.Count(tty.String(), count.Image) != 1 {
		t.Fatal(tty.String())
	}
	args = append(args, "--offline", "--local-admin")
	preview := f.run(false, true, true, args...)
	if preview.Written || preview.Filled.ApptainerPath != site.ApptainerPath || !reflect.DeepEqual(preview.Filled.TaskImages, pins) {
		t.Fatal(preview)
	}
	confirm := initConfirmation(t, args, preview)
	f.duringPrompt = func() { writeFixture(t, base, "join.sif", "drifted!") }
	if r := f.run(false, false, false, confirm...); !slices.Equal(r.Missing, []string{"TaskImages"}) {
		t.Fatal(r)
	}
	if _, err := os.Stat(out); !os.IsNotExist(err) {
		t.Fatal(err)
	}
	f.duringPrompt = nil
	image("join.sif")
	result := f.run(false, false, true, confirm...)
	var written deployment
	requireOK(t, loadConfig(result.Site, &written))
	var got runner.Site
	requireOK(t, loadConfig(written.SiteProfile, &got))
	if !result.Written || !reflect.DeepEqual(got, preview.Filled) || written.PackLockSHA256 != preview.Lock {
		t.Fatal(result, got)
	}
	external := append(slices.Clone(args[:len(args)-1]), "--approval", lock)
	external[0] = filepath.Join(t.TempDir(), "second")
	r := f.run(false, true, true, external...)
	if !f.run(false, false, true, initConfirmation(t, external, r)...).Written || len(f.lookups)+len(f.queries)+len(f.pulls) != 0 || len(f.prompts) != 2 {
		t.Fatal(f)
	}
}
