package main

import (
	"bytes"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// A real configured default and independent, offline count installations.
// Unlike a fresh site template, all retained registrations must resolve.
func countSite(t *testing.T) (deployment, string) {
	t.Helper()
	d, profile, dir := initFixture(t)
	d.localPack = localPack{dir, lockInputPack(t, dir).LockDigest()}
	d.ExecutionPacks = nil
	profile.Entry = filepath.Join(dir, "upstream/count.py")
	delete(profile.TaskImages, "OLD")
	profile.TaskImages["JOIN"] = profile.TaskImages["COUNT"]
	base := filepath.Dir(d.SiteProfile)
	writeFixture(t, base, "current.json", profile)
	writeFixture(t, base, "site.json", d)
	return d, filepath.Join(base, "site.json")
}

func installCounter(t *testing.T, id, version string) (localPack, string) {
	t.Helper()
	d, _, dir := initFixture(t)
	decl := strings.NewReplacer("id: sample-count", "id: "+id, `version: "1.0.0"`, `version: "`+version+`"`).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	wf := lockInputPack(t, dir)
	base := filepath.Dir(d.SiteProfile)
	writeFixture(t, base, "external.lock", string(wf.Lock()))
	return localPack{dir, wf.LockDigest()}, filepath.Join(base, "external.lock")
}

func packInstall(t *testing.T, ok bool, args ...string) siteDraft {
	t.Helper()
	data, err := command(append([]string{"pack", "install"}, args...), false)
	r := data.(siteDraft)
	if !ok && (r.Action != "" || r.Apply != "" || strings.Contains(r.installText(), "已登记  ") || strings.Contains(r.Hint, "草稿尚未写入")) {
		t.Fatalf("error reported as a change: %s", r.installText())
	}
	if (err == nil) != ok || r.OK != ok || r.Ready || r.ServiceChecked || !ok && r.Written {
		t.Fatalf("install %v: %v %+v", args, err, r)
	}
	return r
}

func saveInstall(t *testing.T, action string, args ...string) deployment {
	t.Helper()
	preview := packInstall(t, true, args...)
	if preview.Action != action || preview.Apply != "restart" || preview.Written || preview.Next == "" {
		t.Fatalf("invalid preview %+v", preview)
	}
	saved := packInstall(t, true, initConfirmation(t, args, preview)...)
	if !saved.Written || saved.Site != preview.Site || !strings.Contains(saved.Next, "serve") {
		t.Fatalf("invalid draft %+v", saved)
	}
	var got deployment
	requireOK(t, loadSiteConfig(saved.Site, "site", &got))
	// The existing admission path can read the generated settings and pins.
	for _, p := range got.executions() {
		src, err := openReference(p.PackDir)
		requireOK(t, err)
		wf, err := pack.Load(src, p.PackLockSHA256)
		requireOK(t, err)
		site, err := p.checkExecution(src, wf, true)
		requireOK(t, err)
		_, err = site.TaskBindings(wf.Processes())
		requireOK(t, err)
		requireOK(t, src.Close())
	}
	if again := packInstall(t, true, args[0], "--config", saved.Site); again.Action != "unchanged" || again.Written || again.Apply != "none" || again.Site != saved.Site {
		t.Fatalf("not idempotent %+v", again)
	}
	return got
}

func TestPackInstallAddAndPromote(t *testing.T) {
	d, cfg := countSite(t)
	dir := filepath.Dir(cfg)
	item, lock := installCounter(t, "second-count", "1.0.0")
	args := []string{item.PackDir, "--config", cfg}
	pending := packInstall(t, true, args...)
	if len(pending.Candidates) != 2 || len(pending.Revisions) != 0 || !strings.Contains(pending.Hint, "ReferenceRevisions") {
		t.Fatal("inherited another workflow's reference")
	}
	args = append(args, "--reference", "v2")
	local := packInstall(t, true, args...)
	if local.Action != "add_execution" || local.Candidate == nil || !strings.Contains(local.Next, "--local-admin") || len(local.Images) != 1 || len(local.Images[0].Keys) != 2 || local.Images[0].Status != "reuse" {
		t.Fatalf("missing local preview %+v", local)
	}
	var buf bytes.Buffer
	if run(append([]string{"pack", "install", "--json"}, args...), &buf) != 0 || !bytes.Contains(buf.Bytes(), []byte(`"action":"add_execution"`)) {
		t.Fatalf("no machine preview %s", &buf)
	}
	buf.Reset()
	if run(append([]string{"pack", "install"}, args...), &buf) != 0 || !strings.Contains(buf.String(), local.Next) || !strings.Contains(buf.String(), "复用") {
		t.Fatal("human preview is not directly usable")
	}
	args = append(args, "--approval", lock)
	d.ReadOnlyPacks = []localPack{item}
	writeFixture(t, dir, "site.json", d)
	original := readFixture(t, dir, "site.json")
	change := packInstall(t, true, args...)
	if change.Action != "promote_execution" || change.Previous == nil || change.Previous.Lock != item.PackLockSHA256 {
		t.Fatalf("read-only removal invisible %+v", change)
	}
	got := saveInstall(t, "promote_execution", args...)
	if len(got.ReadOnlyPacks) != 0 || len(got.ExecutionPacks) != 1 || got.ExecutionPacks[0].localPack != item || !slices.Equal(got.ExecutionPacks[0].ReferenceRevisions, []string{"v2"}) {
		t.Fatal("new execution or grants incorrect")
	}
	got.ExecutionPacks, got.ReadOnlyPacks = nil, nil
	d.ReadOnlyPacks = nil
	if !reflect.DeepEqual(d, got) || readFixture(t, dir, "site.json") != original {
		t.Fatal("modified unrelated settings or original file")
	}
}

func TestPackInstallSwitchAndRecovery(t *testing.T) {
	d, cfg := countSite(t)
	b, lockB := installCounter(t, "second-count", "1.0.0")
	sha := pack.Digest([]byte("separate-pin"))
	other := runner.TaskImage{Image: "example.invalid/other@sha256:" + sha, SHA256: sha}
	writeFixture(t, filepath.Dir(cfg), "other.json", record{"Endpoint": "other-site", "TaskImages": map[string]runner.TaskImage{"JOIN": other}})
	first := saveInstall(t, "add_execution", b.PackDir, "--config", cfg, "--approval", lockB, "--reference", "v2", "--profile", filepath.Join(filepath.Dir(cfg), "other.json"))
	site := filepath.Join(filepath.Dir(first.ExecutionPacks[0].SiteProfile), "site.json")
	for _, old := range first.executions() {
		id, err := old.identity()
		requireOK(t, err)
		next, lock := installCounter(t, id.ID, "2.0.0")
		args := []string{next.PackDir, "--config", site, "--approval", lock}
		if r := packInstall(t, false, args...); !slices.Contains(r.Missing, "ReferenceRevisions") {
			t.Fatal("silently inherited the original grant")
		}
		args = append(args, "--reference", "v1")
		sw := packInstall(t, true, args...)
		var original runner.Site
		requireOK(t, loadConfig(old.SiteProfile, &original))
		if sw.Filled.TaskImages["JOIN"] != original.TaskImages["JOIN"] {
			t.Fatal("reused a different workflow's pin")
		}
		if sw.Filled.Endpoint != original.Endpoint {
			t.Fatalf("%s inherited %s instead of %s", id.ID, sw.Filled.Endpoint, original.Endpoint)
		}
		if sw.Previous == nil || sw.Previous.Lock != old.PackLockSHA256 || !slices.Equal(sw.Previous.Revisions, old.ReferenceRevisions) {
			t.Fatal("lost previous identity")
		}
		got := saveInstall(t, "switch_execution", args...)
		old.RecoveryOnly = true
		if len(got.ExecutionPacks) != 2 || !reflect.DeepEqual(got.ExecutionPacks[1], old) {
			t.Fatal("lost recovery permissions")
		}
		if id.ID == "sample-count" && got.ExecutionPacks[0].localPack != b || id.ID == "second-count" && got.localPack != d.localPack {
			t.Fatal("replaced the wrong workflow")
		}
		r := packInstall(t, false, old.PackDir, "--config", sw.Site, "--reference", old.ReferenceRevisions[0])
		if r.Code != "VERSION_CONFLICT" {
			t.Fatal(r.Code)
		}
	}
}

func TestPackInstallConfirmation(t *testing.T) {
	d, cfg := countSite(t)
	b, lock := installCounter(t, "second-count", "1.0.0")
	d.References = d.References[:1]
	base := filepath.Dir(cfg)
	writeFixture(t, base, "site.json", d)
	t.Chdir(base)
	args := []string{b.PackDir, "--approval", lock}
	preview := packInstall(t, true, args...)
	if len(preview.Candidates) != 1 || preview.Candidates[0].Revision != "v1" || len(preview.Revisions) != 0 {
		t.Fatal("a unique candidate should be visible without granting access")
	}
	confirm := initConfirmation(t, args, preview)
	var out bytes.Buffer
	if run(append([]string{"pack", "install", "--json"}, confirm...), &out) == 0 || !bytes.Contains(out.Bytes(), []byte("只读")) {
		t.Fatal("machine write")
	}
	for _, v := range [][]string{
		{b.PackDir, "--approval", filepath.Join(b.PackDir, "pack.lock.json")},
		{b.PackDir, "--approval", "approved.lock.json"},
		{b.PackDir, "--local-admin=false"},
		{b.PackDir, "--out", filepath.Join(d.PackDir, "nested")},
		{b.PackDir, "--out", base},
		{b.PackDir, "--write"},
	} {
		packInstall(t, false, v...)
	}
	d.SlotID = "new-slot"
	writeFixture(t, base, "site.json", d)
	if r := packInstall(t, false, confirm...); r.Code != "PREVIEW_CHANGED" {
		t.Fatal(r.Code)
	}
	if _, err := os.Stat(filepath.Dir(preview.Site)); !os.IsNotExist(err) {
		t.Fatal("wrote before confirmation")
	}
	writeFixture(t, b.PackDir, "workflow.yaml", "review_only: true\n"+readFixture(t, b.PackDir, "workflow.yaml"))
	lockInputPack(t, b.PackDir)
	if r := packInstall(t, false, b.PackDir); !strings.Contains(r.Next, "review_only") {
		t.Fatal("promoted review-only draft")
	}
}

func TestPackInstallSourceChange(t *testing.T) {
	d, cfg := countSite(t)
	b, lock := installCounter(t, "sample-count", "2.0.0")
	var env runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &env))
	sha := pack.Digest([]byte("join"))
	env.TaskImages["JOIN"] = runner.TaskImage{Image: "example.invalid/join@sha256:" + sha, SHA256: sha}
	writeFixture(t, filepath.Dir(cfg), "current.json", env)
	args := []string{b.PackDir, "--config", cfg, "--approval", lock, "--reference", "v2", "--image", "JOIN=" + env.TaskImages["JOIN"].Image}
	before := packInstall(t, true, args...)
	env.TaskImages["JOIN"] = env.TaskImages["COUNT"]
	writeFixture(t, filepath.Dir(cfg), "current.json", env)
	after := packInstall(t, true, args...)
	if len(before.Images) != 2 || len(after.Images) != 2 || before.Images[1].Status != "reuse" ||
		after.Images[1].Status != "confirm" || before.Next == after.Next {
		t.Fatal("source change masked by the explicit image")
	}
	if r := packInstall(t, false, initConfirmation(t, args, before)...); r.Code != "PREVIEW_CHANGED" {
		t.Fatal(r.Code)
	}
}

func TestPackInstallConflictsAndGaps(t *testing.T) {
	d, cfg := countSite(t)
	b, _ := installCounter(t, "sample-count", "1.0.0")
	writeFixture(t, b.PackDir, "workflow.yaml", readFixture(t, b.PackDir, "workflow.yaml")+"\n")
	lockInputPack(t, b.PackDir)
	if r := packInstall(t, false, b.PackDir, "--config", cfg, "--reference", "v1"); r.Code != "VERSION_CONFLICT" {
		t.Fatal(r.Code)
	}
	alt := "example.invalid/changed@sha256:" + pack.Digest([]byte("other"))
	if r := packInstall(t, false, d.PackDir, "--config", cfg, "--image", "JOIN="+alt); r.Code != "VERSION_CONFLICT" {
		t.Fatal(r.Code)
	}
	var env runner.Site
	requireOK(t, loadConfig(d.SiteProfile, &env))
	env.TaskImages = nil
	writeFixture(t, filepath.Dir(cfg), "current.json", env)
	r := packInstall(t, false, b.PackDir, "--config", cfg)
	if !slices.Equal(r.Missing, []string{"TaskImages.COUNT", "TaskImages.JOIN"}) || len(r.Images) != 1 || r.Images[0].Status != "missing" {
		t.Fatal(r.Missing, r.Images)
	}
}

func TestPackInstallExplicitEnvironment(t *testing.T) {
	d, cfg := countSite(t)
	b, _ := installCounter(t, "second-count", "1.0.0")
	base := filepath.Dir(cfg)
	profile := d.SiteProfile
	d.SiteProfile = filepath.Join(base, "other.json")
	d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv"}
	d.ScanRoots = map[string]string{"lab": d.ScanRoots["intake"]}
	writeFixture(t, base, "other.json", record{"Engine": "custom"})
	writeFixture(t, base, "site.json", d)
	args := []string{b.PackDir, "--config", cfg, "--reference", "v1"}
	if r := packInstall(t, false, args...); !slices.Contains(r.Missing, "SiteProfile") {
		t.Fatal("borrowed an incompatible environment")
	}
	r := packInstall(t, true, append(args, "--profile", profile)...)
	if r.PlanFiles != (pack.PlanFiles{}).ForDriver("nextflow") {
		t.Fatal("inherited a different driver's layout", r.PlanFiles)
	}
	if len(r.Images) != 1 || r.Images[0].Status != "confirm" {
		t.Fatal("treated a new pin as approved")
	}
}

func TestPackInstallIncludeNextflowConfig(t *testing.T) {
	_, cfg := countSite(t)
	_, _, dir := initFixture(t)
	up := filepath.Join(dir, "upstream")
	writeFixture(t, up, "nextflow.config", "params.example = 1\n")
	gitFixture(t, up, "init", "-q", "-b", "fixture")
	gitFixture(t, up, "add", ".")
	gitFixture(t, up, "commit", "-qm", "synthetic")
	commit := gitFixture(t, up, "rev-parse", "HEAD")
	oldRev := pack.Digest([]byte(readFixture(t, up, "count.py")))
	decl := strings.NewReplacer(
		"id: sample-count", "id: bulk-git",
		"revision: "+oldRev, "git_root: upstream\n  revision: "+commit,
		"entrypoint: upstream/count.py", "entrypoint: count.py",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	wf := lockInputPack(t, dir)
	lock := filepath.Join(filepath.Dir(cfg), "bulk-git.lock")
	writeFixture(t, filepath.Dir(cfg), "bulk-git.lock", string(wf.Lock()))

	args := []string{dir, "--config", cfg, "--approval", lock, "--reference", "v2", "--include-nextflow-config"}
	preview := packInstall(t, true, args...)
	if !preview.Filled.IncludeNextflowConfig || preview.Filled.NextflowProfile != "" || !strings.Contains(preview.installText(), "upstream/nextflow.config") {
		t.Fatalf("missing IncludeNextflowConfig in preview: %+v\n%s", preview.Filled, preview.installText())
	}
	added := saveInstall(t, "add_execution", args...)
	nextSite := filepath.Join(filepath.Dir(added.ExecutionPacks[0].SiteProfile), "site.json")

	// Switching versions without --include-nextflow-config resets it to false and reports the diff.
	decl2 := strings.Replace(decl, `version: "1.0.0"`, `version: "2.0.0"`, 1)
	dir2 := t.TempDir()
	requireOK(t, os.CopyFS(dir2, os.DirFS(dir)))
	writeFixture(t, dir2, "workflow.yaml", decl2)
	wf2 := lockInputPack(t, dir2)
	writeFixture(t, filepath.Dir(cfg), "bulk-git-v2.lock", string(wf2.Lock()))
	swOff := packInstall(t, true, dir2, "--config", nextSite, "--approval", filepath.Join(filepath.Dir(cfg), "bulk-git-v2.lock"), "--reference", "v2")
	if swOff.Filled.IncludeNextflowConfig || !strings.Contains(swOff.Hint, "IncludeNextflowConfig true → false") {
		t.Fatalf("did not reset or report IncludeNextflowConfig change: %+v", swOff)
	}
	_, prompt := newDockerFixture(t).interact(func() bool { return true }, "\n", false, false, dir2, "--config", nextSite, "--reference", "v2")
	if !strings.Contains(prompt, "IncludeNextflowConfig true → false") || !strings.Contains(prompt, "原登记") || strings.Contains(prompt, "approve") {
		t.Fatalf("interactive switch lost the preview: %s", prompt)
	}
	swOn := packInstall(t, true, dir2, "--config", nextSite, "--approval", filepath.Join(filepath.Dir(cfg), "bulk-git-v2.lock"), "--reference", "v2", "--include-nextflow-config")
	if !swOn.Filled.IncludeNextflowConfig || strings.Contains(swOn.Hint, "换版设置变更") {
		t.Fatalf("did not retain IncludeNextflowConfig when explicitly enabled: %+v", swOn)
	}
}

func TestPackInstallPendingReference(t *testing.T) {
	d, cfg := countSite(t)
	d.References = d.References[:1]
	writeFixture(t, filepath.Dir(cfg), "site.json", d)
	b, lock := installCounter(t, "second-count", "1.0.0")
	args := []string{b.PackDir, "--config", cfg, "--approval", lock}
	if r := packInstall(t, false, append(args, "--reference", "v2")...); !slices.Contains(r.Missing, "ReferenceRevisions") {
		t.Fatal("unknown explicit selection accepted as pending")
	}
	got := saveInstall(t, "add_execution", args...)
	second := got.ExecutionPacks[0]
	if !reflect.DeepEqual(got.executionSettings, d.executionSettings) || second.ReferenceRevisions == nil || len(second.ReferenceRevisions) != 0 {
		t.Fatal("incorrect grants", got)
	}
	site := filepath.Join(filepath.Dir(second.SiteProfile), "site.json")
	if r := packInstall(t, true, b.PackDir, "--config", site); r.Action != "unchanged" || r.Written || len(r.Revisions) != 0 ||
		!strings.Contains(r.Hint, "待补参考") || !strings.Contains(r.installText(), "--reference v1") {
		t.Fatal(r)
	}
	before := readFixture(t, filepath.Dir(site), "site.json")
	args = []string{b.PackDir, "--config", site, "--reference", "v1", "--approval", lock}
	preview := packInstall(t, true, args...)
	if preview.Action != "grant_reference" || preview.Previous == nil || preview.Previous.Lock != b.PackLockSHA256 ||
		preview.Previous.Revisions == nil || len(preview.Previous.Revisions) != 0 || !slices.Equal(preview.Revisions, []string{"v1"}) {
		t.Fatal(preview.installText())
	}
	var out bytes.Buffer
	if run(append([]string{"pack", "install", "--json"}, args...), &out) != 0 ||
		!bytes.Contains(out.Bytes(), []byte(`"action":"grant_reference"`)) || !bytes.Contains(out.Bytes(), []byte(`"written":false`)) {
		t.Fatal(out.String())
	}
	if _, err := os.Stat(filepath.Dir(preview.Site)); !os.IsNotExist(err) {
		t.Fatal("preview wrote a directory")
	}
	changed := append(initConfirmation(t, args, preview), "--out", filepath.Join(t.TempDir(), "other"))
	if r := packInstall(t, false, changed...); r.Code != "PREVIEW_CHANGED" {
		t.Fatal("confirmation allowed a different target", r)
	}
	granted := saveInstall(t, "grant_reference", args...)
	got.ExecutionPacks[0].ReferenceRevisions = []string{"v1"}
	if !reflect.DeepEqual(granted, got) || readFixture(t, filepath.Dir(site), "site.json") != before {
		t.Fatal("changed more than the selected grant")
	}
	again, prompt := newDockerFixture(t).interact(func() bool { return true }, "y\n", false, true,
		b.PackDir, "--config", preview.Site, "--reference", "v1")
	files, err := os.ReadDir(filepath.Dir(preview.Site))
	requireOK(t, err)
	if again.Action != "unchanged" || again.Written || again.Apply != "none" || prompt != "" || len(files) != 1 {
		t.Fatal(again, prompt, files)
	}
	d.References[0].ClosureSHA256 = pack.Digest([]byte("changed"))
	writeFixture(t, filepath.Dir(cfg), "site.json", d)
	if r := packInstall(t, false, d.PackDir, "--config", cfg); !slices.Contains(r.Missing, "Reference") {
		t.Fatal("damaged existing binding reported as unchanged", r)
	}
}

func TestPackInstallReferenceScope(t *testing.T) {
	d, cfg := countSite(t)
	base := filepath.Dir(cfg)
	args := []string{d.PackDir, "--config", cfg, "--reference", "v2", "--approval", filepath.Join(base, "approved.lock.json")}
	// Legacy null means all registered revisions, not an empty grant.
	for _, grants := range [][]string{nil, {"v1"}} {
		d.ReferenceRevisions = grants
		writeFixture(t, base, "site.json", d)
		if r := packInstall(t, false, args...); r.Code != "VERSION_CONFLICT" {
			t.Fatal("replaced an existing grant", r)
		}
	}
	d.ReferenceRevisions = []string{}
	d.References[1].Contract = "other"
	writeFixture(t, base, "site.json", d)
	if r := packInstall(t, false, args...); !slices.Contains(r.Missing, "ReferenceRevisions") {
		t.Fatal("accepted incompatible revision", r)
	}
	d.References[1].Contract = d.References[0].Contract
	writeFixture(t, base, "site.json", d)
	other := t.TempDir()
	requireOK(t, os.CopyFS(other, os.DirFS(d.PackDir)))
	program, err := os.Executable()
	requireOK(t, err)
	writeFixture(t, base, "changed.json", record{"Program": program})
	for _, change := range [][]string{
		append([]string{other}, args[1:]...),
		append(args, "--profile", filepath.Join(base, "changed.json")),
	} {
		if r := packInstall(t, false, change...); r.Code != "VERSION_CONFLICT" {
			t.Fatal("allowed a directory or program change", r)
		}
	}
	preview := packInstall(t, true, args...)
	changed := initConfirmation(t, args, preview)
	changed[4] = "v1"
	if r := packInstall(t, false, changed...); r.Code != "PREVIEW_CHANGED" {
		t.Fatal("confirmed a different revision", r)
	}
	got := saveInstall(t, "grant_reference", args...)
	d.ReferenceRevisions = []string{"v2"}
	if !reflect.DeepEqual(got, d) {
		t.Fatal("changed other default settings")
	}
}
