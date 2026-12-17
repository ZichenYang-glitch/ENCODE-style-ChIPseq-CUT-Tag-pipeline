package main

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"runtime"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

const (
	joinTag   = "registry.example/lab/join:1"
	sharedTag = "registry.example/lab/count:1"
)

func fixturePin(tag string) string {
	return tag[:strings.LastIndexByte(tag, ':')] + "@sha256:" + pack.Digest([]byte(tag))
}

type dockerFixture struct {
	t                       *testing.T
	cache                   map[string]string
	manifests               map[string]string
	fail                    string
	lookups, queries, pulls []string
	prompts                 []string
	decision                string
	duringPrompt            func()
}

func newDockerFixture(t *testing.T, tags ...string) *dockerFixture {
	f := &dockerFixture{t: t, cache: map[string]string{}, manifests: map[string]string{}, decision: "approve mapped@1.0.0"}
	for _, tag := range tags {
		pin := fixturePin(tag)
		f.cache[tag], f.cache[pin] = pin, pin
	}
	return f
}

func (f *dockerFixture) command(_ context.Context, args ...string) (string, error) {
	ref := args[len(args)-1]
	switch args[0] {
	case "image":
		if args[1] != "inspect" || args[2] != "--format" {
			f.t.Fatal(args)
		}
		f.lookups = append(f.lookups, ref)
		pin, ok := f.cache[ref]
		if !ok {
			return "", &exec.ExitError{Stderr: []byte("Error response from daemon: No such image: " + ref)}
		}
		raw, _ := json.Marshal(record{"Id": "sha256:" + pack.Digest([]byte(pin)), "RepoDigests": []string{pin}, "Os": "linux", "Architecture": runtime.GOARCH})
		return string(raw), nil
	case "manifest":
		if !slices.Equal(args, []string{"manifest", "inspect", "--verbose", ref}) {
			f.t.Fatal(args)
		}
		f.queries = append(f.queries, ref)
		if raw, ok := f.manifests[ref]; ok {
			return raw, nil
		}
		return manifest(ref, fixturePin(ref), runtime.GOARCH), nil
	case "pull":
		if !runner.DockerPin(ref).DockerPinned() || !slices.Equal(args, []string{"pull", "--quiet", "--platform", "linux/" + runtime.GOARCH, ref}) {
			f.t.Fatal(args)
		}
		f.pulls = append(f.pulls, ref)
		if f.fail == ref {
			return "", errors.New("injected failure")
		}
		// Digest pulls do not create a tag.
		f.cache[ref] = ref
		return "", nil
	default:
		f.t.Fatal(args)
		return "", os.ErrInvalid
	}
}

func manifest(ref, pin, arch string) string {
	_, d, _ := strings.Cut(pin, "@")
	return fmt.Sprintf(`{"Ref":%q,"Descriptor":{"digest":%q,"platform":{"os":"linux","architecture":%q}}}`, ref, d, arch)
}

func (f *dockerFixture) run(install, machine, ok bool, args ...string) siteDraft {
	f.t.Helper()
	session := installSession{docker: runner.DockerImages{Command: f.command}, admin: func() bool { return true }, decide: func(digest, detail string) string {
		if !runner.SHA.MatchString(digest) {
			f.t.Fatal(digest)
		}
		f.prompts = append(f.prompts, detail)
		if f.duringPrompt != nil {
			f.duringPrompt()
		}
		return f.decision
	}}
	r, err := session.run(args, machine, install)
	if (err == nil) != ok || r.OK != ok || r.Ready || r.ServiceChecked || !ok && r.Written {
		f.t.Fatalf("unexpected result %v: %+v", err, r)
	}
	return r
}

func mappedCounter(t *testing.T, id, version, shared, join string) (string, string) {
	t.Helper()
	p, lock := installCounter(t, id, version)
	coords, _ := json.Marshal(map[string]string{"STAGE:COUNT": shared, "PREP": shared, "JOIN": join})
	decl := strings.Replace(readFixture(t, p.PackDir, "workflow.yaml"), "processes: {JOIN: output, COUNT: auxiliary}", "internal_images: ['STAGE:COUNT', PREP]\n  task_coordinates: "+string(coords), 1)
	writeFixture(t, p.PackDir, "workflow.yaml", decl)
	wf := lockInputPack(t, p.PackDir)
	writeFixture(t, filepath.Dir(lock), filepath.Base(lock), string(wf.Lock()))
	return p.PackDir, lock
}

func onlineConfirmation(t *testing.T, args []string, r siteDraft) []string {
	t.Helper()
	if !strings.Contains(r.Next, "'--online' '--write'") {
		t.Fatal(r.Next)
	}
	return initConfirmation(t, append(slices.Clone(args), "--online"), r)
}

func TestDockerFirstInstall(t *testing.T) {
	d, cfg := countSite(t)
	dir, _ := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	out := filepath.Join(t.TempDir(), "first")
	args := []string{out, "--pack", dir, "--config", cfg, "--reference", "v1", "--local-admin"}
	f := newDockerFixture(t, joinTag)
	r := f.run(false, true, true, args...)
	if r.Action != "draft" || r.Written || len(r.Images) != 2 || len(r.Images[0].Keys) != 2 || r.Images[0].Image != sharedTag || r.Images[0].Status != "missing" || r.Images[1].Status != "cached" || len(r.Filled.TaskImages) != 1 || strings.Contains(r.installText(), "STAGE:COUNT") || strings.Count(r.installText(), sharedTag) != 1 {
		t.Fatal(r.installText(), r.Images)
	}
	if !slices.Equal(f.lookups, []string{sharedTag, joinTag, fixturePin(joinTag)}) {
		t.Fatal(f.lookups)
	}
	if !strings.Contains(r.Hint, "预览只查本机 Docker") || strings.Contains(r.Hint, "未连接 Docker") {
		t.Fatal(r.Hint)
	}
	confirm := onlineConfirmation(t, args, r)
	f.run(false, true, false, confirm...)
	f.run(false, false, false, initConfirmation(t, args, r)...)
	off := f.run(false, false, false, append(slices.Clone(args), "--offline")...)
	if !slices.Equal(off.Missing, []string{sharedTag}) || strings.Count(off.installText(), sharedTag) != 1 || len(f.pulls)+len(f.queries)+len(f.prompts) != 0 {
		t.Fatal(off, f)
	}
	if _, err := os.Stat(out); !os.IsNotExist(err) {
		t.Fatal(err)
	}
	pin := fixturePin(sharedTag)
	_, digest, _ := strings.Cut(pin, "@")
	f.manifests[sharedTag] = "[" + manifest(sharedTag, pin, "other") + "," + manifest(sharedTag+"@"+digest, pin, runtime.GOARCH) + "]"
	saved := f.run(false, false, true, confirm...)
	if !saved.Written || !slices.Equal(f.queries, []string{sharedTag}) || !slices.Equal(f.pulls, []string{fixturePin(sharedTag)}) || len(f.prompts) != 1 || !strings.Contains(f.prompts[0], fixturePin(sharedTag)) || !strings.Contains(f.prompts[0], runner.DockerPlatform) {
		t.Fatal(saved, f)
	}
	var site runner.Site
	requireOK(t, loadConfig(filepath.Join(out, "profile.json"), &site))
	if len(site.TaskImages) != 3 || site.TaskImages["STAGE:COUNT"] != site.TaskImages["PREP"] || site.TaskImages["PREP"].Image != fixturePin(sharedTag) || site.TaskImages["JOIN"].Image != fixturePin(joinTag) {
		t.Fatal(site)
	}
	before := readFixture(t, out, "site.json")
	// A changed tag must never move an installed binding.
	f.cache[sharedTag] = fixturePin("registry.example/lab/count:2")
	again := []string{dir, "--config", saved.Site, "--local-admin"}
	dup := f.run(true, false, true, again...)
	if dup.Action != "unchanged" || dup.Written || dup.hasGaps() || len(f.queries) != 1 || len(f.pulls) != 1 {
		t.Fatal(dup)
	}
	delete(f.cache, fixturePin(sharedTag))
	repair := f.run(true, false, true, again...)
	got := f.run(true, false, true, onlineConfirmation(t, again, repair)...)
	if got.Written || got.Action != "unchanged" || len(f.queries) != 1 || len(f.pulls) != 2 || f.pulls[1] != fixturePin(sharedTag) || readFixture(t, out, "site.json") != before {
		t.Fatal(got, f)
	}
	if _, err := os.Stat(d.SiteProfile); err != nil {
		t.Fatal(err)
	}
}

func TestDockerInstallAndSwitch(t *testing.T) {
	_, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v2", "--approval", lock, "--offline"}
	f := newDockerFixture(t, sharedTag, joinTag)
	r := f.run(true, true, true, args...)
	if r.hasGaps() || len(r.Images) != 2 || r.Action != "add_execution" || strings.Contains(r.Next, "--online") {
		t.Fatal(r)
	}
	saved := f.run(true, false, true, initConfirmation(t, args, r)...)
	if !saved.Written || len(f.pulls)+len(f.queries)+len(f.prompts) != 0 {
		t.Fatal(f)
	}
	prior := filepath.Dir(saved.Site)
	original := readFixture(t, prior, "profile.json")
	delete(f.cache, sharedTag)
	// A different workflow reuses both exact coordinates from a non-default registration.
	other, _ := mappedCounter(t, "other", "1.0.0", sharedTag, joinTag)
	f.lookups = nil
	also := f.run(true, false, true, other, "--config", saved.Site, "--reference", "v2", "--offline")
	if also.hasGaps() || !slices.Equal(f.lookups, []string{fixturePin(sharedTag), fixturePin(joinTag)}) {
		t.Fatal(also, f.lookups)
	}
	// Switch only the second coordinate, while the original pack remains recoverable.
	const next = "registry.example/lab/join:2"
	newDir, _ := mappedCounter(t, "mapped", "2.0.0", sharedTag, next)
	change := []string{newDir, "--config", saved.Site, "--reference", "v1", "--local-admin"}
	preview := f.run(true, false, true, change...)
	f.decision = "approve mapped@2.0.0"
	result := f.run(true, false, true, onlineConfirmation(t, change, preview)...)
	if !result.Written || result.Action != "switch_execution" || !slices.Equal(f.pulls, []string{fixturePin(next)}) || readFixture(t, prior, "profile.json") != original {
		t.Fatal(result, f)
	}
	var deployed deployment
	requireOK(t, loadSiteConfig(result.Site, "site", &deployed))
	if len(deployed.ExecutionPacks) != 2 || deployed.ExecutionPacks[0].PackDir != newDir || !deployed.ExecutionPacks[1].RecoveryOnly || deployed.ExecutionPacks[1].SiteProfile != filepath.Join(prior, "profile.json") || deployed.ExecutionPacks[1].PackDir != dir {
		t.Fatal(deployed)
	}
	for _, p := range deployed.executions() {
		root, err := openReference(p.PackDir)
		requireOK(t, err)
		wf, err := pack.Load(root, p.PackLockSHA256)
		requireOK(t, err)
		site, err := p.checkExecution(root, wf, true)
		requireOK(t, err)
		_, err = site.TaskBindings(wf.Processes())
		requireOK(t, err)
		requireOK(t, root.Close())
		if p.RecoveryOnly && site.TaskImages["JOIN"].Image != fixturePin(joinTag) {
			t.Fatal("recovery pin drift")
		}
	}
}

func TestDockerReuseSourceChange(t *testing.T) {
	_, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v1", "--approval", lock}
	f := newDockerFixture(t, sharedTag, joinTag)
	first := f.run(true, true, true, args...)
	saved := f.run(true, false, true, initConfirmation(t, args, first)...)
	profile := filepath.Join(filepath.Dir(saved.Site), "profile.json")
	var active runner.Site
	requireOK(t, loadConfig(profile, &active))

	// The non-default registration supplies the shared pin. A second missing
	// image must not be pulled if the first pin loses that source at the prompt.
	const next = "registry.example/lab/join:2"
	incoming, _ := mappedCounter(t, "incoming", "1.0.0", sharedTag, next)
	add := []string{incoming, "--config", saved.Site, "--reference", "v1", "--local-admin"}
	f.lookups = nil
	preview := f.run(true, true, true, add...)
	if slices.Contains(f.lookups, sharedTag) || preview.Filled.TaskImages["PREP"].Image != fixturePin(sharedTag) {
		t.Fatal(f.lookups, preview.Images)
	}
	f.decision = "approve incoming@1.0.0"
	f.duringPrompt = func() {
		mirror := runner.DockerPin(fixturePin("mirror.invalid/lab/count:1"))
		active.TaskImages["PREP"], active.TaskImages["STAGE:COUNT"] = mirror, mirror
		writeFixture(t, filepath.Dir(profile), "profile.json", active)
		f.lookups = nil
	}
	got := f.run(true, false, false, onlineConfirmation(t, add, preview)...)
	if got.Code != "PREVIEW_CHANGED" || !slices.Contains(f.lookups, sharedTag) ||
		!maps.Equal(got.Filled.TaskImages, preview.Filled.TaskImages) || len(f.pulls) != 0 {
		t.Fatal(got.Code, got.Images, f.lookups, f.pulls)
	}
	if _, err := os.Stat(filepath.Dir(preview.Site)); !os.IsNotExist(err) {
		t.Fatal(err)
	}
}

func TestDockerManifestFailureKeepsPreview(t *testing.T) {
	_, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v1", "--approval", lock}
	for _, tc := range []struct {
		fail, summary string
		cached        []string
	}{
		{sharedTag, "共 2 个，复用 1 个，待补 1 个", []string{joinTag}},
		{joinTag, "共 2 个，复用 0 个，待补 2 个", nil},
	} {
		f := newDockerFixture(t, tc.cached...)
		f.manifests[tc.fail] = "[]"
		preview := f.run(true, true, true, args...)
		got := f.run(true, false, false, onlineConfirmation(t, args, preview)...)
		if got.Code != "IMAGE_UNAVAILABLE" || len(f.prompts)+len(f.pulls) != 0 ||
			!reflect.DeepEqual(got.Images, preview.Images) || !maps.Equal(got.Filled.TaskImages, preview.Filled.TaskImages) ||
			!strings.Contains(got.installText(), tc.summary) {
			t.Fatal(tc.fail, got.installText(), got.Images)
		}
		if _, err := os.Stat(filepath.Dir(preview.Site)); !os.IsNotExist(err) {
			t.Fatal(err)
		}
	}
}

func TestDockerFailedInstallRetry(t *testing.T) {
	d, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v1", "--approval", lock}
	f := newDockerFixture(t)
	f.fail = fixturePin(joinTag)
	orig, profile := readFixture(t, filepath.Dir(cfg), "site.json"), readFixture(t, filepath.Dir(d.SiteProfile), "current.json")
	r := f.run(true, true, true, args...)
	confirm := onlineConfirmation(t, args, r)
	f.run(true, true, false, confirm...)
	if len(f.queries)+len(f.pulls) != 0 {
		t.Fatal("JSON accessed a registry")
	}
	failed := f.run(true, false, false, confirm...)
	if failed.Code != "IMAGE_UNAVAILABLE" || len(f.pulls) != 2 || len(f.prompts) != 1 {
		t.Fatal(failed, f)
	}
	if _, err := os.Stat(filepath.Dir(r.Site)); !os.IsNotExist(err) {
		t.Fatal(err)
	}
	if orig != readFixture(t, filepath.Dir(cfg), "site.json") || profile != readFixture(t, filepath.Dir(d.SiteProfile), "current.json") {
		t.Fatal("original changed")
	}
	f.fail = ""
	retry := f.run(true, false, true, args...)
	got := f.run(true, false, true, onlineConfirmation(t, args, retry)...)
	if !got.Written || !slices.Equal(f.pulls, []string{fixturePin(sharedTag), fixturePin(joinTag), fixturePin(joinTag)}) {
		t.Fatal(f.pulls)
	}
}

func TestDockerRejectUnverifiedImages(t *testing.T) {
	_, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v1", "--approval", lock}
	tagPin := fixturePin(sharedTag)
	other := fixturePin("registry.example/lab/count:other")
	for _, raw := range []string{
		manifest("elsewhere.invalid/lab/count:1", tagPin, runtime.GOARCH),
		manifest(sharedTag, tagPin, "other"),
		"[" + manifest(sharedTag, tagPin, runtime.GOARCH) + "," + manifest(sharedTag, other, runtime.GOARCH) + "]",
		manifest(sharedTag, "bad@sha256:invalid", runtime.GOARCH),
		"[]",
	} {
		f := newDockerFixture(t, joinTag)
		f.manifests[sharedTag] = raw
		r := f.run(true, true, true, args...)
		rejected := f.run(true, false, false, onlineConfirmation(t, args, r)...)
		if len(f.pulls)+len(f.prompts) != 0 || rejected.Code != "IMAGE_UNAVAILABLE" {
			t.Fatal(raw, rejected)
		}
	}
	for _, wrong := range []string{"", fixturePin("registry.example/wrong/count:1"), tagPin} {
		f := newDockerFixture(t, joinTag)
		f.cache[sharedTag] = wrong
		// Even a matching RepoDigest must resolve by its own fixed reference.
		r := f.run(true, true, false, append(slices.Clone(args), "--offline")...)
		if !slices.Equal(r.Missing, []string{sharedTag}) || len(f.pulls)+len(f.queries) != 0 {
			t.Fatal(r)
		}
	}
	f := newDockerFixture(t, joinTag)
	r := f.run(true, false, true, args...)
	confirm := onlineConfirmation(t, args, r)
	f.decision = ""
	if got := f.run(true, false, false, confirm...); got.Code != "NOT_CONFIRMED" || len(f.pulls) != 0 {
		t.Fatal(got)
	}
	f.decision = "approve mapped@1.0.0"
	f.duringPrompt = func() {
		f.cache[joinTag] = fixturePin("registry.example/lab/join:3")
		f.cache[f.cache[joinTag]] = f.cache[joinTag]
	}
	if got := f.run(true, false, false, confirm...); got.Code != "PREVIEW_CHANGED" || len(f.pulls) != 0 {
		t.Fatal(got)
	}
	if _, err := os.Stat(filepath.Dir(r.Site)); !os.IsNotExist(err) {
		t.Fatal(err)
	}
}

func TestDockerFixedAndExplicit(t *testing.T) {
	_, cfg := countSite(t)
	pin := fixturePin(joinTag)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, pin)
	args := []string{dir, "--config", cfg, "--reference", "v1", "--approval", lock}
	f := newDockerFixture(t)
	mirror := fixturePin("mirror.invalid/cache/count:1")
	f.cache[mirror] = mirror
	args = append(args, "--image", "PREP="+mirror)
	off := f.run(true, true, false, append(slices.Clone(args), "--offline")...)
	if !slices.Equal(off.Missing, []string{pin}) || off.Filled.TaskImages["STAGE:COUNT"].Image != mirror {
		t.Fatal(off)
	}
	f.run(true, false, false, append(slices.Clone(args), "--image", "JOIN="+mirror)...)
	f.run(true, false, false, append(slices.Clone(args), "--image", "STAGE:COUNT="+pin)...)
	f.run(true, false, false, append(slices.Clone(args), "--image", "COUNT="+pin)...)
	r := f.run(true, true, true, args...)
	saved := f.run(true, false, true, onlineConfirmation(t, args, r)...)
	if !saved.Written || len(f.queries)+len(f.prompts) != 0 || !slices.Equal(f.pulls, []string{pin}) {
		t.Fatal(f)
	}
}
