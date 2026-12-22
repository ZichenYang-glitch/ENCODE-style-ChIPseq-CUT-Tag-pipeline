package main

import (
	"encoding/json"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type installTerminal struct {
	io.Reader
	strings.Builder
	onPrompt func()
}

func (tty *installTerminal) Write(p []byte) (int, error) {
	if tty.onPrompt != nil {
		tty.onPrompt()
	}
	return tty.Builder.Write(p)
}

func (f *dockerFixture) interact(admin func() bool, answer string, machine, ok bool, args ...string) (siteDraft, string) {
	f.t.Helper()
	tty := &installTerminal{Reader: strings.NewReader(answer), onPrompt: f.duringPrompt}
	s := installSession{docker: runner.DockerImages{Command: f.command}, admin: admin, terminal: tty}
	r, err := s.run(args, machine, true)
	if (err == nil) != ok || r.OK != ok || r.Ready || r.ServiceChecked || !ok && r.Written {
		f.t.Fatalf("%v: %s", err, r.installText())
	}
	return r, tty.String()
}

func TestPackInstallHelp(t *testing.T) {
	var out strings.Builder
	if code := run([]string{"pack", "install", "--help"}, &out); code != 0 {
		t.Fatal(code, out.String())
	}
	usage := out.String()
	for _, want := range []string{"[y/N]", "回车取消", "--json 始终只读", "确认后只拉取缺项"} {
		if !strings.Contains(usage, want) {
			t.Fatalf("missing %q in help: %s", want, usage)
		}
	}
}

func TestInteractiveInstall(t *testing.T) {
	d, cfg := countSite(t)
	dir, _ := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	t.Chdir(filepath.Dir(cfg))
	d.References = d.References[:1]
	writeFixture(t, ".", "site.json", d)
	before := readFixture(t, ".", "site.json")
	requireOK(t, os.Rename(dir, "B"))
	admin := func() bool { return true }
	f := newDockerFixture(t, sharedTag, joinTag)
	preview, _ := f.interact(admin, "", true, true, "./B")
	saved, prompt := f.interact(admin, "y\n", false, true, "./B")
	for _, want := range []string{"增装", "mapped@1.0.0", "来源", "入口", saved.Lock, "确认后只写新配置", "复用 2 个", saved.Site, "[y/N]"} {
		if want == "" || !strings.Contains(prompt, want) {
			t.Fatalf("missing %q: %s", want, prompt)
		}
	}
	if strings.Count(prompt, "[y/N]") != 1 || strings.Contains(prompt, "approve") || strings.Contains(prompt, "--write") ||
		!saved.Written || saved.Apply != "restart" || !strings.Contains(saved.Next, "serve") || readFixture(t, ".", "site.json") != before {
		t.Fatal(prompt, saved.installText())
	}
	var candidate deployment
	requireOK(t, loadSiteConfig(saved.Site, "site", &candidate))
	if len(candidate.ExecutionPacks) != 1 || candidate.ExecutionPacks[0].PackDir != filepath.Join(filepath.Dir(cfg), "B") {
		t.Fatal(candidate.ExecutionPacks)
	}
	// A unique candidate is not necessarily selected. Follow the planner's
	// grants, and show any pending reference before the operator decides.
	granted := candidate.ExecutionPacks[0].ReferenceRevisions
	if !slices.Equal(granted, preview.Revisions) || len(preview.Candidates) != 1 || preview.Candidates[0].Revision != "v1" {
		t.Fatal(granted, preview.Revisions, preview.Candidates)
	}
	if len(granted) == 0 {
		if !strings.Contains(prompt, "待补参考") || !strings.Contains(prompt, "--reference v1") || strings.Contains(prompt, "参考  v1") {
			t.Fatal(prompt)
		}
	} else if !slices.Equal(granted, []string{"v1"}) || !strings.Contains(prompt, "参考  v1") || strings.Contains(prompt, "待补参考") {
		t.Fatal(granted, prompt)
	}
	args := []string{"./B", "--config", saved.Site, "--online"}
	again, prompt := f.interact(admin, "y\n", false, true, args...)
	if again.Written || again.Action != "unchanged" || again.Apply != "none" || prompt != "" || len(f.queries)+len(f.pulls) != 0 {
		t.Fatal(prompt, again, f)
	}
	prior := readFixture(t, filepath.Dir(saved.Site), "site.json")
	delete(f.cache, fixturePin(sharedTag))
	repair, prompt := f.interact(admin, "Y\n", false, true, args...)
	if repair.Written || repair.Action != "unchanged" || !strings.Contains(prompt, "不改配置") || !slices.Equal(f.pulls, []string{fixturePin(sharedTag)}) ||
		len(f.queries) != 0 || readFixture(t, filepath.Dir(saved.Site), "site.json") != prior {
		t.Fatal(prompt, repair, f)
	}
}

func TestInteractiveInstallOnline(t *testing.T) {
	d, cfg := countSite(t)
	dir, lock := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	args := []string{dir, "--config", cfg, "--reference", "v2", "--out", filepath.Join(t.TempDir(), "new site's config")}
	online := append(slices.Clone(args), "--online")
	admin := func() bool { return true }
	f := newDockerFixture(t, joinTag)
	gaps, prompt := f.interact(admin, "y\n", false, true, args...)
	if prompt != "" || gaps.Written || !strings.HasSuffix(gaps.Next, "'--online'") || strings.Contains(gaps.Next, "--write") {
		t.Fatal(gaps, prompt)
	}
	for _, tc := range []struct {
		args               []string
		machine, admin, ok bool
	}{
		{append(slices.Clone(online), "--local-admin"), false, true, true},
		{append(slices.Clone(args), "--offline"), false, true, false},
		{online, true, true, true},
		{append(slices.Clone(online), "--write=false"), false, true, true},
		{online, false, false, true},
		{append(slices.Clone(online), "--approval", lock), false, true, true},
		{append(slices.Clone(online), "--yes"), false, true, false},
	} {
		r, prompt := f.interact(func() bool { return tc.admin }, "y\n", tc.machine, tc.ok, tc.args...)
		if r.Written || prompt != "" || len(f.queries)+len(f.pulls) != 0 {
			t.Fatal(prompt, r, f)
		}
	}
	f.run(true, false, true, online...) // no terminal
	if len(f.queries)+len(f.pulls)+len(f.prompts) != 0 {
		t.Fatal(f)
	}
	for _, answer := range []string{"\n", "n\n", "y", "approve mapped@1.0.0\n"} {
		cancel, prompt := f.interact(admin, answer, false, false, online...)
		if cancel.Code != "NOT_CONFIRMED" || !strings.Contains(prompt, fixturePin(sharedTag)) || !strings.Contains(prompt, "待补 1 个") || len(f.pulls) != 0 {
			t.Fatal(cancel, prompt, f)
		}
		if _, err := os.Stat(filepath.Dir(cancel.Site)); !os.IsNotExist(err) {
			t.Fatal(err)
		}
	}
	authorized := true
	f.duringPrompt = func() { authorized = false }
	refused, _ := f.interact(func() bool { return authorized }, "y\n", false, false, online...)
	if !slices.Contains(refused.Missing, "approval") || len(f.pulls) != 0 {
		t.Fatal(refused, f)
	}
	f.duringPrompt = func() {
		d.SlotID = "changed"
		writeFixture(t, filepath.Dir(cfg), "site.json", d)
	}
	changed, _ := f.interact(admin, "y\n", false, false, online...)
	if changed.Code != "PREVIEW_CHANGED" || len(f.pulls) != 0 {
		t.Fatal(changed, f)
	}
	f.duringPrompt, f.queries = nil, nil
	saved, prompt := f.interact(admin, "y\n", false, true, online...)
	if !strings.Contains(prompt, "参考  v2") || strings.Contains(prompt, "待补参考") {
		t.Fatal(prompt)
	}
	if !saved.Written || strings.Count(prompt, "[y/N]") != 1 || !slices.Equal(f.queries, []string{sharedTag}) || !slices.Equal(f.pulls, []string{fixturePin(sharedTag)}) {
		t.Fatal(saved, prompt, f)
	}
}

func TestInteractiveFirstInstall(t *testing.T) {
	d, cfg := countSite(t)
	dir, _ := mappedCounter(t, "mapped", "1.0.0", sharedTag, joinTag)
	out := filepath.Join(t.TempDir(), "new site")
	args := []string{out, "--pack", dir, "--config", cfg, "--reference", "v2"}
	f := newDockerFixture(t, sharedTag, joinTag)
	terminal := &installTerminal{}
	s := installSession{docker: runner.DockerImages{Command: f.command}, admin: func() bool { return true }, terminal: terminal}
	check := func(answer string, machine bool) siteDraft {
		t.Helper()
		f.lookups = nil
		terminal.Reset()
		terminal.Reader = strings.NewReader(answer)
		r, err := s.run(args, machine, false)
		if (err == nil) != r.OK || r.Ready || r.ServiceChecked || len(f.queries)+len(f.pulls) != 0 {
			t.Fatal(err, r, f)
		}
		return r
	}
	// Invalid reference bytes are diagnosed by explicit previews. The short
	// path defers the only content read until the operator confirms.
	writeFixture(t, d.Volumes[safefs.Reference], "v2.fa", "bad fixture")
	if r := check("y\n", true); !slices.Contains(r.Missing, "Reference") || terminal.Len() != 0 {
		t.Fatal(r, terminal.String())
	}
	if r := check("\n", false); r.Code != "NOT_CONFIRMED" || r.Written || !strings.Contains(terminal.String(), "参考  v2") {
		t.Fatal(r, terminal.String())
	}
	if r := check("y\n", false); !slices.Contains(r.Missing, "Reference") || r.Written {
		t.Fatal(r)
	}
	if _, err := os.Stat(out); !os.IsNotExist(err) {
		t.Fatal(err)
	}
	sequenceRef(t, d.Volumes[safefs.Reference], "v2")
	r := check("y\n", false)
	if !r.Written || strings.Count(terminal.String(), "[y/N]") != 1 || strings.Contains(terminal.String(), "approve ") ||
		strings.Contains(r.Next, "--write") || !strings.Contains(r.Next, "doctor") || strings.Contains(r.installText(), "预览摘要") {
		t.Fatal(terminal.String(), r.installText())
	}
	// Each cached tag and digest is inspected once before and once after
	// confirmation. No third check in Ensure for a digest already in cache.
	if len(f.lookups) != 8 {
		t.Fatal(f.lookups)
	}
}

func TestInteractiveFirstInstallFixedImages(t *testing.T) {
	d, site, dir := initFixture(t)
	base := filepath.Dir(d.SiteProfile)
	join := site.TaskImages["JOIN"]
	args := []string{filepath.Join(t.TempDir(), "new"), "--pack", dir, "--config", filepath.Join(base, "site.json"), "--reference", "v2"}
	tty := &installTerminal{Reader: strings.NewReader("y\n"), onPrompt: func() {
		site.TaskImages["JOIN"] = site.TaskImages["COUNT"]
		writeFixture(t, base, "current.json", site)
	}}
	session := installSession{admin: func() bool { return true }, terminal: tty}
	r, _ := session.run(append(args, "--image", "JOIN="+join.Image), false, false)
	if r.Written || r.Code != "PREVIEW_CHANGED" || !strings.Contains(tty.String(), join.Image) {
		t.Fatal(r, tty.String())
	}

	delete(site.TaskImages, "JOIN")
	writeFixture(t, base, "current.json", site)
	writeFixture(t, d.Volumes[safefs.Reference], "v2.fa", "invalid")
	r, _ = session.run(args, true, false)
	if r.Written || !slices.Contains(r.Missing, "TaskImages.JOIN") || !slices.Contains(r.Missing, "Reference") {
		t.Fatal(r)
	}
}

func TestLocalFileWorkflowInstall(t *testing.T) {
	for _, driver := range []string{"custom", "snakemake"} {
		t.Run(driver, func(t *testing.T) {
			d, cfg := countSite(t)
			dir, _, _ := observationPack(t, "zero")
			writeFixture(t, dir, "workflow.yaml", strings.NewReplacer(
				"id: sample-count", "id: local-count",
				"driver: custom", "driver: "+driver+"\n  output_mode: files",
				"required_anchors: [counts.tsv]", "required_anchors: []",
			).Replace(readFixture(t, dir, "workflow.yaml")))
			a := lockInputPack(t, dir)
			args := []string{dir, "--config", cfg}
			if r := packInstall(t, false, args...); !slices.Contains(r.Missing, "SiteProfile") {
				t.Fatal(r)
			}
			base := filepath.Dir(cfg)
			profile := record{"Program": "/usr/bin/python3", "Engine": driver, "Version": "v1", "Runtime": "local"}
			writeFixture(t, base, "local.json", profile)
			path := filepath.Join(base, "local.json")
			args = append(args, "--profile", path)
			admin := func() bool { return true }
			f := newDockerFixture(t)
			first := []string{filepath.Join(base, "empty lab"), "--pack", dir, "--profile", path}
			// The existing workflow allows subreaper fallback. Neither a new
			// site nor an addition should silently pick it up from that profile.
			original := readFixture(t, base, "site.json")
			for _, cmd := range [][]string{append([]string{"init"}, first...), append([]string{"pack", "install"}, args...)} {
				var out strings.Builder
				if code := run(append(cmd, "--json"), &out); code != 0 {
					t.Fatal(code, out.String())
				}
				var preview siteDraft
				requireOK(t, json.Unmarshal([]byte(out.String()), &preview))
				src := preview.ProfileSource
				if src == nil || src.From != "--profile" || src.Path != path || !slices.Equal(src.Defaults, []string{"Config", "Endpoint", "Profile"}) ||
					preview.Filled.Config != (proctree.Config{}) || preview.Written || preview.Ready || preview.ServiceChecked {
					t.Fatal(out.String())
				}
				if _, err := os.Stat(filepath.Dir(preview.Site)); !os.IsNotExist(err) || readFixture(t, base, "site.json") != original {
					t.Fatal("preview wrote a site")
				}
			}
			tty := &installTerminal{Reader: strings.NewReader("y\n")}
			s := installSession{admin: admin, terminal: tty}
			saved, err := s.run(first, false, false)
			requireOK(t, err)
			if !saved.Written || strings.Count(tty.String(), "[y/N]") != 1 || strings.Contains(saved.Hint, "Docker") ||
				!strings.Contains(tty.String(), "驱动默认要求 cgroup v2") || !strings.Contains(tty.String(), "AllowSubreaper=false") {
				t.Fatal(saved, tty.String())
			}
			preview, _ := f.interact(admin, "", true, true, args...)
			if preview.Written || preview.Filled.Endpoint != "local" || !runner.SHA.MatchString(preview.Filled.Profile) {
				t.Fatal(preview)
			}
			f.duringPrompt = func() {
				profile["Version"] = "v2"
				writeFixture(t, base, "local.json", profile)
			}
			if r, _ := f.interact(admin, "y\n", false, false, args...); r.Code != "PREVIEW_CHANGED" {
				t.Fatal(r)
			}
			f.duringPrompt = nil
			r, prompt := f.interact(admin, "y\n", false, true, args...)
			if !r.Written || r.Filled.Profile == preview.Filled.Profile || strings.Count(prompt, "[y/N]") != 1 ||
				r.Filled.Entry != filepath.Join(dir, a.Entrypoint()) || r.PlanFiles.SampleSheet != "plan/samples.tsv" || r.PlanFiles.Parameters != "plan/params.json" {
				t.Fatal(r, prompt)
			}
			var got deployment
			requireOK(t, loadSiteConfig(r.Site, "site", &got))
			if got.PackDir != d.PackDir || len(got.ExecutionPacks) != 1 || len(got.ExecutionPacks[0].ReferenceRevisions) != 0 {
				t.Fatal(got)
			}
			src, err := openReference(dir)
			requireOK(t, err)
			defer func() { _ = src.Close() }()
			site, err := got.ExecutionPacks[0].checkExecution(src, a, true)
			requireOK(t, err)
			requireOK(t, checkHostBinding(site))
			again, prompt := f.interact(admin, "", false, true, dir, "--config", r.Site)
			if again.Written || again.Action != "unchanged" || prompt != "" || len(f.lookups)+len(f.pulls)+len(f.queries) != 0 {
				t.Fatal(again, f)
			}
			if src := again.ProfileSource; src == nil || src.From != "SiteProfile" || src.Path != got.ExecutionPacks[0].SiteProfile ||
				len(src.Defaults) > 0 || again.Filled.Config != r.Filled.Config {
				t.Fatal(again)
			}
			profile["config"] = record{"AllowSubreaper": true, "CgroupParent": "/delegated", "Grace": 1_000_000_000}
			writeFixture(t, base, "local.json", profile)
			chosen := packInstall(t, true, append(args, "--out", filepath.Join(base, "other"))...)
			prompt = chosen.installText()
			if !strings.Contains(prompt, "--profile \""+path+"\"") || !strings.Contains(prompt, `CgroupParent="/delegated"  AllowSubreaper=true  Grace=1s`) ||
				strings.Contains(prompt, "驱动默认") || slices.Contains(chosen.ProfileSource.Defaults, "Config") {
				t.Fatal(prompt)
			}
			if conflict := packInstall(t, false, dir, "--config", r.Site, "--profile", path); conflict.Code != "VERSION_CONFLICT" {
				t.Fatal(conflict)
			}
			delete(profile, "config")
			profile["Engine"] = "nextflow"
			writeFixture(t, base, "local.json", profile)
			packInstall(t, false, args...)
		})
	}
}

func TestInteractiveInstallParsedOnce(t *testing.T) {
	_, cfg := countSite(t)
	b, _ := installCounter(t, "second-count", "1.0.0")
	args := []string{b.PackDir, "--config", cfg, "--reference", "v1"}
	f := newDockerFixture(t)
	f.duringPrompt = func() { args[4] = "v2" }
	r, prompt := f.interact(func() bool { return true }, "y\n", false, true, args...)
	var got deployment
	requireOK(t, loadSiteConfig(r.Site, "site", &got))
	if !r.Written || strings.Count(prompt, "[y/N]") != 1 || !slices.Equal(got.ExecutionPacks[0].ReferenceRevisions, []string{"v1"}) {
		t.Fatal(r, prompt)
	}
}
