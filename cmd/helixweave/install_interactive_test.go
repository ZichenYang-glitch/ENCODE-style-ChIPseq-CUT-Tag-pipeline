package main

import (
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/runner"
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
	usage := packInstall(t, false, "--help").installText()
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
