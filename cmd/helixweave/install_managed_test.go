package main

import (
	"context"
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// Reusable file-mode Pack for the multi-workflow scan and restart tests.
// The generic counter expects a.tsv and sample_R1.tsv under intake.
func managedCounter(t *testing.T, id string) string {
	t.Helper()
	dir := genericSingleFilePack(t, true)
	writeFixture(t, dir, "workflow.yaml", strings.NewReplacer(
		"id: sample-count", "id: "+id, "required_anchors: [counts.tsv]", "required_anchors: []",
	).Replace(readFixture(t, dir, "workflow.yaml")))
	lockInputPack(t, dir)
	return dir
}

func TestManagedInstallRestart(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	bin := buildService(t)
	s := prepareService(t, t.Context(), bin, dir, 0, func(d *deployment) {
		d.ManagedSite = true
		root := d.ScanRoots["intake"]
		writeFixture(t, root, "a.tsv", "id\tval\na\t10\n")
		writeFixture(t, root, "sample_R1.tsv", "id\tval\nr1\t20\n")
	})
	defer s.stop()
	cfg := filepath.Join(filepath.Dir(s.cfg), "site.json")
	requireOK(t, os.Rename(s.cfg, cfg))
	start := func() { requireOK(t, s.launch(exec.CommandContext(t.Context(), bin, "serve", "--config", cfg))) }
	start()
	var original deployment
	requireOK(t, loadConfig(cfg, &original))
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	first := counterRun{wf: "sample-count", lock: original.PackLockSHA256, count: 8}
	first.plan(t, s, false)
	s.request("POST", "runs/"+first.id+"/start", initialTrace(), false, 200)
	gen := waitTrace(t, s, first.id, "succeeded")["current_generation_id"].(string)
	history := first.handoff(t, s, gen)
	list := func(want ...string) {
		t.Helper()
		got := s.cli("", "pack", "list")
		data, err := json.Marshal(got)
		requireOK(t, err)
		t.Logf("pack list --json %s", data)
		var ids []string
		for _, item := range got["workflows"].([]any) {
			w := item.(record)
			ids = append(ids, w["workflow_id"].(string))
			if w["ready"] != true {
				t.Fatal(w)
			}
		}
		if !slices.Equal(ids, want) {
			t.Fatal(ids, want)
		}
	}
	f := newDockerFixture(t)
	admin := func() bool { return true }
	for i, id := range []string{"extra-count", "third-count"} {
		args := []string{managedCounter(t, id), "--config", cfg, "--profile", original.SiteProfile}
		saved, prompt := f.interact(admin, "y\n", false, true, args...)
		if !saved.Managed || !saved.Written || saved.Site != cfg || saved.ProfileTarget == "" || !strings.Contains(prompt, saved.ProfileTarget) || !strings.Contains(prompt, cfg) || strings.Count(prompt, "[y/N]") != 1 || !strings.Contains(saved.Next, "pack list") {
			t.Fatal(prompt, saved)
		}
		var disk deployment
		requireOK(t, loadSiteConfig(cfg, "site", &disk))
		if len(disk.ExecutionPacks) != i+1 || disk.ExecutionPacks[i].SiteProfile != saved.ProfileTarget || disk.PackLockSHA256 != original.PackLockSHA256 {
			t.Fatal(disk)
		}
		t.Logf("saved %s: %d active, new profile %s", id, len(disk.executions()), filepath.Base(saved.ProfileTarget))
		before, err := os.Stat(cfg)
		requireOK(t, err)
		again, prompt := f.interact(admin, "", false, true, args...)
		after, err := os.Stat(cfg)
		requireOK(t, err)
		if again.Action != "unchanged" || prompt != "" || again.Written || !os.SameFile(before, after) || !strings.Contains(again.Next, "pack list") {
			t.Fatal(again, prompt)
		}
		list("sample-count")
	}
	s.stop()
	start()
	list("sample-count", "extra-count", "third-count")
	// Use the current API with an explicit draft, independent of grouped scan changes.
	const api = "workflows/extra-count/"
	draft := s.request("GET", api+"intake-draft", nil, true, 200)
	scan := record{"root_id": "intake", "draft_id": draft["draft_id"], "base_revision": draft["revision"], "contract_sha256": draft["contract_sha256"]}
	proposal := s.request("POST", "intake-scans", scan, true, 200)["pairing_proposal"].(record)
	confirm := editing(draft)
	confirm["sample_rows"] = []record{}
	confirm["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
	draft = s.request("PUT", api+"intake-draft", confirm, true, 200)
	rows := draft["sample_rows"].([]any)
	if len(rows) != 2 {
		t.Fatal(rows)
	}
	val := editing(draft)
	val["mode"], val["samples"] = "issue_snapshot", []any{rows[0].(record)["cells"], rows[1].(record)["cells"]}
	snap := s.request("POST", api+"validate", val, true, 200)
	create := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "extra-count"}
	run := s.request("POST", api+"runs", create, false, 200)["run"].(record)
	id := run["run_id"].(string)
	s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": run["revision"]}, false, 200)
	s.request("POST", "runs/"+id+"/start", initialTrace(), false, 200)
	waitTrace(t, s, id, "succeeded")
	t.Log("extra-count with intake: 2 rows, run succeeded")
	if !reflect.DeepEqual(history, first.handoff(t, s, gen)) || !reflect.DeepEqual(first.draft, s.request("GET", countAPI+"intake-draft", nil, true, 200)) {
		t.Fatal("old handoff or draft changed")
	}
	s.stop()
	var disk deployment
	requireOK(t, loadConfig(cfg, &disk))
	writeFixture(t, filepath.Dir(cfg), filepath.Base(disk.ExecutionPacks[0].SiteProfile), "{")
	out, err := exec.CommandContext(t.Context(), bin, "serve", "--config", cfg).CombinedOutput()
	if err == nil || !strings.Contains(string(out), "extra-count@1.0.0 未加载") || !strings.Contains(string(out), "SiteProfile") {
		t.Fatal(string(out), err)
	}
	t.Logf("startup rejected: %s", out)
}

func TestManagedInstallAdoptionAndExport(t *testing.T) {
	d, cfg := countSite(t)
	base := filepath.Dir(cfg)
	original := readFixture(t, base, "site.json")
	b, lock := installCounter(t, "extra-count", "1.0.0")
	args := []string{b.PackDir, "--config", cfg, "--approval", lock}
	manual := packInstall(t, true, args...)
	if manual.Managed || manual.Site == cfg {
		t.Fatal(manual)
	}
	out := filepath.Join(t.TempDir(), "export")
	packInstall(t, false, append(args, "--manage-site", "--out", out)...)
	f := newDockerFixture(t)
	admin := func() bool { return true }
	adopt := []string{d.PackDir, "--config", cfg, "--manage-site"}
	cancel, prompt := f.interact(admin, "\n", false, false, adopt...)
	if !strings.Contains(prompt, "纳入管理") || cancel.Code != "NOT_CONFIRMED" || readFixture(t, base, "site.json") != original {
		t.Fatal(cancel, prompt)
	}
	saved, prompt := f.interact(admin, "y\n", false, true, adopt...)
	if !saved.Written || saved.Site != cfg || saved.ProfileTarget != "" || !strings.Contains(prompt, "固定配置") {
		t.Fatal(saved, prompt)
	}
	d.ManagedSite = true
	var got deployment
	requireOK(t, loadConfig(cfg, &got))
	if !reflect.DeepEqual(d, got) {
		t.Fatal("adoption changed execution settings")
	}
	fixed := readFixture(t, base, "site.json")
	exported := saveInstall(t, "add_execution", append(args, "--out", out)...)
	if exported.ManagedSite || readFixture(t, base, "site.json") != fixed {
		t.Fatal("export moved managed entry")
	}
	pending, prompt := f.interact(admin, "y\n", false, true, args[:3]...)
	if !pending.Written || !strings.Contains(prompt, "待补参考") || !strings.Contains(prompt, pending.ProfileTarget) {
		t.Fatal(pending, prompt)
	}
	var staged deployment
	requireOK(t, loadConfig(cfg, &staged))
	if len(staged.ExecutionPacks) != 1 || len(staged.ExecutionPacks[0].ReferenceRevisions) != 0 {
		t.Fatal(staged)
	}
	profile, err := os.Stat(pending.ProfileTarget)
	requireOK(t, err)
	grant, _ := f.interact(admin, "y\n", false, true, append(args[:3:3], "--reference", "v2")...)
	if grant.Action != "grant_reference" || !grant.Written || grant.ProfileTarget != "" || grant.Apply != "restart" || grant.ServiceChecked {
		t.Fatal(grant)
	}
	after, err := os.Stat(pending.ProfileTarget)
	requireOK(t, err)
	var granted deployment
	requireOK(t, loadConfig(cfg, &granted))
	staged.ExecutionPacks[0].ReferenceRevisions = []string{"v2"}
	if !reflect.DeepEqual(granted, staged) || !os.SameFile(profile, after) {
		t.Fatal("grant changed other settings or environment")
	}
	next, _ := installCounter(t, "extra-count", "2.0.0")
	switched, _ := f.interact(admin, "y\n", false, true, next.PackDir, "--config", cfg, "--reference", "v1")
	var updated deployment
	requireOK(t, loadConfig(cfg, &updated))
	old := granted.ExecutionPacks[0]
	old.RecoveryOnly = true
	if switched.Action != "switch_execution" || len(updated.ExecutionPacks) != 2 || !reflect.DeepEqual(updated.ExecutionPacks[1], old) || switched.ProfileTarget == old.SiteProfile {
		t.Fatal(updated)
	}
}

func managedCountSite(t *testing.T) string {
	t.Helper()
	d, cfg := countSite(t)
	d.ManagedSite = true
	writeFixture(t, filepath.Dir(cfg), "site.json", d)
	return cfg
}

func TestManagedInstallConcurrent(t *testing.T) {
	cfg := managedCountSite(t)
	admin := func() bool { return true }
	// Both confirmations have already passed the final inventory check
	// before either pull completes. Only one may publish its snapshot.
	ready := make(chan struct{}, 2)
	release := make(chan struct{})
	results := make(chan siteDraft, 2)
	for _, id := range []string{"extra-count", "third-count"} {
		dir, _ := mappedCounter(t, id, "1.0.0", sharedTag, joinTag)
		f := newDockerFixture(t, joinTag)
		tty := &installTerminal{Reader: strings.NewReader("y\n")}
		session := installSession{admin: admin, terminal: tty}
		session.docker.Command = func(ctx context.Context, args ...string) (string, error) {
			if args[0] == "pull" {
				ready <- struct{}{}
				<-release
			}
			return f.command(ctx, args...)
		}
		go func() {
			r, _ := session.run([]string{dir, "--config", cfg, "--online"}, false, true)
			results <- r
		}()
	}
	for range 2 {
		select {
		case <-ready:
		case r := <-results:
			close(release)
			t.Fatal("failed before pull", r)
		case <-time.After(10 * time.Second):
			close(release)
			t.Fatal("download blocked by installer lock")
		}
	}
	close(release)
	saved, stale := <-results, <-results
	if !saved.Written {
		saved, stale = stale, saved
	}
	if !saved.Written || stale.Written || stale.Code != "PREVIEW_CHANGED" || !strings.Contains(stale.Next, "重新") {
		t.Fatal(saved, stale)
	}
	var d deployment
	requireOK(t, loadConfig(cfg, &d))
	if len(d.ExecutionPacks) != 1 || d.ExecutionPacks[0].PackLockSHA256 != saved.Lock {
		t.Fatal(d)
	}
	t.Logf("%s saved, %s rejected with %s", saved.ID, stale.ID, stale.Code)
	f := newDockerFixture(t, sharedTag, joinTag)
	delete(f.cache, fixturePin(sharedTag))
	repair, prompt := f.interact(admin, "y\n", false, true, d.ExecutionPacks[0].PackDir, "--config", cfg, "--online")
	if repair.Written || repair.Action != "unchanged" || !strings.Contains(prompt, "不改配置") || !slices.Equal(f.pulls, []string{fixturePin(sharedTag)}) {
		t.Fatal(repair, prompt)
	}
}

func TestManagedInstallInterrupted(t *testing.T) {
	cfg := managedCountSite(t)
	b, lock := installCounter(t, "extra-count", "1.0.0")
	args := []string{b.PackDir, "--config", cfg, "--approval", lock}
	preview := packInstall(t, true, args...)
	confirm := initConfirmation(t, args, preview)
	original := readFixture(t, filepath.Dir(cfg), "site.json")
	// Limit only the disposable CLI child. The profile fits, but the
	// larger replacement site document cannot reach rename.
	cmd := []string{"-c", `ulimit -f 1 && exec "$@"`, "limit", buildService(t), "pack", "install"}
	out, err := exec.CommandContext(t.Context(), "bash", append(cmd, confirm...)...).CombinedOutput()
	if err == nil || readFixture(t, filepath.Dir(cfg), "site.json") != original {
		t.Fatal(string(out), err)
	}
	var site runner.Site
	requireOK(t, loadSiteConfig(preview.ProfileTarget, "profile", &site))
	if !reflect.DeepEqual(site, preview.Filled) {
		t.Fatal(site)
	}
	writeFixture(t, filepath.Dir(cfg), filepath.Base(preview.ProfileTarget), "reserved")
	if r := packInstall(t, false, confirm...); r.Code != "PROFILE_EXISTS" {
		t.Fatal(r)
	}
	if readFixture(t, filepath.Dir(cfg), filepath.Base(preview.ProfileTarget)) != "reserved" || readFixture(t, filepath.Dir(cfg), "site.json") != original {
		t.Fatal("overwrote environment or site")
	}
	t.Log("site write interrupted after profile creation, original entry intact")
}
