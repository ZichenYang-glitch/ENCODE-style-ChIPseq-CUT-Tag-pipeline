package main

import (
	"context"
	"encoding/binary"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

// An included configuration is read once by each full source measurement.
// Watch both events so successive reads cannot be coalesced by inotify.
func watchSource(t *testing.T, dir string) func() {
	t.Helper()
	fd, err := unix.InotifyInit1(unix.IN_NONBLOCK | unix.IN_CLOEXEC)
	requireOK(t, err)
	t.Cleanup(func() { _ = unix.Close(fd) })
	_, err = unix.InotifyAddWatch(fd, filepath.Join(dir, "source/selected.config"), unix.IN_OPEN|unix.IN_CLOSE_NOWRITE)
	requireOK(t, err)
	return func() {
		t.Helper()
		var buf [8 * unix.SizeofInotifyEvent]byte
		n, err := unix.Read(fd, buf[:])
		requireOK(t, err)
		var pair [2]unix.InotifyEvent
		_, err = binary.Decode(buf[:n], binary.NativeEndian, &pair)
		requireOK(t, err)
		if n != 2*unix.SizeofInotifyEvent || pair[0].Mask != unix.IN_OPEN || pair[1].Mask != unix.IN_CLOSE_NOWRITE {
			t.Fatalf("expected one source measurement, got %d events", n/unix.SizeofInotifyEvent)
		}
	}
}

// Exercise the installed entry with a synthetic Git project. Only the
// config probe can run. No engine task, history or published result exists.
func TestInstalledSiteAdmission(t *testing.T) {
	bin, kit := buildService(t), t.TempDir()
	requireOK(t, os.Symlink(bin, filepath.Join(kit, "helixweave")))
	launcher := filepath.Join(kit, "start-site")
	requireOK(t, os.WriteFile(launcher, []byte(readFixture(t, "../../packaging/linux", "start-site")), 0700))
	x, _, _ := profileExecutor(t, "example", "")
	profile := x.Local.Site
	profile.TaskImages["INACTIVE"] = profile.TaskImages["COUNT"]
	dir := filepath.Dir(filepath.Dir(profile.Entry))
	profile.ApptainerPath = filepath.Join(dir, "apptainer")
	requireOK(t, os.WriteFile(profile.ApptainerPath, []byte("#!/bin/sh\nexit 79\n"), 0700))
	const id = "bulk-rnaseq-test"
	decl := strings.NewReplacer("id: sample-count", "id: "+id, "driver: nextflow", "driver: nextflow\n  processes: {COUNT: output, INACTIVE: image_only}").Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	approved := lockInputPack(t, dir).LockDigest()
	writeFixture(t, dir, "test-checks.json", record{"ready": false})
	s := prepareService(t, t.Context(), bin, dir, 0, func(d *deployment) {
		writeFixture(t, dir, "profile.json", profile)
		d.SiteProfile = filepath.Join(dir, "profile.json")
	})
	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	original := readFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg))
	other := extraPack(t)
	catalog := s.write(executionSettings{localPack: other, SiteProfile: catalogProfile(t, other)})
	once := watchSource(t, dir)
	preview := func(p executionSettings, code string) catalogChange {
		t.Helper()
		return catalogCLI(t, catalog, code, "add-execution", s.write(p), "--version", "1.0.0", "--lock-sha256", p.PackLockSHA256)
	}
	if r := preview(d.executionSettings, ""); r.Action != "add_execution" || r.Written || r.Hint != "" {
		t.Fatalf("unexpected execution preview: %+v", r)
	}
	once()
	requireOK(t, s.launch(exec.CommandContext(t.Context(), launcher, s.cfg)))
	once()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	if wf := s.request("GET", "workflows/"+id, nil, false, 200)["workflow"].(record); wf["ready"] != true {
		t.Fatal("complete Pack unavailable")
	}
	r := counterRun{wf: id, lock: approved, count: 17}
	r.plan(t, s, false)
	once()
	if run := s.request("GET", "runs/"+r.id, nil, false, 200)["run"].(record); run["state"] != "planned" {
		t.Fatalf("unexpected state after preflight: %v", run["state"])
	}
	if plan := readFixture(t, s.volumes[safefs.Database], "locks/"+r.id+"/plan.json"); !strings.Contains(plan, approved) {
		t.Fatal("preflight did not seal the approved Pack")
	}
	s.stop()
	if readFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg)) != original {
		t.Fatal("launcher rewrote site configuration")
	}

	// Exercise first boot against a new empty control volume too. Failure
	// must precede any account creation or recovery of an existing site.
	d.Volumes[safefs.Database] = t.TempDir()
	reject := func(p executionSettings, want string) {
		t.Helper()
		d.executionSettings = p
		cfg := s.write(d)
		for _, args := range [][]string{{launcher, "--bootstrap", "new", cfg}, {launcher, cfg}, {bin, "serve", "--config", cfg}} {
			ctx, cancel := context.WithTimeout(t.Context(), 5*time.Second)
			cmd := exec.CommandContext(ctx, args[0], args[1:]...)
			cmd.Stdin = strings.NewReader("fixture-password")
			out, err := cmd.CombinedOutput()
			cancel()
			if err == nil || cmd.ProcessState.ExitCode() != 1 || !strings.Contains(string(out), want) || strings.Contains(string(out), dir) {
				t.Fatalf("expected %s, got %s (%v)", want, out, err)
			}
			files, err := os.ReadDir(d.Volumes[safefs.Database])
			requireOK(t, err)
			if len(files) != 0 {
				t.Fatal("touched control store on rejection")
			}
		}
	}
	base := d.executionSettings
	bad := base
	bad.PackLockSHA256 = strings.Repeat("0", 64)
	reject(bad, "PackLockSHA256")
	bad = base
	bad.PackVersion = "2.0.0"
	reject(bad, "PackVersion")
	bad = base
	bad.SiteProfile = ""
	reject(bad, "SiteProfile")
	missing := profile
	missing.Profile, missing.Endpoint, missing.Program = "", "", ""
	bad.SiteProfile = s.write(missing)
	reject(bad, "SiteProfile.Profile")
	if r := preview(bad, ""); r.Written || !strings.Contains(r.Hint, "SiteProfile.Profile") {
		t.Fatalf("offline preview lost the pending host binding: %+v", r)
	}
	bad = base
	bad.PlanFiles = pack.PlanFiles{SampleSheet: "plan/test.tsv"}
	reject(bad, "PlanFiles")
	bad = base
	for _, images := range []map[string]runner.TaskImage{nil, {"INACTIVE": profile.TaskImages["COUNT"], "OTHER": profile.TaskImages["COUNT"]}} {
		unbound := profile
		unbound.TaskImages = images
		bad.SiteProfile = s.write(unbound)
		reject(bad, "TaskImages")
		if !strings.Contains(preview(bad, "INVALID_EXECUTION").Hint, "TaskImages") {
			t.Fatal("catalog accepted incomplete image bindings")
		}
	}
	// Keep the same input and result contracts, including an inactive
	// image-only selector. Only the locked review restriction disallows use.
	bad = base
	draft := "review_only: true\n" + strings.Replace(decl, id, "renamed", 1)
	writeFixture(t, dir, "workflow.yaml", draft)
	writeFixture(t, dir, "test-checks.json", record{"ready": true})
	bad.PackLockSHA256 = lockInputPack(t, dir).LockDigest()
	reject(bad, "review_only")
	if !strings.Contains(preview(bad, "INVALID_EXECUTION").Hint, "review_only") {
		t.Fatal("catalog accepted a review copy for execution")
	}
}
