package main

import (
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

const emptyEntry = "// A\n"

func gitFixture(t *testing.T, dir string, args ...string) string {
	t.Helper()
	cmd := exec.CommandContext(t.Context(), "git", args...)
	cmd.Dir = dir
	cmd.Env = []string{"PATH=/usr/bin:/bin", "GIT_CONFIG_NOSYSTEM=1", "GIT_CONFIG_GLOBAL=/dev/null",
		"GIT_AUTHOR_NAME=Fixture", "GIT_AUTHOR_EMAIL=fixture@example.invalid", "GIT_COMMITTER_NAME=Fixture", "GIT_COMMITTER_EMAIL=fixture@example.invalid",
		"GIT_AUTHOR_DATE=2025-01-01T00:00:00Z", "GIT_COMMITTER_DATE=2025-01-01T00:00:00Z"}
	b, err := cmd.Output()
	requireOK(t, err)
	return strings.TrimSpace(string(b))
}

// The engine simulator reads the inert, five-byte entry. Only Git tree
// verification reads the optional auxiliary module.
func gitService(t *testing.T, bin, mode string) (serviceTest, record, string, pack.GitSource) {
	t.Helper()
	t.Setenv("HELIXWEAVE_TEST_NEXTFLOW", "")
	var source string
	var want pack.GitSource
	variant := mode
	if mode == "delivery" {
		variant = "matrix"
	}
	s, inputs := tracePack(t, bin, variant, func(dir string) {
		source = filepath.Join(dir, "source")
		requireOK(t, os.Mkdir(source, 0700))
		writeFixture(t, source, "main.nf", emptyEntry)
		if mode == "config" {
			writeFixture(t, source, "nextflow.config", "params.example = 1\n")
		}
		if mode == "module" {
			writeFixture(t, source, "mod.nf", strings.Repeat("/", 1<<20))
		}
		gitFixture(t, source, "init", "-q", "-b", "fixture")
		gitFixture(t, source, "add", ".")
		gitFixture(t, source, "commit", "-qm", "synthetic")
		if mode == "second" {
			gitFixture(t, source, "commit", "--allow-empty", "-qm", "different")
		}
		want = pack.GitSource{Commit: gitFixture(t, source, "rev-parse", "HEAD"), EntrySHA256: pack.Digest([]byte(emptyEntry)), Path: "main.nf"}
		old := pack.Digest([]byte(readFixture(t, dir, "upstream/main.nf")))
		revision, entry := "git_root: source\n  revision: "+want.Commit, "main.nf"
		if mode == "digest" {
			revision, entry = "revision: "+want.EntrySHA256, "source/main.nf"
		}
		decl := strings.NewReplacer("revision: "+old, revision, "entrypoint: upstream/main.nf", "entrypoint: "+entry).Replace(readFixture(t, dir, "workflow.yaml"))
		if mode == "module" {
			// An explicit mapping exercises controlled snapshot replay at materialization.
			decl = strings.Replace(decl, "path_columns: []", "path_columns: []\n    column_map: {sample: sample}", 1)
		}
		if mode == "delivery" {
			decl += "\nhandoffs:\n  - {profile: results, required: true, include_roles: [counts, item]}\n"
		}
		writeFixture(t, dir, "workflow.yaml", decl)
	})
	return s, inputs, source, want
}

func TestNextflowConfigAdmission(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"config", "plain", "digest"} {
		t.Run(mode, func(t *testing.T) {
			s, _, source, _ := gitService(t, bin, mode)
			s.stop()
			if mode == "digest" {
				// This file is outside the legacy entry digest.
				writeFixture(t, source, "nextflow.config", "params.example = 1\n")
			}
			var cfg deployment
			requireOK(t, loadConfig(s.cfg, &cfg))
			var site runner.Site
			requireOK(t, loadConfig(cfg.SiteProfile, &site))
			site.IncludeNextflowConfig = true
			writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), site)
			if err := s.start(); (err == nil) != (mode == "config") {
				t.Fatalf("unexpected config admission: %v", err)
			}
		})
	}
}

func TestNextflowGitHistory(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"digest", "plain"} {
		t.Run(mode, func(t *testing.T) {
			s, inputs, root, old := gitService(t, bin, mode)
			defer s.stop()
			id, st := startTrace(t, s, inputs, "history", "", "succeeded")
			attempt := st["last_attempt_id"].(string)
			path := "runs/" + id
			base := filepath.Join(s.volumes[safefs.Database], "locks", id)
			ex := filepath.Join(base, "executions", attempt)
			route := path + "/task-evidence?attempt_id=" + attempt
			history := func() string {
				t.Helper()
				result := s.request("GET", route, nil, false, 200)
				raw, err := json.Marshal(result["items"])
				requireOK(t, err)
				if result["complete"] != true || len(result["items"].([]any)) != 3 {
					t.Error("original tasks unavailable")
				}
				return string(raw)
			}
			want := history()
			s.stop()
			gitFixture(t, root, "commit", "--allow-empty", "-qm", "new version")
			current := old
			current.Commit = gitFixture(t, root, "rev-parse", "HEAD")
			dir := filepath.Dir(root)
			decl := strings.NewReplacer("version: \"1.0.0\"", "version: \"1.0.1\"", old.Commit, current.Commit,
				"revision: "+old.EntrySHA256, "git_root: source\n  revision: "+current.Commit,
				"entrypoint: source/main.nf", "entrypoint: main.nf").Replace(readFixture(t, dir, "workflow.yaml"))
			writeFixture(t, dir, "workflow.yaml", decl)
			var cfg deployment
			requireOK(t, loadConfig(s.cfg, &cfg))
			cfg.PackLockSHA256 = pack.Digest(lockInputPack(t, dir).Lock())
			writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), cfg)
			s.restart()
			if history() != want {
				t.Error("upgraded Pack changed history")
			}
			s.stop()
			work := s.volumes[safefs.Work]
			requireOK(t, os.Rename(filepath.Join(work, path, "cache"), filepath.Join(work, "retired")))
			s.restart()
			if history() != want {
				t.Error("history depended on work cache")
			}

			// A mutually consistent report, drain and cache seal still have
			// to match the original Attempt, even with a resealed main plan.
			var report runner.TraceReport
			var exit runner.Reconciliation
			var trace runner.TracePlan
			requireOK(t, json.Unmarshal([]byte(readFixture(t, ex, "tasks.json")), &report))
			requireOK(t, json.Unmarshal([]byte(readFixture(t, ex, "exit")), &exit))
			raw := readFixture(t, base, "trace-plan.json")
			requireOK(t, json.Unmarshal([]byte(raw), &trace))
			if (report.Source.Commit == "") != (mode == "digest") || report.Source != exit.Source || report.Source != trace.Source || report.Source == current {
				t.Fatal("missing distinct historical source")
			}
			report.Source, exit.Source, trace.Source = current, current, current
			writeFixture(t, ex, "exit", exit)
			report.Receipt = pack.Digest([]byte(readFixture(t, ex, "exit")))
			resealTasks(t, ex, report)
			writeFixture(t, base, "trace-plan.json", trace)
			before := pack.Digest([]byte(raw))
			after := pack.Digest([]byte(readFixture(t, base, "trace-plan.json")))
			for _, name := range []string{"cache.json", "plan.json"} {
				data := readFixture(t, base, name)
				if strings.Count(data, before) != 1 {
					t.Fatal("missing original trace digest")
				}
				revised := strings.Replace(data, before, after, 1)
				writeFixture(t, base, name, revised)
				if name == "plan.json" {
					writeFixture(t, base, "plan.sha256", pack.Digest([]byte(revised)))
				}
				unavailableTasks(t, s, id)
				if readFixture(t, base, name) != revised {
					t.Fatal("history query rewrote evidence")
				}
			}
		})
	}
}

// Only tree verification opens mod.nf. Count across processes, keeping each
// watch clear of fixture setup and deliberate edits. Alternating open/close
// events avoid inotify coalescing consecutive measurements.
func checkGitReads(t *testing.T, module string, want int, action func()) {
	t.Helper()
	fd, err := unix.InotifyInit1(unix.IN_CLOEXEC | unix.IN_NONBLOCK)
	requireOK(t, err)
	defer func() { _ = unix.Close(fd) }()
	_, err = unix.InotifyAddWatch(fd, module, unix.IN_OPEN|unix.IN_CLOSE_NOWRITE)
	requireOK(t, err)
	action()
	const pair = 2 * unix.SizeofInotifyEvent
	var events [32 * pair]byte
	n, err := unix.Read(fd, events[:])
	if err == unix.EAGAIN {
		n = 0
	} else {
		requireOK(t, err)
	}
	if n != want*pair {
		t.Fatalf("auxiliary module opened %d times, want %d", n/pair, want)
	}
}

func TestNextflowGitIdentity(t *testing.T) {
	bin := buildService(t)
	s, inputs, source, want := gitService(t, bin, "module")
	defer s.stop()
	dir := filepath.Dir(source)
	var compiled struct{ Files map[string]string }
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "pack.lock.json")), &compiled))
	if compiled.Files["source/main.nf"] != want.EntrySHA256 {
		t.Fatal("missing measured entry")
	}
	// Isolate the install from the fixture's compile drift check.
	module := filepath.Join(source, "mod.nf")
	s.stop()
	checkGitReads(t, module, 1, func() { compilePack(t, dir, true, "--write") })
	checkGitReads(t, module, 1, s.restart)
	var id string
	checkGitReads(t, module, 1, func() { id = planTrace(t, s, inputs, "git", 200) })
	base := filepath.Join(s.volumes[safefs.Database], "locks", id)
	original := readFixture(t, base, "trace-plan.json")
	var tr runner.TracePlan
	requireOK(t, json.Unmarshal([]byte(original), &tr))
	if tr.Entry != want.EntrySHA256 || tr.Source != want {
		t.Fatal("incorrect code identity")
	}
	t.Logf("admitted commit=%s entry_sha256=%s", want.Commit, tr.Entry)
	var p lifecycle.Plan
	requireOK(t, json.Unmarshal([]byte(readFixture(t, base, "plan.json")), &p))
	if len(p.Bound) == 0 {
		t.Fatal("expected a bound snapshot")
	}
	setPlan := func(plan runner.TracePlan) {
		writeFixture(t, base, "trace-plan.json", plan)
		p.TraceSHA = pack.Digest([]byte(readFixture(t, base, "trace-plan.json")))
		writeFixture(t, base, "plan.json", p)
		writeFixture(t, base, "plan.sha256", pack.Digest([]byte(readFixture(t, base, "plan.json"))))
	}
	path := "runs/" + id
	reject := func() {
		t.Helper()
		s.request("POST", path+"/start", initialTrace(), false, 409)
		st := s.request("GET", path, nil, false, 200)["run"].(record)
		if st["revision"] != float64(3) || st["last_attempt_id"] != nil {
			t.Fatal("attempt reserved for stale code")
		}
		if _, err := os.Stat(filepath.Join(base, "cache.json")); !os.IsNotExist(err) {
			t.Fatal("cache was materialized")
		}
	}
	info, err := os.Stat(module)
	requireOK(t, err)
	saved := readFixture(t, source, "mod.nf")
	writeFixture(t, source, "mod.nf", "x"+saved[1:])
	requireOK(t, os.Chtimes(module, info.ModTime(), info.ModTime()))
	reject()
	writeFixture(t, source, "mod.nf", saved)
	writeFixture(t, source, "main.nf", "// B\n")
	reject()
	writeFixture(t, source, "main.nf", emptyEntry)
	gitFixture(t, source, "commit", "--allow-empty", "-qm", "different commit, same entry")
	other := gitFixture(t, source, "rev-parse", "HEAD")
	if other == want.Commit {
		t.Fatal("unchanged HEAD")
	}
	reject()
	gitFixture(t, source, "switch", "--detach", want.Commit)
	for _, change := range []func(*runner.TracePlan){
		func(v *runner.TracePlan) { v.Source.Commit = other },
		func(v *runner.TracePlan) { v.Source.EntrySHA256 = strings.Repeat("e", 64) },
		func(v *runner.TracePlan) { v.Entry = strings.Repeat("e", 64) },
		func(v *runner.TracePlan) { v.Source = pack.GitSource{} },
	} {
		bad := tr
		change(&bad)
		setPlan(bad)
		reject()
		if readFixture(t, base, "trace-plan.json") == original {
			t.Fatal("evidence repaired in place")
		}
	}
	setPlan(tr)
	if readFixture(t, base, "trace-plan.json") != original {
		t.Fatal("wrong control plan")
	}
	// Reservation, materialization, launch, handoff, drain and verification.
	var st record
	checkGitReads(t, module, 6, func() {
		s.request("POST", path+"/start", initialTrace(), false, 200)
		st = waitTrace(t, s, id, "succeeded")
	})
	checkGitReads(t, module, 0, func() {
		for range 100 {
			run := s.request("GET", path, nil, false, 200)["run"].(record)
			if run["state"] != "succeeded" || run["last_attempt_id"] != st["last_attempt_id"] {
				t.Fatal("status query lost the completed attempt")
			}
		}
	})
	attempt := st["last_attempt_id"].(string)
	execDir := filepath.Join(base, "executions", attempt)
	var tasks runner.TraceReport
	var exit runner.Reconciliation
	requireOK(t, json.Unmarshal([]byte(readFixture(t, execDir, "tasks.json")), &tasks))
	requireOK(t, json.Unmarshal([]byte(readFixture(t, execDir, "exit")), &exit))
	if exit.Source != want || tasks.Source != want || len(tasks.Tasks) != 3 {
		t.Fatal("missing supervisor or task binding")
	}
	gen := filepath.Join(s.volumes[safefs.Bundle], path, "generations", st["current_generation_id"].(string))
	var lock bundle.TraceLock
	raw := readFixture(t, gen, "lock.json")
	requireOK(t, json.Unmarshal([]byte(raw), &lock))
	if lock.Version != 5 || lock.Execution.Source == nil || lock.Execution.Source.Commit != want.Commit || lock.Execution.Source.Entry != want.EntrySHA256 || strings.Contains(raw, source) || strings.Contains(raw, "main.nf") {
		t.Fatal("incorrect public source")
	}
	t.Log("plan, drain, three tasks and published lock agree")
	checkTraceCopy(t, bin, gen, nil)
	for name, change := range map[string]func(*bundle.TraceLock){
		"commit":  func(l *bundle.TraceLock) { l.Execution.Source.Commit = other },
		"entry":   func(l *bundle.TraceLock) { l.Execution.Source.Entry = strings.Repeat("d", 64) },
		"missing": func(l *bundle.TraceLock) { l.Execution.Source = nil },
		"task":    func(l *bundle.TraceLock) { l.Trace.Tasks[0].Source = l.Trace.Tasks[1].Source },
		"downgrade": func(l *bundle.TraceLock) {
			l.Version = 2
			l.Execution.Source = nil
			for i := range l.Trace.Tasks {
				l.Trace.Tasks[i].Source = nil
			}
		},
	} {
		t.Run(name, func(t *testing.T) {
			checkTraceCopy(t, bin, gen, func(dst string) {
				var v bundle.TraceLock
				requireOK(t, json.Unmarshal([]byte(raw), &v))
				change(&v)
				updated, err := json.Marshal(v)
				requireOK(t, err)
				writeFixture(t, dst, "lock.json", strings.ReplaceAll(string(updated), v.Evidence.Receipt, v.Receipt()))
			})
		})
	}
}

func TestNextflowGitTables(t *testing.T) {
	bin := buildService(t)
	for _, mode := range []string{"matrix", "delivery"} {
		t.Run(mode, func(t *testing.T) {
			s, inputs, _, _ := gitService(t, bin, mode)
			defer s.stop()
			id, st := startTrace(t, s, inputs, "git-tables", "", "succeeded")
			gen := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", st["current_generation_id"].(string))
			checkTraceCopy(t, bin, gen, nil)
		})
	}
}

func TestNextflowGitAdmission(t *testing.T) {
	bin := buildService(t)
	s, inputs, source, want := gitService(t, bin, "plain")
	defer s.stop()
	dir := filepath.Dir(source)
	lock := readFixture(t, dir, "pack.lock.json")
	decl := readFixture(t, dir, "workflow.yaml")
	// A stale tree before preflight must not produce a reusable plan.
	writeFixture(t, source, "main.nf", "// B\n")
	id := planTrace(t, s, inputs, "preflight", 409)
	if _, err := os.Stat(filepath.Join(s.volumes[safefs.Database], "locks", id, "trace-plan.json")); !os.IsNotExist(err) {
		t.Fatal("stale trace plan installed")
	}
	s.stop()
	writeFixture(t, source, "main.nf", emptyEntry)
	object := filepath.Join(source, ".git", "objects", want.Commit[:2], want.Commit[2:])
	for _, tc := range []struct{ name, file, change string }{
		{"same-size-entry", filepath.Join(source, "main.nf"), "// B\n"},
		{"missing-object", object, ""},
		{"forged-object", object, "untrusted"},
		{"missing-head", filepath.Join(source, ".git/HEAD"), ""},
		{"missing-entry", filepath.Join(source, "main.nf"), ""},
		{"caller-commit", filepath.Join(dir, "workflow.yaml"), strings.Replace(decl, want.Commit, strings.Repeat("e", 40), 1)},
		{"digest-as-commit", filepath.Join(dir, "workflow.yaml"), strings.Replace(decl, want.Commit, want.EntrySHA256, 1)},
		{"escape", filepath.Join(dir, "workflow.yaml"), strings.Replace(decl, "git_root: source", "git_root: ../source", 1)},
	} {
		t.Run(tc.name, func(t *testing.T) {
			saved := filepath.Join(t.TempDir(), "saved")
			requireOK(t, os.Rename(tc.file, saved))
			if tc.change != "" {
				requireOK(t, os.WriteFile(tc.file, []byte(tc.change), 0600))
			}
			compilePack(t, dir, false, "--write")
			if s.start() == nil {
				t.Fatal("started with invalid Git source")
			}
			if readFixture(t, dir, "pack.lock.json") != lock {
				t.Fatal("changed approved lock")
			}
			requireOK(t, os.Rename(saved, tc.file))
		})
	}
	t.Run("same-entry-other-commit", func(t *testing.T) {
		gitFixture(t, source, "commit", "--allow-empty", "-qm", "second")
		other := gitFixture(t, source, "rev-parse", "HEAD")
		compilePack(t, dir, false, "--write")
		if s.start() == nil {
			t.Fatal("started with a different checked out commit")
		}
		writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, want.Commit, other, 1))
		compilePack(t, dir, true, "--write")
		if readFixture(t, dir, "pack.lock.json") == lock || s.start() == nil {
			t.Fatal("self-issued lock bypassed independent approval")
		}
		writeFixture(t, dir, "workflow.yaml", decl)
		gitFixture(t, source, "switch", "--detach", want.Commit)
		compilePack(t, dir, true, "--write")
	})
	t.Run("aliased-site", func(t *testing.T) {
		var cfg deployment
		requireOK(t, loadConfig(s.cfg, &cfg))
		var site runner.Site
		requireOK(t, loadConfig(cfg.SiteProfile, &site))
		alias := filepath.Join(t.TempDir(), "main.nf")
		requireOK(t, os.Symlink(site.Entry, alias))
		orig := site.Entry
		site.Entry = alias
		writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), site)
		if s.start() == nil {
			t.Fatal("site alias crossed source boundary")
		}
		site.Entry = orig
		writeFixture(t, filepath.Dir(cfg.SiteProfile), filepath.Base(cfg.SiteProfile), site)
	})
	s.restart()
}

func TestNextflowGitResume(t *testing.T) {
	bin := buildService(t)
	s, inputs, source, want := gitService(t, bin, "plain")
	defer s.stop()
	id, st := startTrace(t, s, inputs, "resume-git", "interrupt", "retryable")
	path := "runs/" + id
	parent := st["last_attempt_id"].(string)
	req := record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": st["revision"], "operation_key": "resume", "parent_attempt_id": parent, "cache_envelope_sha256": st["cache_envelope_sha256"]}
	base := filepath.Join(s.volumes[safefs.Database], "locks", id)
	dir := filepath.Join(base, "executions", parent)
	original := readFixture(t, dir, "tasks.json")
	cache := readFixture(t, base, "cache.json")
	drain := readFixture(t, dir, "exit")
	var cfg deployment
	requireOK(t, loadConfig(s.cfg, &cfg))
	local := runner.Local{Source: want}
	requireOK(t, loadConfig(cfg.SiteProfile, &local.Site))
	var err error
	local.DB, err = safefs.Open(safefs.Database, s.volumes[safefs.Database], safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	defer func() { _ = local.DB.Close() }()
	local.Work, err = safefs.Open(safefs.Work, s.volumes[safefs.Work], safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	defer func() { _ = local.Work.Close() }()
	var prior runner.TraceReport
	requireOK(t, json.Unmarshal([]byte(original), &prior))
	planDigest := pack.Digest([]byte(readFixture(t, base, "trace-plan.json")))
	requireOK(t, local.CheckLaunch(id, planDigest))
	requireOK(t, local.CheckResume(prior.Intent, prior.Session))
	reject := func() {
		t.Helper()
		before := readFixture(t, dir, "tasks.json")
		if local.CheckResume(prior.Intent, prior.Session) == nil || before == original && local.CheckLaunch(id, planDigest) == nil {
			t.Fatal("runner accepted stale code or task evidence")
		}
		s.request("POST", path+"/start", req, false, 409)
		now := s.request("GET", path, nil, false, 200)["run"].(record)
		if now["revision"] != st["revision"] || now["last_attempt_id"] != parent || now["state"] != "retryable" ||
			readFixture(t, base, "cache.json") != cache || readFixture(t, dir, "tasks.json") != before || readFixture(t, dir, "exit") != drain {
			t.Fatal("rejected resume consumed or rewrote evidence")
		}
	}
	writeFixture(t, source, "main.nf", "// B\n")
	reject()
	writeFixture(t, source, "main.nf", emptyEntry)
	gitFixture(t, source, "commit", "--allow-empty", "-qm", "different")
	other := gitFixture(t, source, "rev-parse", "HEAD")
	reject()
	gitFixture(t, source, "switch", "--detach", want.Commit)
	// Borrow a genuine report from the other commit with identical entry bytes.
	foreign, second, _, otherSource := gitService(t, bin, "second")
	otherID, completed := startTrace(t, foreign, second, "other-source", "", "succeeded")
	foreign.stop()
	var donor runner.TraceReport
	requireOK(t, json.Unmarshal([]byte(readFixture(t, foreign.volumes[safefs.Database], "locks/"+otherID+"/executions/"+completed["last_attempt_id"].(string)+"/tasks.json")), &donor))
	if donor.Source != otherSource || donor.Source.Commit != other || donor.Source.EntrySHA256 != want.EntrySHA256 {
		t.Fatal("missing second source control")
	}
	for _, replacement := range []pack.GitSource{
		donor.Source,
		{Commit: want.Commit, EntrySHA256: strings.Repeat("f", 64), Path: want.Path},
		{},
	} {
		var v runner.TraceReport
		requireOK(t, json.Unmarshal([]byte(original), &v))
		v.Source = replacement
		resealTasks(t, dir, v)
		reject()
		unavailableTasks(t, s, id)
	}
	writeFixture(t, dir, "tasks.json", original)
	s.restart()
	requireOK(t, os.Remove(filepath.Join(s.volumes[safefs.Work], path, "cache/launch/interrupt")))
	s.request("POST", path+"/start", req, false, 200)
	final := waitTrace(t, s, id, "succeeded")
	gen := filepath.Join(s.volumes[safefs.Bundle], path, "generations", final["current_generation_id"].(string))
	var l bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, gen, "lock.json")), &l))
	if len(l.Execution.Cache.Keys) != 2 || l.Execution.Cache.Parent != parent || l.Execution.Cache.Envelope != st["cache_envelope_sha256"] || readFixture(t, dir, "tasks.json") != original {
		t.Fatal("parent or cache drift")
	}
	previous := l.ReuseKey(l.Trace.Tasks[0], nil)
	l.Execution.Source.Commit = other
	if l.ReuseKey(l.Trace.Tasks[0], nil) == previous {
		t.Fatal("reuse key ignored changed commit")
	}
	g := final["current_generation_id"].(string)
	hand := s.request("GET", path+"/generations/"+g+"/handoff", nil, false, 200)
	pin := []string{"--manifest-sha256", hand["manifest_sha256"].(string)}
	s.stop()
	if verified := offlineDelivery(t, bin, gen, "verify", true, pin...); verified["generation_id"] != g {
		t.Fatal("unexpected generation after offline resume")
	}
	foreignPath := "runs/" + otherID + "/generations/" + completed["current_generation_id"].(string)
	otherGen := filepath.Join(foreign.volumes[safefs.Bundle], foreignPath)
	for _, verb := range []string{"verify", "inspect"} {
		legacy := offlineDelivery(t, bin, otherGen, verb, true)
		if legacy["generation_id"] != completed["current_generation_id"] || legacy["manifest_sha256"] != nil || legacy["run_id"] != nil || legacy["attempt_id"] != nil {
			t.Fatal("unpinned verification claimed a receipt")
		}
	}
	rejected := offlineDelivery(t, bin, otherGen, "verify", false, pin...)
	if !pack.EqualJSON(rejected["issues"], []any{"digest mismatch manifest.json"}) {
		t.Fatal("expected a valid but unrelated generation to fail the receipt check", rejected)
	}
	offlineDelivery(t, bin, gen, "verify", false, "--manifest-sha256", "")
	incomplete := t.TempDir()
	requireOK(t, os.CopyFS(incomplete, os.DirFS(gen)))
	requireOK(t, os.Remove(filepath.Join(incomplete, "lock.json")))
	for _, verb := range []string{"verify", "inspect"} {
		result := offlineDelivery(t, bin, incomplete, verb, false, pin...)
		if result["manifest_sha256"] != nil || result["run_id"] != nil || result["attempt_id"] != nil || result["bundle"] != nil {
			t.Fatal("missing file produced a receipt or inspection")
		}
	}
	var otherLock bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, foreign.volumes[safefs.Bundle], foreignPath+"/lock.json")), &otherLock))
	checkTraceCopy(t, bin, gen, func(dst string) {
		var v bundle.TraceLock
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dst, "lock.json")), &v))
		v.Trace.Tasks[0].Source = otherLock.Trace.Tasks[0].Source
		data, err := json.Marshal(v)
		requireOK(t, err)
		writeFixture(t, dst, "lock.json", strings.ReplaceAll(string(data), v.Evidence.Receipt, v.Receipt()))
	})
	t.Log("five stale requests rejected, unchanged parent reused twice after restoration")
}

// Rebind the existing synthetic recording to an inert SHA-256 Git checkout.
// The commit and entry have identical textual lengths and different meanings.
func TestNextflowGitRecording(t *testing.T) {
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir)))
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	fs := filepath.Join(dir, "fixtures")
	fr, err := openReference(fs)
	requireOK(t, err)
	defer func() { _ = fr.Close() }()
	source := filepath.Join(dir, "source")
	requireOK(t, os.MkdirAll(filepath.Join(source, "lib"), 0700))
	writeFixture(t, source, "main.nf", emptyEntry)
	writeFixture(t, source, "lib/file", "a")
	writeFixture(t, source, "lib.ext", "b")
	requireOK(t, os.Chmod(filepath.Join(source, "lib/file"), 0700))
	gitFixture(t, source, "init", "-q", "--object-format=sha256", "-b", "fixture")
	gitFixture(t, source, "add", ".")
	gitFixture(t, source, "commit", "-qm", "synthetic")
	commit, sha := gitFixture(t, source, "rev-parse", "HEAD"), pack.Digest([]byte(emptyEntry))
	if len(commit) != len(sha) || commit == sha {
		t.Fatal("need distinct full SHA-256 identities")
	}
	original, err := pack.Compile(root)
	requireOK(t, err)
	decl := strings.Replace(readFixture(t, dir, "workflow.yaml"), "revision: "+original.Revision(), "git_root: source\n  revision: "+commit, 1)
	writeFixture(t, dir, "workflow.yaml", decl)
	a := lockInputPack(t, dir)
	if a.EntrySHA256() != sha || a.Revision() != commit || a.GitSource().Check(filepath.Join(source, "main.nf")) != nil {
		t.Fatal("Git tree or entry not verified")
	}
	writeFixture(t, source, "lib/file", "x")
	compilePack(t, dir, false, "--write")
	writeFixture(t, source, "lib/file", "a")
	writeFixture(t, source, "extra", "unexpected")
	compilePack(t, dir, false, "--write")
	requireOK(t, os.Remove(filepath.Join(source, "extra")))
	requireOK(t, os.Symlink("main.nf", filepath.Join(source, "alias")))
	compilePack(t, dir, false, "--write")
	requireOK(t, os.Remove(filepath.Join(source, "alias")))
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(fr, "conformance.json", &cases))
	c := cases[0]
	confirmed, err := a.AdmitFixture(fr, c.Reference, c.References, c.Inputs, c.EngineParams)
	requireOK(t, err)
	files, _, err := a.RenderPlan(c.PlanFiles, confirmed.Inputs, confirmed.Slots, c.EngineParams)
	requireOK(t, err)
	inputs, err := confirmed.RecordingDigest(a, c.ID, files, nil)
	requireOK(t, err)
	var pub, receipt record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, fs, "publication.json")), &pub))
	pin := pub["engine"].(record)["nextflow"].(record)
	name := "recording/" + pin["attempt_id"].(string) + "/receipt.json"
	requireOK(t, json.Unmarshal([]byte(readFixture(t, fs, name)), &receipt))
	receipt["inputs_sha256"] = inputs
	for _, tc := range []struct {
		name    string
		version int
		code    any
		ok      bool
	}{
		{"correct", 2, record{"commit": commit, "entry_sha256": sha}, true},
		{"inverted", 2, record{"commit": sha, "entry_sha256": commit}, false},
		{"missing-commit", 2, record{"entry_sha256": sha}, false},
		{"missing-digest", 2, record{"commit": commit}, false},
		{"dropped", 2, nil, false},
		{"downgrade", 1, nil, false},
		{"old-with-source", 1, record{"commit": commit, "entry_sha256": sha}, false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			receipt["schema_version"] = tc.version
			delete(receipt, "source")
			if tc.code != nil {
				receipt["source"] = tc.code
			}
			writeFixture(t, fs, name, receipt)
			pin["receipt_sha256"] = pack.Digest([]byte(readFixture(t, fs, name)))
			writeFixture(t, fs, "publication.json", pub)
			report, err := conformance(root, fr, a, "local-fixture", false)
			if (err == nil) != tc.ok || report.OK != tc.ok || len(report.Cases) != 6 || !tc.ok && (report.Cases[5].Status != "unverified" || !strings.Contains(strings.Join(report.Cases[1].Issues, ","), "recorded Nextflow receipt differs")) {
				t.Fatal(report, err)
			}
		})
	}
}
