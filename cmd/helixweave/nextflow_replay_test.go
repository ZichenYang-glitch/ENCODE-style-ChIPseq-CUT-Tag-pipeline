package main

import (
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Recompute both local seals without changing the consumed snapshot or the
// dictionary. Every rejection must leave the same initial request usable.
func TestNextflowReplayTaskRules(t *testing.T) {
	t.Setenv("HELIXWEAVE_TEST_NEXTFLOW", "")
	bin := buildService(t)
	s, inputs := traceService(t, bin)
	defer s.stop()
	id := planTrace(t, s, inputs, "rules", 200)
	path := "runs/" + id + "/"
	dir := filepath.Join(s.volumes[safefs.Database], "locks", id)
	raw := readFixture(t, dir, "trace-plan.json")
	var p lifecycle.Plan
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "plan.json")), &p))
	seal := func(data string) {
		writeFixture(t, dir, "trace-plan.json", data)
		p.TraceSHA = pack.Digest([]byte(data))
		writeFixture(t, dir, "plan.json", p)
		writeFixture(t, dir, "plan.sha256", pack.Digest([]byte(readFixture(t, dir, "plan.json"))))
	}
	for _, field := range []string{"owner", "role", "kind", "tag", "pattern", "cardinality", "process", "missing"} {
		var plan runner.TracePlan
		requireOK(t, json.Unmarshal([]byte(raw), &plan))
		n := slices.IndexFunc(plan.Rules, func(r runner.TraceRule) bool { return r.Process == "COUNT" && r.Tag == "s000001" && r.Owner == "A" })
		if n < 0 {
			t.Fatal("missing sample rule")
		}
		r := &plan.Rules[n]
		switch field {
		case "owner":
			r.Owner = "B"
		case "role":
			r.Role = "other"
		case "kind":
			r.Kind = "run"
		case "tag":
			r.Tag = "s000002"
		case "pattern":
			r.Pattern = "s000002.txt"
		case "cardinality":
			r.Cardinality = "optional"
		case "process":
			r.Process = "INACTIVE"
		case "missing":
			plan.Rules = slices.Delete(plan.Rules, n, n+1)
		}
		changed, e := json.Marshal(plan)
		requireOK(t, e)
		seal(string(changed))
		s.request("POST", path+"start", initialTrace(), false, 409)
		got := s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
		if got["revision"] != float64(3) || got["last_attempt_id"] != nil || got["current_generation_id"] != nil {
			t.Fatalf("reservation after %s drift: %v", field, got)
		}
	}
	seal(raw)
	s.request("POST", path+"start", initialTrace(), false, 200)
	st := waitTrace(t, s, id, "succeeded")
	for range 2 {
		got := s.request("GET", path+"task-evidence", nil, false, 200)
		var owners []string
		for _, v := range got["items"].([]any) {
			row := v.(record)
			if row["process"] == "COUNT" {
				owners = append(owners, row["sample_id"].(string))
			}
		}
		slices.Sort(owners)
		if !slices.Equal(owners, []string{"A", "B"}) {
			t.Fatal(owners)
		}
		s.restart()
	}
	dir = filepath.Join(s.volumes[safefs.Bundle], path, "generations", st["current_generation_id"].(string))
	var catalog struct {
		Artifacts []bundle.Artifact `json:"artifacts"`
	}
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "artifacts.json")), &catalog))
	var names []string
	for _, a := range catalog.Artifacts {
		if a.Role == "item" {
			names = append(names, a.ID+"/"+a.Scope.ID)
		}
	}
	slices.Sort(names)
	if !slices.Equal(names, []string{"item.s000001/A", "item.s000002/B"}) {
		t.Fatal(names)
	}
	checkTraceCopy(t, bin, dir, nil)
}

func TestNextflowPublishedOutputs(t *testing.T) {
	bin := buildService(t)
	for _, variant := range []string{"private", "private-glob", "staged", "undeclared", "multi"} {
		t.Run(variant, func(t *testing.T) {
			s, inputs := traceVariant(t, bin, variant)
			defer s.stop()
			var id string
			var st record
			switch variant {
			case "private", "private-glob":
				id = planTrace(t, s, inputs, variant, 409)
				st = s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
				if st["last_attempt_id"] != nil {
					t.Fatal(st)
				}
			case "multi":
				id, st = startTrace(t, s, inputs, variant, "", "succeeded")
				src := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", st["current_generation_id"].(string))
				checkTraceCopy(t, bin, src, nil)
				if readFixture(t, src, "results/other.txt") != readFixture(t, src, "results/s000001.txt") {
					t.Fatal("independent bytes differ")
				}
				var l bundle.TraceLock
				requireOK(t, json.Unmarshal([]byte(readFixture(t, src, "lock.json")), &l))
				for _, task := range l.Trace.Tasks {
					if task.Process == "JOIN" && slices.Equal(task.Sources, []string{"counts", "extra"}) {
						return
					}
				}
				t.Fatal("missing legitimate multi-role output")
			default:
				id, st = startTrace(t, s, inputs, variant, "", "verification_failed")
				// Distinguish missing data from a real, non-output work file.
				name := "other.txt"
				if variant == "staged" {
					name = "in/s000001.txt"
				}
				files, e := filepath.Glob(filepath.Join(s.volumes[safefs.Work], "runs", id, "cache/work/*/*", name))
				requireOK(t, e)
				if len(files) != 1 || readFixture(t, filepath.Dir(files[0]), filepath.Base(files[0])) != "8\n" {
					t.Fatal("negative control absent")
				}
			}
			if st["current_generation_id"] != nil {
				t.Fatal("unexpected publication")
			}
			s.stop()
			db, e := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, e)
			defer func() { _ = db.Close() }()
			ctrl := controlSQL{db, t}
			if ctrl.count("SELECT count(*) FROM run_generations") != 0 || !strings.HasPrefix(variant, "private") && ctrl.count("SELECT count(*) FROM run_attempts WHERE failure_phase='trace'") != 1 {
				t.Fatal("wrong rejection phase")
			}
		})
	}
}

func TestNextflowSessionRecovery(t *testing.T) {
	bin := buildService(t)
	s, inputs := traceService(t, bin)
	defer s.stop()
	other, cold := startTrace(t, s, inputs, "independent", "", "succeeded")
	id, st := startTrace(t, s, inputs, "multi-retry", "interrupt", "retryable")
	if other == id || cold["last_attempt_id"] == st["last_attempt_id"] {
		t.Fatal("missing independent Run")
	}
	path := "runs/" + id + "/"
	w := filepath.Join(s.volumes[safefs.Work], path)
	session := strings.Split(readFixture(t, w, "cache/nfmeta/history"), "\t")[5]
	if len(session) != 36 {
		t.Fatal("missing private session")
	}
	db := filepath.Join(w, "cache/nfmeta/cache", session, "db")
	initial := st["last_attempt_id"].(string)
	ids := []string{initial}
	checkOrigins := func() {
		t.Helper()
		hits := 0
		for _, v := range s.request("GET", path+"task-evidence", nil, false, 200)["items"].([]any) {
			row := v.(record)
			if row["execution"] == "CACHED" && row["process"] == "COUNT" && row["produced_by_attempt_id"] == initial {
				hits++
			}
		}
		if hits != 2 {
			t.Fatal("lost prior producers")
		}
	}
	for n, want := range []string{"retryable", "succeeded"} {
		requireOK(t, os.Rename(db, db+".saved"))
		requireOK(t, os.Mkdir(db, 0700))
		s.restart()
		req := record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": st["revision"], "operation_key": fmt.Sprintf("retry-%d", n), "parent_attempt_id": st["last_attempt_id"], "cache_envelope_sha256": st["cache_envelope_sha256"]}
		reject := func() {
			t.Helper()
			s.request("POST", path+"start", req, false, 409)
			now := s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
			if now["revision"] != st["revision"] || now["last_attempt_id"] != st["last_attempt_id"] || now["current_generation_id"] != nil ||
				now["state"] != "retryable" || now["resume_eligible"] != true {
				t.Fatal("stale evidence consumed revision or disabled retry")
			}
		}
		reject()
		requireOK(t, os.Remove(db))
		requireOK(t, os.Rename(db+".saved", db))
		// Reseal only the parent report. First point to an actual producer
		// from a different Run, then to an intermediate cache hit.
		s.stop()
		dir := filepath.Join(s.volumes[safefs.Database], "locks", id, "executions", ids[n])
		original := readFixture(t, dir, "tasks.json")
		var report runner.TraceReport
		requireOK(t, json.Unmarshal([]byte(original), &report))
		k := slices.IndexFunc(report.Tasks, func(task runner.TaskEvidence) bool {
			return task.Process == "COUNT" && task.Tag == "s000001"
		})
		if k < 0 || report.Tasks[k].Origin != initial || report.Tasks[k].Status != []string{"COMPLETED", "CACHED"}[n] {
			t.Fatal("unexpected parent evidence")
		}
		report.Tasks[k].Origin = []string{cold["last_attempt_id"].(string), ids[n]}[n]
		report.Seal = ""
		data, err := json.Marshal(report)
		requireOK(t, err)
		report.Seal = pack.Digest(data)
		writeFixture(t, dir, "tasks.json", report)
		s.restart()
		reject()
		bad := s.request("GET", path+"task-evidence", nil, false, 200)
		if bad["complete"] != false || len(bad["items"].([]any)) != 0 || !strings.Contains(fmt.Sprint(bad["issues"]), "TRACE_UNAVAILABLE") {
			t.Fatal("inconsistent producer visible")
		}
		s.stop()
		writeFixture(t, dir, "tasks.json", original)
		s.restart()
		if n == 1 {
			requireOK(t, os.Remove(filepath.Join(w, "cache/launch/interrupt")))
		}
		s.request("POST", path+"start", req, false, 200)
		st = waitTrace(t, s, id, want)
		ids = append(ids, st["last_attempt_id"].(string))
		checkOrigins()
	}
	s.restart()
	checkOrigins()
	for _, a := range ids {
		if !strings.Contains(readFixture(t, w, "attempts/"+a+"/engine.log"), session) {
			t.Fatal("private log missing session")
		}
		for _, stream := range []string{"engine.log", "stdout", "stderr"} {
			route := path + "logs?attempt_id=" + a + "&stream_name=" + stream
			check := func(query string) record {
				page := s.request("GET", route+query, nil, false, 200)
				if strings.Contains(fmt.Sprint(page["text"], page["chunks"]), session) {
					t.Fatal("session exposed", stream)
				}
				return page
			}
			check("&tail=1000")
			for page := check(""); page["complete"] != true; {
				page = check("&cursor=" + page["next_cursor"].(string))
			}
		}
	}
	src := filepath.Join(s.volumes[safefs.Bundle], path, "generations", st["current_generation_id"].(string))
	var lock bundle.TraceLock
	requireOK(t, json.Unmarshal([]byte(readFixture(t, src, "lock.json")), &lock))
	hits := 0
	for _, task := range lock.Trace.Tasks {
		if task.Process == "COUNT" && task.Status == "CACHED" && task.Origin == initial {
			hits++
		}
	}
	if hits != 2 || lock.Execution.Cache.Parent != ids[1] {
		t.Fatal("incorrect published producers")
	}
	if lock.Execution.Session != pack.Digest([]byte(session)) || readFixture(t, src, "results/counts.tsv") != "fragments\n17\n" {
		t.Fatal("session or result drift")
	}
	checkTraceCopy(t, bin, src, nil)
}
