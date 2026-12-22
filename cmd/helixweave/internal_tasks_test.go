package main

import (
	"encoding/json"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestNextflowInternalTasks(t *testing.T) {
	bin := buildService(t)
	s, inputs := traceVariant(t, bin, "upstream")
	defer s.stop()
	check := func(id string, st record, parent string, n int) {
		t.Helper()
		path := "runs/" + id
		dir := filepath.Join(s.volumes[safefs.Bundle], path, "generations", st["current_generation_id"].(string))
		var lock bundle.TraceLock
		raw := readFixture(t, dir, "lock.json")
		requireOK(t, json.Unmarshal([]byte(raw), &lock))
		if lock.Version != 7 || len(lock.Trace.Images) != 4 || len(lock.Trace.Tasks) != n+3 || strings.Contains(raw, "private/seed.txt") {
			t.Fatal("internal task labels leaked or the admitted image set changed")
		}
		if readFixture(t, dir, "results/counts.tsv") != "fragments\n17\n" ||
			readFixture(t, dir, "results/s000001.txt") != "8\n" || readFixture(t, dir, "results/s000002.txt") != "9\n" {
			t.Fatal("wrong delivery")
		}
		origin, status := lock.Attempt, "COMPLETED"
		if parent != "" {
			origin, status = parent, "CACHED"
		}
		for _, row := range lock.Trace.Tasks {
			if row.Process == "WORK" {
				if row.Tag != "-" || row.Sources == nil || len(row.Sources) != 0 || row.Status != status || row.Origin != origin {
					t.Fatal("incorrect internal task", row)
				}
				n--
			}
		}
		if n != 0 {
			t.Fatal("missing internal tasks")
		}
		checkTraceCopy(t, bin, dir, nil)
		checkRecoveryHandoff(t, dir, false)
		s.restart()
		history := s.request("GET", path+"/task-evidence", nil, false, 200)
		items := history["items"].([]any)
		if history["complete"] != true || len(items) != len(lock.Trace.Tasks) {
			t.Fatal("incomplete after restart", history)
		}
		for _, item := range items {
			row := item.(record)
			if row["process"] == "WORK" && (row["sample_id"] != nil || row["sample_attribution"] != "UNASSIGNED" || row["produced_by_attempt_id"] != origin) {
				t.Fatal("wrong internal attribution", row)
			}
		}
	}
	cold, st := startTrace(t, s, inputs, "cold", "", "succeeded")
	initial := 2
	if os.Getenv("HELIXWEAVE_TEST_NEXTFLOW") == "" {
		initial++ // The simulator also records an optional untagged task.
	}
	check(cold, st, "", initial)
	id, first := startTrace(t, s, inputs, "interrupted", "interrupt", "retryable")
	path := "runs/" + id
	parent := first["last_attempt_id"].(string)
	requireOK(t, os.Remove(filepath.Join(s.volumes[safefs.Work], path, "cache/launch/interrupt")))
	s.restart()
	s.request("POST", path+"/start", record{"schema_version": "run-start-v1", "mode": "resume", "expected_run_revision": first["revision"], "operation_key": "resume", "parent_attempt_id": parent, "cache_envelope_sha256": first["cache_envelope_sha256"]}, false, 200)
	check(id, waitTrace(t, s, id, "succeeded"), parent, 2)

	// A private row disappearing after publication must not turn into a
	// harmless upstream omission when the query is filtered or paginated.
	s.stop()
	ex := filepath.Join(s.volumes[safefs.Database], "locks", cold, "executions", st["last_attempt_id"].(string))
	var report runner.TraceReport
	requireOK(t, json.Unmarshal([]byte(readFixture(t, ex, "tasks.json")), &report))
	for i, row := range report.Tasks {
		if row.Process == "WORK" {
			report.Tasks = slices.Delete(report.Tasks, i, i+1)
			break
		}
	}
	resealTasks(t, ex, report)
	s.restart()
	unavailableTasks(t, s, cold)
}

func TestNextflowInternalBoundary(t *testing.T) {
	t.Setenv("HELIXWEAVE_TEST_NEXTFLOW", "")
	bin := buildService(t)
	for _, fault := range []string{"outside", "duplicate", "extra", "branch", "missing", "owner", "reused"} {
		t.Run(fault, func(t *testing.T) {
			s, inputs := traceVariant(t, bin, "upstream")
			defer s.stop()
			id, st := startTrace(t, s, inputs, fault, fault, "verification_failed")
			if st["current_generation_id"] != nil || st["resume_eligible"] == true {
				t.Fatal(st)
			}
			unavailableTasks(t, s, id)
		})
	}
}
