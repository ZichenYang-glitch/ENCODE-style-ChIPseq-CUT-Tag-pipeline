//go:build faultinject

package fault_test

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func reindex(t *testing.T) {
	f := newFixture(t)
	// The CLI takes exclusive ownership on each invocation. Drop the test
	// observer's idle connections before each offline handoff as well.
	f.sql.SetMaxIdleConns(0)
	f.planned(t)
	p := f.frozen(t, "g1")
	ctx := t.Context()
	must(t, f.svc.Publish(ctx, f.disk, p))
	bin := buildCLI(t)
	paths := map[safefs.Role]string{}
	for role := range f.volumes {
		paths[role] = filepath.Join(f.root, string(role))
	}
	cfg := filepath.Join(f.root, "deployment.json")
	must(t, os.WriteFile(cfg, encoded(t, object{"Volumes": paths, "TemporaryCI": true}), 0600))
	cli := func(id string, success bool) {
		t.Helper()
		out, err := exec.CommandContext(ctx, bin, "admin", "reindex", "--config", cfg, "--run", id, "--generation", "g1", "--json").CombinedOutput()
		if (err == nil) != success {
			t.Fatalf("reindex %s: %v %s", id, err, out)
		}
	}
	control := func() []byte {
		t.Helper()
		var rows []string
		for _, query := range []string{
			"SELECT owner_id || acl_json || revision || owner_epoch || state FROM runs",
			"SELECT attempt_id || owner_epoch || state FROM run_attempts",
			"SELECT group_concat(event_key,',') FROM (SELECT event_key FROM security_audit_events ORDER BY seq)",
			"SELECT group_concat(user_id||role,',') FROM users",
			"SELECT group_concat(session_id,',') FROM auth_sessions",
		} {
			var s string
			must(t, f.sql.QueryRowContext(ctx, query).Scan(&s))
			rows = append(rows, s)
		}
		return encoded(t, rows)
	}
	for _, pruned := range []bool{false, true} {
		if pruned {
			f.openDB(t)
			must(t, f.collect(ctx, &f.user, run.Cleanup{Run: p.Run, Revision: f.state(t).Revision, Manual: true, Mode: "artifacts", Roles: []string{"counts"}, Generation: p.ID, Digest: p.Digest, Operation: "manual"}))
		}
		before := control()
		must(t, f.db.Close())
		f.db = nil
		f.exec(t, "DELETE FROM run_qc_metrics WHERE run_id=? AND generation=?", p.Run, p.ID)
		f.exec(t, "DELETE FROM run_artifacts WHERE run_id=? AND generation=?", p.Run, p.ID)
		cli("unregistered", false)
		if f.count(t, "SELECT count(*) FROM run_artifacts") != 0 {
			t.Fatal("unexpected reconstructed identity")
		}
		for range 2 {
			cli(p.Run, true)
			if f.count(t, "SELECT count(*) FROM run_qc_metrics q JOIN run_artifacts a ON a.generation=q.generation AND a.run_id=q.run_id AND a.artifact_id=q.source_artifact_id WHERE q.unit='count' AND ((a.role='counts' AND q.value_text='1.001') OR (a.role='summary' AND q.value_text='2.001'))") != 2 {
				var observed string
				must(t, f.sql.QueryRowContext(ctx, "SELECT coalesce(group_concat(a.role || '=' || q.value_text || ' ' || q.unit), '') FROM run_artifacts a LEFT JOIN run_qc_metrics q ON a.artifact_id=q.source_artifact_id").Scan(&observed))
				t.Fatalf("rebuilt projections differ, observed %q (%d artifacts)", observed, f.count(t, "SELECT count(*) FROM run_artifacts"))
			}
			gone := f.count(t, "SELECT count(*) FROM run_artifacts WHERE availability='pruned' AND artifact_id='counts' AND pruned_at IS NOT NULL")
			if (gone == 1) != pruned || !bytes.Equal(before, control()) {
				t.Fatal("reindex changed control identity or tombstones")
			}
		}
	}
	summary := filepath.Join(paths[safefs.Bundle], "runs", p.Run, "generations", p.ID, "data", "summary.tsv")
	// This missing member has no matching prune event.
	must(t, os.Rename(summary, filepath.Join(f.root, "saved-summary")))
	cli(p.Run, false)
	if f.count(t, "SELECT count(*) FROM run_artifacts") != 2 || f.count(t, "SELECT count(*) FROM run_qc_metrics") != 2 {
		t.Fatal("failed verification partially changed indexes")
	}
}
