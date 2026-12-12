//go:build faultinject

package fault_test

import (
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func (f *fixture) reopenWorker(t *testing.T) {
	t.Helper()
	must(t, f.db.Close())
	f.db = nil
	f.openDB(t)
	f.handler(t, nil)
}

// Exit only the child, after safefs wrote one byte to its exclusive temporary
// file. Neither its deferred unlink nor the destination rename can run.
func TestC3InterruptedFreeze(t *testing.T) {
	if work := os.Getenv("HW_FREEZE_TEST_ROOT"); work != "" {
		w, err := safefs.Open(safefs.Work, work, safefs.Options{TemporaryCI: true})
		must(t, err)
		name := os.Getenv("HW_FREEZE_TEST_DST")
		must(t, w.EnsureDir(filepath.Dir(name)))
		stop := &breakReader{src: strings.NewReader(""), hit: func(string) { os.Exit(71) }}
		must(t, w.Write(name, io.MultiReader(strings.NewReader("f"), stop), false))
		t.Fatal("missed freeze write")
	}
	f := newFixture(t)
	f.changePack(t, map[string][][2]string{
		"workflow.yaml": {
			{"driver: custom", "driver: custom\n  output_mode: files"},
			{"qualification_tier: qualified", "qualification_tier: standard"},
		},
		"upstream/count.py": {{"print(\"fragments\")", `from pathlib import Path
Path("results").mkdir()
sys.stdout = open("results/counts.tsv","w")
print("fragments")`}},
	})
	f.handler(t, nil)
	f.planned(t)
	id, ctx := f.start.Run, t.Context()
	i, err := f.worker.Start(ctx, f.user, id, "start", "", "", f.start.Revision)
	must(t, err)
	for until := time.Now().Add(20 * time.Second); f.state(t).Phase != "verifying"; {
		if time.Now().After(until) {
			t.Fatal(f.state(t))
		}
		must(t, f.worker.Step(ctx, id))
		time.Sleep(15 * time.Millisecond)
	}
	work := filepath.Join(f.root, string(safefs.Work))
	dst := "runs/" + id + "/frozen/" + i.Attempt + "/g-" + i.Attempt + "/results/counts.tsv"
	must(t, f.db.Close())
	f.db = nil
	cmd := exec.CommandContext(ctx, os.Args[0], "-test.run=^TestC3InterruptedFreeze$")
	cmd.Env = append(os.Environ(), "HW_FREEZE_TEST_ROOT="+work, "HW_FREEZE_TEST_DST="+dst)
	if b, e := cmd.CombinedOutput(); e == nil || cmd.ProcessState == nil || cmd.ProcessState.ExitCode() != 71 {
		t.Fatal(e, string(b))
	}
	dir := filepath.Join(work, filepath.Dir(dst))
	files, err := os.ReadDir(dir)
	must(t, err)
	if len(files) != 1 || files[0].Name() == "counts.tsv" {
		t.Fatal(files)
	}
	remnant := filepath.Join(dir, files[0].Name())
	f.openDB(t)
	f.handler(t, nil)
	lock, err := f.disk.Control.Lock("locks/"+id+"/work.lock", false, true)
	must(t, err)
	before := f.state(t)
	err = f.worker.Poll(ctx)
	must(t, lock.Close())
	if err == nil || f.state(t).Revision != before.Revision {
		t.Fatal("freeze must defer to an existing work owner", err)
	}
	if err = f.worker.Poll(ctx); err == nil {
		t.Fatal("unlisted member accepted")
	}
	st := f.state(t)
	if st.Phase != "verification_failed" || st.Attempt.Failure != "freeze" || st.Active != i.Attempt {
		t.Fatal(st)
	}
	f.reopenWorker(t)
	for range 3 {
		must(t, f.worker.Poll(ctx))
	}
	if f.state(t).Revision != st.Revision || f.pointer(t) != "" ||
		f.count(t, "SELECT count(*) FROM run_generations") != 0 ||
		f.count(t, "SELECT count(*) FROM security_audit_events WHERE detail_code='freeze_quarantined'") != 1 {
		t.Fatal("repeated or published a quarantined freeze")
	}
	b, err := os.ReadFile(remnant)
	must(t, err)
	if string(b) != "f" {
		t.Fatal("abandoned evidence changed")
	}
	// Simulate an operator preserving the identified remnant separately.
	// Only an explicit re-verification can now admit the same Attempt.
	must(t, os.Rename(remnant, filepath.Join(work, "preserved")))
	must(t, f.svc.Verification(ctx, i, st.Revision, "retry"))
	must(t, f.worker.Poll(ctx))
	if f.state(t).Phase != "succeeded" || f.pointer(t) != "g-"+i.Attempt || f.count(t, "SELECT count(*) FROM run_attempts") != 1 {
		t.Fatal(f.state(t))
	}
	must(t, verifyAt(f.disk.Results, "runs/"+id+"/generations/g-"+i.Attempt))
}

func TestC3CompleteFreezeReopen(t *testing.T) {
	f := newFixture(t)
	f.planned(t)
	p := f.originals(t, 2, 16<<20+1)
	f.reopenWorker(t)
	samples, err := f.ast.SampleDocument(object{"samples": []any{object{"sample": "A"}}})
	must(t, err)
	v := run.VerificationInput{Pack: f.ast, Hooks: f.worker.Hooks, Tier: f.ast.Tier(), Samples: samples}
	again, err := f.svc.VerifyAndFreeze(t.Context(), f.disk, f.local, p, v)
	must(t, err)
	if again != p {
		t.Fatal("new identity on reopen")
	}
	must(t, f.svc.Publish(t.Context(), f.disk, again))
	must(t, verifyAt(f.disk.Results, "runs/"+p.Run+"/generations/"+p.ID))
	if f.count(t, "SELECT count(*) FROM run_artifacts WHERE size_bytes=16777217") != 2 || f.count(t, "SELECT count(*) FROM run_attempts") != 1 {
		t.Fatal(f.state(t))
	}
}
