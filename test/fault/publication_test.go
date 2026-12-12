//go:build faultinject

package fault_test

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"syscall"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// The publisher can be exercised with an existing protected generation even
// when the installed engine has no UI action to supersede a successful run.
func (f *fixture) publicationAttempt(t *testing.T) run.Intent {
	t.Helper()
	ctx := t.Context()
	var intent run.Intent
	if f.state(t).Generation == "" {
		intent = f.reserve(t)
	} else {
		must(t, f.db.Edit(ctx, f.start.Run, nil, func(tx run.Tx, r run.State) error {
			start := f.start
			start.Key, start.Revision = "supersede", r.Revision
			if _, _, err := tx.Replay(start); err != nil {
				return err
			}
			intent = r.Attempt.Intent
			intent.Attempt, intent.Operation = "next-attempt", start.Key
			intent.Number++
			intent.Epoch++
			r.Epoch, r.Phase, r.Cache, r.Active = intent.Epoch, "queued", "held", intent.Attempt
			r.Attempt = run.Attempt{Intent: intent, Phase: "reserved", Cleanup: "not_started", Isolation: intent.Isolation}
			return tx.Save(run.Change{State: r, NewAttempt: true}, "reserved")
		}))
	}
	return intent
}

func (f *fixture) frozen(t *testing.T, generation string) run.Publication {
	t.Helper()
	ctx := t.Context()
	st := f.state(t)
	intent := f.publicationAttempt(t)
	// Drain evidence is a fixture precondition. The separate 96-row case
	// exercises the real engine, extraction and QC before publication.
	must(t, f.db.Edit(ctx, intent.Run, nil, func(tx run.Tx, r run.State) error {
		r.Phase, r.Attempt.Phase, r.Attempt.Drained, r.Attempt.Cleanup = "verifying", "verifying", true, "drained"
		return tx.Save(run.Change{State: r}, "verifying")
	}))
	p := run.Publication{Run: intent.Run, Attempt: intent.Attempt, Epoch: intent.Epoch, Revision: f.state(t).Revision, ID: generation, Previous: st.Generation}
	sources := map[string]bundle.Source{}
	add := func(name string, b []byte) bundle.File {
		expected := bundle.File{SHA256: pack.Digest(b), Size: int64(len(b))}
		sources[name] = bundle.Source{Content: bytes.NewReader(b), Expected: expected}
		return expected
	}
	var artifacts, metrics []object
	for n, role := range []string{"counts", "summary"} {
		name := "data/" + role + ".tsv"
		proof := add(name, []byte(generation+"-"+role+"\n"))
		artifacts = append(artifacts, object{"id": role, "role": role, "path": name, "sha256": proof.SHA256, "size_bytes": proof.Size})
		metrics = append(metrics, object{"id": role, "value": fmt.Sprintf("%d.001", n+1), "unit": "count", "source_artifact_id": role})
	}
	// Crash points cover recovery of G1 data/ intents after upgrading.
	legacy, err := os.ReadFile("../../cmd/helixweave/testdata/g1/result-contract.json")
	must(t, err)
	docs := map[string]bundle.File{
		"artifacts.json":       add("artifacts.json", encoded(t, object{"artifacts": artifacts})),
		"qc.json":              add("qc.json", encoded(t, object{"metrics": metrics})),
		"samples.json":         add("samples.json", []byte(`{"samples":["A"]}`)),
		"result-contract.json": add("result-contract.json", legacy),
	}
	add("lock.json", encoded(t, object{"epoch": intent.Epoch}))
	add("bundle.json", encoded(t, object{"kind": "BundleHandoff", "schema_version": "1.0", "run_id": p.Run, "attempt_id": p.Attempt, "generation_id": p.ID, "documents": docs}))
	p, err = f.disk.Freeze(p, sources, nil)
	must(t, err)
	return p
}

type crashSpec struct {
	Root, Point string
	Publication run.Publication
}

type stoppedVolume struct {
	run.Volume
	hit func(string)
}

func (v stoppedVolume) EnsureDir(name string) error {
	if strings.Contains(name, "/.staging/") {
		v.hit("intent")
	}
	return v.Volume.EnsureDir(name)
}
func (v stoppedVolume) Write(name string, src io.Reader, replace bool) error {
	if strings.Contains(name, "/.staging/") && strings.HasSuffix(name, "/data/counts.tsv") {
		// The first reader ends after a single byte. MultiReader calls the
		// second reader only after that byte was written to the real temp file.
		src = io.MultiReader(io.LimitReader(src, 1), &breakReader{src: src, hit: v.hit})
	}
	if strings.HasSuffix(name, "/CURRENT") {
		v.hit("before-current")
	}
	err := v.Volume.Write(name, src, replace)
	if err == nil && strings.HasSuffix(name, "/CURRENT") {
		v.hit("after-current")
	}
	return err
}

type breakReader struct {
	src io.Reader
	hit func(string)
}

func (r *breakReader) Read(b []byte) (int, error) {
	r.hit("partial-write")
	n, err := r.src.Read(b)
	if err == io.EOF {
		r.hit("before-fsync")
	}
	return n, err
}
func (v stoppedVolume) Rename(from, to string) error {
	if strings.Contains(to, "/generations/") {
		v.hit("before-rename")
	}
	err := v.Volume.Rename(from, to)
	if err == nil && strings.Contains(to, "/generations/") {
		v.hit("after-rename")
	}
	return err
}

type stoppedStore struct {
	run.Store
	hit func(string)
}
type stoppedTx struct {
	run.Tx
	hit func(string)
}

func (s stoppedStore) Edit(ctx context.Context, id string, p *run.Principal, fn func(run.Tx, run.State) error) error {
	projected := false
	err := s.Store.Edit(ctx, id, p, func(tx run.Tx, r run.State) error {
		return fn(stoppedTx{tx, func(point string) { projected = true; s.hit(point) }}, r)
	})
	if err == nil && projected {
		s.hit("after-commit")
	}
	return err
}
func (tx stoppedTx) Save(change run.Change, event string) error {
	if change.Project != nil {
		tx.hit("before-projection")
	}
	err := tx.Tx.Save(change, event)
	if err == nil && change.Project != nil {
		tx.hit("before-commit")
	}
	return err
}

// Only the explicitly launched child can enter a barrier. No runtime hooks
// or environment switches are compiled into helixweave.
func TestPublisherProcess(t *testing.T) {
	input := os.Getenv("HW_TEST_PUBLISH_SPEC")
	if input == "" {
		return
	}
	var spec crashSpec
	must(t, json.Unmarshal([]byte(input), &spec))
	f := openFixture(t, spec.Root)
	hit := func(point string) {
		if spec.Point == point {
			fmt.Fprintln(os.Stdout, "barrier", point)
			must(t, syscall.Kill(os.Getpid(), syscall.SIGKILL))
		}
	}
	disk := f.disk
	disk.Results = stoppedVolume{disk.Results, hit}
	svc := f.svc
	svc.Store = stoppedStore{svc.Store, hit}
	must(t, svc.Publish(t.Context(), disk, spec.Publication))
	t.Fatal("publisher did not reach barrier", spec.Point)
}

func publication(t *testing.T) {
	t.Run("cancel-first", func(t *testing.T) {
		f := newFixture(t)
		f.planned(t)
		g0 := f.frozen(t, "g0")
		must(t, f.svc.Publish(t.Context(), f.disk, g0))
		g1 := f.frozen(t, "g1")
		must(t, f.svc.Cancel(t.Context(), f.user, g1.Run, g1.Revision, "first"))
		if err := f.svc.Publish(t.Context(), f.disk, g1); !errors.Is(err, run.ErrConflict) {
			t.Fatal(err)
		}
		if f.pointer(t) != "g0" || f.count(t, "SELECT count(*) FROM run_generations") != 1 {
			t.Fatal("cancel lost previous generation")
		}
	})
	t.Run("publish-first", func(t *testing.T) {
		f := newFixture(t)
		f.planned(t)
		p := f.frozen(t, "g1")
		h := f.handler(t, nil)
		ctx, cancel := context.WithTimeout(t.Context(), 5*time.Second)
		defer cancel()
		reached, release := make(chan struct{}), make(chan struct{})
		disk := f.disk
		disk.Results = stoppedVolume{disk.Results, func(point string) {
			if point == "before-current" {
				close(reached)
				select {
				case <-release:
				case <-ctx.Done():
				}
			}
		}}
		done := make(chan error, 1)
		go func() { done <- f.svc.Publish(ctx, disk, p) }()
		select {
		case <-reached:
		case err := <-done:
			t.Fatal("missed barrier", err)
		case <-ctx.Done():
			t.Fatal(ctx.Err())
		}
		w := response(h, f.request(ctx, http.MethodPost, "runs/"+p.Run+"/cancel", encoded(t, object{"expected_run_revision": p.Revision})))
		close(release)
		must(t, <-done)
		checkResponse(t, w, 409, "PUBLISH_IN_PROGRESS")
		must(t, f.svc.Publish(t.Context(), f.disk, p))
	})

	binary := buildCLI(t)
	for _, previous := range []string{"", "g0"} {
		label := "with-previous"
		if previous == "" {
			label = "first"
		}
		t.Run(label, func(t *testing.T) {
			for _, point := range []string{"intent", "partial-write", "before-fsync", "before-rename", "after-rename", "before-current", "after-current", "before-projection", "before-commit", "after-commit"} {
				t.Run(point, func(t *testing.T) { crashAndRecover(t, binary, point, previous) })
			}
		})
	}
}

func buildCLI(t *testing.T) string {
	t.Helper()
	binary := filepath.Join(t.TempDir(), "helixweave")
	build := exec.CommandContext(t.Context(), "go", "build", "-trimpath", "-o", binary, "../../cmd/helixweave")
	build.Env = append(os.Environ(), "CGO_ENABLED=0")
	if out, err := build.CombinedOutput(); err != nil {
		t.Fatalf("build CLI: %v %s", err, out)
	}
	return binary
}

func crashAndRecover(t *testing.T, binary, point, previous string) {
	ctx, cancel := context.WithTimeout(t.Context(), 20*time.Second)
	defer cancel()
	f := newFixture(t)
	f.planned(t)
	var prior run.Publication
	if previous != "" {
		prior = f.frozen(t, previous)
		must(t, f.svc.Publish(ctx, f.disk, prior))
	}
	p := f.frozen(t, "g1")
	attempts := f.count(t, "SELECT count(*) FROM run_attempts")
	must(t, f.db.Close())
	f.db = nil
	cmd := exec.CommandContext(ctx, os.Args[0], "-test.run=^TestPublisherProcess$")
	cmd.Env = append(os.Environ(), "HW_TEST_PUBLISH_SPEC="+string(encoded(t, crashSpec{f.root, point, p})))
	out, err := cmd.CombinedOutput()
	var exit *exec.ExitError
	if !errors.As(err, &exit) || exit.Sys().(syscall.WaitStatus).Signal() != syscall.SIGKILL || !bytes.Contains(out, []byte("barrier "+point+"\n")) {
		t.Fatalf("missed %s: %v %s", point, err, out)
	}
	diskHead, sqlHead := previous, previous
	switch point {
	case "after-commit":
		diskHead, sqlHead = p.ID, p.ID
	case "after-current", "before-projection", "before-commit":
		diskHead = p.ID
	}
	var projected string
	must(t, f.sql.QueryRow("SELECT coalesce(projected_generation,'') FROM runs WHERE run_id=?", p.Run).Scan(&projected))
	if got := f.pointer(t); got != diskHead || projected != sqlHead {
		t.Fatalf("at %s: disk=%q SQL=%q", point, got, projected)
	}
	expectedRows := 0
	if sqlHead == p.ID {
		expectedRows = 2
	}
	if f.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1'") != expectedRows ||
		f.count(t, "SELECT count(*) FROM run_qc_metrics WHERE generation='g1'") != expectedRows {
		t.Fatal("partial projection visible")
	}
	base := "runs/" + p.Run + "/generations/"
	checkBytes := func(g run.Publication) {
		t.Helper()
		must(t, verifyAt(f.disk.Results, base+g.ID))
		raw, e := pack.Read(f.volumes[safefs.Bundle], base+g.ID+"/manifest.json", 1<<20)
		must(t, e)
		if pack.Digest(raw) != g.Digest {
			t.Fatal("manifest changed", g.ID)
		}
	}
	if previous != "" {
		checkBytes(prior)
	}
	profile := filepath.Join(f.root, "site.json")
	must(t, os.WriteFile(profile, encoded(t, f.local.Site), 0600))
	args := []string{"doctor", "--recover-profile", profile, "--temporary-ci", "--json"}
	for role := range f.volumes {
		args = append(args, "--"+strings.ReplaceAll(string(role), "_", "-"), filepath.Join(f.root, string(role)))
	}
	for range 2 {
		out, err := exec.CommandContext(ctx, binary, args...).CombinedOutput()
		if err != nil {
			t.Fatalf("restart: %v %s", err, out)
		}
		if f.pointer(t) != p.ID || f.count(t, "SELECT count(*) FROM runs WHERE projected_generation='g1' AND state='succeeded' AND active_attempt_id IS NULL") != 1 ||
			f.count(t, "SELECT count(*) FROM security_audit_events WHERE event_key=?", "published/"+p.Run+"/g1") != 1 ||
			f.count(t, "SELECT count(*) FROM run_attempts") != attempts {
			t.Fatal("recovery did not converge")
		}
		if f.count(t, "SELECT count(*) FROM run_qc_metrics q JOIN run_artifacts a USING(run_id,generation) WHERE q.generation='g1' AND q.source_artifact_id=a.artifact_id AND q.value_text IN ('1.001','2.001')") != 2 {
			t.Fatal("recovered projection")
		}
		checkBytes(p)
		if previous != "" {
			checkBytes(prior)
		}
	}
}
