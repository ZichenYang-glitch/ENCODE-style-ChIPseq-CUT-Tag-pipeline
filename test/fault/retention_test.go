//go:build faultinject

package fault_test

import (
	"bytes"
	"errors"
	"io/fs"
	"net/http"
	"net/http/httptest"
	"strconv"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Pause inside ServeContent, while both the physical and SQL reader pins are live.
type pausedResponse struct {
	*httptest.ResponseRecorder
	entered, release chan struct{}
	once             sync.Once
}

func (w *pausedResponse) Write(p []byte) (int, error) {
	w.once.Do(func() { close(w.entered); <-w.release })
	return w.ResponseRecorder.Write(p)
}
func pinnedGeneration(t *testing.T) {
	f := newFixture(t)
	ctx := t.Context()
	f.planned(t)
	first := f.frozen(t, "g0")
	must(t, f.svc.Publish(ctx, f.disk, first))
	expiry := run.Retention{Policy: "ephemeral", Expires: time.Now().Add(-time.Hour)}
	for _, gen := range []string{"", "g0"} {
		must(t, f.db.SetRetention(ctx, f.user, first.Run, gen, f.state(t).Revision, expiry))
	}
	h := f.handler(t, nil)
	get := func(gen, role string) *http.Request {
		return f.request(ctx, "GET", "runs/"+first.Run+"/artifacts/"+role+"/download?generation_id="+gen, nil)
	}
	locked := &pausedResponse{ResponseRecorder: httptest.NewRecorder(), entered: make(chan struct{}), release: make(chan struct{})}
	req := get("g0", "counts")
	req.Header.Set("Range", "bytes=0-2")
	finished := make(chan struct{})
	go func() { defer close(finished); h.ServeHTTP(locked, req) }()
	release := sync.OnceFunc(func() { close(locked.release); <-finished })
	defer release()
	select {
	case <-locked.entered:
	case <-finished:
		t.Fatalf("Range finished before streaming: %d %s", locked.Code, locked.Body)
	case <-time.After(5 * time.Second):
		t.Fatal("Range did not reach the response body")
	}
	if f.count(t, "SELECT count(*) FROM generation_pins WHERE kind='reader' AND generation='g0'") != 1 {
		t.Fatal("missing reader pin")
	}
	next := f.frozen(t, "g1")
	must(t, f.svc.Publish(ctx, f.disk, next))
	old := run.Cleanup{Run: first.Run, Revision: f.state(t).Revision, Operation: "gc-old", Mode: "generation", Generation: "g0", Digest: first.Digest}
	blocked := func() {
		t.Helper()
		if err := f.collect(ctx, nil, old); !errors.Is(err, run.ErrConflict) {
			t.Fatal("pinned retirement", err)
		}
		if f.pointer(t) != "g1" {
			t.Fatal("wrong CURRENT")
		}
	}
	blocked()
	pin := run.Pin{Run: first.Run, Generation: "g0", ID: "view", Kind: "session", Holder: f.user.Session, Until: time.Now().Add(time.Minute)}
	must(t, f.db.PinGeneration(ctx, f.user, pin))
	release()
	checkResponse(t, locked.ResponseRecorder, 206, "")
	if locked.Body.String() != "g0-" || locked.Header().Get("Content-Range") != "bytes 0-2/10" ||
		locked.Header().Get("ETag") != strconv.Quote(pack.Digest([]byte("g0-counts\n"))) {
		t.Fatalf("wrong Range %q %v", locked.Body.String(), locked.Header())
	}
	if f.count(t, "SELECT count(*) FROM generation_pins WHERE kind='reader'") != 0 {
		t.Fatal("reader pin leaked")
	}
	blocked()
	must(t, f.db.ReleasePin(ctx, pin.ID, pin.Holder))
	pin.Kind, pin.ID = "handoff", "handoff"
	must(t, f.db.PinGeneration(ctx, f.user, pin))
	blocked()
	must(t, f.db.ReleasePin(ctx, pin.ID, pin.Holder))

	must(t, f.db.SetRetention(ctx, f.user, first.Run, "g1", f.state(t).Revision, expiry))
	current := run.Cleanup{Run: first.Run, Revision: f.state(t).Revision, Operation: "current", Mode: "generation", Generation: "g1", Digest: next.Digest}
	if err := f.collect(ctx, nil, current); !errors.Is(err, run.ErrDenied) {
		t.Fatal("automatic CURRENT deletion", err)
	}
	whole := run.Cleanup{Run: first.Run, Revision: current.Revision, Operation: "whole", Mode: "run"}
	if err := f.collect(ctx, nil, whole); !errors.Is(err, fs.ErrPermission) {
		t.Fatal("automatic Run deletion", err)
	}

	must(t, f.local.Work.EnsureDir("runs/"+first.Run+"/cache/work"))
	f.exec(t, "UPDATE runs SET cache_expires_at=retention_expires_at WHERE run_id=?", first.Run)
	due, err := f.db.Due(ctx)
	must(t, err)
	if len(due) != 2 || due[0].Mode != "work" || due[1].Generation != "g0" {
		t.Fatalf("GC candidates %+v", due)
	}
	winners := race(func() error { return f.collect(ctx, nil, due[0]) }, func() error { return f.collect(ctx, nil, due[1]) })
	if (winners[0] == nil) == (winners[1] == nil) || !errors.Is(errors.Join(winners...), run.ErrConflict) {
		t.Fatal("dual GC revision fence", winners)
	}
	due, err = f.db.Due(ctx)
	must(t, err)
	if len(due) != 1 {
		t.Fatal("expected remaining GC", due)
	}
	must(t, f.collect(ctx, nil, due[0]))
	after, err := f.db.Due(ctx)
	must(t, err)
	if len(after) != 0 || f.state(t).Cache != "purged" || f.pointer(t) != "g1" {
		t.Fatal("post-GC state", after)
	}
	checkResponse(t, response(h, get("g0", "counts")), 410, "GENERATION_DELETED")
	checkResponse(t, response(h, get("g1", "counts")), 200, "")

	manifest := "runs/" + first.Run + "/generations/g1/manifest.json"
	before, err := pack.Read(f.volumes[safefs.Bundle], manifest, 1<<20)
	must(t, err)
	prune := run.Cleanup{Run: first.Run, Mode: "artifacts", Generation: "g1", Digest: next.Digest, Revision: f.state(t).Revision, Roles: []string{"counts"}, Operation: "prune", Manual: true}
	automatic := prune
	automatic.Manual = false
	if err := f.collect(ctx, nil, automatic); !errors.Is(err, fs.ErrPermission) {
		t.Fatal("automatic prune", err)
	}
	for range 2 {
		must(t, f.collect(ctx, &f.user, prune))
	}
	remaining, err := pack.Read(f.volumes[safefs.Bundle], manifest, 1<<20)
	must(t, err)
	if !bytes.Equal(before, remaining) || pack.Digest(remaining) != next.Digest || f.pointer(t) != "g1" {
		t.Fatal("prune changed current manifest")
	}
	if f.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1' AND artifact_id='counts' AND availability='pruned' AND pruned_at IS NOT NULL") != 1 {
		t.Fatal("missing prune tombstone")
	}
	checkResponse(t, response(h, get("g1", "counts")), 410, "ARTIFACT_PRUNED")
	summary := response(h, get("g1", "summary"))
	checkResponse(t, summary, 200, "")
	if summary.Body.String() != "g1-summary\n" {
		t.Fatal("untargeted role changed")
	}
}
