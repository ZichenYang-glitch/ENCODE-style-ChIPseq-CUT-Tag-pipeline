package track

import (
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"net/http/httptest"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func sources(t *testing.T, g string) map[string]bundle.Source {
	src := map[string]bundle.Source{}
	add := func(p, data string) bundle.File {
		f := bundle.File{Size: int64(len(data)), SHA256: fmt.Sprintf("%x", sha256.Sum256([]byte(data)))}
		src[p] = bundle.Source{Content: strings.NewReader(data), Expected: f}
		return f
	}
	data := add("results/demo.bw", "0123456789")
	track := map[string]any{"artifact_id": "demo", "source_generation": g, "source_revision": "r1", "converter_id": "native", "role": "signal", "kind": "signal", "content_format": "bigwig", "coordinate_convention": "0-based-half-open", "status": "ready", "data_path": "results/demo.bw", "data_sha256": data.SHA256, "data_size": data.Size}
	b, e := json.Marshal(map[string]any{"schema_version": "1.0", "tracks": []any{track}})
	if e != nil {
		t.Fatal(e)
	}
	add("track-inventory.json", string(b))
	docs := map[string]bundle.File{}
	for _, p := range []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"} {
		docs[p] = add(p, "{}")
	}
	add("lock.json", "{}")
	b, e = json.Marshal(map[string]any{"kind": "BundleHandoff", "schema_version": "1.0", "run_id": "run1", "attempt_id": "a1", "generation_id": g, "documents": docs})
	if e != nil {
		t.Fatal(e)
	}
	add("bundle.json", string(b))
	return src
}

type slowWriter struct {
	*httptest.ResponseRecorder
	check func()
}

func (w slowWriter) Write(p []byte) (int, error) { w.check(); return w.ResponseRecorder.Write(p) }
func TestPinnedHTTP(t *testing.T) {
	root := func(role safefs.Role) *safefs.Root {
		v, e := safefs.Open(role, t.TempDir(), safefs.Options{TemporaryCI: true})
		if e != nil {
			t.Fatal(e)
		}
		t.Cleanup(func() { _ = v.Close() })
		return v
	}
	s, e := New(root(safefs.Database), root(safefs.Bundle), "run1")
	if e != nil {
		t.Fatal(e)
	}
	if e = s.store.Publish("", "g1", sources(t, "g1")); e != nil {
		t.Fatal(e)
	}
	if e = s.store.Publish("g1", "g2", sources(t, "g2")); e != nil {
		t.Fatal(e)
	}
	expired := bundle.Retention{Policy: bundle.Ephemeral, Expires: time.Now().Add(-time.Hour)}
	load := func() (bundle.State, error) {
		return bundle.State{Run: expired, Current: "g2", Generations: map[string]bundle.Retention{"g1": expired, "g2": expired}, Terminal: true, Drained: true, Idle: true}, nil
	}
	for _, tc := range []struct {
		ranges, ifRange string
		status          int
		body            string
	}{{"bytes=3-5", "", 206, "345"}, {"bytes=-2", "", 206, "89"}, {"bytes=8-", "", 206, "89"}, {"bytes=10-", "", 416, ""}, {"bytes=1-10", "", 416, ""}, {"bytes=1-2,3-4", "", 416, ""}, {"bytes=3-5", "old", 200, "0123456789"}} {
		r := httptest.NewRequest("GET", "/", nil)
		r.Header.Set("Range", tc.ranges)
		r.Header.Set("If-Range", tc.ifRange)
		w := httptest.NewRecorder()
		s.Serve(slowWriter{w, func() {
			if s.store.DeleteGeneration("g1", false, load) == nil {
				t.Fatal("deleted during response")
			}
		}}, r, "g1", "demo", "data")
		if w.Code != tc.status || w.Body.String() != tc.body {
			t.Fatal(tc, w.Code, w.Body.String())
		}
		if w.Code == 206 && w.Header().Get("ETag") == "" {
			t.Fatal("missing strong ETag")
		}
	}
	if e = s.store.DeleteGeneration("g1", false, load); e != nil {
		t.Fatal(e)
	}
	w := httptest.NewRecorder()
	s.Serve(w, httptest.NewRequest("GET", "/", nil), "g1", "demo", "data")
	if w.Code != 410 {
		t.Fatal(w.Code)
	}
}
