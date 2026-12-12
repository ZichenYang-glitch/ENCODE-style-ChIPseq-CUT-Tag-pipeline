package track

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"io"
	"net/http/httptest"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func sources(t *testing.T, g string, bam bool) map[string]bundle.Source {
	src := map[string]bundle.Source{}
	add := func(p, data string) bundle.File {
		f := bundle.File{Size: int64(len(data)), SHA256: fmt.Sprintf("%x", sha256.Sum256([]byte(data)))}
		src[p] = bundle.Source{Content: strings.NewReader(data), Expected: f}
		return f
	}
	data := add("results/demo.bw", "0123456789")
	track := map[string]any{"artifact_id": "demo", "source_generation": g, "source_revision": "r1", "converter_id": "native", "role": "signal", "kind": "signal", "content_format": "bigwig", "coordinate_convention": "0-based-half-open", "status": "ready", "data_path": "results/demo.bw", "data_sha256": data.SHA256, "data_size": data.Size}
	if bam {
		src["results/demo.bam"] = src["results/demo.bw"]
		delete(src, "results/demo.bw")
		idx := add("results/demo.bai", "index")
		track["content_format"], track["data_path"] = "bam", "results/demo.bam"
		track["index_path"], track["index_sha256"], track["index_size"] = "results/demo.bai", idx.SHA256, idx.Size
	}
	b, e := json.Marshal(map[string]any{"schema_version": "1.0", "tracks": []any{track}})
	if e != nil {
		t.Fatal(e)
	}
	add("track-inventory.json", string(b))
	docs := map[string]bundle.File{}
	for _, p := range []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"} {
		docs[p] = add(p, "{}")
	}
	docs["result-contract.json"] = add("result-contract.json", `{"schema_version":"1.0","roles":{},"formats":{},"metrics":{}}`)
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
func newServer(t *testing.T) *Server {
	t.Helper()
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
	return s
}
func TestPinnedHTTP(t *testing.T) {
	s := newServer(t)
	if e := s.store.Publish("", "g1", sources(t, "g1", false)); e != nil {
		t.Fatal(e)
	}
	if e := s.store.Publish("g1", "g2", sources(t, "g2", false)); e != nil {
		t.Fatal(e)
	}
	expired := bundle.Retention{Policy: bundle.Ephemeral, Expires: time.Now().Add(-time.Hour)}
	load := func(check bundle.CheckHead) (bundle.State, error) {
		return bundle.State{Run: expired, Current: "g2", Generations: map[string]bundle.Retention{"g1": expired, "g2": expired}, Terminal: true, Drained: true, Idle: true}, check("g2")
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
	if e := s.store.DeleteGeneration("g1", false, load); e != nil {
		t.Fatal(e)
	}
	w := httptest.NewRecorder()
	s.Serve(w, httptest.NewRequest("GET", "/", nil), "g1", "demo", "data")
	if w.Code != 410 {
		t.Fatal(w.Code)
	}
}

func TestRangeRequiresPublishedPair(t *testing.T) {
	for _, tc := range []struct {
		name, changed, requested string
		remove                   bool
	}{
		{"data contents", "results/demo.bam", "data", false},
		{"index contents", "results/demo.bai", "data", false},
		{"data for index request", "results/demo.bam", "index", false},
		{"missing index", "results/demo.bai", "data", true},
		{"unpublished manifest", "manifest.json", "data", false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			s := newServer(t)
			if err := s.store.Publish("", "g1", sources(t, "g1", true)); err != nil {
				t.Fatal(err)
			}
			request := func(method string) *httptest.ResponseRecorder {
				w := httptest.NewRecorder()
				r := httptest.NewRequest(method, "/", nil)
				r.Header.Set("Range", "bytes=1-2")
				s.Serve(w, r, "g1", "demo", tc.requested)
				return w
			}
			if w := request("GET"); w.Code != 206 {
				t.Fatal(w.Code)
			}
			path := "runs/run1/generations/g1/" + tc.changed
			if tc.remove {
				if err := s.volume.Remove(path, false); err != nil {
					t.Fatal(err)
				}
			} else {
				f, err := s.volume.Read(path)
				if err != nil {
					t.Fatal(err)
				}
				data, err := io.ReadAll(f)
				_ = f.Close()
				if err != nil {
					t.Fatal(err)
				}
				if tc.changed == "manifest.json" {
					data = append(data, '\n')
				} else {
					data[0] ^= 1
				}
				if err := s.volume.Write(path, bytes.NewReader(data), true); err != nil {
					t.Fatal(err)
				}
			}
			for _, method := range []string{"GET", "HEAD"} {
				w := request(method)
				if w.Code < 400 || w.Header().Get("ETag") != "" || w.Body.Len() != 0 {
					t.Fatalf("%s returned %d %v %q", method, w.Code, w.Header(), w.Body.String())
				}
			}
		})
	}
}

type onHeaders struct {
	*httptest.ResponseRecorder
	after func()
}

func (w onHeaders) WriteHeader(code int) {
	w.ResponseRecorder.WriteHeader(code)
	w.after()
}

func TestRangeStreamsVerifiedDescriptor(t *testing.T) {
	s := newServer(t)
	if err := s.store.Publish("", "g1", sources(t, "g1", true)); err != nil {
		t.Fatal(err)
	}
	r := httptest.NewRequest("GET", "/", nil)
	r.Header.Set("Range", "bytes=2-4")
	rec := httptest.NewRecorder()
	s.Serve(onHeaders{rec, func() {
		if err := s.volume.Write("runs/run1/generations/g1/results/demo.bam", strings.NewReader("abcdefghij"), true); err != nil {
			t.Fatal(err)
		}
	}}, r, "g1", "demo", "data")
	want := fmt.Sprintf("\"%x\"", sha256.Sum256([]byte("0123456789")))
	if rec.Code != 206 || rec.Body.String() != "234" || rec.Header().Get("ETag") != want {
		t.Fatal(rec.Result().Status, rec.Body, rec.Header())
	}
}

func TestDeferredBEDPairAndWindow(t *testing.T) {
	for _, prefix := range []string{"results", "data"} {
		t.Run(prefix, func(t *testing.T) { deferredBEDPairAndWindow(t, prefix+"/loop.bedpe") })
	}
}
func deferredBEDPairAndWindow(t *testing.T, name string) {
	s := newServer(t)
	s.Cache = &Cache{}
	src := sources(t, "g1", false)
	delete(src, "track-inventory.json")
	add := func(name string, data []byte) bundle.File {
		f := bundle.File{Size: int64(len(data)), SHA256: fmt.Sprintf("%x", sha256.Sum256(data))}
		src[name] = bundle.Source{Content: bytes.NewReader(data), Expected: f}
		return f
	}
	bed := add(name, []byte("chr1\t0\t6\tchr2\t10\t15\n"))
	catalog, _ := json.Marshal(map[string]any{"artifacts": []map[string]any{{"id": "loop", "role": "loops", "sha256": bed.SHA256, "path": name}}})
	add("artifacts.json", catalog)
	docs := map[string]bundle.File{}
	for _, name := range []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"} {
		docs[name] = src[name].Expected
	}
	b, _ := json.Marshal(map[string]any{"kind": "BundleHandoff", "schema_version": "1.0", "run_id": "run1", "attempt_id": "a1", "generation_id": "g1", "documents": docs})
	add("bundle.json", b)
	if e := s.store.Publish("", "g1", src); e != nil {
		t.Fatal(e)
	}
	pin, e := s.store.Pin("g1")
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = pin.Close() }()
	tracks, e := s.Catalog(pin, "g1")
	if e != nil || len(tracks) != 1 || tracks[0].Status != "deferred" {
		t.Fatal(tracks, e)
	}
	files := map[string]bundle.File{}
	for name, v := range src {
		files[name] = v.Expected
	}
	tr, e := s.Prepare(pin, tracks[0], files)
	if e != nil || tr.Status != "cache_only" || *tr.Anchors != 2 || *tr.Pairs != 1 {
		t.Fatal(tr, e)
	}
	for _, q := range []struct {
		chrom   string
		a, b, n int
	}{{"chr1", 5, 7, 1}, {"chr2", 15, 16, 0}, {"chr2", 14, 16, 1}} {
		v, e := s.Summary(pin, tr, q.chrom, q.a, q.b)
		if e != nil || v["records"] != q.n {
			t.Fatal(q, v, e)
		}
	}
	for _, part := range []string{"data", "index", "provenance"} {
		w := httptest.NewRecorder()
		r := httptest.NewRequest("GET", "/", nil)
		r.Header.Set("Range", "bytes=0-1")
		s.Serve(w, r, "g1", "loop", part)
		if w.Code != 206 || w.Body.Len() != 2 {
			t.Fatal(part, w.Code)
		}
	}
}
