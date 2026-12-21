package track

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"io"
	"net/http/httptest"
	"path"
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
	items := []bundle.PruneTarget{{ID: "demo", Role: "signal", Path: track["data_path"].(string), File: data}}
	if bam {
		items = append(items, bundle.PruneTarget{ID: "sidecar", Role: "index", Path: "results/demo.bai", File: src["results/demo.bai"].Expected})
	}
	cat, err := json.Marshal(map[string]any{"artifacts": items})
	if err != nil {
		t.Fatal(err)
	}
	b, e := json.Marshal(map[string]any{"schema_version": "1.0", "tracks": []any{track}})
	if e != nil {
		t.Fatal(e)
	}
	add("track-inventory.json", string(b))
	docs := map[string]bundle.File{}
	for _, p := range []string{"samples.json", "qc.json"} {
		docs[p] = add(p, "{}")
	}
	docs["artifacts.json"] = add("artifacts.json", string(cat))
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

type testServer struct {
	*Server
	volume, control *safefs.Root
}

func newServer(t *testing.T) *testServer {
	t.Helper()
	s, _ := serverWithControl(t)
	return s
}
func serverWithControl(t *testing.T) (*testServer, *safefs.Root) {
	t.Helper()
	root := func(role safefs.Role) *safefs.Root {
		v, e := safefs.Open(role, t.TempDir(), safefs.Options{TemporaryCI: true})
		if e != nil {
			t.Fatal(e)
		}
		t.Cleanup(func() { _ = v.Close() })
		return v
	}
	db := root(safefs.Database)
	volume := root(safefs.Bundle)
	store, e := bundle.New(db, volume, "run1")
	if e != nil {
		t.Fatal(e)
	}
	store.Verified = &bundle.VerifiedFiles{}
	t.Cleanup(store.Verified.Close)
	noPrunes := func(string, []bundle.PruneTarget) (map[string]string, error) { return nil, nil }
	return &testServer{New(store, "run1", nil, noPrunes), volume, db}, db
}
func (s *testServer) seed(t *testing.T, g string, src map[string]bundle.Source) {
	t.Helper()
	dir := "runs/run1/generations/" + g + "/"
	m := bundle.Manifest{Version: "1.0", Files: map[string]bundle.File{}}
	for name, f := range src {
		if err := s.volume.EnsureDir(path.Dir(dir + name)); err != nil {
			t.Fatal(err)
		}
		if err := s.volume.Write(dir+name, f.Content, false); err != nil {
			t.Fatal(err)
		}
		m.Files[name] = f.Expected
	}
	raw, err := json.Marshal(m)
	if err != nil {
		t.Fatal(err)
	}
	if err = s.volume.Write(dir+"manifest.json", bytes.NewReader(raw), false); err != nil {
		t.Fatal(err)
	}
	seal, err := json.Marshal(bundle.PublishIntent{Manifest: fmt.Sprintf("%x", sha256.Sum256(raw))})
	if err != nil {
		t.Fatal(err)
	}
	if err = s.control.Write("locks/run1/publish-"+g, bytes.NewReader(seal), false); err != nil {
		t.Fatal(err)
	}
	if err = s.volume.Write("runs/run1/CURRENT", strings.NewReader(g+"\n"), true); err != nil {
		t.Fatal(err)
	}
}

func TestPinnedHTTP(t *testing.T) {
	s := newServer(t)
	s.seed(t, "g1", sources(t, "g1", false))
	s.seed(t, "g2", sources(t, "g2", false))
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
			s.seed(t, "g1", sources(t, "g1", true))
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

type browserIndexCase struct {
	name, changed         string
	short, both, mismatch bool
}

// Model the sealed inputs to the browser reader. Current publishers refuse
// the two-index case, but an earlier 1.6 publisher signed such generations.
func (tc browserIndexCase) setup(t *testing.T) (*testServer, Track) {
	t.Helper()
	const contract = `{
		"schema_version":"1.6", "validation":{"driver":"custom","validator_id":"helixweave-tables","validator_version":"1","reference_required":false},
		"roles":{
			"data":{"scope":"sample","cardinality":"one","format_profile":"file","glob":"{sample}/orig.bam","artifact_role":"track"},
			"index":{"scope":"sample","cardinality":"one","format_profile":"file","glob":"{sample}/orig.bam.bai","artifact_role":"track"},
			"extra":{"scope":"sample","cardinality":"optional","format_profile":"file","glob":"{sample}/or*g.bai","artifact_role":null}
		},
		"formats":{"file":{"reader":"bytes","unit":"bytes","scaling":"none","visibility":"public"}},
		"tracks":[{"source_role":"data","content_format":"bam","converter_id":"native-bai","index_role":"index"}],
		"metrics":{}, "handoffs":[]
	}`
	s, db := serverWithControl(t)
	const dir = "runs/run1/generations/g1/"
	const base = "results/s000002/orig"
	if err := s.volume.EnsureDir(dir + "results/s000002"); err != nil {
		t.Fatal(err)
	}
	encode := func(v any) []byte {
		raw, err := json.Marshal(v)
		if err != nil {
			t.Fatal(err)
		}
		return raw
	}
	m := bundle.Manifest{Version: "1.0", Files: map[string]bundle.File{}}
	write := func(name string, b []byte) bundle.File {
		f := bundle.File{Size: int64(len(b)), SHA256: fmt.Sprintf("%x", sha256.Sum256(b))}
		if name == tc.changed {
			b[len(b)-1] = ' ' // Same length and decoded document, different seal.
		}
		if err := s.volume.Write(dir+name, bytes.NewReader(b), false); err != nil {
			t.Fatal(err)
		}
		m.Files[name] = f
		return f
	}
	var items []bundle.Artifact
	add := func(role, name string) bundle.File {
		f := write(name, []byte(":"+role+"-synthetic"))
		items = append(items, bundle.Artifact{
			Scope:       bundle.Scope{Kind: "sample", ID: "s000002"},
			PruneTarget: bundle.PruneTarget{ID: role + ".s000002", Role: role, Path: name, File: f},
		})
		return f
	}
	selected, other, dict := base+".bam.bai", base+".bai", contract
	if tc.short {
		selected, other = other, selected
		dict = strings.NewReplacer("orig.bam.bai", "orig.bai", "or*g.bai", "or*g.bam.bai").Replace(dict)
	}
	if err := bundle.CheckContract([]byte(dict)); err != nil {
		t.Fatal(err)
	}
	data, index := add("data", base+".bam"), add("index", selected)
	if tc.both {
		add("extra", other)
	}
	if tc.mismatch {
		selected = "results/s000002/origg.bai"
		index = add("extra", selected)
	}
	write("artifacts.json", append(encode(map[string]any{"artifacts": items}), '\n'))
	write("result-contract.json", []byte(dict+"\n"))
	tr := Track{
		ID: items[0].ID, Role: "data", Generation: "g1", Revision: data.SHA256,
		Converter: "native-bai", Format: "bam", Kind: "bam", Coordinates: "0-based-half-open", Status: "ready",
		Data: base + ".bam", DataHash: data.SHA256, DataSize: &data.Size, Index: selected, IndexHash: index.SHA256, IndexSize: &index.Size,
	}
	m.Tracks = encode([]Track{tr})
	seal := write("manifest.json", encode(m))
	if err := db.Write("locks/run1/publish-g1", bytes.NewReader(encode(bundle.PublishIntent{Manifest: seal.SHA256})), false); err != nil {
		t.Fatal(err)
	}

	return s, tr
}

func TestBrowserPublishedIndexes(t *testing.T) {
	for _, tc := range []browserIndexCase{
		{name: "unused-glob"},
		{name: "short-only", short: true},
		{name: "both-long-selected", both: true},
		{name: "both-short-selected", short: true, both: true},
		{name: "unrelated-index-selected", mismatch: true},
		{name: "changed-catalog", changed: "artifacts.json"},
		{name: "changed-contract", changed: "result-contract.json"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			s, tr := tc.setup(t)
			// Direct reads must work without a preceding session or reindex.
			valid := !tc.both && !tc.mismatch && tc.changed == ""
			readPair := func() {
				for part, digest := range map[string]string{"data": tr.DataHash, "index": tr.IndexHash} {
					for _, method := range []string{"GET", "HEAD"} {
						w := httptest.NewRecorder()
						r := httptest.NewRequest(method, "/", nil)
						r.Header.Set("Range", "bytes=1-5")
						s.Serve(w, r, "g1", tr.ID, part)
						if !valid {
							if w.Code < 400 || w.Body.Len() != 0 || w.Header().Get("ETag") != "" || w.Header().Get("Content-Range") != "" {
								t.Errorf("%s %s leaked %d %v %q", method, part, w.Code, w.Header(), w.Body.String())
							}
							continue
						}
						want := ""
						if method == "GET" {
							want = (part + "-synthetic")[:5]
						}
						if w.Code != 206 || w.Body.String() != want || w.Header().Get("ETag") != fmt.Sprintf("%q", digest) {
							t.Errorf("%s %s got %d %v %q", method, part, w.Code, w.Header(), w.Body.String())
						}
					}
				}
			}
			readPair()
			pin, err := s.store.Pin("g1")
			if err != nil {
				t.Fatal(err)
			}
			defer func() { _ = pin.Close() }()
			// Even genuine byte receipts for both selected members cannot
			// establish that they are the only possible pair.
			if tc.both {
				for _, o := range []Object{{tr.Data, tr.DataHash, *tr.DataSize}, {tr.Index, tr.IndexHash, *tr.IndexSize}} {
					if err := s.verifyObject(pin, o); err != nil {
						t.Fatal(err)
					}
				}
				readPair()
			}
			got, err := s.Catalog(pin, "g1", nil)
			if (err == nil) != valid || valid && (len(got) != 1 || got[0].Status != "ready" || got[0].Index != tr.Index) {
				t.Fatalf("catalog %v %v", got, err)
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
	s.seed(t, "g1", sources(t, "g1", true))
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
	catalog, _ := json.Marshal(map[string]any{"artifacts": []map[string]any{{"id": "loop", "role": "loops", "sha256": bed.SHA256, "size_bytes": bed.Size, "path": name}}})
	add("artifacts.json", catalog)
	docs := map[string]bundle.File{}
	for _, name := range []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"} {
		docs[name] = src[name].Expected
	}
	b, _ := json.Marshal(map[string]any{"kind": "BundleHandoff", "schema_version": "1.0", "run_id": "run1", "attempt_id": "a1", "generation_id": "g1", "documents": docs})
	add("bundle.json", b)
	s.seed(t, "g1", src)
	pin, e := s.store.Pin("g1")
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = pin.Close() }()
	tracks, e := s.Catalog(pin, "g1", nil)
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

	// The historical inventory has no inline source mapping. Even a hot
	// derivative must depend on its original bytes under this pin.
	if err := s.volume.Write("runs/run1/generations/g1/"+name, strings.NewReader("chr1\t0\t5\tchr2\t10\t15\n"), true); err != nil {
		t.Fatal(err)
	}
	if _, err := s.Catalog(pin, "g1", nil); err == nil {
		t.Error("cached track reported ready with a changed source")
	}
	if _, err := s.Summary(pin, tr, "chr1", 0, 6); err == nil {
		t.Error("cached summary returned for a changed source")
	}
	for _, method := range []string{"GET", "HEAD"} {
		w := httptest.NewRecorder()
		r := httptest.NewRequest(method, "/", nil)
		r.Header.Set("Range", "bytes=0-1")
		s.Serve(w, r, "g1", tr.ID, "data")
		if w.Code != 500 || w.Header().Get("ETag") != "" || w.Body.Len() != 0 {
			t.Errorf("%s served cached derivative with changed source: %d", method, w.Code)
		}
	}
}
