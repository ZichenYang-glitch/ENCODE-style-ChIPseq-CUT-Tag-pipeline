package track

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"io"
	"io/fs"
	"math"
	"net/http"
	"strconv"
	"strings"
	"sync"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

type cacheEntry struct {
	source Object
	track  Track
	parts  map[string][]byte
	size   int
	used   time.Time
}
type Cache struct {
	mu      sync.Mutex
	entries map[string]*cacheEntry
	size    int
}

// A rendered display is not evidence for its source. Historical inventories
// may have no inline source mapping, so retain the sealed identity at Prepare.
func (s *Server) cached(pin *bundle.Pin, t Track) (*cacheEntry, error) {
	c := s.Cache
	if c == nil {
		return nil, nil
	}
	c.mu.Lock()
	e := c.entries[s.cacheKey(t)]
	if e != nil {
		e.used = time.Now()
	}
	c.mu.Unlock()
	if e != nil {
		if err := s.verifyObject(pin, e.source); err != nil {
			return nil, err
		}
	}
	return e, nil
}
func (s *Server) cacheKey(t Track) string {
	return strings.Join([]string{s.run, t.Generation, t.ID, t.Revision, t.Converter}, "/")
}

func sourceList(pin *bundle.Pin, files map[string]bundle.File) ([]bundle.Artifact, error) {
	file, ok := files["artifacts.json"]
	if !ok {
		return nil, fs.ErrNotExist
	}
	raw, e := sealed(pin, "artifacts.json", file, 16<<20)
	if e != nil {
		return nil, e
	}
	var doc struct{ Artifacts []bundle.Artifact }
	if e = json.Unmarshal(raw, &doc); e != nil {
		return nil, e
	}
	return doc.Artifacts, nil
}
func sealed(pin *bundle.Pin, name string, expect bundle.File, limit int64) ([]byte, error) {
	if expect.Size > limit {
		return nil, fs.ErrInvalid
	}
	f, e := pin.Open(name)
	if e != nil {
		return nil, e
	}
	defer func() { _ = f.Close() }()
	b, e := io.ReadAll(io.LimitReader(f, expect.Size+1))
	if e != nil || int64(len(b)) != expect.Size || fmt.Sprintf("%x", sha256.Sum256(b)) != expect.SHA256 {
		return nil, fs.ErrInvalid
	}
	return b, nil
}
func historical(items []bundle.Artifact, g string, files map[string]bundle.File) ([]byte, error) {
	tracks := []Track{}
	for _, a := range items {
		name := strings.TrimSuffix(strings.ToLower(a.Path), ".gz")
		format := ""
		switch {
		case strings.HasSuffix(name, ".bedpe"):
			format = "bedpe"
		case strings.HasSuffix(name, ".bed"):
			format = "bed"
		default:
			continue
		}
		if a.SHA256 != files[a.Path].SHA256 || !digest.MatchString(a.SHA256) {
			return nil, fs.ErrInvalid
		}
		tracks = append(tracks, Track{ID: a.ID, Role: a.Role, Generation: g, Revision: a.SHA256, Converter: "bed-v1", Kind: format, Format: format, Coordinates: "0-based-half-open", Status: "deferred", Reason: "ON_DEMAND"})
	}
	return json.Marshal(map[string]any{"schema_version": "1.0", "tracks": tracks})
}
func (s *Server) Catalog(pin *bundle.Pin, g string, absent map[string]bool) ([]Track, error) {
	m, _, e := s.store.PublishedManifest(g)
	if e != nil {
		return nil, e
	}
	inv, e := readInventory(pin, g, m)
	if e != nil {
		return nil, e
	}
	tracks := inv.Tracks()
	for i, t := range tracks {
		c, err := s.cached(pin, t)
		if err != nil {
			return nil, err
		}
		if c != nil {
			tracks[i] = c.track
			continue
		}
		if t.Status != "ready" {
			continue
		}
		// Only skip tombstones reconciled with the control-side claims
		// under this pin. The HTTP projection hides the affected pair.
		for _, part := range inv.entries[t.ID] {
			if absent[part.Path] {
				continue
			}
			if err := s.verifyObject(pin, part); err != nil {
				return nil, bundle.ErrInventory
			}
		}
		if src, ok := inv.sources[t.ID]; ok {
			if err := s.verifyObject(pin, src); err != nil {
				return nil, err
			}
		}
	}
	return tracks, nil
}
func (s *Server) Prepare(pin *bundle.Pin, t Track, files map[string]bundle.File) (Track, error) {
	if t.Status != "deferred" {
		return t, nil
	}
	if s.Cache == nil {
		return t, fs.ErrPermission
	}
	c := s.Cache
	c.mu.Lock()
	key := s.cacheKey(t)
	if old := c.entries[key]; old != nil {
		c.mu.Unlock()
		return old.track, s.verifyObject(pin, old.source)
	}
	defer c.mu.Unlock()
	items, e := sourceList(pin, files)
	if e != nil {
		return t, e
	}
	for _, a := range items {
		if a.ID != t.ID {
			continue
		}
		file, ok := files[a.Path]
		if !ok || a.SHA256 != file.SHA256 || file.SHA256 != t.Revision {
			return t, fs.ErrInvalid
		}
		if file.Size > 32<<20 {
			t.Status, t.Reason = "source_too_large", "SOURCE_TOO_LARGE"
			return t, nil
		}
		raw, e := sealed(pin, a.Path, file, 32<<20)
		if e != nil {
			return t, e
		}
		rendered, parts, e := render(context.Background(), t, raw, file.SHA256, math.MaxInt64)
		if e != nil || rendered.Status != "ready" {
			return rendered, e
		}
		size := len(parts["data"]) + len(parts["index"]) + len(parts["provenance"])
		t.DataSize, t.IndexSize = rendered.DataSize, rendered.IndexSize
		t.Anchors, t.Pairs, t.Region, t.Score = rendered.Anchors, rendered.Pairs, rendered.Region, rendered.Score
		if c.entries == nil {
			c.entries = map[string]*cacheEntry{}
		}
		for c.size+size > 64<<20 || len(c.entries) >= 128 {
			oldest := ""
			for k, v := range c.entries {
				if oldest == "" || v.used.Before(c.entries[oldest].used) {
					oldest = k
				}
			}
			c.size -= c.entries[oldest].size
			delete(c.entries, oldest)
		}
		t.Status, t.Reason = "cache_only", ""
		c.entries[key] = &cacheEntry{Object{a.Path, file.SHA256, file.Size}, t, parts, size, time.Now()}
		c.size += size
		return t, nil
	}
	return t, fs.ErrNotExist
}
func (s *Server) Summary(pin *bundle.Pin, t Track, chrom string, a, b int) (map[string]any, error) {
	out := map[string]any{"ok": true, "kind": t.Kind, "records": nil, "truncated": false, "complete": false, "detail": t.Status, "issues": []any{}}
	if !chromID.MatchString(chrom) || a < 0 || b <= a || b > 1<<29 {
		return nil, fs.ErrInvalid
	}
	var data io.ReadSeeker
	var index io.Reader
	c, err := s.cached(pin, t)
	if err != nil {
		return nil, err
	}
	if c != nil {
		data = bytes.NewReader(c.parts["data"])
		index = bytes.NewReader(c.parts["index"])
	} else if t.Status == "ready" && strings.HasSuffix(t.Index, ".tbi") {
		if *t.IndexSize > 16<<20 {
			return nil, fs.ErrInvalid
		}
		idx, e := s.openVerified(pin, Object{t.Index, t.IndexHash, *t.IndexSize})
		if e != nil {
			return nil, e
		}
		defer func() { _ = idx.Close() }()
		f, e := s.openVerified(pin, Object{t.Data, t.DataHash, *t.DataSize})
		if e != nil {
			return nil, e
		}
		defer func() { _ = f.Close() }()
		data, index = f, idx
	} else {
		return out, nil
	}
	n, e := countRegion(data, index, chrom, a, b)
	if e != nil {
		return nil, e
	}
	out["records"], out["truncated"], out["complete"], out["detail"] = min(n, 100000), n > 100000, n <= 100000, "overlapping display records"
	return out, nil
}
func (e *cacheEntry) serve(w http.ResponseWriter, r *http.Request, part string) {
	b, ok := e.parts[part]
	if !ok {
		http.NotFound(w, r)
		return
	}
	w.Header().Set("ETag", strconv.Quote(fmt.Sprintf("%x", sha256.Sum256(b))))
	w.Header().Set("Content-Type", "application/octet-stream")
	http.ServeContent(w, r, part, time.Time{}, bytes.NewReader(b))
}
