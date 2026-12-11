package track

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"net/http"
	"strconv"
	"strings"
	"sync"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

type cacheEntry struct {
	track Track
	parts map[string][]byte
	size  int
	used  time.Time
}
type Cache struct {
	verified map[syscall.Stat_t]string
	mu       sync.Mutex
	entries  map[string]*cacheEntry
	size     int
}

func (c *Cache) get(key string) *cacheEntry {
	if c == nil {
		return nil
	}
	c.mu.Lock()
	defer c.mu.Unlock()
	e := c.entries[key]
	if e != nil {
		e.used = time.Now()
	}
	return e
}
func (s *Server) cacheKey(t Track) string {
	return strings.Join([]string{s.run, t.Generation, t.ID, t.Revision, t.Converter}, "/")
}

type artifact struct{ ID, Role, Path, SHA256 string }

func sourceList(pin *bundle.Pin, files map[string]bundle.File) ([]artifact, error) {
	file, ok := files["artifacts.json"]
	if !ok {
		return nil, fs.ErrNotExist
	}
	raw, e := sealed(pin, "artifacts.json", file, 16<<20)
	if e != nil {
		return nil, e
	}
	var doc struct{ Artifacts []artifact }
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
func historical(pin *bundle.Pin, g string, files map[string]bundle.File) ([]byte, error) {
	items, e := sourceList(pin, files)
	if e != nil {
		return nil, e
	}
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
func (s *Server) Catalog(pin *bundle.Pin, g string) ([]Track, error) {
	inv, e := s.inventory(pin, g)
	if e != nil {
		return nil, e
	}
	tracks := inv.Tracks()
	for i, t := range tracks {
		if c := s.Cache.get(s.cacheKey(t)); c != nil {
			tracks[i] = c.track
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
	defer c.mu.Unlock()
	key := s.cacheKey(t)
	if old := c.entries[key]; old != nil {
		return old.track, nil
	}
	items, e := sourceList(pin, files)
	if e != nil {
		return t, e
	}
	for _, a := range items {
		if a.ID != t.ID {
			continue
		}
		file, ok := files[a.Path]
		if !ok || a.SHA256 != file.SHA256 {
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
		var reader io.Reader = bytes.NewReader(raw)
		if bytes.HasPrefix(raw, []byte{31, 139}) {
			gz, e := gzip.NewReader(reader)
			if e != nil {
				return t, e
			}
			defer func() { _ = gz.Close() }()
			reader = gz
		}
		limited := &io.LimitedReader{R: reader, N: (256 << 20) + 1}
		lines := bufio.NewScanner(limited)
		lines.Buffer(make([]byte, 4096), 65536)
		var rows []interval
		var pairs int64
		for lines.Scan() {
			line := lines.Text()
			if line == "" || strings.HasPrefix(line, "#") || strings.HasPrefix(line, "track ") || strings.HasPrefix(line, "browser ") {
				continue
			}
			cols := strings.Split(line, "\t")
			r, e := parseInterval(cols)
			if e == nil && t.Format == "bedpe" {
				var mate interval
				mate, e = parseInterval(cols[3:])
				if e == nil {
					left, right := r, mate
					r.text += fmt.Sprintf("\t%s:%d-%d,1", right.chrom, right.start, right.end)
					if left != right {
						mate.text += fmt.Sprintf("\t%s:%d-%d,1", left.chrom, left.start, left.end)
						rows = append(rows, mate)
					}
					pairs++
				}
			} else if e == nil {
				r.text = line
			}
			if errors.Is(e, errCoordinateRange) {
				t.Status, t.Reason = "unindexable", errCoordinateRange.Error()
				return t, nil
			}
			if e != nil {
				return t, e
			}
			rows = append(rows, r)
			if len(rows) > 2000000 {
				t.Status, t.Reason = "source_too_large", "ROW_LIMIT"
				return t, nil
			}
		}
		if e := lines.Err(); e != nil {
			return t, e
		}
		if limited.N == 0 {
			t.Status, t.Reason = "source_too_large", "EXPANSION_LIMIT"
			return t, nil
		}
		data, index, e := encodeIntervals(rows)
		if e != nil {
			return t, e
		}
		count := int64(len(rows))
		t.Anchors = &count
		if t.Format == "bedpe" {
			t.Pairs = &pairs
		}
		provenance, e := json.Marshal(map[string]any{"source_generation": t.Generation, "source_revision": t.Revision, "source_sha256": file.SHA256, "converter_id": t.Converter, "anchor_row_count": count, "pair_count": t.Pairs})
		if e != nil {
			return t, e
		}
		parts := map[string][]byte{"data": data, "index": index, "provenance": provenance}
		size := len(data) + len(index) + len(provenance)
		if size > 64<<20 {
			t.Status, t.Reason = "source_too_large", "CACHE_LIMIT"
			return t, nil
		}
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
		dataSize, indexSize := int64(len(data)), int64(len(index))
		t.DataSize, t.IndexSize = &dataSize, &indexSize
		t.Status, t.Reason = "cache_only", ""
		c.entries[key] = &cacheEntry{t, parts, size, time.Now()}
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
	if c := s.Cache.get(s.cacheKey(t)); c != nil {
		data = bytes.NewReader(c.parts["data"])
		index = bytes.NewReader(c.parts["index"])
	} else if t.Status == "ready" && strings.HasSuffix(t.Index, ".tbi") {
		idx, e := sealed(pin, t.Index, bundle.File{Size: *t.IndexSize, SHA256: t.IndexHash}, 16<<20)
		if e != nil {
			return nil, e
		}
		index = bytes.NewReader(idx)
		f, e := pin.Open(t.Data)
		if e != nil {
			return nil, e
		}
		defer func() { _ = f.Close() }()
		if e = s.verifyMember(f, Object{t.Data, t.DataHash, *t.DataSize}); e != nil {
			return nil, e
		}
		data = f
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

// Verify the pinned inode on its first indexed read. Mutation changes ctime,
// and replacement changes inode, so subsequent seeks can reuse the receipt.
func (s *Server) verifyMember(f *bundle.Reader, obj Object) error {
	st, e := f.Stat()
	if e != nil {
		return e
	}
	key := *st.Sys().(*syscall.Stat_t)
	if st.Size() != obj.Size {
		return fs.ErrInvalid
	}
	key.Atim = syscall.Timespec{}
	c := s.Cache
	if c != nil {
		c.mu.Lock()
		match := c.verified[key] == obj.SHA256
		c.mu.Unlock()
		if match {
			return nil
		}
	}
	h := sha256.New()
	if _, e = io.Copy(h, io.NewSectionReader(f, 0, st.Size())); e != nil {
		return e
	}
	if fmt.Sprintf("%x", h.Sum(nil)) != obj.SHA256 {
		return fs.ErrInvalid
	}
	if c != nil {
		c.mu.Lock()
		defer c.mu.Unlock()
		if c.verified == nil || len(c.verified) >= 128 {
			c.verified = map[syscall.Stat_t]string{}
		}
		c.verified[key] = obj.SHA256
	}
	return nil
}
