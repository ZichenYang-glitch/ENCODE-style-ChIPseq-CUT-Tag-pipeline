package track

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"net/http"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Server struct {
	Cache      *Cache
	store      *bundle.Store
	db, volume *safefs.Root
	run        string
}

func New(db, volume *safefs.Root, run string) (*Server, error) {
	store, e := bundle.New(db, volume, run)
	if e != nil {
		return nil, e
	}
	return &Server{store: store, db: db, volume: volume, run: run}, nil
}

// Stage 1 stores additional inventory documents as manifest members. Accept
// both that encoding and inline S3 tracks, authenticated by the pinned manifest.
func (s *Server) inventory(pin *bundle.Pin, g string) (*Inventory, error) {
	f, e := s.volume.Read("runs/" + s.run + "/generations/" + g + "/manifest.json")
	if e != nil {
		return nil, e
	}
	defer func() { _ = f.Close() }()
	b, e := io.ReadAll(io.LimitReader(f, (32<<20)+1))
	if e != nil || len(b) > 32<<20 || !json.Valid(b) {
		return nil, errors.New("invalid manifest")
	}
	// The durable control-volume publication record binds these exact bytes.
	receipt, e := s.db.Read("locks/" + s.run + "/publish-" + g)
	if e != nil {
		return nil, e
	}
	defer func() { _ = receipt.Close() }()
	var published struct{ Manifest string }
	if e := json.NewDecoder(io.LimitReader(receipt, 4096)).Decode(&published); e != nil || published.Manifest != fmt.Sprintf("%x", sha256.Sum256(b)) {
		return nil, errors.New("manifest differs from publication record")
	}
	var m struct {
		Version string                 `json:"schema_version"`
		Files   map[string]bundle.File `json:"files"`
		Tracks  json.RawMessage        `json:"tracks"`
	}
	if e = json.Unmarshal(b, &m); e != nil || m.Version != "1.0" {
		return nil, errors.New("invalid manifest")
	}
	if len(m.Tracks) > 0 {
		if _, ambiguous := m.Files["track-inventory.json"]; ambiguous {
			return nil, errors.New("ambiguous track inventory")
		}
		b, e = json.Marshal(map[string]any{"schema_version": m.Version, "tracks": m.Tracks})
		if e != nil {
			return nil, e
		}
	} else {
		expected, ok := m.Files["track-inventory.json"]
		if !ok {
			b, e = historical(pin, g, m.Files)
			if e != nil {
				return nil, e
			}
		} else {
			if expected.Size > MaxInventory {
				return nil, errors.New("track inventory too large")
			}
			catalog, e := pin.Open("track-inventory.json")
			if e != nil {
				return nil, e
			}
			defer func() { _ = catalog.Close() }()
			b, e = io.ReadAll(io.LimitReader(catalog, MaxInventory+1))
			if e != nil || int64(len(b)) != expected.Size || fmt.Sprintf("%x", sha256.Sum256(b)) != expected.SHA256 {
				return nil, errors.New("track inventory digest mismatch")
			}
		}
	}
	inv, e := Parse(bytes.NewReader(b), g)
	if e != nil {
		return nil, e
	}
	for _, parts := range inv.entries {
		for _, part := range parts {
			file, ok := m.Files[part.Path]
			if !ok || file.Size != part.Size || file.SHA256 != part.SHA256 {
				return nil, errors.New("track identity differs from manifest")
			}
		}
	}
	return inv, nil
}

// Serve is called after authorization. Both metadata and selected bytes are
// opened under one generation pin, held until the final response write returns.
func (s *Server) Serve(w http.ResponseWriter, r *http.Request, generation, artifact, part string) {
	if r.Method != http.MethodGet && r.Method != http.MethodHead {
		w.Header().Set("Allow", "GET, HEAD")
		w.WriteHeader(405)
		return
	}
	pin, e := s.store.Pin(generation)
	if e != nil {
		serveError(w, e)
		return
	}
	defer func() { _ = pin.Close() }()
	inventory, e := s.inventory(pin, generation)
	if e != nil {
		serveError(w, e)
		return
	}
	for _, t := range inventory.Tracks() {
		if t.ID == artifact {
			if cached := s.Cache.get(s.cacheKey(t)); cached != nil {
				cached.serve(w, r, part)
				return
			}
			break
		}
	}
	obj, ok := inventory.Lookup(artifact, part)
	if !ok {
		w.WriteHeader(404)
		return
	}
	var f *bundle.Reader
	for key, member := range inventory.entries[artifact] {
		reader, err := pin.Open(member.Path)
		if err != nil {
			serveError(w, err)
			return
		}
		defer func() { _ = reader.Close() }()
		st, err := reader.Stat()
		if err != nil || st.Size() != member.Size {
			w.WriteHeader(500)
			return
		}
		hash := sha256.New()
		size, err := io.Copy(hash, reader)
		if err != nil || size != member.Size || fmt.Sprintf("%x", hash.Sum(nil)) != member.SHA256 {
			w.WriteHeader(500)
			return
		}
		if key == part {
			f = reader
		}
	}
	tag := strconv.Quote(obj.SHA256)
	h := w.Header()
	h.Set("ETag", tag)
	h.Set("Accept-Ranges", "bytes")
	h.Set("Content-Type", "application/octet-stream")
	h.Set("X-Content-Type-Options", "nosniff")
	start, end, status := int64(0), obj.Size-1, 200
	if ranges := r.Header.Values("Range"); len(ranges) > 0 && (r.Header.Get("If-Range") == "" || r.Header.Get("If-Range") == tag) {
		var ok bool
		start, end, ok = parseRange(ranges[0], obj.Size)
		if len(ranges) != 1 || !ok {
			h.Set("Content-Range", fmt.Sprintf("bytes */%d", obj.Size))
			w.WriteHeader(416)
			return
		}
		status = 206
		h.Set("Content-Range", fmt.Sprintf("bytes %d-%d/%d", start, end, obj.Size))
	}
	length := end - start + 1
	h.Set("Content-Length", strconv.FormatInt(length, 10))
	w.WriteHeader(status)
	if r.Method == http.MethodGet {
		_, _ = io.CopyN(w, io.NewSectionReader(f, start, length), length)
	}
}
func serveError(w http.ResponseWriter, e error) {
	var gone *bundle.ErrArtifactGone
	switch {
	case errors.As(e, &gone):
		w.WriteHeader(410)
	case errors.Is(e, fs.ErrInvalid), errors.Is(e, fs.ErrNotExist):
		w.WriteHeader(404)
	default:
		w.WriteHeader(500)
	}
}
func number(s string) (int64, bool) {
	if s == "" || strings.Trim(s, "0123456789") != "" {
		return 0, false
	}
	n, e := strconv.ParseInt(s, 10, 64)
	return n, e == nil
}
func parseRange(header string, size int64) (int64, int64, bool) {
	spec, ok := strings.CutPrefix(header, "bytes=")
	left, right, cut := strings.Cut(spec, "-")
	if !ok || !cut || size <= 0 {
		return 0, 0, false
	}
	if left == "" {
		n, ok := number(right)
		return size - min(n, size), size - 1, ok && n > 0
	}
	first, ok := number(left)
	if !ok || first >= size {
		return 0, 0, false
	}
	if right == "" {
		return first, size - 1, true
	}
	last, ok := number(right)
	return first, last, ok && last >= first && last < size
}
