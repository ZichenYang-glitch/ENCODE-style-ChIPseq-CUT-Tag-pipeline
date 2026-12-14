package track

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"net/http"
	"slices"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

type Server struct {
	Cache  *Cache
	store  *bundle.Store
	run    string
	claims bundle.ClaimReader
}

func New(store *bundle.Store, run string, cache *Cache, claims bundle.ClaimReader) *Server {
	return &Server{store: store, run: run, Cache: cache, claims: claims}
}

// Stage 1 stores additional inventory documents as manifest members. Accept
// both that encoding and inline S3 tracks, authenticated by the pinned manifest.
func readInventory(pin *bundle.Pin, g string, m bundle.Manifest) (*Inventory, error) {
	list, e := sourceList(pin, m.Files)
	if e != nil {
		return nil, bundle.ErrInventory
	}
	var b []byte
	if expected, ok := m.Files["track-inventory.json"]; ok {
		b, e = sealed(pin, "track-inventory.json", expected, MaxInventory)
		if errors.Is(e, fs.ErrInvalid) {
			return nil, errors.New("track inventory integrity error")
		}
	} else if len(m.Tracks) == 0 {
		b, e = historical(list, g, m.Files)
	}
	if e != nil {
		return nil, e
	}
	inv, e := CheckInventory(m, g, b)
	if e != nil {
		return nil, e
	}
	inv.artifacts = list
	if len(m.Tracks) == 0 {
		return inv, nil
	}
	tracks := inv.Tracks()
	paired := slices.ContainsFunc(tracks, func(t Track) bool { return t.Converter == "native-bai" })
	isDisplay := func(t Track) bool { return t.Converter == "bedpe-longrange-v1" || t.Converter == "bed-bgzip-tabix-v1" }
	displays := slices.ContainsFunc(tracks, isDisplay)
	if paired {
		const name = "result-contract.json"
		contract, err := sealed(pin, name, m.Files[name], 32<<20)
		if err != nil || bundle.CheckTrackPairs(contract, list, tracks) != nil {
			return nil, bundle.ErrInventory
		}
	}
	if !displays {
		return inv, nil
	}
	sources := map[string]bundle.PruneTarget{}
	for _, a := range list {
		sources[a.ID] = a.PruneTarget
	}
	for _, t := range tracks {
		if !isDisplay(t) {
			continue
		}
		a := sources[t.ID]
		f, ok := m.Files[a.Path]
		if !ok || a.Role != t.Role || a.SHA256 != t.Revision || f.SHA256 != a.SHA256 {
			return nil, errors.New("track source mismatch")
		}
		inv.sources[t.ID] = Object{a.Path, f.SHA256, f.Size}
	}
	return inv, nil
}

// CheckInventory checks both inline and standalone inventories against one
// authenticated manifest. The offline verifier has no control volume or pin.
func CheckInventory(m bundle.Manifest, g string, b []byte) (*Inventory, error) {
	if len(m.Tracks) > 0 {
		if _, ambiguous := m.Files["track-inventory.json"]; ambiguous {
			return nil, errors.New("ambiguous track inventory")
		}
		var err error
		b, err = json.Marshal(map[string]any{"schema_version": m.Version, "tracks": m.Tracks})
		if err != nil {
			return nil, err
		}
	}
	inv, e := Parse(bytes.NewReader(b), g)
	if e != nil {
		return nil, e
	}
	claimed := map[string]bool{}
	for _, parts := range inv.entries {
		for _, part := range parts {
			file, ok := m.Files[part.Path]
			if !ok || file.Size != part.Size || file.SHA256 != part.SHA256 {
				return nil, errors.New("track identity differs from manifest")
			}
			claimed[part.Path] = true
		}
	}
	for name := range m.Files {
		if strings.HasPrefix(name, "tracks/") && !claimed[name] {
			return nil, errors.New("unclaimed track member")
		}
	}
	return inv, nil
}

func (s *Server) openVerified(pin *bundle.Pin, o Object) (*bundle.Reader, error) {
	f, err := pin.Open(o.Path)
	if err != nil {
		return nil, err
	}
	if err := s.store.Verified.Verify(f, bundle.File{SHA256: o.SHA256, Size: o.Size}); err != nil {
		_ = f.Close()
		return nil, bundle.ErrInventory
	}
	return f, nil
}

func (s *Server) verifyObject(pin *bundle.Pin, o Object) error {
	f, err := s.openVerified(pin, o)
	if err != nil {
		return err
	}
	return f.Close()
}

// The URL names only the source. Resolve all original paths in this track
// against the sealed catalog, including an index owned by another artifact.
func (i *Inventory) selected(t Track) ([]bundle.PruneTarget, error) {
	paths := map[string]bool{}
	for _, o := range i.entries[t.ID] {
		if strings.HasPrefix(o.Path, "results/") {
			paths[o.Path] = true
		}
	}
	var selected []bundle.PruneTarget
	found := false
	for _, a := range i.artifacts {
		if a.ID != t.ID && !paths[a.Path] {
			continue
		}
		if a.ID == t.ID {
			if found || a.Role != t.Role || strings.HasPrefix(t.Data, "results/") && t.Data != a.Path {
				return nil, bundle.ErrInventory
			}
			found = true
		}
		selected = append(selected, a.PruneTarget)
		delete(paths, a.Path)
	}
	if !found || len(paths) > 0 {
		return nil, bundle.ErrInventory
	}
	return selected, nil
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
	m, seal, e := s.store.PublishedManifest(generation)
	if e != nil {
		serveError(w, e)
		return
	}
	inv, e := readInventory(pin, generation, m)
	if e != nil {
		serveError(w, e)
		return
	}
	var absent map[string]bool
	for _, t := range inv.Tracks() {
		if t.ID == artifact {
			targets, err := inv.selected(t)
			if err == nil {
				absent, err = pin.CheckSelected(m, seal.Manifest, s.claims, targets...)
			}
			if err != nil {
				serveError(w, err)
				return
			}
			cached, err := s.cached(pin, t)
			if err != nil {
				w.WriteHeader(500)
				return
			}
			if cached != nil {
				cached.serve(w, r, part)
				return
			}
			if source, ok := inv.sources[t.ID]; ok && s.verifyObject(pin, source) != nil {
				w.WriteHeader(500)
				return
			}
			break
		}
	}
	obj, ok := inv.Lookup(artifact, part)
	if !ok {
		w.WriteHeader(404)
		return
	}
	var f *bundle.Reader
	for key, member := range inv.entries[artifact] {
		if absent[member.Path] {
			continue
		}
		reader, err := s.openVerified(pin, member)
		if err != nil {
			serveError(w, bundle.ErrInventory)
			return
		}
		defer func() { _ = reader.Close() }()
		if key == part {
			f = reader
		}
	}
	// A missing or changed survivor overrides a valid peer tombstone.
	if len(absent) != 0 {
		serveError(w, &bundle.ErrArtifactGone{Code: "ARTIFACT_PRUNED", Generation: generation})
		return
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
		w.Header().Set("Content-Type", "application/json")
		w.WriteHeader(410)
		_ = json.NewEncoder(w).Encode(map[string]any{"ok": false, "code": gone.Code, "issues": []map[string]string{{"code": gone.Code, "message": gone.Code, "severity": "error"}}})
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
