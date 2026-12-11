package httpapi

import (
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
	"io"
	"io/fs"
	"net/http"
	"strconv"
	"time"
)

func member(p *bundle.Pin, name string) ([]byte, error) {
	f, e := p.Open(name)
	if e != nil {
		return nil, e
	}
	defer func() { _ = f.Close() }()
	raw, e := io.ReadAll(io.LimitReader(f, (16<<20)+1))
	if len(raw) > 16<<20 {
		return nil, errors.New("oversized generation metadata")
	}
	return raw, e
}
func (s *server) result(w http.ResponseWriter, r *http.Request, p run.Principal, op string, body object) (any, error) {
	id := r.PathValue("run_id")
	g := r.PathValue("generation_id")
	if op == "prepareRunBrowserTrack" {
		if !exact(body, "generation", "revision") || !identifier.MatchString(str(body["generation"])) || !identifier.MatchString(str(body["revision"])) {
			return nil, invalid
		}
		g = str(body["generation"])
	}
	if g == "" {
		g = r.PathValue("generation")
	}
	if g == "" {
		g = r.URL.Query().Get("generation_id")
	}
	if g == "" {
		st, e := s.state(r.Context(), id)
		if e != nil {
			return nil, e
		}
		g = st.Generation
	}
	if !identifier.MatchString(g) {
		return nil, fs.ErrNotExist
	}
	art := r.PathValue("artifact_id")
	release, e := s.pin(r.Context(), p, id, g, art)
	if e != nil {
		return nil, e
	}
	defer release()
	if len(r.Header.Values("Authorization")) == 0 && (op == "getRunBrowserSession" || op == "readRunBrowserTrackBytes" || op == "headRunBrowserTrackBytes") {
		key := pack.Digest([]byte(p.Session + "/" + id + "/" + g))
		if e := s.Store.PinGeneration(r.Context(), p, run.Pin{ID: key, Holder: p.Session, Run: id, Generation: g, Kind: "session", Until: time.Now().Add(time.Minute)}); e != nil {
			return nil, e
		}
	}
	if op == "readRunBrowserTrackBytes" || op == "headRunBrowserTrackBytes" {
		t, e := s.Tracks(id)
		if e != nil {
			return nil, e
		}
		t.Serve(w, r, g, art, r.PathValue("file_token"))
		return nil, nil
	}
	b, e := s.Bundle(id)
	if e != nil {
		return nil, e
	}
	pin, e := b.Pin(g)
	if e != nil {
		return nil, e
	}
	defer func() { _ = pin.Close() }()
	raw, e := member(pin, "bundle.json")
	if e != nil {
		return nil, e
	}
	var meta pack.BundleHandoff
	if json.Unmarshal(raw, &meta) != nil || meta.Run != id || meta.Generation != g {
		return nil, errors.New("generation identity mismatch")
	}
	out := object{"run_id": id, "generation_id": g, "attempt_id": meta.Attempt}
	manifest, digest, e := s.Manifest(id, g)
	if e != nil {
		return nil, e
	}
	if manifest.Files["bundle.json"].SHA256 != pack.Digest(raw) {
		return nil, errors.New("bundle seal mismatch")
	}
	out["manifest_sha256"] = digest
	switch op {
	case "getRunGenerationHandoff":
		out["bundle_json"], out["bundle_json_sha256"] = string(raw), pack.Digest(raw)
		out["consumers"] = []object{{"consumer_id": "verify", "display_name": "Verify generation", "argv": []string{"helixweave", "bundle", "verify", "<generation-dir>"}}}
		out["issues"] = []any{}
	case "getRunBrowserSession", "prepareRunBrowserTrack", "summarizeRunBrowserTrackRegion":
		ts, e := s.Tracks(id)
		if e != nil {
			return nil, e
		}
		tracks, e := ts.Catalog(pin, g)
		if e != nil {
			return nil, e
		}
		if op != "getRunBrowserSession" {
			for _, t := range tracks {
				if t.ID != art {
					continue
				}
				if op == "prepareRunBrowserTrack" {
					if t.Revision != body["revision"] {
						return nil, run.ErrConflict
					}
					v, e := ts.Prepare(pin, t, manifest.Files)
					return object{"ok": true, "run_id": id, "track": trackView(id, v)}, e
				}
				if t.Revision != r.PathValue("revision") {
					return nil, run.ErrConflict
				}
				q := r.URL.Query()
				a, e := strconv.Atoi(q.Get("start"))
				b, f := strconv.Atoi(q.Get("end"))
				if e != nil || f != nil {
					return nil, invalid
				}
				v, e := ts.Summary(pin, t, q.Get("chrom"), a, b)
				if errors.Is(e, fs.ErrInvalid) {
					return nil, invalid
				}
				return v, e
			}
			return nil, fs.ErrNotExist
		}
		out["workflow_id"], out["artifact_generation"], out["reference"], out["issues"] = meta.Pack.ID, g, meta.Reference, []any{}
		rows := make([]object, 0, len(tracks))
		for _, t := range tracks {
			rows = append(rows, trackView(id, t))
		}
		out["tracks"], out["ok"], out["unavailable"], out["draw_record_limit"] = rows, true, []any{}, 100000
	default:
		name, key := "artifacts.json", "artifacts"
		if op == "listRunQcMetrics" {
			name, key = "qc.json", "metrics"
		}
		data, e := member(pin, name)
		if e != nil {
			return nil, e
		}
		if pack.Digest(data) != meta.Documents[name].SHA {
			return nil, errors.New("document digest mismatch")
		}
		var doc map[string]json.RawMessage
		if json.Unmarshal(data, &doc) != nil || doc[key] == nil {
			return nil, errors.New("invalid result inventory")
		}
		if art == "" {
			out[key] = doc[key]
			return out, nil
		}
		var entries []object
		if json.Unmarshal(doc[key], &entries) != nil {
			return nil, errors.New("invalid artifact")
		}
		for _, a := range entries {
			if a["id"] != art {
				continue
			}
			f, e := pin.Open(str(a["path"]))
			if e != nil {
				return nil, e
			}
			defer func() { _ = f.Close() }()
			if op == "getRunArtifact" {
				out["artifact"] = a
				return out, nil
			}
			expected, ok := manifest.Files[str(a["path"])]
			hash := sha256.New()
			n, e := io.Copy(hash, f)
			if !ok || e != nil || n != expected.Size || hex.EncodeToString(hash.Sum(nil)) != expected.SHA256 || expected.SHA256 != str(a["sha256"]) {
				return nil, errors.New("artifact seal mismatch")
			}
			w.Header().Set("Content-Type", "application/octet-stream")
			w.Header().Set("Content-Disposition", "attachment")
			http.ServeContent(w, r, art, time.Time{}, f)
			return nil, nil
		}
		return nil, fs.ErrNotExist
	}
	return out, nil
}

func trackView(id string, t track.Track) object {
	base := "/api/v1/runs/" + id + "/browser-tracks/" + t.ID
	v := object{"artifact_id": t.ID, "name": t.ID, "label": t.ID, "revision": t.Revision, "source_revision": t.Revision, "source_generation": t.Generation, "role": t.Role, "kind": t.Kind, "preparation": t.Status, "status": t.Status, "reason_code": t.Reason, "converter_id": t.Converter, "content_format": t.Format, "coordinate_convention": t.Coordinates, "suggested_region": t.Region, "pair_count": t.Pairs, "anchor_row_count": t.Anchors, "score_meaning": t.Score, "content_path": nil, "index_path": nil}
	if t.Status == "ready" || t.Status == "cache_only" {
		v["content_path"] = base + "/bytes/" + t.Generation + "/data"
		if t.Index != "" || t.Status == "cache_only" {
			v["index_path"] = base + "/bytes/" + t.Generation + "/index"
		}
		v["region_summary_path"] = base + "/region-summary/" + t.Generation + "/" + t.Revision
	}
	return v
}
