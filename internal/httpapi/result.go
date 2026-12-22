package httpapi

import (
	"cmp"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
	"io"
	"io/fs"
	"maps"
	"net/http"
	"path"
	"slices"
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
		if _, given := body["revision"]; given {
			if !exact(body, "generation_id", "revision") || !identifier.MatchString(str(body["revision"])) {
				return nil, invalid
			}
		} else if !exact(body, "generation_id") {
			return nil, invalid
		}
		if !identifier.MatchString(str(body["generation_id"])) {
			return nil, invalid
		}
		g = str(body["generation_id"])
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
	trackBytes := op == "readRunBrowserTrackBytes" || op == "headRunBrowserTrackBytes"
	single := op == "getRunArtifact" || op == "downloadRunArtifact"
	release, e := s.pin(r.Context(), p, id, g, art, trackBytes || single)
	if e != nil {
		return nil, e
	}
	defer release()
	sessionID := pack.Digest([]byte(p.Session + "/" + id + "/" + g))
	if len(r.Header.Values("Authorization")) == 0 && (op == "getRunBrowserSession" || trackBytes) {
		if e := s.Store.PinGeneration(r.Context(), p, run.Pin{ID: sessionID, Holder: p.Session, Run: id, Generation: g, Kind: "session", Until: time.Now().Add(time.Minute)}); e != nil {
			return nil, e
		}
	}
	b, e := s.Bundle(id)
	if e != nil {
		return nil, e
	}
	readClaims := func(digest string, targets []bundle.PruneTarget) (map[string]string, error) {
		selected := make([]run.Artifact, len(targets))
		for i, a := range targets {
			selected[i] = run.Artifact{ID: a.ID, Path: a.Path, Role: a.Role, Size: a.Size, SHA: a.SHA256}
		}
		return s.Store.Pruned(r.Context(), p, id, g, digest, selected...)
	}
	if trackBytes {
		track.New(b, id, s.TrackCache, readClaims).Serve(w, r, g, art, r.PathValue("file_token"))
		return nil, nil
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
	manifest, seal, e := b.PublishedManifest(g)
	if e != nil {
		return nil, e
	}
	if manifest.Files["bundle.json"] != (bundle.File{Size: int64(len(raw)), SHA256: pack.Digest(raw)}) {
		return nil, errors.New("bundle seal mismatch")
	}
	digest := seal.Manifest
	out["manifest_sha256"] = digest
	var claims map[string]string
	var absent map[string]bool
	if !single {
		claims, e = readClaims(digest, nil)
		if e != nil {
			return nil, e
		}
		if len(claims) > 0 || len(meta.Handoffs) > 0 && (op == "getRunGenerationHandoff" || op == "listRunQcMetrics") {
			absent, e = pin.CheckClaims(manifest, digest, claims, true)
			if e != nil {
				return nil, e
			}
		}
		if len(claims) > 0 {
			out["pruned_artifact_ids"] = slices.Sorted(maps.Keys(claims))
			for i, profile := range meta.Handoffs {
				if profile.Status == "ready" && slices.ContainsFunc(profile.Members, func(id string) bool { return claims[id] != "" }) {
					meta.Handoffs[i] = pack.Profile{Profile: profile.Profile, Status: "blocked", Reasons: []string{"ARTIFACT_PRUNED"}}
				}
			}
		}
	}
	switch op {
	case "getRunGenerationHandoff":
		if values, ok := r.URL.Query()["include_sample_annotations"]; ok {
			if len(values) != 1 || (values[0] != "true" && values[0] != "false") {
				return nil, invalid
			}
			if values[0] == "true" {
				notes, err := s.sampleAnnotations(r.Context(), p, meta.Pack.ID, id)
				if err != nil {
					return nil, err
				}
				out["sample_annotations"] = notes
			}
		}
		out["bundle_json"], out["bundle_json_sha256"] = string(raw), pack.Digest(raw)
		out["consumers"] = []object{{"consumer_id": "verify", "display_name": "Verify generation", "argv": []string{"helixweave", "bundle", "verify", "<generation-dir>"}}}
		out["issues"] = []any{}
		out["handoffs"] = meta.Handoffs
		if len(claims) > 0 {
			out["issues"] = []object{{"code": "ARTIFACT_PRUNED", "severity": "warning", "message": "Some sealed members were pruned. Check current handoffs before use."}}
		}
	case "getRunBrowserSession", "prepareRunBrowserTrack", "summarizeRunBrowserTrackRegion":
		ts := track.New(b, id, s.TrackCache, readClaims)
		tracks, e := ts.Catalog(pin, g, absent)
		if e != nil {
			return nil, e
		}
		unavailable := []object{}
		tracks = slices.DeleteFunc(tracks, func(t track.Track) bool {
			if claims[t.ID] != "" || absent[t.Data] || absent[t.Index] {
				unavailable = append(unavailable, object{"artifact_id": t.ID, "reason_code": "ARTIFACT_PRUNED"})
				return true
			}
			return false
		})
		if op != "getRunBrowserSession" {
			for _, item := range unavailable {
				if item["artifact_id"] == art {
					return nil, run.ErrPruned
				}
			}
			for _, t := range tracks {
				if t.ID != art {
					continue
				}
				if op == "prepareRunBrowserTrack" {
					if body["revision"] != nil && t.Revision != body["revision"] {
						return nil, run.ErrConflict
					}
					v, e := ts.Prepare(pin, t, manifest.Files)
					return trackView(id, v), e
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
				if e == nil {
					v["generation_id"] = g
					v["bins"] = []int{}
					if n, ok := v["records"].(int); ok {
						v["bins"] = []int{n}
					}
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
		out["session_id"] = sessionID
		out["tracks"], out["ok"], out["unavailable"], out["draw_record_limit"] = rows, true, unavailable, 100000
	default:
		catalog, e := sealedDocument(pin, meta, "artifacts.json")
		if e != nil {
			return nil, e
		}
		if op == "listRunQcMetrics" {
			return qcView(pin, meta, catalog, out)
		}
		entries, ok := catalog["artifacts"].([]any)
		if !ok {
			return nil, errors.New("invalid artifact inventory")
		}
		if op == "listRunArtifacts" {
			entries, out["next_cursor"], e = artifactPage(r, entries)
			if e != nil {
				return nil, e
			}
		}
		for _, raw := range entries {
			a, ok := raw.(object)
			if !ok {
				return nil, errors.New("invalid artifact")
			}
			a["generation_id"], a["artifact_id"], a["filename"] = g, a["id"], path.Base(str(a["path"]))
			if claims[str(a["id"])] != "" {
				a["availability"] = "pruned"
			} else {
				a["availability"] = "present"
			}
			a["protocol"] = cmp.Or(str(a["protocol"]), str(a["assay_protocol"]), "unknown")
			for _, key := range []string{"entity_level", "unit", "scaling"} {
				a[key] = cmp.Or(str(a[key]), "unknown")
			}
			if a["id"] != art {
				continue
			}
			name := str(a["path"])
			expected, ok := manifest.Files[name]
			if !ok || expected.SHA256 != str(a["sha256"]) {
				return nil, bundle.ErrInventory
			}
			target := bundle.PruneTarget{ID: art, Path: name, Role: str(a["role"]), File: expected}
			gone, err := pin.CheckSelected(manifest, digest, readClaims, target)
			if err != nil {
				return nil, err
			}
			if gone[name] {
				return nil, run.ErrPruned
			}
			f, e := pin.Open(name)
			if e != nil {
				return nil, e
			}
			defer func() { _ = f.Close() }()
			if op == "getRunArtifact" {
				return a, nil
			}
			if b.Verified.Verify(f, expected) != nil {
				return nil, errors.New("artifact seal mismatch")
			}
			w.Header().Set("Content-Type", "application/octet-stream")
			w.Header().Set("Content-Disposition", "attachment")
			w.Header().Set("ETag", strconv.Quote(expected.SHA256))
			http.ServeContent(w, r, art, time.Time{}, f)
			return nil, nil
		}
		if art == "" {
			out["artifacts"] = entries
			return out, nil
		}
		return nil, fs.ErrNotExist
	}
	return out, nil
}

func trackView(id string, t track.Track) object {
	base := "/api/v1/runs/" + id + "/browser-tracks/" + t.ID
	size := int64(0)
	if t.DataSize != nil {
		size = *t.DataSize
	}
	v := object{"generation_id": t.Generation, "format": t.Format, "data_size": size, "index_size": t.IndexSize, "artifact_id": t.ID, "name": t.ID, "label": t.ID, "revision": t.Revision, "source_revision": t.Revision, "source_generation": t.Generation, "role": t.Role, "kind": t.Kind, "preparation": t.Status, "status": t.Status, "reason_code": nullable(t.Reason), "converter_id": t.Converter, "content_format": t.Format, "coordinate_convention": t.Coordinates, "suggested_region": t.Region, "pair_count": t.Pairs, "anchor_row_count": t.Anchors, "score_meaning": t.Score, "content_path": nil, "index_path": nil}
	if t.Status == "ready" || t.Status == "cache_only" {
		v["status"] = "ready"
		v["content_path"] = base + "/bytes/" + t.Generation + "/data"
		if t.Index != "" || t.Status == "cache_only" {
			v["index_path"] = base + "/bytes/" + t.Generation + "/index"
		}
		v["region_summary_path"] = base + "/region-summary/" + t.Generation + "/" + t.Revision
	}
	return v
}

func sealedDocument(pin *bundle.Pin, meta pack.BundleHandoff, name string) (object, error) {
	raw, e := member(pin, name)
	if e != nil {
		return nil, e
	}
	if pack.Digest(raw) != meta.Documents[name].SHA {
		return nil, errors.New("document digest mismatch")
	}
	return parseObject(raw)
}
func array(v any) []any { a, _ := v.([]any); return a }
func sampleID(v any) string {
	if m, ok := v.(object); ok {
		return str(m["sample_id"])
	}
	return str(v)
}
func qcView(pin *bundle.Pin, meta pack.BundleHandoff, catalog, out object) (object, error) {
	samples, e := sealedDocument(pin, meta, "samples.json")
	if e != nil {
		return nil, e
	}
	qc, e := sealedDocument(pin, meta, "qc.json")
	if e != nil {
		return nil, e
	}
	return projectQC(meta, samples, qc, catalog, out)
}

func projectQC(meta pack.BundleHandoff, samples, qc, catalog, out object) (object, error) {
	// A sample can be published in one matrix and excluded from another.
	// Preserve such disagreements as unknown in the cross-matrix summary.
	ready := slices.ContainsFunc(meta.Handoffs, func(p pack.Profile) bool { return p.Status == "ready" })
	states := map[string]string{}
	for _, v := range array(samples["samples"]) {
		states[sampleID(v)] = ""
	}
	columns := []string{}
	headers := map[string][]string{}
	for _, v := range array(catalog["artifacts"]) {
		a, _ := v.(object)
		for _, v := range array(child(a, "details")["sample_columns"]) {
			col, _ := v.(object)
			name, id := str(col["column"]), sampleID(col)
			if name == "" || id == "" {
				return nil, errors.New("invalid sealed sample column")
			}
			headers[str(a["id"])] = append(headers[str(a["id"])], id)
			if !slices.Contains(columns, name) {
				columns = append(columns, name)
			}
		}
	}
	for _, v := range array(catalog["matrix_membership"]) {
		m, _ := v.(object)
		seen := map[string]bool{}
		var published []string
		for _, group := range []string{"published", "excluded_trim", "excluded_mapping", "unknown"} {
			for _, v := range array(m[group]) {
				id := sampleID(v)
				if id == "" {
					return nil, errors.New("invalid sealed membership")
				}
				prev, known := states[id]
				if !known || seen[id] || group == "unknown" {
					ready = false
				}
				seen[id] = true
				if group == "published" {
					published = append(published, id)
				}
				if prev != "" && prev != group {
					states[id] = "unknown"
				} else {
					states[id] = group
				}
			}
		}
		if len(seen) != len(states) {
			ready = false
		}
		if !slices.Equal(published, headers[str(m["artifact_id"])]) {
			return nil, errors.New("matrix membership differs from sealed header")
		}
	}
	metrics := []object{}
	for _, v := range array(qc["metrics"]) {
		m, ok := v.(object)
		if !ok {
			return nil, errors.New("invalid sealed metric")
		}
		scope := child(m, "scope")
		id := cmp.Or(sampleID(m), sampleID(scope))
		if scope["kind"] == "sample" {
			id = cmp.Or(str(scope["id"]), id)
		}
		if sources := array(m["source_artifact_ids"]); len(sources) > 1 {
			return nil, errors.New("ambiguous metric source")
		} else if len(sources) == 1 {
			m["source_artifact_id"] = sources[0]
		}
		m["sample_id"], m["membership"] = id, cmp.Or(states[id], "unknown")
		m["metric"] = cmp.Or(str(m["metric_key"]), str(m["name"]), str(m["id"]))
		if m["value"] == nil {
			m["value"] = m["value_decimal"]
		}
		if _, ok := m["reason_code"]; !ok {
			m["reason_code"] = nil
		}
		if _, known := states[id]; id != "" && !known {
			ready = false
		}
		metrics = append(metrics, m)
	}
	if groups, ok := catalog["matrix_membership"]; ok {
		out["matrix_membership"] = groups
	}
	out["metrics"], out["matrix_columns"], out["ready_handoff"] = metrics, columns, ready
	return out, nil
}

func artifactPage(r *http.Request, entries []any) ([]any, any, error) {
	cursor, limit, err := pageArgs(r)
	if err != nil {
		return nil, nil, err
	}
	start := min(cursor, int64(len(entries)))
	end := min(start+int64(limit), int64(len(entries)))
	var next any
	if end < int64(len(entries)) {
		next = strconv.FormatInt(end, 10)
	}
	return entries[start:end], next, nil
}
