// Package track serves only named objects in a sealed generation inventory.
package track

import (
	"bytes"
	"encoding/json"
	"errors"
	"io"
	"regexp"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const MaxInventory = 2 << 20

var id = regexp.MustCompile(`^[A-Za-z][A-Za-z0-9_.-]{0,127}$`)
var genID = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)
var digest = regexp.MustCompile(`^[0-9a-f]{64}$`)

type Object struct {
	Path, SHA256 string
	Size         int64
}
type Track struct {
	ID             string          `json:"artifact_id"`
	Generation     string          `json:"source_generation"`
	Revision       string          `json:"source_revision"`
	Converter      string          `json:"converter_id"`
	Role           string          `json:"role"`
	Kind           string          `json:"kind"`
	Format         string          `json:"content_format"`
	Coordinates    string          `json:"coordinate_convention"`
	Status         string          `json:"status"`
	Reason         string          `json:"reason_code"`
	Data           string          `json:"data_path"`
	DataHash       string          `json:"data_sha256"`
	DataSize       *int64          `json:"data_size"`
	Index          string          `json:"index_path"`
	IndexHash      string          `json:"index_sha256"`
	IndexSize      *int64          `json:"index_size"`
	Provenance     string          `json:"provenance_path"`
	ProvenanceHash string          `json:"provenance_sha256"`
	ProvenanceSize *int64          `json:"provenance_size"`
	Score          *string         `json:"score_meaning"`
	Pairs          *int64          `json:"pair_count"`
	Anchors        *int64          `json:"anchor_row_count"`
	Region         json.RawMessage `json:"suggested_region"`
}
type Inventory struct {
	rows    []byte
	entries map[string]map[string]Object
}

func strictJSON(d *json.Decoder, depth int) error {
	if depth > 16 {
		return errors.New("inventory too deeply nested")
	}
	t, e := d.Token()
	if e != nil {
		return e
	}
	if t != json.Delim('{') && t != json.Delim('[') {
		return nil
	}
	keys := map[string]bool{}
	for d.More() {
		if t == json.Delim('{') {
			key, e := d.Token()
			if e != nil {
				return e
			}
			s := key.(string)
			if keys[s] || s != strings.ToLower(s) {
				return errors.New("ambiguous inventory key")
			}
			keys[s] = true
		}
		if e = strictJSON(d, depth+1); e != nil {
			return e
		}
	}
	_, e = d.Token()
	return e
}
func Parse(r io.Reader, generation string) (*Inventory, error) {
	b, e := io.ReadAll(io.LimitReader(r, MaxInventory+1))
	if e != nil || len(b) > MaxInventory || !utf8.Valid(b) || !json.Valid(b) || !genID.MatchString(generation) {
		return nil, errors.New("invalid track inventory")
	}
	if e = strictJSON(json.NewDecoder(bytes.NewReader(b)), 0); e != nil {
		return nil, e
	}
	var doc struct {
		Version string  `json:"schema_version"`
		Tracks  []Track `json:"tracks"`
	}
	d := json.NewDecoder(bytes.NewReader(b))
	d.DisallowUnknownFields()
	if e = d.Decode(&doc); e != nil {
		return nil, e
	}
	if doc.Version != "1.0" || doc.Tracks == nil || len(doc.Tracks) > 4096 {
		return nil, errors.New("unsupported track inventory")
	}
	inv := &Inventory{b, map[string]map[string]Object{}}
	claimed := map[string]bool{}
	for _, t := range doc.Tracks {
		if !id.MatchString(t.ID) || !genID.MatchString(t.Role) || t.Generation != generation || t.Revision == "" || t.Format == "" || t.Kind == "" || t.Converter == "" || t.Coordinates == "" {
			return nil, errors.New("invalid track identity")
		}
		if _, dup := inv.entries[t.ID]; dup {
			return nil, errors.New("duplicate track")
		}
		objects := map[string]Object{}
		inv.entries[t.ID] = objects
		if t.Status != "ready" {
			if !slices.Contains([]string{"deferred", "unindexable", "source_too_large"}, t.Status) || t.Reason == "" || t.Data != "" || t.DataHash != "" || t.DataSize != nil || t.Index != "" || t.IndexHash != "" || t.IndexSize != nil || t.Provenance != "" || t.ProvenanceHash != "" || t.ProvenanceSize != nil {
				return nil, errors.New("invalid deferred track")
			}
			continue
		}
		if t.Data == "" || t.Reason != "" {
			return nil, errors.New("missing ready object")
		}
		switch strings.ToLower(t.Format) {
		case "bam":
			if !strings.HasSuffix(t.Data, ".bam") || !strings.HasSuffix(t.Index, ".bai") {
				return nil, errors.New("missing BAM pair")
			}
		case "bigwig", "bigbed", "hic":
			if t.Index != "" {
				return nil, errors.New("self-indexed format has sidecar")
			}
		case "bed", "bedpe", "annotation", "bed.gz":
			if t.Index != t.Data+".tbi" || t.Provenance == "" {
				return nil, errors.New("incomplete display pair")
			}
		default:
			return nil, errors.New("unsupported track format")
		}
		for _, part := range []struct {
			key, path, sha string
			size           *int64
		}{{"data", t.Data, t.DataHash, t.DataSize}, {"index", t.Index, t.IndexHash, t.IndexSize}, {"provenance", t.Provenance, t.ProvenanceHash, t.ProvenanceSize}} {
			if part.path == "" && part.sha == "" && part.size == nil {
				continue
			}
			if !safefs.Valid(part.path) || !strings.HasPrefix(part.path, "tracks/"+t.ID+"/") && !strings.HasPrefix(part.path, "results/") || part.size == nil || *part.size < 0 || !digest.MatchString(part.sha) || claimed[part.path] {
				return nil, errors.New("invalid track object")
			}
			objects[part.key] = Object{part.path, part.sha, *part.size}
			claimed[part.path] = true
		}
	}
	return inv, nil
}

// Tracks returns a detached, ordered snapshot for the inventory view.
func (i *Inventory) Tracks() []Track {
	var doc struct {
		Tracks []Track `json:"tracks"`
	}
	_ = json.Unmarshal(i.rows, &doc)
	return doc.Tracks
}
func (i *Inventory) Lookup(artifact, part string) (Object, bool) {
	o, ok := i.entries[artifact][part]
	return o, ok
}
