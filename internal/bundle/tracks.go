package bundle

import (
	"bytes"
	"cmp"
	"encoding/json"
	"path"
	"reflect"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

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
	Reason         string          `json:"reason_code,omitempty"`
	Data           string          `json:"data_path,omitempty"`
	DataHash       string          `json:"data_sha256,omitempty"`
	DataSize       *int64          `json:"data_size,omitempty"`
	Index          string          `json:"index_path,omitempty"`
	IndexHash      string          `json:"index_sha256,omitempty"`
	IndexSize      *int64          `json:"index_size,omitempty"`
	Provenance     string          `json:"provenance_path,omitempty"`
	ProvenanceHash string          `json:"provenance_sha256,omitempty"`
	ProvenanceSize *int64          `json:"provenance_size,omitempty"`
	Score          *string         `json:"score_meaning,omitempty"`
	Pairs          *int64          `json:"pair_count,omitempty"`
	Anchors        *int64          `json:"anchor_row_count,omitempty"`
	Region         json.RawMessage `json:"suggested_region,omitempty"`
}

type trackRule struct {
	Role      string            `json:"source_role"`
	Format    string            `json:"content_format"`
	Converter string            `json:"converter_id"`
	Index     planField[string] `json:"index_role,omitempty"`
}

func (d dictionary) validTracks() bool {
	claimed := map[string]bool{}
	for _, t := range d.trackRules {
		r := d.Roles[t.Role]
		reader := d.Formats[r.Profile].Reader
		supported := reader == "bytes" || reader == "bedpe" && t.Format == "bedpe"
		if !supported || claimed[t.Role] || t.Index.present != (t.Format == "bam") {
			return false
		}
		claimed[t.Role] = true
		converter := "native"
		switch t.Format {
		case "bam":
			converter = "native-bai"
			name := r.Glob.value
			if !strings.HasSuffix(name, ".bam") || r.Cardinality == "many" || claimed[t.Index.value] {
				return false
			}
			claimed[t.Index.value] = true
			found := false
			for role, idx := range d.Roles {
				if idx.Scope != r.Scope || idx.Glob.value != name+".bai" && idx.Glob.value != strings.TrimSuffix(name, ".bam")+".bai" {
					continue
				}
				if t.Index.value != role || d.Formats[idx.Profile].Reader != "bytes" || idx.Cardinality == "many" || !reflect.DeepEqual(idx.When, r.When) {
					return false
				}
				found = true
			}
			if !found {
				return false
			}
		case "bigwig", "bigbed", "hic":
		case "bedpe":
			converter = "bedpe-longrange-v1"
		case "bed", "annotation":
			converter = "bed-bgzip-tabix-v1"
		default:
			return false
		}
		if converter != t.Converter {
			return false
		}
	}
	return true
}

// TrackInput carries the sealed original, even when the displayed bytes
// are a separate derivative. The source itself never comes from a cache.
type TrackInput struct {
	Track
	Source PruneTarget
}

// The plan is computed from the contract, never from a manifest claim.
// Counted originals have already passed strict source checks during QC.
func (in TrackInput) Precompute() bool {
	return in.Status == "deferred" && in.Reason != "ON_DEMAND"
}

func (a *Analysis) planTracks(d dictionary, artifacts []Artifact, files map[source][]Artifact) error {
	rules := map[string]trackRule{}
	indexes := map[string]string{}
	for _, r := range d.trackRules {
		rules[r.Role] = r
		if r.Index.present {
			indexes[r.Index.value] = r.Role
		}
	}
	// Check actual members, including sidecars emitted by unrelated globs.
	// The plan has already established that every path is unique.
	sidecars := map[string]Scope{}
	for _, a := range artifacts {
		if strings.HasSuffix(a.Path, ".bai") {
			sidecars[a.Path] = a.Scope
		}
	}
	for _, src := range artifacts {
		if parent, ok := indexes[src.Role]; ok && len(files[source{parent, src.Scope.ID}]) != 1 {
			return ErrInventory
		}
		r, ok := rules[src.Role]
		if !ok {
			continue
		}
		t := Track{ID: src.ID, Revision: src.SHA256, Converter: r.Converter, Role: src.Role, Kind: r.Format, Format: r.Format, Coordinates: "0-based-half-open"}
		if r.Converter == "native" || r.Converter == "native-bai" {
			if src.Size == 0 {
				return ErrInventory
			}
			t.Status, t.Data, t.DataHash, t.DataSize = "ready", src.Path, src.SHA256, &src.Size
			if r.Index.present {
				pair := files[source{r.Index.value, src.Scope.ID}]
				if len(pair) != 1 || pair[0].Size == 0 {
					return ErrInventory
				}
				idx := pair[0]
				long, short := src.Path+".bai", strings.TrimSuffix(src.Path, ".bam")+".bai"
				if idx.Scope != src.Scope || idx.Path != long && idx.Path != short ||
					sidecars[long] == src.Scope && sidecars[short] == src.Scope {
					return ErrInventory
				}
				t.Index, t.IndexHash, t.IndexSize = idx.Path, idx.SHA256, &idx.Size
			}
		} else {
			t.Status, t.Reason = "deferred", "PRECOMPUTE_BUDGET"
			if d.Formats[src.Profile].Reader == "bedpe" {
				t.Reason = "ON_DEMAND"
			}
			if src.Size > 32<<20 {
				t.Status, t.Reason = "source_too_large", "SOURCE_TOO_LARGE"
			}
		}
		a.Tracks = append(a.Tracks, TrackInput{t, src.PruneTarget})
	}
	slices.SortFunc(a.Tracks, func(x, y TrackInput) int { return cmp.Compare(x.ID, y.ID) })
	return nil
}

// CheckTrackPairs reconstructs the native pairs from the sealed vocabulary
// and actual members. Older 1.6 publishers could select one of two indexes.
// The browser has already bound every track to the pinned generation.
func CheckTrackPairs(contract []byte, artifacts []Artifact, tracks []Track) error {
	var d dictionary
	if !d.decode(contract) {
		return ErrInventory
	}
	if !d.delivery() {
		return nil
	}
	var a Analysis
	if a.planTracks(d, artifacts, bySource(artifacts)) != nil || len(a.Tracks) != len(tracks) {
		return ErrInventory
	}
	for i, input := range a.Tracks {
		want := input.Track
		want.Generation = tracks[i].Generation
		if (want.Converter == "native-bai" || tracks[i].Converter == "native-bai") && !reflect.DeepEqual(want, tracks[i]) {
			return ErrInventory
		}
	}
	return nil
}

// Older 1.6 publishers could seal ambiguous sidecars and unchecked deferred
// sources. Reuse the publication rules on reads, without generating displays.
func sourceChecks(contract, catalogJSON []byte, claims map[string]string) (map[string]*Track, error) {
	var d dictionary
	if !d.decode(contract) {
		return nil, ErrInventory
	}
	if !d.delivery() || len(d.trackRules) == 0 {
		return nil, nil
	}
	var cat struct{ Artifacts []Artifact }
	var a Analysis
	if json.Unmarshal(catalogJSON, &cat) != nil || a.planTracks(d, cat.Artifacts, bySource(cat.Artifacts)) != nil {
		return nil, ErrInventory
	}
	for _, item := range cat.Artifacts {
		if _, pruned := claims[item.ID]; pruned && !d.prunable(item.Role) {
			return nil, ErrInventory
		}
	}
	checks := map[string]*Track{}
	for i, input := range a.Tracks {
		if input.Precompute() {
			checks[input.ID] = &a.Tracks[i].Track
		}
	}
	return checks, nil
}

func (v Verifier) tracks(root *safefs.Root, dir, g string, m Manifest, inputs []TrackInput, omitted map[string]bool) bool {
	var tracks []Track
	if len(m.Tracks) > 2<<20 || !decodeDocument(m.Tracks, &tracks) || len(tracks) != len(inputs) {
		return false
	}
	for i, input := range inputs {
		t, want := tracks[i], input.Track
		want.Generation = g
		if input.Precompute() {
			// A derived display always requires its source for replay.
			if v.Replay == nil || omitted[t.ID] {
				return false
			}
			raw, err := read(root, path.Join(dir, input.Source.Path), input.Source.Size)
			if err != nil {
				return false
			}
			want, err = v.Replay(want, raw, t.Status == "deferred")
			if err != nil {
				return false
			}
		}
		if !reflect.DeepEqual(t, want) {
			return false
		}
	}
	raw, err := json.Marshal(tracks)
	return err == nil && bytes.Equal(m.Tracks, raw)
}
