package bundle

import (
	"bytes"
	"encoding/json"
	jsonv2 "encoding/json/v2"
	"errors"
	"maps"
	"path"
	"regexp"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Scope struct {
	Kind string `json:"kind"`
	ID   string `json:"id,omitempty"`
}

type Artifact struct {
	PruneTarget
	Scope    Scope  `json:"scope"`
	Profile  string `json:"format_profile"`
	Entity   string `json:"entity_level"`
	Unit     string `json:"unit"`
	Scaling  string `json:"scaling"`
	Media    string `json:"media_type"`
	Encoding string `json:"encoding"`
}

type Measurement struct {
	Key      string   `json:"metric_key"`
	Scope    Scope    `json:"scope"`
	Quantity string   `json:"quantity"`
	Unit     string   `json:"unit"`
	Sources  []string `json:"source_artifact_ids"`
	Status   string   `json:"status"`
	Value    string   `json:"value_decimal,omitempty"`
	Flag     string   `json:"qc_flag,omitempty"`
	Reason   string   `json:"reason_code,omitempty"`
}

// LegacyQC is the original G1 projection. Keep its wire shape closed so an
// old dictionary cannot make a 1.1 measurement disappear during recovery.
type LegacyQC struct {
	Metrics []struct {
		ID         string `json:"id"`
		Name       string `json:"name"`
		Display    string `json:"display_name"`
		Value      string `json:"value"`
		Unit       string `json:"unit"`
		Scope      string `json:"scope"`
		Source     string `json:"source_artifact_id"`
		Sample     string `json:"sample_id"`
		Experiment string `json:"experiment_id"`
		Flag       string `json:"flag"`
	} `json:"metrics"`
}

func (d dictionary) legacyRecords(docs map[string][]byte) bool {
	if d.Handoffs != nil || d.Tracks != nil || d.Roles == nil || d.Formats == nil || d.Metrics == nil {
		return false
	}
	for _, role := range d.Roles {
		if role.Class != nil {
			return false
		}
	}
	var cat struct {
		Artifacts []struct {
			PruneTarget
			Profile    string `json:"format_profile"`
			Entity     string `json:"entity_level"`
			Unit       string `json:"unit"`
			Scaling    string `json:"scaling"`
			Sample     string `json:"sample_id"`
			Experiment string `json:"experiment_id"`
		} `json:"artifacts"`
	}
	var qc LegacyQC
	if !decodeDocument(docs["artifacts.json"], &cat) || !decodeDocument(docs["qc.json"], &qc) {
		return false
	}
	// G1 wrote QC evidence under data/. Historical display tracks can
	// have other paths, but cannot serve as a replacement measurement.
	paths := map[string]string{}
	for _, a := range cat.Artifacts {
		paths[a.ID] = a.Path
	}
	for _, m := range qc.Metrics {
		if !strings.HasPrefix(paths[m.Source], "data/") {
			return false
		}
	}
	return true
}

type column struct {
	Name string `json:"name"`
	Type string `json:"type"`
	Unit string `json:"unit"`
}

type format struct {
	Media      string   `json:"media_type"`
	Entity     string   `json:"entity_level"`
	Encoding   string   `json:"encoding"`
	Unit       string   `json:"unit"`
	Scaling    string   `json:"scaling"`
	Reader     string   `json:"reader"`
	Visibility string   `json:"visibility"`
	Columns    []column `json:"columns"`
}
type dictionary struct {
	Version string `json:"schema_version"`
	Roles   map[string]struct {
		Scope       string          `json:"scope"`
		Cardinality string          `json:"cardinality"`
		Profile     string          `json:"format_profile"`
		Class       json.RawMessage `json:"artifact_role"`
	} `json:"roles"`
	Formats map[string]format `json:"formats"`
	Metrics map[string]struct {
		Role        string  `json:"source_role"`
		Owner       *string `json:"owner_column"`
		Column      string  `json:"value_column"`
		Policy      string  `json:"missing_policy"`
		Quantity    string  `json:"quantity"`
		Unit        string  `json:"unit"`
		Scope       string  `json:"scope"`
		Selector    string  `json:"selector"`
		Denominator *string `json:"denominator"`
	} `json:"metrics"`
	Tracks   json.RawMessage `json:"tracks"`
	Handoffs json.RawMessage `json:"handoffs"`
}

func emptyList(raw json.RawMessage) bool {
	var list []json.RawMessage
	return json.Unmarshal(raw, &list) == nil && list != nil && len(list) == 0
}

var decimal = regexp.MustCompile(`^-?(0|[1-9][0-9]{0,25})(\.[0-9]{0,11}[1-9])?$`)
var artifactID = regexp.MustCompile(`^[A-Za-z][A-Za-z0-9_.-]{0,127}$`)
var ErrInventory = errors.New("invalid artifact inventory")
var errEvidence = errors.New("invalid result evidence")

// One exact header and one record per owner. Blank records, extra fields
// and spreadsheet quoting must not change which cell supplies a metric.
func (f format) row(b []byte) (map[string]string, error) {
	header, line, ok := strings.Cut(strings.TrimSuffix(string(b), "\n"), "\n")
	if !ok || !utf8.Valid(b) || strings.ContainsAny(line, "\n\r\x00") || len(f.Columns) == 0 {
		return nil, errEvidence
	}
	names, values := strings.SplitN(header, "\t", len(f.Columns)+1), strings.SplitN(line, "\t", len(f.Columns)+1)
	if len(names) != len(f.Columns) || len(values) != len(names) {
		return nil, errEvidence
	}
	row := map[string]string{}
	for i, col := range f.Columns {
		v := values[i]
		if _, dup := row[col.Name]; dup || names[i] != col.Name || col.Name == "" || !slices.Contains([]string{"string", "integer", "decimal"}, col.Type) {
			return nil, errEvidence
		}
		if v != "" && col.Type != "string" && (!decimal.MatchString(v) || v == "-0" || col.Type == "integer" && strings.Contains(v, ".")) {
			return nil, errEvidence
		}
		row[col.Name] = v
	}
	return row, nil
}

// Match fixed fields byte-for-byte while preserving case-sensitive map keys.
func decodeDocument(b []byte, dst any) bool {
	return jsonv2.Unmarshal(b, dst, jsonv2.RejectUnknownMembers(true)) == nil
}

// Measure derives the public QC records from the attempt-private view.
func Measure(root *safefs.Root, raw []byte, artifacts []Artifact, samples []string) ([]Measurement, error) {
	var d dictionary
	if !decodeDocument(raw, &d) {
		return nil, errEvidence
	}
	return d.measure(root, "", artifacts, samples, nil)
}

// The dictionary binds each role and owner to a single TSV. Only a retained
// projection under a pin can omit a table with an authenticated tombstone.
func (d dictionary) measure(root *safefs.Root, dir string, artifacts []Artifact, samples []string, pruned map[string]bool) ([]Measurement, error) {
	if d.Version != "1.1" || d.Metrics == nil || len(artifacts) == 0 || !emptyList(d.Tracks) || !emptyList(d.Handoffs) {
		return nil, errEvidence
	}
	type source struct{ role, owner string }
	// A sample may be present on several lanes. A metric belongs to the
	// sample once, irrespective of the number or order of its input rows.
	known := map[string]bool{}
	for _, id := range samples {
		if !identifier.MatchString(id) {
			return nil, ErrInventory
		}
		known[id] = true
	}
	rows := map[source]map[string]string{}
	ids := map[source]string{}
	seen, paths := map[string]bool{}, map[string]bool{}
	for _, a := range artifacts {
		r := d.Roles[a.Role]
		f := d.Formats[r.Profile]
		k := source{a.Role, a.Scope.ID}
		name, ok := strings.CutPrefix(a.Path, "results/")
		prefix, _, nested := strings.Cut(name, "/")
		if !ok || !validPath(name) || strings.ContainsAny(name, ":?#\r\n\t") || nested && slices.Contains([]string{"results", "data", "tracks", "sources"}, prefix) {
			return nil, ErrInventory
		}
		if paths[a.Path] || !artifactID.MatchString(a.ID) || seen[a.ID] || ids[k] != "" {
			return nil, ErrInventory
		}
		if a.Scope.Kind != r.Scope || (r.Scope == "run") != (k.owner == "") || k.owner != "" && !known[k.owner] {
			return nil, ErrInventory
		}
		if a.Profile != r.Profile || f.Reader != "tsv" || f.Visibility != "public" || f.Encoding != "identity" ||
			a.Encoding != f.Encoding || a.Media != f.Media || a.Entity != f.Entity || a.Unit != f.Unit || a.Scaling != f.Scaling {
			return nil, ErrInventory
		}
		seen[a.ID], paths[a.Path], ids[k] = true, true, a.ID
		if pruned[a.ID] {
			continue
		}
		if dir != "" {
			name = path.Join(dir, a.Path)
		}
		b, err := read(root, name, 16<<20)
		file, e := digest(bytes.NewReader(b))
		if err != nil || e != nil || file != a.File {
			return nil, errEvidence
		}
		rows[k], err = f.row(b)
		if err != nil {
			return nil, err
		}
	}
	owners := map[string][]string{"run": {""}, "sample": slices.Sorted(maps.Keys(known))}
	for role, r := range d.Roles {
		if len(owners[r.Scope]) == 0 || string(r.Class) != "null" || !slices.Contains([]string{"one", "optional", "many"}, r.Cardinality) {
			return nil, errEvidence
		}
		for _, id := range owners[r.Scope] {
			if r.Cardinality == "one" && ids[source{role, id}] == "" {
				return nil, ErrInventory
			}
		}
	}
	metrics := []Measurement{}
	for _, key := range slices.Sorted(maps.Keys(d.Metrics)) {
		m := d.Metrics[key]
		r := d.Roles[m.Role]
		f := d.Formats[r.Profile]
		col := slices.IndexFunc(f.Columns, func(c column) bool { return c.Name == m.Column })
		if col < 0 || f.Columns[col].Type == "string" || f.Columns[col].Unit != m.Unit || m.Selector == "" || m.Denominator != nil ||
			!identifier.MatchString(key) || !identifier.MatchString(m.Quantity) || m.Scope != r.Scope || (m.Owner == nil) != (m.Scope == "run") ||
			!slices.Contains([]string{"required", "missing", "not_applicable"}, m.Policy) || !slices.Contains([]string{"count", "fraction", "ratio", "score"}, m.Unit) {
			return nil, errEvidence
		}
		for _, id := range owners[m.Scope] {
			k := source{m.Role, id}
			if pruned[ids[k]] {
				continue
			}
			row := rows[k]
			if row != nil && m.Owner != nil && row[*m.Owner] != id {
				return nil, errEvidence
			}
			item := Measurement{Key: key, Scope: Scope{m.Scope, id}, Quantity: m.Quantity, Unit: m.Unit, Value: row[m.Column], Sources: []string{}}
			if row != nil {
				item.Sources = append(item.Sources, ids[k])
			}
			v := item.Value
			if v == "" {
				if m.Policy == "required" {
					return nil, errors.New("required measurement missing")
				}
				item.Status, item.Reason = m.Policy, "NOT_MEASURED"
			} else {
				if m.Unit == "count" && strings.ContainsAny(v, ".-") ||
					m.Unit == "fraction" && v != "0" && v != "1" && !strings.HasPrefix(v, "0.") {
					return nil, errEvidence
				}
				item.Status, item.Flag = "measured", "unclassified"
			}
			metrics = append(metrics, item)
		}
	}
	return metrics, nil
}
