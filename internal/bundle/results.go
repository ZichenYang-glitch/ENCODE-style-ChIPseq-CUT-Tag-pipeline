package bundle

import (
	"bufio"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"encoding/json/jsontext"
	jsonv2 "encoding/json/v2"
	"errors"
	"io"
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

// A 1.2 field is forbidden in older documents even when explicitly null
// or empty. Decode with the enclosing document's strict JSON options.
type planField[T any] struct {
	value   T
	present bool
}

func (f *planField[T]) UnmarshalJSONFrom(in *jsontext.Decoder) error {
	f.present = true
	return jsonv2.UnmarshalDecode(in, &f.value)
}

type dictionary struct {
	Version string              `json:"schema_version"`
	Anchors planField[[]string] `json:"required_anchors,omitempty"`
	Roles   map[string]struct {
		Scope       string             `json:"scope"`
		Cardinality string             `json:"cardinality"`
		Profile     string             `json:"format_profile"`
		Process     planField[string]  `json:"process,omitempty"`
		Glob        planField[string]  `json:"glob,omitempty"`
		When        planField[scalars] `json:"when_config,omitempty"`
		Witness     planField[string]  `json:"owner_evidence_role,omitempty"`
		Class       json.RawMessage    `json:"artifact_role"`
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

var processName = regexp.MustCompile(`^[A-Za-z_][A-Za-z0-9_]*(:[A-Za-z_][A-Za-z0-9_]*)*$`)

func (d *dictionary) decode(raw []byte) bool {
	if !decodeDocument(raw, d) {
		return false
	}
	if !d.named() && (d.Version != "1.0" && d.Version != "1.1" || d.Anchors.present) {
		return false
	}
	for _, r := range d.Roles {
		if (d.Version == "1.4") != r.Process.present || r.Process.present && (len(r.Process.value) > 192 || !processName.MatchString(r.Process.value)) {
			return false
		}
		if !d.named() && (r.Glob.present || r.Witness.present) || !d.selects() && r.When.present {
			return false
		}
	}
	return true
}

func emptyList(raw json.RawMessage) bool {
	var list []json.RawMessage
	return json.Unmarshal(raw, &list) == nil && list != nil && len(list) == 0
}

var decimal = regexp.MustCompile(`^-?(0|[1-9][0-9]{0,25})(\.[0-9]{0,11}[1-9])?$`)
var artifactID = regexp.MustCompile(`^[A-Za-z][A-Za-z0-9_.-]{0,127}$`)
var ErrInventory = errors.New("invalid artifact inventory")
var errEvidence = errors.New("invalid result evidence")

// The TSV dialect has no quoting, hidden CR trimming or implicit blank lines.
func (f format) row(header, line string) (map[string]string, error) {
	if !utf8.ValidString(line) || strings.ContainsAny(line, "\n\r\x00") || len(f.Columns) == 0 {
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
func Measure(root *safefs.Root, raw []byte, artifacts []Artifact, plan OutputPlan) ([]Measurement, error) {
	var d dictionary
	if !d.decode(raw) {
		return nil, errEvidence
	}
	return d.measure(root, "", artifacts, plan, nil)
}

type source struct{ role, owner string }
type binding struct{ scope, column, selector string }
type observation struct {
	digest [sha256.Size]byte
	values map[string]string
}

// Consume each table once, keeping only rows indexed by a confirmed owner.
// ReadString has a hard aggregate bound even for an unterminated last line.
func (f format) table(root *safefs.Root, name string, a Artifact, b binding, tokens map[string]string, rows map[source]observation) error {
	if a.Size < 0 || a.Size > 16<<20 {
		return errEvidence
	}
	file, err := root.Read(name)
	if err != nil {
		return err
	}
	defer func() { _ = file.Close() }()
	h := sha256.New()
	src := &io.LimitedReader{R: file, N: a.Size + 1}
	reader := bufio.NewReader(io.TeeReader(src, h))
	header, err := reader.ReadString('\n')
	if err != nil || !utf8.ValidString(header) || strings.ContainsAny(header, "\r\x00") {
		return errEvidence
	}
	count := 0
	for {
		line, err := reader.ReadString('\n')
		if err != nil && err != io.EOF {
			return err
		}
		if line == "" {
			break
		}
		line = strings.TrimSuffix(line, "\n")
		row, e := f.row(strings.TrimSuffix(header, "\n"), line)
		if e != nil {
			return e
		}
		id := a.Scope.ID
		if b.column != "" {
			owner, ok := tokens[row[b.column]]
			if !ok || id != "" && id != owner {
				return errEvidence
			}
			id = owner
		}
		k := source{a.Role, id}
		if rows[k].values != nil {
			return errEvidence
		}
		// A small cell can otherwise retain an entire multi-megabyte row.
		for _, col := range f.Columns {
			if col.Type == "string" {
				delete(row, col.Name)
			} else {
				row[col.Name] = strings.Clone(row[col.Name])
			}
		}
		rows[k] = observation{sha256.Sum256([]byte(line)), row}
		count++
	}
	want := 1
	if a.Scope.Kind == "run" && b.column != "" {
		want = len(tokens)
	}
	if count != want || count == 0 || src.N != 1 || hex.EncodeToString(h.Sum(nil)) != a.SHA256 {
		return errEvidence
	}
	return nil
}

func (d dictionary) measure(root *safefs.Root, dir string, artifacts []Artifact, plan OutputPlan, pruned map[string]bool) ([]Measurement, error) {
	if d.Version != "1.1" && !d.named() || d.Metrics == nil || len(artifacts) == 0 || !emptyList(d.Tracks) || !emptyList(d.Handoffs) {
		return nil, errEvidence
	}
	var selected []Member
	if d.named() {
		names := make([]string, len(artifacts))
		for i, a := range artifacts {
			names[i] = strings.TrimPrefix(a.Path, "results/")
		}
		var err error
		selected, err = plan.Select(names)
		if err != nil {
			return nil, err
		}
	}
	owners := map[string][]string{}
	for kind, ids := range plan.byScope {
		owners[kind] = slices.Sorted(maps.Values(ids))
	}
	bindings := map[string]binding{}
	for _, m := range d.Metrics {
		r := d.Roles[m.Role]
		if d.named() && (r.Cardinality != "one" || r.When.present || strings.Contains(r.Glob.value, "*")) {
			return nil, errEvidence
		}
		f := d.Formats[r.Profile]
		if m.Scope != r.Scope && (r.Witness.value == "" || d.Roles[r.Witness.value].Scope != m.Scope) || (m.Owner == nil) != (m.Scope == "run") {
			return nil, errEvidence
		}
		if m.Owner != nil {
			if *m.Owner == "" || !slices.ContainsFunc(f.Columns, func(c column) bool { return c.Name == *m.Owner && c.Type == "string" }) {
				return nil, errEvidence
			}
			b := binding{m.Scope, *m.Owner, m.Selector}
			if old, ok := bindings[m.Role]; ok && b != old {
				return nil, errEvidence
			}
			bindings[m.Role] = b
		}
	}
	rows := map[source]observation{}
	ids := map[source]string{}
	seen, paths := map[string]bool{}, map[string]bool{}
	for i, a := range artifacts {
		r := d.Roles[a.Role]
		f := d.Formats[r.Profile]
		k := source{a.Role, a.Scope.ID}
		name, ok := strings.CutPrefix(a.Path, "results/")
		many := d.selects() && r.Cardinality == "many"
		if !ok || !validOriginal(name) || paths[a.Path] || !artifactID.MatchString(a.ID) || seen[a.ID] || ids[k] != "" && !many {
			return nil, ErrInventory
		}
		if d.named() {
			m := selected[i]
			if m.ID != a.ID || m.Path != name || m.Role != a.Role || a.Scope != (Scope{m.Kind, m.Owner}) {
				return nil, ErrInventory
			}
		} else if a.Scope.Kind != r.Scope || !slices.Contains(owners[r.Scope], k.owner) {
			return nil, ErrInventory
		}
		if a.Profile != r.Profile || f.Visibility != "public" || f.Encoding != "identity" ||
			a.Encoding != f.Encoding || a.Media != f.Media || a.Entity != f.Entity || a.Unit != f.Unit || a.Scaling != f.Scaling {
			return nil, ErrInventory
		}
		seen[a.ID], paths[a.Path], ids[k] = true, true, a.ID
		if f.Reader == "bytes" && d.named() && f.Media == "application/octet-stream" && f.Columns != nil && len(f.Columns) == 0 {
			continue
		}
		if f.Reader != "tsv" {
			return nil, ErrInventory
		}
		if pruned[a.ID] {
			continue
		}
		if dir != "" {
			name = path.Join(dir, a.Path)
		}
		b := bindings[a.Role]
		destination := rows
		if many {
			destination = map[source]observation{}
		}
		if err := f.table(root, name, a, b, plan.byScope[b.scope], destination); err != nil {
			return nil, err
		}
	}
	for role, r := range d.Roles {
		if !d.named() && len(owners[r.Scope]) == 0 || string(r.Class) != "null" || !slices.Contains([]string{"one", "optional", "many"}, r.Cardinality) {
			return nil, errEvidence
		}
		for _, id := range owners[r.Scope] {
			if !d.named() && r.Cardinality == "one" && ids[source{role, id}] == "" {
				return nil, ErrInventory
			}
		}
		if r.Witness.present {
			w := d.Roles[r.Witness.value]
			if r.Scope != "run" || w.Scope == "run" || w.Scope != bindings[role].scope || r.Profile != w.Profile || w.Cardinality != "one" || w.When.present || strings.Contains(w.Glob.value, "*") {
				return nil, errEvidence
			}
			for _, id := range owners[w.Scope] {
				row := rows[source{role, id}]
				if row.values == nil || row.digest != rows[source{r.Witness.value, id}].digest {
					return nil, errEvidence
				}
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
			!identifier.MatchString(key) || !identifier.MatchString(m.Quantity) || f.Reader != "tsv" ||
			!slices.Contains([]string{"required", "missing", "not_applicable"}, m.Policy) || !slices.Contains([]string{"count", "fraction", "ratio", "score"}, m.Unit) {
			return nil, errEvidence
		}
		for _, id := range owners[m.Scope] {
			k := source{m.Role, id}
			src := k
			if r.Scope == "run" {
				src.owner = ""
			}
			if pruned[ids[src]] {
				continue
			}
			row := rows[k].values
			item := Measurement{Key: key, Scope: Scope{m.Scope, id}, Quantity: m.Quantity, Unit: m.Unit, Value: row[m.Column], Sources: []string{}}
			if row != nil {
				item.Sources = append(item.Sources, ids[src])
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
