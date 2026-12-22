package bundle

import (
	"bufio"
	"cmp"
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
	"strconv"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Scope struct {
	Kind string `json:"kind"`
	ID   string `json:"id,omitempty"`
}

type RoleMapping struct {
	Inventory  json.RawMessage `json:"inventory_id,omitempty"`
	OutputType json.RawMessage `json:"manifest_output_type,omitempty"`
	Class      json.RawMessage `json:"artifact_role,omitempty"`
}

type Artifact struct {
	RoleMapping
	Details json.RawMessage `json:"details,omitempty"`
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
	ScoreMax    planField[uint32]         `json:"score_max,omitempty"`
	Header      planField[*integerHeader] `json:"header_integer,omitempty"`
	Quantity    planField[string]         `json:"quantity,omitempty"`
	Numerator   planField[string]         `json:"numerator,omitempty"`
	Denominator planField[string]         `json:"denominator,omitempty"`
	Name        string                    `json:"name"`
	Type        string                    `json:"type"`
	Unit        string                    `json:"unit"`
}

type format struct {
	FileRole   planField[string] `json:"sample_file_role,omitempty"`
	BlankIndex planField[bool]   `json:"blank_sample_index,omitempty"`
	ScoreMin   planField[string] `json:"score_min_param,omitempty"`
	Media      string            `json:"media_type"`
	Entity     string            `json:"entity_level"`
	Encoding   string            `json:"encoding"`
	Unit       string            `json:"unit"`
	Scaling    string            `json:"scaling"`
	Reader     string            `json:"reader"`
	Visibility string            `json:"visibility"`
	Columns    []column          `json:"columns"`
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

type SourceIdentity struct {
	Commit string `json:"commit"`
	Entry  string `json:"entry_sha256"`
}

var commitID = regexp.MustCompile(`^([a-f0-9]{40}|[a-f0-9]{64})$`)

// ResultSchema is the header needed to project QC from an already verified contract.
type ResultSchema struct {
	Version string `json:"schema_version"`
}

type QCFormat uint8

const (
	QCUnknown QCFormat = iota
	QCLegacy
	QCMeasurements
)

func (s ResultSchema) QCFormat() QCFormat {
	switch {
	case s.Version == "1.0":
		return QCLegacy
	case s.Version == "1.1" || s.named():
		return QCMeasurements
	default:
		return QCUnknown
	}
}

type dictionary struct {
	ResultSchema
	Processes      planField[map[string]jsontext.Value] `json:"processes,omitempty"`
	InternalImages planField[[]string]                  `json:"internal_images,omitempty"`
	modes          map[string]string
	tagged         map[string]taggedAuxiliary
	Source         planField[*SourceIdentity] `json:"source,omitempty"`
	annotated      bool                       // three-column transcript mapping
	digest         string
	profiles       []profileRule
	trackRules     []trackRule
	Validation     planField[*validation] `json:"validation,omitempty"`
	Anchors        planField[[]string]    `json:"required_anchors,omitempty"`
	Roles          map[string]struct {
		Scope              string                 `json:"scope"`
		Cardinality        string                 `json:"cardinality"`
		Profile            string                 `json:"format_profile"`
		Process            planField[string]      `json:"process,omitempty"`
		PublishedDirectory planField[string]      `json:"published_directory,omitempty"`
		RunTag             planField[string]      `json:"run_tag,omitempty"`
		TaskPath           planField[string]      `json:"task_path,omitempty"`
		Glob               planField[string]      `json:"glob,omitempty"`
		When               planField[scalars]     `json:"when_config,omitempty"`
		Matrix             planField[*matrixRule] `json:"matrix,omitempty"`
		Mapping            planField[string]      `json:"tx2gene_role,omitempty"`
		Witness            planField[string]      `json:"owner_evidence_role,omitempty"`
		ReadGroups         planField[*readGroups] `json:"read_groups,omitempty"`
		RoleMapping
	} `json:"roles"`
	Formats map[string]format `json:"formats"`
	Metrics map[string]struct {
		Records     planField[string] `json:"record_count_role,omitempty"`
		Role        string            `json:"source_role"`
		Owner       *string           `json:"owner_column"`
		Column      string            `json:"value_column"`
		Policy      string            `json:"missing_policy"`
		Quantity    string            `json:"quantity"`
		Unit        string            `json:"unit"`
		Scope       string            `json:"scope"`
		Selector    string            `json:"selector"`
		Denominator *string           `json:"denominator"`
	} `json:"metrics"`
	Tracks   json.RawMessage `json:"tracks"`
	Handoffs json.RawMessage `json:"handoffs"`
}

var processName = regexp.MustCompile(`^[A-Za-z_][A-Za-z0-9_]*(:[A-Za-z_][A-Za-z0-9_]*)*$`)

type taggedAuxiliary struct {
	Tag  string             `json:"auxiliary_tag"`
	When planField[scalars] `json:"when_config,omitempty"`
}

// Even unused names become string values in trace.images, where the metadata
// path guard rejects file URIs. Preserve the exact case of all accepted names.
func validProcessName(name string) bool {
	return len(name) <= 192 && processName.MatchString(name) && !strings.HasPrefix(strings.ToLower(name), "file:")
}

func (d *dictionary) decode(raw []byte) bool {
	if !decodeDocument(raw, d) {
		return false
	}
	for _, r := range d.Roles {
		if f := d.Formats[r.Profile]; f.Reader == "tx2gene" && len(f.Columns) == 3 {
			d.annotated = true
		}
	}
	if !d.validTables() || !d.validDelivery() || !d.validSampleScores() {
		return false
	}
	if d.Processes.present != (d.Version == "1.8") || d.InternalImages.present != (d.Version == "1.10") {
		return false
	}
	inventory := d.Processes.present || d.InternalImages.present
	if !inventory && d.Source.present != (d.Version == "1.7") {
		return false
	}
	if s := d.Source.value; d.Source.present && (s == nil || !commitID.MatchString(s.Commit) || !sha256Hex.MatchString(s.Entry)) {
		return false
	}
	if d.tables() {
		sum := sha256.Sum256(raw)
		d.digest = hex.EncodeToString(sum[:])
	}
	if d.QCFormat() == QCUnknown || !d.named() && d.Anchors.present {
		return false
	}
	outputs := map[string]bool{}
	for _, r := range d.Roles {
		if d.traced() != r.Process.present || r.Process.present && !validProcessName(r.Process.value) {
			return false
		}
		if r.PublishedDirectory.present {
			dir, file, _ := strings.Cut(r.Glob.value, "/")
			if !d.InternalImages.present || r.PublishedDirectory.value != "{sample}" || r.Scope != "sample" || r.Cardinality != "one" || r.When.present ||
				dir != r.PublishedDirectory.value || strings.Contains(file, "/") || !validMemberName(file, true) {
				return false
			}
		}
		// publishDir hex-encodes the entire output tag in one 255-byte component.
		if (r.RunTag.present || r.TaskPath.present) && (!inventory || r.Scope != "run") ||
			r.RunTag.present && (len(r.RunTag.value) > 127 || !identifier.MatchString(r.RunTag.value)) ||
			r.TaskPath.present && (r.Cardinality == "many" || !validMemberName(r.TaskPath.value, true) || !validMemberName(r.Glob.value, true)) {
			return false
		}
		if inventory {
			outputs[r.Process.value] = true
		}
		if !d.named() && (r.Glob.present || r.Witness.present) || !d.selects() && r.When.present {
			return false
		}
	}
	if !inventory {
		return true
	}
	if d.InternalImages.present {
		d.modes = map[string]string{}
		for _, name := range d.InternalImages.value {
			if !validProcessName(name) || d.modes[name] != "" {
				return false
			}
			d.modes[name] = "internal"
		}
		// Sharing a producer's image never grants its name to internal tasks.
		for name := range outputs {
			d.modes[name] = "output"
		}
		return len(outputs) > 0 && len(d.InternalImages.value) > 0 && len(d.modes) <= 4096
	}
	if len(outputs) == 0 || len(d.Processes.value) > 4096 {
		return false
	}
	d.modes = make(map[string]string, len(d.Processes.value))
	d.tagged = map[string]taggedAuxiliary{}
	for name, raw := range d.Processes.value {
		var mode string
		if raw.Kind() == '{' {
			var aux taggedAuxiliary
			if !decodeDocument(raw, &aux) || aux.Tag != "{sample}" && !identifier.MatchString(aux.Tag) ||
				aux.When.present && !validCondition(aux.When.value) {
				return false
			}
			d.tagged[name], mode = aux, "tagged_auxiliary"
		} else if json.Unmarshal(raw, &mode) != nil || !slices.Contains([]string{"output", "auxiliary", "image_only"}, mode) {
			return false
		}
		if !validProcessName(name) || (mode == "output") != outputs[name] {
			return false
		}
		d.modes[name] = mode
		delete(outputs, name)
	}
	return len(outputs) == 0
}

func emptyList(raw json.RawMessage) bool {
	var list []json.RawMessage
	return json.Unmarshal(raw, &list) == nil && list != nil && len(list) == 0
}

const decimalPrefix = `^-?(0|[1-9][0-9]{0,25})`

var decimal = regexp.MustCompile(decimalPrefix + `(\.[0-9]{0,11}[1-9])?$`)

// Indexed summaries measure only integers (validRecordCounts). Keep the other
// cells as source text. Fixed notation can have three zeros before 17 significant digits.
var indexedDecimal = regexp.MustCompile(decimalPrefix + `(\.[0-9]{1,20})?([eE][+-]?[0-9]{1,2})?$`)
var artifactID = regexp.MustCompile(`^[A-Za-z][A-Za-z0-9_.-]{0,127}$`)
var ErrInventory = errors.New("invalid artifact inventory")
var errEvidence = errors.New("invalid result evidence")

// Both TSV measurements and normalized report cells use canonical decimals.
func inUnitInterval(value string) bool {
	return value == "0" || value == "1" || strings.HasPrefix(value, "0.")
}

// The TSV dialect has no quoting, hidden CR trimming or implicit blank lines.
func (f format) row(line string) (map[string]string, error) {
	if !utf8.ValidString(line) || strings.ContainsAny(line, "\n\r\x00") || len(f.Columns) == 0 {
		return nil, errEvidence
	}
	values := strings.SplitN(line, "\t", len(f.Columns)+1)
	if len(values) != len(f.Columns) {
		return nil, errEvidence
	}
	row := map[string]string{}
	for i, col := range f.Columns {
		v := values[i]
		if _, dup := row[col.Name]; dup || col.Name == "" || !slices.Contains([]string{"string", "integer", "decimal"}, col.Type) {
			return nil, errEvidence
		}
		if col.ScoreMax.present {
			score, ok := boundedScore(v, col.ScoreMax.value)
			if !ok {
				return nil, errEvidence
			}
			row[col.Name] = score
			continue
		}
		syntax := decimal
		if f.BlankIndex.value && col.Type == "decimal" {
			syntax = indexedDecimal
		}
		if v != "" && col.Type != "string" && (!syntax.MatchString(v) || v == "-0" || col.Type == "integer" && strings.Contains(v, ".")) {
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
	out, err := Analyze(root, raw, artifacts, plan)
	return out.Metrics, err
}

type source struct{ role, owner string }
type binding struct{ scope, column, selector string }
type observation struct {
	digest [sha256.Size]byte
	values map[string]string
}

// Consume each table once, keeping only rows indexed by a confirmed owner.
// ReadString has a hard aggregate bound even for an unterminated last line.
func (f format) table(root *safefs.Root, name string, a Artifact, b binding, plan OutputPlan, rows map[source]observation, analysis *Analysis) error {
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
	names := strings.SplitN(strings.TrimSuffix(header, "\n"), "\t", len(f.Columns)+1)
	if len(names) != len(f.Columns) {
		return errEvidence
	}
	for i, c := range f.Columns {
		want := c.Name
		if i == 0 && f.BlankIndex.value {
			want = ""
		} else if h := c.Header.value; h != nil {
			want = *h.Prefix + string(plan.selection.Config[h.Param]) + *h.Suffix
		}
		if names[i] != want || f.BlankIndex.value && slices.Contains(names[:i], want) {
			return errEvidence
		}
	}
	tokens := plan.byScope[b.scope]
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
		row, e := f.row(line)
		if e != nil {
			return e
		}
		id := a.Scope.ID
		if f.FileRole.present {
			file := plan.fixed[row[b.column]]
			if file.Role != f.FileRole.value || file.Owner != id {
				return errEvidence
			}
		} else if b.column != "" {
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
	if f.BlankIndex.value {
		analysis.checks[a.ID] = tableResult{Reader: f.Reader, Profile: a.Profile, Header: traceDigest(names), Rows: count}
	}
	return nil
}

func (d dictionary) measure(root *safefs.Root, dir string, artifacts []Artifact, plan OutputPlan, pruned map[string]bool, analysis *Analysis) ([]Measurement, error) {
	if d.QCFormat() != QCMeasurements || d.Metrics == nil || len(artifacts) == 0 || d.Version == "1.9" && plan.selection == nil || !d.delivery() && (!emptyList(d.Tracks) || !emptyList(d.Handoffs)) {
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
	metricBudget := 65536
	for _, m := range d.Metrics {
		r := d.Roles[m.Role]
		metricBudget -= len(owners[m.Scope])
		if d.tables() && metricBudget < 0 {
			return nil, errEvidence
		}
		if d.named() && (r.Cardinality != "one" || r.When.present || strings.Contains(r.Glob.value, "*")) {
			return nil, errEvidence
		}
		f := d.Formats[r.Profile]
		witness := cmp.Or(m.Records.value, r.Witness.value)
		if m.Scope != r.Scope && (witness == "" || d.Roles[witness].Scope != m.Scope) || (m.Owner == nil) != (m.Scope == "run") {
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
		if a.Profile != r.Profile || f.Visibility != "public" || f.Encoding != "identity" && f.Reader != "bedpe" ||
			a.Encoding != f.Encoding || a.Media != f.Media || a.Entity != f.Entity || a.Unit != f.Unit || a.Scaling != f.Scaling {
			return nil, ErrInventory
		}
		seen[a.ID], paths[a.Path], ids[k] = true, true, a.ID
		if f.Reader == "bytes" && d.named() && f.Media == "application/octet-stream" && f.Columns != nil && len(f.Columns) == 0 {
			continue
		}
		if d.tables() && f.Reader != "tsv" && f.Reader != "bytes" {
			if pruned[a.ID] {
				return nil, errEvidence
			}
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
		if err := f.table(root, name, a, b, plan, destination, analysis); err != nil {
			return nil, err
		}
	}
	if d.tables() {
		if err := analysis.readTables(d, root, dir, artifacts, plan, rows, bindings); err != nil {
			return nil, err
		}
	}
	for role, r := range d.Roles {
		if !d.named() && len(owners[r.Scope]) == 0 || !d.delivery() && string(r.Class) != "null" || !slices.Contains([]string{"one", "optional", "many"}, r.Cardinality) {
			return nil, errEvidence
		}
		for _, id := range owners[r.Scope] {
			if !d.named() && r.Cardinality == "one" && ids[source{role, id}] == "" {
				return nil, ErrInventory
			}
		}
		if r.Witness.present && d.Formats[r.Profile].Reader != "multiqc" {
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
		allowedUnit := slices.Contains([]string{"count", "fraction", "ratio", "score"}, m.Unit) || f.Reader == "multiqc" && m.Unit == "estimated_count"
		if !allowedUnit || col < 0 || f.Columns[col].Type == "string" || m.Selector == "" ||
			(f.Reader != "multiqc" && (f.Columns[col].Unit != m.Unit || m.Denominator != nil)) ||
			!identifier.MatchString(key) || !identifier.MatchString(m.Quantity) || f.Reader != "tsv" && f.Reader != "multiqc" ||
			!slices.Contains([]string{"required", "missing", "not_applicable"}, m.Policy) {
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
			if row != nil || f.Reader == "multiqc" {
				item.Sources = append(item.Sources, ids[src])
			}
			v := item.Value
			if v == "" {
				if m.Policy == "required" {
					return nil, errors.New("required measurement missing")
				}
				item.Status, item.Reason = m.Policy, "NOT_MEASURED"
				if f.Reader == "multiqc" {
					if m.Policy == "not_applicable" {
						item.Reason = "NOT_APPLICABLE"
					}
					if m.Denominator != nil && rows[source{r.Witness.value, id}].values[*m.Denominator] == "0" {
						item.Reason = "ZERO_DENOMINATOR"
					}
				}
			} else {
				if m.Records.present {
					evidence := ids[source{m.Records.value, id}]
					if result, ok := analysis.checks[evidence]; !ok || v != strconv.Itoa(result.Rows) {
						return nil, errEvidence
					}
				}
				if m.Unit == "count" && strings.ContainsAny(v, ".-") ||
					m.Unit == "fraction" && !inUnitInterval(v) {
					return nil, errEvidence
				}
				item.Status, item.Flag = "measured", "unclassified"
			}
			metrics = append(metrics, item)
		}
	}
	return metrics, nil
}
