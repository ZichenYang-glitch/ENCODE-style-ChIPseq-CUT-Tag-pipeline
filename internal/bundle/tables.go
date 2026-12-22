package bundle

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"io"
	"math/big"
	"path"
	"reflect"
	"regexp"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const TableValidator = "helixweave-tables"
const TableVersion = "1"

type validation struct {
	Reference planField[*bool]  `json:"reference_required,omitempty"`
	Driver    string            `json:"driver"`
	ID        string            `json:"validator_id"`
	Version   string            `json:"validator_version"`
	QCHook    planField[string] `json:"qc_hook_sha256,omitempty"`
}
type matrixRule struct {
	Quant     string          `json:"quant_role,omitempty"`
	SumByGene planField[bool] `json:"sum_by_gene,omitempty"`
	Trim      *filter         `json:"trim,omitempty"`
	Mapping   *filter         `json:"mapping,omitempty"`
}
type filter struct {
	Metric    string `json:"metric"`
	Threshold string `json:"threshold"`
	Notice    string `json:"notice_role,omitempty"`
}

func (s ResultSchema) nextflowContract() bool {
	return s.Version == "1.7" || s.Version == "1.8" || s.Version == "1.10"
}

// A Nextflow contract can opt into tables. A table contract can use the Nextflow driver.
func (s ResultSchema) requiresTables() bool { return s.Version == "1.5" || s.tableDelivery() }
func (s ResultSchema) requiresTrace() bool  { return s.Version == "1.4" || s.nextflowContract() }

func (d dictionary) tables() bool {
	return d.requiresTables() || d.nextflowContract() && d.Validation.present
}
func (d dictionary) traced() bool {
	return d.requiresTrace() || d.tables() && d.Validation.value.Driver == "nextflow"
}

// CheckContract also runs at installation and CLI compilation. The standalone
// reader must be able to reject a malformed contract without a Pack cache.
func CheckContract(raw []byte) error {
	var d dictionary
	if !d.decode(raw) {
		return errEvidence
	}
	return nil
}

func (d dictionary) validTables() bool {
	v := d.Validation.value
	if d.tables() != d.Validation.present || d.tables() && (v == nil || v.ID != TableValidator || v.Version != TableVersion || v.Driver != "nextflow" && v.Driver != "custom") {
		return false
	}
	if d.nextflowContract() && v != nil && v.Driver != "nextflow" {
		return false
	}
	if v != nil && v.QCHook.present && (d.InternalImages.present || !sha256Hex.MatchString(v.QCHook.value)) {
		return false
	}
	if !d.validRecordCounts() {
		return false
	}
	for _, f := range d.Formats {
		if d.fileDelivery() && (f.Reader != "bytes" || f.Media != "application/octet-stream" || f.Encoding != "identity" ||
			f.Columns == nil || len(f.Columns) != 0 || f.Unit != "bytes" || f.Scaling != "none" || f.Visibility != "public") {
			return false
		}
		if (f.Reader == "bedpe") != f.ScoreMin.present || f.ScoreMin.present && (d.Version != "1.9" || !configName.MatchString(f.ScoreMin.value)) ||
			f.BlankIndex.present && (d.Version != "1.9" || f.Reader != "tsv" || !f.BlankIndex.value || !f.validProfile()) {
			return false
		}
		if !d.tables() && slices.Contains([]string{"multiqc", "salmon_quant", "matrix", "tx2gene"}, f.Reader) {
			return false
		}
		for i, c := range f.Columns {
			if h := c.Header.value; c.Header.present && (i == 0 || !f.BlankIndex.value || h == nil || !configName.MatchString(h.Param) ||
				h.Prefix == nil || h.Suffix == nil || strings.ContainsAny(*h.Prefix+*h.Suffix, "\x00\r\n\t")) {
				return false
			}
			if (c.Quantity.present || c.Numerator.present || c.Denominator.present) && (!d.tables() || f.Reader != "multiqc") {
				return false
			}
		}
	}
	table, notices := false, map[string]bool{}
	for role, r := range d.Roles {
		if !d.tables() {
			if r.Matrix.present || r.Mapping.present || r.ReadGroups.present {
				return false
			}
			continue
		}
		f := d.Formats[r.Profile]
		if r.ReadGroups.present && (f.Reader != "multiqc" || f.Entity != "sample" || !r.Witness.present || r.Cardinality != "one" || r.When.present || !d.validReadGroups(role, f)) {
			return false
		}
		if (f.Reader == "matrix") != r.Matrix.present || (f.Reader == "salmon_quant") != r.Mapping.present {
			return false
		}
		if f.Reader == "bytes" && (f.Unit != "bytes" || f.Scaling != "none") {
			return false
		}
		if f.Reader == "bytes" || f.Reader == "tsv" || f.Reader == "bedpe" {
			continue
		}
		table = true
		if !f.validProfile() || r.Cardinality == "many" || strings.Contains(r.Glob.value, "*") ||
			(f.Reader == "salmon_quant" && r.Scope != "sample") || (f.Reader != "salmon_quant" && r.Scope != "run") ||
			f.Reader != "multiqc" && r.Witness.present {
			return false
		}
		switch f.Reader {
		case "matrix":
			m := r.Matrix.value
			if m == nil || d.annotated && m.Quant == "" {
				return false
			}
			if m.SumByGene.present && (!m.SumByGene.value || m.Quant == "") {
				return false
			}
			if m.Quant != "" {
				q := d.Roles[m.Quant]
				qf := d.Formats[q.Profile]
				if qf.Reader != "salmon_quant" || f.Unit == "integer_count" || f.Scaling != "none" {
					return false
				}
				if m.SumByGene.value {
					if !d.annotated || f.Entity != "gene" || f.Unit != "estimated_count" && f.Unit != "tpm" {
						return false
					}
				} else if qf.Entity != f.Entity {
					return false
				}
				if d.annotated {
					link := d.Roles[q.Mapping.value]
					if len(d.Formats[link.Profile].Columns) != 3 {
						return false
					}
					annotation := "gene_id"
					if f.Entity == "gene" {
						annotation = "gene_name"
					}
					if len(f.Columns) != 2 || f.Columns[1].Name != annotation || f.Columns[1].Unit != "id" {
						return false
					}
				}
			}
			for _, stage := range []*filter{m.Trim, m.Mapping} {
				if stage == nil {
					continue
				}
				metric := d.Metrics[stage.Metric]
				source := d.Formats[d.Roles[metric.Role].Profile]
				if metric.Scope != "sample" || source.Reader != "multiqc" || source.Entity != "sample" || !identifier.MatchString(stage.Threshold) ||
					stage == m.Trim && (metric.Quantity != "trimmed_reads" || metric.Unit != "count") ||
					stage == m.Mapping && (metric.Quantity != "mapped_fraction" || metric.Unit != "fraction") {
					return false
				}
				if stage.Notice != "" {
					unit := "count"
					if stage == m.Mapping {
						unit = "percent"
					}
					notice := d.Roles[stage.Notice]
					nf := d.Formats[notice.Profile]
					if notice.Witness.present || notice.When.present || notice.Cardinality != "one" || nf.Reader != "multiqc" || nf.Entity != "sample" || len(nf.Columns) != 2 ||
						nf.Columns[1].Quantity.value != metric.Quantity || nf.Columns[1].Unit != unit {
						return false
					}
					notices[stage.Notice] = true
				}
			}
		case "tx2gene":
			if len(f.Columns) == 3 && d.Version != "1.10" {
				return false
			}
		case "salmon_quant":
			name := path.Base(r.Glob.value)
			if f.Entity == "gene" && name != "quant.genes.sf" || f.Entity == "transcript" && name != "quant.sf" {
				return false
			}
			link := d.Roles[r.Mapping.value]
			mf := d.Formats[link.Profile]
			// The annotated mapping requires complete transcript evidence.
			// A gene-level file cannot stand in for those observations.
			annotated := len(mf.Columns) == 3
			if link.Cardinality != "one" || link.When.present || mf.Reader != "tx2gene" ||
				r.PublishedDirectory.present != annotated || annotated && f.Entity != "transcript" {
				return false
			}
		case "multiqc":
			if r.Witness.present && !d.validSummary(role, f, r.Witness.value) {
				return false
			}
		}
	}
	if table != d.tables() && !d.delivery() {
		return false
	}
	if table {
		for role, r := range d.Roles {
			if d.Formats[r.Profile].Reader == "multiqc" && !r.Witness.present && !notices[role] {
				return false
			}
		}
	}
	return true
}

func (f format) validProfile() bool {
	if f.Visibility != "public" || f.Media != "text/tab-separated-values" || f.Encoding != "identity" || len(f.Columns) == 0 || len(f.Columns) > 256 {
		return false
	}
	names := map[string]bool{}
	for _, c := range f.Columns {
		if c.Name == "" || names[c.Name] || strings.ContainsAny(c.Name, "\x00\r\n\t") || !identifier.MatchString(c.Unit) {
			return false
		}
		names[c.Name] = true
	}
	first := f.Columns[0]
	if first.Type != "string" || first.Unit != "id" || first.Quantity.present || first.Numerator.present || first.Denominator.present {
		return false
	}
	if f.Reader == "matrix" || f.Reader == "salmon_quant" {
		if f.Entity != "gene" && f.Entity != "transcript" {
			return false
		}
	}
	switch f.Reader {
	case "tsv":
		return f.BlankIndex.value && f.Entity == "sample" && f.Scaling == "none" && f.Unit == "row"
	case "matrix":
		if f.Entity == "gene" && first.Name != "gene_id" ||
			f.Entity == "transcript" && !slices.Contains([]string{"transcript_id", "tx_id", "tx"}, first.Name) {
			return false
		}
		for _, c := range f.Columns {
			if c.Type != "string" {
				return false
			}
		}
		return (f.Scaling == "none" && slices.Contains([]string{"estimated_count", "integer_count", "tpm", "bp"}, f.Unit)) ||
			f.Unit == "estimated_count" && (f.Scaling == "scaledTPM" || f.Scaling == "lengthScaledTPM")
	case "salmon_quant":
		if len(f.Columns) != 5 || f.Unit != "mixed" || f.Scaling != "none" {
			return false
		}
		for i, c := range f.Columns {
			if c.Name != [5]string{"Name", "Length", "EffectiveLength", "TPM", "NumReads"}[i] || c.Type != [5]string{"string", "integer", "decimal", "decimal", "decimal"}[i] || c.Unit != [5]string{"id", "bp", "bp", "tpm", "estimated_count"}[i] {
				return false
			}
		}
		return true
	case "tx2gene":
		if f.Scaling != "none" || f.Entity != "transcript" || f.Unit != "id" || len(f.Columns) < 2 || f.Columns[1].Name != "gene_id" || f.Columns[1].Type != "string" || f.Columns[1].Unit != "id" {
			return false
		}
		if len(f.Columns) == 2 {
			return first.Name == "tx_id" || first.Name == "transcript_id"
		}
		return len(f.Columns) == 3 && first.Name == "transcript_id" && f.Columns[2].Name == "gene_name" && f.Columns[2].Type == "string" && f.Columns[2].Unit == "id"
	case "multiqc":
		if first.Name != "Sample" || f.Scaling != "none" || f.Unit != "mixed" || !slices.Contains([]string{"sample", "read1", "read2"}, f.Entity) || len(f.Columns) < 2 {
			return false
		}
		for _, c := range f.Columns[1:] {
			if !slices.Contains([]string{"count", "estimated_count", "percent", "fraction", "ratio", "score"}, c.Unit) ||
				!identifier.MatchString(c.Quantity.value) || c.Type != "integer" && c.Type != "decimal" || (c.Type == "integer") != (c.Unit == "count") ||
				c.Numerator.present != c.Denominator.present || c.Numerator.present && (c.Numerator.value == "" || !identifier.MatchString(c.Denominator.value) || c.Numerator.value == c.Denominator.value) {
				return false
			}
		}
		return true
	}
	return false
}

type tableResult struct {
	Reader  string        `json:"reader"`
	Profile string        `json:"format_profile"`
	Header  string        `json:"header_sha256,omitempty"`
	Rows    int           `json:"rows"`
	Metrics []Measurement `json:"metrics,omitempty"`
}

type Analysis struct {
	Handoffs   []Handoff
	Tracks     []TrackInput
	Metrics    []Measurement
	Membership []Membership
	checks     map[string]tableResult
	details    map[string]json.RawMessage
	contract   string
}

func Analyze(root *safefs.Root, raw []byte, artifacts []Artifact, plan OutputPlan) (Analysis, error) {
	var d dictionary
	if !d.decode(raw) {
		return Analysis{}, errEvidence
	}
	return d.inspect(root, "", artifacts, plan, nil)
}

func (d dictionary) inspect(root *safefs.Root, dir string, artifacts []Artifact, p OutputPlan, pruned map[string]bool) (Analysis, error) {
	a := Analysis{contract: d.digest}
	if d.tables() {
		a.checks = map[string]tableResult{}
	}
	metrics, err := d.measure(root, dir, artifacts, p, pruned, &a)
	a.Metrics = metrics
	if err != nil {
		return a, err
	}
	for _, m := range metrics {
		if len(m.Sources) != 1 {
			continue
		}
		id := m.Sources[0]
		if check, ok := a.checks[id]; ok {
			check.Metrics = append(check.Metrics, m)
			a.checks[id] = check
		}
	}
	for i, item := range artifacts {
		var mapping RoleMapping
		if d.delivery() {
			mapping = d.Roles[item.Role].RoleMapping
		}
		if dir == "" {
			artifacts[i].RoleMapping = mapping
		} else if !reflect.DeepEqual(mapping, item.RoleMapping) {
			return a, errEvidence
		}
		want := a.details[item.ID]
		if dir == "" {
			artifacts[i].Details = want
		} else if string(want) != string(item.Details) {
			return a, errEvidence
		}
	}
	if d.delivery() {
		err = a.deliver(d, p, artifacts)
	}
	return a, err
}

// The scanner has a hard row bound even on an unterminated line. Never use
// ScanLines here: it strips carriage returns. Digest exactly the bytes parsed.
func (f format) scan(root *safefs.Root, dir string, a Artifact, visit func([]string, bool) error) (tableResult, error) {
	result := tableResult{Profile: a.Profile, Reader: f.Reader}
	name := path.Join(dir, a.Path)
	if dir == "" {
		name = strings.TrimPrefix(a.Path, "results/")
	}
	file, err := root.Read(name)
	if err != nil {
		return result, err
	}
	defer func() { _ = file.Close() }()
	h := sha256.New()
	src := &io.LimitedReader{R: file, N: a.Size + 1}
	input := io.TeeReader(src, h)
	width, limit, lineLimit := 0, 4097, 1<<20
	if f.Reader == "bedpe" {
		// Headerless BEDPE. Digest the original gzip stream and count
		// validated records through EOF, including the gzip trailer.
		gz, err := gzip.NewReader(input)
		if err != nil {
			return result, errEvidence
		}
		defer func() { _ = gz.Close() }()
		input, width, limit, lineLimit = gz, 10, 11, 64<<10
	}
	reader := bufio.NewScanner(input)
	reader.Buffer(make([]byte, 4096), lineLimit)
	reader.Split(func(data []byte, eof bool) (int, []byte, error) {
		if i := bytes.IndexByte(data, '\n'); i >= 0 {
			return i + 1, data[:i], nil
		}
		if eof && len(data) > 0 {
			return len(data), data, nil
		}
		return 0, nil, nil
	})
	for reader.Scan() {
		line := reader.Text()
		if !utf8.ValidString(line) || strings.ContainsAny(line, "\r\x00") {
			return result, errEvidence
		}
		cells := strings.SplitN(line, "\t", limit)
		if width == 0 {
			width = len(cells)
			limit = width + 1
			if width > 4096 || width < len(f.Columns) || (f.Reader != "matrix" && width != len(f.Columns)) {
				return result, errEvidence
			}
			seen := map[string]bool{}
			for i, x := range cells {
				if x == "" || seen[x] || i < len(f.Columns) && x != f.Columns[i].Name {
					return result, errEvidence
				}
				seen[x] = true
			}
			result.Header = traceDigest(cells)
		} else {
			if len(cells) != width {
				return result, errEvidence
			}
			result.Rows++
		}
		if err := visit(cells, result.Rows == 0); err != nil {
			return result, err
		}
	}
	if reader.Err() != nil || width == 0 || (result.Rows == 0 && f.Reader != "multiqc") || src.N != 1 || hex.EncodeToString(h.Sum(nil)) != a.SHA256 {
		return result, errEvidence
	}
	return result, nil
}

var physical = regexp.MustCompile(`^-?[0-9]{1,26}(\.[0-9]{1,18})?([eE][+-]?[0-9]{1,2})?$`)

// Keep machine TSV spellings separate from the canonical public Decimal.
// Restrict the exponent before constructing a rational.
func number(raw string, signed, integer bool) (string, bool) {
	if !physical.MatchString(raw) || !signed && raw[0] == '-' || integer && strings.ContainsAny(raw, ".Ee") {
		return "", false
	}
	if decimal.MatchString(raw) && raw != "-0" {
		return raw, true
	}
	n, ok := new(big.Rat).SetString(raw)
	if !ok {
		return "", false
	}
	v := decimalText(n)
	check, ok := new(big.Rat).SetString(v)
	return v, ok && decimal.MatchString(v) && check.Cmp(n) == 0
}
