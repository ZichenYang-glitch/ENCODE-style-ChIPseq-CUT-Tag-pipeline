package pack

import (
	"bytes"
	"encoding/json"
	"io/fs"
	"math"
	"slices"
	"strconv"
	"strings"
)

type WorkbenchRow struct {
	ID    string            `json:"row_id"`
	Cells map[string]string `json:"cells"`
}

const MaxDraftRows = 2000

var reservedDraftFields = strings.Fields("__proto__ prototype constructor issues revision base_revision snapshot_id run_id contract_sha256 file_ref confirmed")

func SafeField(k string) bool {
	return ident.MatchString(k) && !slices.Contains(reservedDraftFields, k)
}
func CellValue(v any) (string, bool) {
	s, ok := v.(string)
	return s, ok && len(s) <= 4096 && !strings.ContainsAny(s, "/\\\x00\r\n")
}

// ValidDraftRow is shared by the editor and the read-only catalog projection.
func ValidDraftRow(id string, cells map[string]any) bool {
	if cells == nil || !ident.MatchString(id) {
		return false
	}
	for k, v := range cells {
		if _, ok := CellValue(v); !ok || !SafeField(k) {
			return false
		}
	}
	return true
}

// Use the same canonical field constraints for partial draft projection and
// confirmation. The native schema can narrow them but cannot relax them.
func validIdentity(key string, value any) bool {
	field := intakeSchema.Properties["rows"].Items2020.Properties[key]
	return field != nil && field.Validate(value) == nil
}

// IntakeRow keeps malformed edits in the editing cells only. A reserved
// identity never falls through into pack_fields, even when it is incomplete.
func (r WorkbenchRow) IntakeRow() Row {
	text := func(key, value string) *string {
		if value == "" || !validIdentity(key, value) {
			return nil
		}
		return &value
	}
	replicate := func(key string) *int {
		value := r.Cells[key]
		n, err := strconv.ParseFloat(value, 64)
		if err != nil || !EqualJSON(json.Number(value), n) || !validIdentity(key, n) {
			return nil
		}
		return new(int(n))
	}
	cells := r.Cells
	sample := cells["sample_id"]
	if sample == "" {
		sample = cells["sample"]
	}
	row := Row{
		ID: r.ID, Sample: text("sample_id", sample), Fields: object{},
		R1: text("r1_binding_id", cells["fastq_1"]), R2: text("r2_binding_id", cells["fastq_2"]),
		Library: text("library_id", cells["library_id"]), Lane: text("lane_id", cells["lane_id"]),
		Assay: text("assay", cells["assay"]), Layout: text("layout", cells["layout"]), Role: text("role", cells["role"]),
		Experiment: text("experiment_id", cells["experiment_id"]), Control: text("control_sample_id", cells["control_sample_id"]),
		Reference:  text("reference_id", cells["reference_id"]),
		Biological: replicate("biological_replicate"), Technical: replicate("technical_replicate"),
	}
	for k, v := range cells {
		if k != "sample" && !slices.Contains(intakeKeys, k) {
			row.Fields[k] = v
		}
	}
	return row
}

func (a *AST) WorkbenchInputs(config, options object, editing []WorkbenchRow) (object, error) {
	// Partial drafts may be incomplete, but must never store a reference
	// flag or its source as an editable override.
	if len(a.flagKeys) > 0 {
		for _, values := range []object{config, options} {
			for key := range values {
				if a.flagKeys[spelling(key)] {
					return nil, fs.ErrInvalid
				}
			}
		}
	}
	rows := make([]any, 0, len(editing))
	seen := map[string]bool{}
	if len(editing) > maxSampleRows {
		return nil, fs.ErrInvalid
	}
	for _, r := range editing {
		if !ident.MatchString(r.ID) || seen[r.ID] {
			return nil, fs.ErrInvalid
		}
		seen[r.ID] = true
		sample := object{}
		for k, v := range r.Cells {
			def := asObject(a.cells[k])
			if def == nil || len(v) > 4096 {
				return nil, fs.ErrInvalid
			}
			switch def["type"] {
			case "integer", "number":
				if v == "" {
					continue
				}
				n, e := strconv.ParseFloat(v, 64)
				if e != nil || !json.Valid([]byte(v)) || math.IsInf(n, 0) || math.IsNaN(n) || def["type"] == "integer" && math.Trunc(n) != n || math.Abs(n) > 9007199254740991 {
					return nil, fs.ErrInvalid
				}
				sample[k] = json.Number(v)
			case "string":
				sample[k] = v
			default:
				return nil, fs.ErrInvalid
			}
		}
		// The workbench transports every string column, including empty R2.
		for k, v := range a.cells {
			if _, ok := sample[k]; !ok && asObject(v)["type"] == "string" {
				sample[k] = ""
			}
		}
		rows = append(rows, sample)
	}
	return object{"config": config, "options": options, "samples": rows}, nil
}

// ProjectStoredDraft is injected at assembly so storage can independently
// verify the signed canonical inputs using the installed Pack contract.
func (a *AST) ProjectStoredDraft(wf, contract string, raw []byte) ([]byte, error) {
	if a.ID() != wf || Digest(a.projection) != contract {
		return nil, fs.ErrInvalid
	}
	var d struct {
		Config, Options object
		Rows            []WorkbenchRow `json:"sample_rows"`
	}
	dec := json.NewDecoder(bytes.NewReader(raw))
	dec.UseNumber()
	if e := dec.Decode(&d); e != nil {
		return nil, e
	}
	if d.Config == nil || d.Options == nil || d.Rows == nil {
		return nil, fs.ErrInvalid
	}
	inputs, e := a.WorkbenchInputs(d.Config, d.Options, d.Rows)
	if e != nil {
		return nil, e
	}
	return canonical(inputs)
}
