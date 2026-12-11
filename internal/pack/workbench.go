package pack

import (
	"bytes"
	"encoding/json"
	"io/fs"
	"math"
	"strconv"
)

type WorkbenchRow struct {
	ID    string            `json:"row_id"`
	Cells map[string]string `json:"cells"`
}

func (a *AST) WorkbenchInputs(config, options object, editing []WorkbenchRow) (object, error) {
	var schema object
	if json.Unmarshal(a.projection, &schema) != nil {
		return nil, fs.ErrInvalid
	}
	child := func(m object, k string) object { next, _ := m[k].(object); return next }
	cols := child(child(child(child(schema, "properties"), "samples"), "items"), "properties")
	rows := make([]any, 0, len(editing))
	seen := map[string]bool{}
	if len(editing) > 2000 {
		return nil, fs.ErrInvalid
	}
	for _, r := range editing {
		if !ident.MatchString(r.ID) || seen[r.ID] {
			return nil, fs.ErrInvalid
		}
		seen[r.ID] = true
		sample := object{}
		for k, v := range r.Cells {
			def := child(cols, k)
			if def == nil || len(v) > 4096 {
				return nil, fs.ErrInvalid
			}
			switch def["type"] {
			case "integer", "number":
				if v == "" {
					continue
				}
				n, e := strconv.ParseFloat(v, 64)
				if e != nil || !json.Valid([]byte(v)) || math.IsInf(n, 0) || math.IsNaN(n) || def["type"] == "integer" && (math.Trunc(n) != n || math.Abs(n) > 9007199254740991) {
					return nil, fs.ErrInvalid
				}
				sample[k] = json.Number(v)
			case "string":
				sample[k] = v
			default:
				return nil, fs.ErrInvalid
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
