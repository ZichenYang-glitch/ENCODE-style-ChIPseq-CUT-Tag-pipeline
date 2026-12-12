package pack

import (
	"bytes"
	"encoding/csv"
	"fmt"
)

func (a *AST) renderRows(rows []any) ([]byte, error) {
	var out bytes.Buffer
	w := csv.NewWriter(&out)
	s := a.decl.Engine.Sheet
	if s.Format == "tsv" {
		w.Comma = '\t'
	}
	if e := w.Write(s.Columns); e != nil {
		return nil, e
	}
	native := make([]any, 0, len(rows))
	tokens, _ := a.tokens(rows)
	for _, v := range rows {
		row := asObject(v)
		r := object{}
		for i, k := range a.columns {
			val, present := row[k]
			if !present || val == "" && asObject(a.cells[k])["anyOf"] != nil {
				continue
			}
			if a.FileOutputs() && (k == "sample" || k == "sample_id" || k == "control_sample_id") && val != "" {
				val = tokens[val.(string)]
			}
			r[s.Columns[i]] = val
		}
		native = append(native, r)
		if a.row.Items2020 == nil && a.row.Items == nil {
			if e := validate(a.row, r); e != nil {
				return nil, e
			}
		}
		cells := make([]string, len(s.Columns))
		for i, k := range s.Columns {
			if val, ok := r[k]; ok {
				cells[i] = fmt.Sprint(val)
			}
		}
		if e := w.Write(cells); e != nil {
			return nil, e
		}
	}
	if a.row.Items2020 != nil || a.row.Items != nil {
		if e := validate(a.row, native); e != nil {
			return nil, e
		}
	}
	w.Flush()
	return out.Bytes(), w.Error()
}
