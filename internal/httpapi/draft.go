package httpapi

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"math"
	"slices"
	"strconv"
	"strings"
	"time"
)

type draft struct {
	payload  json.RawMessage
	ID       string `json:"draft_id"`
	Workflow string `json:"workflow_id"`
	Pack     string `json:"pack_id"`
	Version  string `json:"schema_version"`
	Revision int64  `json:"revision"`
	Contract string `json:"contract_sha256"`
	Config   object `json:"config"`
	Options  object `json:"options"`
	Rows     []row  `json:"sample_rows"`
}
type row struct {
	ID    string            `json:"row_id"`
	Cells map[string]string `json:"cells"`
}

func (s *server) draft(ctx context.Context, p run.Principal) (draft, error) {
	d := draft{Workflow: s.Workflow.ID(), Pack: s.Workflow.ID(), Version: "intake-draft-workbench-v1", Contract: s.contract, Config: object{}, Options: object{}, Rows: []row{}}
	v, e := s.Store.GetDraft(ctx, p, d.Pack)
	if errors.Is(e, sql.ErrNoRows) {
		return d, nil
	}
	if e != nil {
		return d, e
	}
	d.payload = v.Payload
	doc, e := pack.JSON(v.Payload)
	m, ok := doc.(object)
	if e != nil || !ok {
		return d, invalid
	}
	d.Config, d.Options = child(m, "config"), child(m, "options")
	if rows, ok := m["sample_rows"].([]any); ok {
		if e := appendRows(&d, rows); e != nil {
			return d, e
		}
	} else {
		// Stage 3 stored normalized inputs with no editing row IDs.
		samples, ok := m["samples"].([]any)
		if !ok {
			return d, invalid
		}
		for i, v := range samples {
			cells := map[string]string{}
			fields, ok := v.(object)
			if !ok {
				return d, invalid
			}
			for k, cell := range fields {
				switch c := cell.(type) {
				case string:
					cells[k] = c
				case json.Number:
					cells[k] = c.String()
				default:
					return d, invalid
				}
			}
			d.Rows = append(d.Rows, row{"row-" + strconv.Itoa(i+1), cells})
		}
	}
	d.ID, d.Revision, d.Contract = v.SnapshotID, v.Revision, v.Contract
	return d, nil
}
func child(m object, k string) object { next, _ := m[k].(object); return next }
func (s *server) inputs(d draft) (object, error) {
	var schema object
	if json.Unmarshal(s.Workflow.Projection(), &schema) != nil {
		return nil, invalid
	}
	cols := child(child(child(child(schema, "properties"), "samples"), "items"), "properties")
	rows := make([]any, 0, len(d.Rows))
	seen := map[string]bool{}
	if len(d.Rows) > 2000 {
		return nil, invalid
	}
	for _, r := range d.Rows {
		if !identifier.MatchString(r.ID) || seen[r.ID] {
			return nil, invalid
		}
		seen[r.ID] = true
		sample := object{}
		for k, v := range r.Cells {
			def := child(cols, k)
			if def == nil || len(v) > 4096 {
				return nil, invalid
			}
			switch def["type"] {
			case "integer", "number":
				if v == "" {
					continue
				}
				n, e := strconv.ParseFloat(v, 64)
				if e != nil || !json.Valid([]byte(v)) || math.IsInf(n, 0) || math.IsNaN(n) || def["type"] == "integer" && (math.Trunc(n) != n || math.Abs(n) > 9007199254740991) {
					return nil, invalid
				}
				sample[k] = json.Number(v)
			case "string":
				sample[k] = v
			default:
				return nil, invalid
			}
		}
		rows = append(rows, sample)
	}
	return object{"config": d.Config, "options": d.Options, "samples": rows}, nil
}
func (s *server) check(ctx context.Context, inputs object) ([]object, error) {
	issue := func(code, path string) object { return object{"code": code, "path": path, "severity": "error"} }
	if _, e := s.Workflow.Parameters(inputs, nil, nil); e != nil {
		return []object{issue("INVALID_INPUTS", "inputs")}, nil
	}
	if _, e := s.Workflow.SampleSheet(inputs); e != nil {
		return []object{issue("INVALID_SAMPLE", "samples")}, nil
	}
	if _, _, ok := s.Workflow.Hook("validate"); ok {
		result, e := s.Hooks.Run(ctx, s.Workflow, hook.Call{Verb: "validate", Inputs: inputs})
		if e != nil {
			if e.Error() != "HOOK_REJECTED" {
				return nil, unavailable
			}
			issues := []object{}
			for _, v := range result.Issues {
				issues = append(issues, issue(v.Code, v.Path))
			}
			if len(issues) == 0 {
				return nil, unavailable
			}
			return issues, nil
		}
	}
	return []object{}, nil
}
func (s *server) match(d draft, m object) error {
	if d.Contract != s.contract || m["contract_sha256"] != d.Contract {
		return problem{409, "CONTRACT_CONFLICT"}
	}
	if revision(m["base_revision"]) != d.Revision || str(m["draft_id"]) != d.ID {
		return run.ErrConflict
	}
	return nil
}
func (s *server) validate(ctx context.Context, p run.Principal, m object) (any, error) {
	if !exact(m, "draft_id", "base_revision", "contract_sha256", "config", "options", "samples", "mode") {
		return nil, invalid
	}
	d, e := s.draft(ctx, p)
	if e != nil {
		return nil, e
	}
	if e = s.match(d, m); e != nil {
		return nil, e
	}
	inputs := object{"config": m["config"], "options": m["options"], "samples": m["samples"]}
	issues, e := s.check(ctx, inputs)
	if e != nil {
		return nil, e
	}
	res := object{"valid": len(issues) == 0, "issues": issues, "snapshot_id": nil, "snapshot_sha256": nil}
	if m["mode"] == "shadow" || len(issues) > 0 {
		return res, nil
	}
	expected, e := s.inputs(d)
	if e != nil || !pack.EqualJSON(inputs, expected) {
		return nil, run.ErrStale
	}
	// Stage 3 consumes canonical Pack inputs. Never sign editing rows as engine inputs.
	persisted, e := pack.JSON(d.payload)
	if e != nil || !pack.EqualJSON(inputs, persisted) {
		return nil, problem{503, "SNAPSHOT_PROJECTION_REQUIRED"}
	}
	snap, e := s.Store.IssueSnapshot(ctx, p, run.DraftInput{Workflow: d.Pack, Contract: d.Contract, Revision: d.Revision, Payload: d.payload}, json.RawMessage("[]"), time.Now().Add(15*time.Minute))
	if e != nil {
		return nil, e
	}
	res["snapshot_id"], res["snapshot_sha256"] = snap.SnapshotID, snap.Digest
	return res, nil
}
func safeField(k string) bool {
	return identifier.MatchString(k) && !slices.Contains(strings.Fields("__proto__ prototype constructor issues revision base_revision snapshot_id run_id contract_sha256 file_ref confirmed"), k)
}
func cellValue(v any) (string, bool) {
	s, ok := v.(string)
	return s, ok && len(s) <= 4096 && !strings.ContainsAny(s, "/\\\x00\r\n")
}
func (s *server) edit(ctx context.Context, p run.Principal, m object, bearer bool) (any, error) {
	d, e := s.draft(ctx, p)
	if e != nil {
		return nil, e
	}
	if e = s.match(d, m); e != nil {
		return nil, e
	}
	patch := m["schema_version"] == "intake-patch-v1"
	if patch {
		if !exact(m, "schema_version", "proposal_id", "agent_id", "draft_id", "base_revision", "contract_sha256", "commands") || !identifier.MatchString(str(m["proposal_id"])) || !identifier.MatchString(str(m["agent_id"])) {
			return nil, invalid
		}
		commands, ok := m["commands"].([]any)
		if !ok || len(commands) == 0 || len(commands) > 128 {
			return nil, invalid
		}
		for _, raw := range commands {
			cmd, _ := raw.(object)
			if e = apply(&d, cmd); e != nil {
				return nil, e
			}
		}
	} else {
		if bearer {
			return nil, problem{403, "PATCH_REQUIRED"}
		}
		if !exact(m, "draft_id", "base_revision", "contract_sha256", "config", "options", "sample_rows") {
			return nil, invalid
		}
		d.Config, d.Options = child(m, "config"), child(m, "options")
		rows, ok := m["sample_rows"].([]any)
		if !ok || d.Config == nil || d.Options == nil {
			return nil, invalid
		}
		d.Rows = []row{}
		if e = appendRows(&d, rows); e != nil {
			return nil, e
		}
	}
	inputs, e := s.inputs(d)
	if e != nil {
		return nil, e
	}
	if len(d.Rows) > 0 || patch || len(d.Config) > 0 || len(d.Options) > 0 {
		issues, e := s.check(ctx, inputs)
		if e != nil {
			return nil, e
		}
		if len(issues) > 0 {
			return nil, invalid
		}
	}
	if patch && bearer {
		return object{"proposal": m, "preview": d, "requires_human_approval": true}, nil
	}
	raw, e := json.Marshal(object{"config": d.Config, "options": d.Options, "sample_rows": d.Rows})
	if e != nil {
		return nil, e
	}
	saved, e := s.Store.SaveDraft(ctx, p, run.DraftInput{Workflow: d.Pack, Revision: d.Revision, Contract: d.Contract, Payload: raw})
	if e != nil {
		return nil, e
	}
	d.ID, d.Revision = saved.SnapshotID, saved.Revision
	return d, nil
}
func appendRows(d *draft, rows []any) error {
	if len(d.Rows)+len(rows) > 2000 {
		return invalid
	}
	for _, v := range rows {
		m, _ := v.(object)
		cells := child(m, "cells")
		if !exact(m, "row_id", "cells") || cells == nil || !identifier.MatchString(str(m["row_id"])) {
			return invalid
		}
		item := row{str(m["row_id"]), map[string]string{}}
		for k, v := range cells {
			s, ok := cellValue(v)
			if !safeField(k) || !ok {
				return invalid
			}
			item.Cells[k] = s
		}
		d.Rows = append(d.Rows, item)
	}
	return nil
}
func apply(d *draft, m object) error {
	find := func(id string) int { return slices.IndexFunc(d.Rows, func(r row) bool { return r.ID == id }) }
	switch m["type"] {
	case "set_cell":
		i := find(str(m["row_id"]))
		col := str(m["column"])
		v, ok := cellValue(m["value"])
		if !exact(m, "type", "row_id", "column", "value") || i < 0 || !safeField(col) || !ok {
			return invalid
		}
		d.Rows[i].Cells[col] = v
	case "add_rows":
		rows, ok := m["rows"].([]any)
		if !exact(m, "type", "rows") || !ok || len(rows) == 0 {
			return invalid
		}
		return appendRows(d, rows)
	case "remove_rows":
		ids, ok := m["row_ids"].([]any)
		if !exact(m, "type", "row_ids") || !ok || len(ids) == 0 {
			return invalid
		}
		for _, id := range ids {
			i := find(str(id))
			if i < 0 {
				return invalid
			}
			d.Rows = slices.Delete(d.Rows, i, i+1)
		}
	case "set_config":
		path, ok := m["path"].([]any)
		if d.Config == nil || !exact(m, "type", "path", "value") || !ok || len(path) == 0 || len(path) > 8 {
			return invalid
		}
		target := d.Config
		for i, v := range path {
			k := str(v)
			if !safeField(k) {
				return invalid
			}
			if i == len(path)-1 {
				switch x := m["value"].(type) {
				case string:
					if _, ok := cellValue(x); !ok {
						return invalid
					}
				case bool, json.Number:
				default:
					return invalid
				}
				target[k] = m["value"]
			} else {
				target = child(target, k)
				if target == nil {
					return invalid
				}
			}
		}
	default:
		return invalid
	}
	return nil
}
