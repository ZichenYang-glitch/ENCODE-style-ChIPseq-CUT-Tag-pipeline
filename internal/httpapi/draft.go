package httpapi

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"maps"
	"slices"
	"strconv"
	"strings"
	"time"
)

type draft struct {
	Updated     string              `json:"updated_at"`
	YAML        string              `json:"yaml_text"`
	ReferenceID *string             `json:"reference_profile_revision_id"`
	Intake      *pack.IntakeDraftV1 `json:"intake"`
	bindings    map[string]pack.ScanBinding
	Pairing     object `json:"pairing_confirmation"`
	digest      string
	ID          string `json:"draft_id"`
	Workflow    string `json:"workflow_id"`
	Pack        string `json:"pack_id"`
	Version     string `json:"schema_version"`
	Revision    int64  `json:"revision"`
	Contract    string `json:"contract_sha256"`
	Config      object `json:"config"`
	Options     object `json:"options"`
	Rows        []row  `json:"sample_rows"`
}
type row = pack.WorkbenchRow

func (s *server) draft(ctx context.Context, p run.Principal, scope uint8) (draft, error) {
	d := draft{ID: run.DraftID(p.User, s.Workflow.ID()), Workflow: s.Workflow.ID(), Pack: s.Workflow.ID(), Version: "intake-draft-workbench-v1", Contract: s.contract, Config: object{}, Options: object{}, Rows: []row{}}

	v, e := s.Store.GetDraft(ctx, p, d.Pack, scope)
	if errors.Is(e, sql.ErrNoRows) {
		if s.Reference != nil {
			d.ReferenceID = &s.Reference.Version
		}
		d.digest = pack.Digest([]byte("{}"))
		d.project()
		return d, nil
	}
	if e != nil {
		return d, e
	}
	d.digest = v.Digest
	m, e := parseObject(v.Payload)
	if e != nil {
		return d, invalid
	}
	d.Updated = str(m["updated_at"])
	if d.Updated == "" {
		d.Updated = v.Created
	}
	d.YAML = str(m["yaml_text"])
	if ref, ok := m["reference_profile_revision_id"]; ok {
		d.ReferenceID = nil
		if id, ok := ref.(string); ok {
			d.ReferenceID = &id
		}
	}
	d.Pairing = child(m, "pairing_confirmation")
	var private struct{ Bindings map[string]pack.ScanBinding }
	if e := json.Unmarshal(v.Payload, &private); e != nil {
		return d, e
	}
	d.bindings = private.Bindings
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
			d.Rows = append(d.Rows, row{ID: "row-" + strconv.Itoa(i+1), Cells: cells})
		}
	}
	d.ID, d.Revision, d.Contract = v.SnapshotID, v.Revision, v.Contract
	d.project()
	return d, nil
}
func child(m object, k string) object { next, _ := m[k].(object); return next }
func (s *server) inputs(d draft) (object, error) {
	for _, r := range d.Rows {
		for _, col := range s.Workflow.PathColumns() {
			if ref := r.Cells[col]; ref != "" {
				b, ok := d.bindings[ref]
				if !ok || s.Scanner.Check(b) != nil {
					return nil, invalid
				}
			}
		}
	}
	inputs, e := s.Workflow.WorkbenchInputs(d.Config, d.Options, d.Rows)
	if e != nil {
		return nil, invalid
	}
	return inputs, nil
}
func issue(code, path string) object {
	return object{"code": code, "message": code, "severity": "error", "path": path}
}
func (s *server) check(ctx context.Context, inputs object, bindings map[string]pack.ScanBinding) (pack.Confirmation, []object, error) {
	c, e := s.Workflow.Admit(s.InputSources, inputs, bindings)
	if e != nil {
		return c, []object{issue("INVALID_INPUTS", "inputs")}, nil
	}
	if _, _, ok := s.Workflow.Hook("validate"); ok {
		result, e := s.Hooks.Run(ctx, s.Workflow, hook.Call{Verb: "validate", Inputs: c.Inputs, Reference: c.Slots})
		if e != nil {
			if e.Error() != "HOOK_REJECTED" {
				return c, nil, unavailable
			}
			issues := []object{}
			for _, v := range result.Issues {
				issues = append(issues, issue(v.Code, v.Path))
			}
			if len(issues) == 0 {
				return c, nil, unavailable
			}
			return c, issues, nil
		}
	}
	return c, []object{}, nil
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
	var d draft
	var e error
	if m["mode"] != "shadow" || !exact(m, "config", "options", "samples", "mode") {
		if !exact(m, "draft_id", "base_revision", "contract_sha256", "config", "options", "samples", "mode") {
			return nil, invalid
		}
		scope := run.Read
		if m["mode"] == "issue_snapshot" {
			scope = run.Draft
		}
		d, e = s.draft(ctx, p, scope)
		if e != nil {
			return nil, e
		}
		if e = s.match(d, m); e != nil {
			return nil, e
		}
	}
	inputs := object{"config": m["config"], "options": m["options"], "samples": m["samples"]}
	confirmed, issues, e := s.check(ctx, inputs, d.bindings)
	if e != nil {
		return nil, e
	}
	res := object{"valid": len(issues) == 0, "issues": issues, "snapshot_id": nil, "snapshot_sha256": nil}
	if confirmed.Digest != "" && len(issues) == 0 {
		res["samplesheet_sha256"] = pack.Digest(confirmed.Sheet)
	}
	if m["mode"] == "shadow" || len(issues) > 0 {
		return res, nil
	}
	if len(d.bindings) > 0 && d.Pairing == nil {
		return nil, problem{409, "PAIRING_CONFIRMATION_REQUIRED"}
	}
	expected, e := s.inputs(d)
	if e != nil || !pack.EqualJSON(inputs, expected) {
		return nil, run.ErrStale
	}
	raw, e := json.Marshal(expected)
	if e != nil {
		return nil, e
	}
	if s.Reference != nil && (d.ReferenceID == nil || *d.ReferenceID != s.Reference.Version) || s.Reference == nil && d.ReferenceID != nil {
		return nil, run.ErrStale
	}
	snap, e := s.Store.IssueSnapshot(ctx, p, run.SnapshotRequest{Admission: confirmed.Digest, DraftID: d.ID, DraftDigest: d.digest, DraftInput: run.DraftInput{Workflow: d.Pack, Contract: d.Contract, Revision: d.Revision, Payload: raw}}, confirmed.References, time.Now().Add(15*time.Minute))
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

// A metadata edit may complete a scan row. File handles and previously
// assigned sample/lane identities remain attached to the original row ID.
func samePairing(before, after []row) bool {
	for i, r := range before {
		if i >= len(after) || r.ID != after[i].ID {
			return false
		}
		for _, k := range []string{"sample", "sample_id", "library_id", "lane_id", "layout", "fastq_1", "fastq_2"} {
			if (r.Cells[k] != "" || k == "fastq_1" || k == "fastq_2") && r.Cells[k] != after[i].Cells[k] {
				return false
			}
		}
	}
	return true
}

func (s *server) edit(ctx context.Context, p run.Principal, m object, bearer bool) (any, error) {
	d, e := s.draft(ctx, p, run.Draft)
	if e != nil {
		return nil, e
	}
	if e = s.match(d, m); e != nil {
		return nil, e
	}
	var deadline time.Time
	patch := m["schema_version"] == "intake-patch-v1"
	commands, present := m["commands"]
	if patch {
		if !exact(m, "schema_version", "proposal_id", "agent_id", "draft_id", "base_revision", "contract_sha256", "commands") || !identifier.MatchString(str(m["proposal_id"])) || !identifier.MatchString(str(m["agent_id"])) {
			return nil, invalid
		}
	} else {
		if bearer {
			return nil, problem{403, "PATCH_REQUIRED"}
		}
		m = maps.Clone(m)
		delete(m, "commands")
		if yaml, ok := m["yaml_text"]; ok {
			value, ok := yaml.(string)
			if !ok || len(value) > 256<<10 {
				return nil, invalid
			}
			d.YAML = value
			delete(m, "yaml_text")
		}
		if ref, ok := m["reference_profile_revision_id"]; ok {
			if ref != nil && (s.Reference == nil || ref != s.Reference.Version) {
				return nil, invalid
			}
			d.ReferenceID = nil
			if ref != nil {
				d.ReferenceID = &s.Reference.Version
			}
			delete(m, "reference_profile_revision_id")
		}
		if !exact(m, "draft_id", "base_revision", "contract_sha256", "config", "options", "sample_rows") {
			return nil, invalid
		}
		d.Config, d.Options = child(m, "config"), child(m, "options")
		rows, ok := m["sample_rows"].([]any)
		if !ok || d.Config == nil || d.Options == nil {
			return nil, invalid
		}
		oldRows := d.Rows
		d.Rows = []row{}
		if e = appendRows(&d, rows); e != nil {
			return nil, e
		}
		if !samePairing(oldRows, d.Rows) {
			d.Pairing = nil
		}
	}
	if patch || present {
		list, ok := commands.([]any)
		if !ok || len(list) == 0 || len(list) > 128 {
			return nil, invalid
		}
		for _, raw := range list {
			cmd, _ := raw.(object)
			if !patch && cmd["type"] == "clear_conditional" {
				path, ok := cmd["controller_path"].([]any)
				if !ok || len(path) == 0 || len(path) > 8 || !exact(cmd, "type", "controller_path", "confirmed") || cmd["confirmed"] != true {
					return nil, invalid
				}
				parent := d.Config
				for i, v := range path {
					k := str(v)
					if !safeField(k) {
						return nil, invalid
					}
					if i == len(path)-1 {
						delete(parent, k)
					} else {
						parent = child(parent, k)
					}
				}
				continue
			}
			if cmd["type"] == "apply_pairing" {
				if d.Pairing == nil && len(d.bindings) > 0 {
					return nil, invalid
				}
				if !exact(cmd, "type", "pairing_proposal_id", "proposal_digest") {
					return nil, invalid
				}
				id, sha := str(cmd["pairing_proposal_id"]), str(cmd["proposal_digest"])
				pair, bindings, e := s.Scanner.Confirm(ctx, p.User, d.ID, d.Contract, id, sha, d.Revision)
				if e != nil {
					return nil, invalid
				}
				if d.bindings == nil {
					d.bindings = map[string]pack.ScanBinding{}
				}
				maps.Copy(d.bindings, bindings)
				if deadline.IsZero() || pair.Expires.Before(deadline) {
					deadline = pair.Expires
				}
				for n, entry := range pair.Entries {
					d.Rows = append(d.Rows, row{ID: "scan-" + id + "-" + strconv.Itoa(n), Cells: entry.Cells})
				}
				d.Pairing = object{"scan_id": pair.Scan, "pairing_proposal_id": id, "confirmed_at": time.Now().UTC(), "proposal_digest": sha}
				continue
			}
			if cmd["type"] != "set_config" && (cmd["type"] != "set_cell" || slices.Contains(strings.Fields("sample sample_id library_id lane_id layout fastq_1 fastq_2"), str(cmd["column"]))) {
				d.Pairing = nil
			}
			if e = apply(&d, cmd); e != nil {
				return nil, e
			}
		}
	}
	inputs, e := s.inputs(d)
	if e != nil {
		return nil, e
	}
	if patch {
		_, issues, e := s.check(ctx, inputs, d.bindings)
		if e != nil {
			return nil, e
		}
		if len(issues) > 0 {
			return nil, invalid
		}
	}
	used := map[string]bool{}
	for _, row := range d.Rows {
		for _, column := range s.Workflow.PathColumns() {
			used[row.Cells[column]] = true
		}
	}
	for ref := range d.bindings {
		if !used[ref] {
			delete(d.bindings, ref)
		}
	}
	if patch && bearer {
		return object{"proposal": m, "preview": d, "requires_human_approval": true}, nil
	}
	d.Updated = time.Now().UTC().Format(time.RFC3339Nano)
	raw, e := json.Marshal(object{"updated_at": d.Updated, "yaml_text": d.YAML, "reference_profile_revision_id": d.ReferenceID, "config": d.Config, "options": d.Options, "sample_rows": d.Rows, "pairing_confirmation": d.Pairing, "bindings": d.bindings})
	if e != nil {
		return nil, e
	}
	if !deadline.IsZero() {
		for _, b := range d.bindings {
			if e := s.Scanner.Check(b); e != nil {
				return nil, invalid
			}
		}
	}
	saved, e := s.Store.SaveDraft(ctx, p, run.DraftInput{Deadline: deadline, Workflow: d.Pack, Revision: d.Revision, Contract: d.Contract, Payload: raw})
	if e != nil {
		return nil, e
	}
	d.ID, d.Revision, d.digest = saved.SnapshotID, saved.Revision, saved.Digest
	d.project()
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
		item := row{ID: str(m["row_id"]), Cells: map[string]string{}}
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

func (d *draft) project() {
	source := "manual"
	if d.Pairing != nil {
		source = "scan"
	}
	i := &pack.IntakeDraftV1{Kind: "IntakeDraft", Version: "1.0", ID: d.ID, Revision: d.Revision, Pack: d.Pack, Source: object{"type": source, "snapshot_sha256": d.digest}, Rows: []pack.Row{}, Bindings: []pack.Binding{}, Issues: []pack.DraftIssue{}}
	for _, id := range slices.Sorted(maps.Keys(d.bindings)) {
		b := d.bindings[id]
		i.Bindings = append(i.Bindings, pack.Binding{ID: id, Kind: "local", Scope: "project", SourceFile: &id, Root: &b.Root, Path: &b.Path, Size: &b.Size, SHA: &b.SHA, Checksum: pack.Checksum{Status: "unavailable"}})
	}
	for _, r := range d.Rows {
		values := object{}
		for k, v := range r.Cells {
			values[k] = v
		}
		row := pack.Row{ID: r.ID, Fields: values}
		for k, p := range map[string]**int{"biological_replicate": &row.Biological, "technical_replicate": &row.Technical} {
			if v, err := strconv.ParseFloat(r.Cells[k], 64); err == nil && v >= 0 && v <= 9007199254740991 && float64(int(v)) == v {
				*p = new(int(v))
				delete(values, k)
			}
		}
		for k, p := range map[string]**string{"sample": &row.Sample, "sample_id": &row.Sample, "library_id": &row.Library, "lane_id": &row.Lane, "assay": &row.Assay, "layout": &row.Layout, "role": &row.Role, "experiment_id": &row.Experiment, "reference_id": &row.Reference, "control_sample_id": &row.Control, "fastq_1": &row.R1, "fastq_2": &row.R2} {
			if v := r.Cells[k]; v != "" {
				*p = &v
			}
			delete(values, k)
		}
		i.Rows = append(i.Rows, row)
	}
	d.Intake = i
}
