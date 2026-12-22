package httpapi

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/gowebpki/jcs"
	"maps"
	"slices"
	"strconv"
	"strings"
	"time"
)

type draft struct {
	PackLock                 string              `json:"pack_lock_sha256"`
	PackVersion              string              `json:"pack_version"`
	RequiresPackConfirmation bool                `json:"requires_pack_confirmation,omitempty"`
	Updated                  string              `json:"updated_at"`
	YAML                     string              `json:"yaml_text"`
	ReferenceID              *string             `json:"reference_profile_revision_id"`
	Intake                   *pack.IntakeDraftV1 `json:"intake"`
	bindings                 map[string]pack.ScanBinding
	Pairing                  object `json:"pairing_confirmation"`
	digest                   string
	ID                       string `json:"draft_id"`
	Workflow                 string `json:"workflow_id"`
	Pack                     string `json:"pack_id"`
	Version                  string `json:"schema_version"`
	Revision                 int64  `json:"revision"`
	Contract                 string `json:"contract_sha256"`
	Config                   object `json:"config"`
	Options                  object `json:"options"`
	Rows                     []row  `json:"sample_rows"`
}
type row = pack.WorkbenchRow

// The scan and relay endpoints have no workflow path. An unsaved draft has
// an ID tied to its owner, Pack lock and fixed reference. A saved ID can
// predate a change. Resolve it by owner without loading unrelated drafts.
// Callers still check the selected draft's revision and contract.
func (s *server) forDraft(ctx context.Context, owner, id string) (*server, error) {
	if len(s.active) == 0 || id == s.unsavedID(owner) {
		return s, nil
	}
	for i := range s.active {
		wf := s.active[i].workflow
		if id == run.DraftID(owner, wf.ID(), wf.LockDigest(), boundReference(s.active[i].inputs.Reference)) {
			return s.active[i].bind(*s), nil
		}
	}
	if id == "" || s.DraftWorkflow == nil {
		return nil, nil
	}
	wf, err := s.DraftWorkflow(ctx, owner, id)
	if errors.Is(err, sql.ErrNoRows) {
		return nil, nil
	}
	if err != nil {
		return nil, err
	}
	return s.forWorkflow(wf), nil
}

func boundReference(ref *pack.Reference) *string {
	if ref == nil {
		return nil
	}
	return &ref.Version
}

func (s *server) referenceChanged(d draft) bool {
	if s.Reference == nil {
		return d.ReferenceID != nil
	}
	return d.ReferenceID == nil || *d.ReferenceID != s.Reference.Version
}

// A continuation rechecks the owner and version of an existing proposal.
// Only the first page and saved-sample queries need the editor payload.
func (s *server) scanDraft(ctx context.Context, p run.Principal, continuation bool) (draft, error) {
	if !continuation {
		return s.draft(ctx, p, run.Read)
	}
	v, err := s.Store.GetDraftIdentity(ctx, p, s.Workflow.ID())
	if errors.Is(err, sql.ErrNoRows) {
		return draft{ID: s.unsavedID(p.User), Contract: s.contract}, nil
	}
	return draft{ID: v.ID, Revision: v.Revision, Contract: v.Contract, RequiresPackConfirmation: v.PackLock != s.Workflow.LockDigest()}, err
}

func (s *server) unsavedID(owner string) string {
	return run.DraftID(owner, s.Workflow.ID(), s.Workflow.LockDigest(), boundReference(s.Reference))
}

func (s *server) draft(ctx context.Context, p run.Principal, scope uint8) (draft, error) {
	d := draft{
		PackLock: s.Workflow.LockDigest(), PackVersion: s.Workflow.Version(),
		Workflow: s.Workflow.ID(), Pack: s.Workflow.ID(), Contract: s.contract,
		Version: "intake-draft-workbench-v1", Config: object{}, Options: object{}, Rows: []row{},
	}

	v, e := s.Store.GetDraft(ctx, p, d.Pack, scope)
	if errors.Is(e, sql.ErrNoRows) {
		d.ReferenceID = boundReference(s.Reference)
		d.ID = s.unsavedID(p.User)
		d.digest = pack.Digest([]byte("{}"))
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
	d.RequiresPackConfirmation = str(m["pack_lock_sha256"]) != d.PackLock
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
		d.Rows, e = normalizedRows(m)
		if e != nil {
			return d, e
		}
	}
	d.ID, d.Revision, d.Contract = v.SnapshotID, v.Revision, v.Contract
	return d, nil
}
func normalizedRows(m object) ([]row, error) {
	rows := []row{}
	samples, ok := m["samples"].([]any)
	if !ok {
		return nil, invalid
	}
	for i, v := range samples {
		cells := map[string]string{}
		fields, ok := v.(object)
		if !ok {
			return nil, invalid
		}
		for k, cell := range fields {
			switch c := cell.(type) {
			case string:
				cells[k] = c
			case json.Number:
				cells[k] = c.String()
			default:
				return nil, invalid
			}
		}
		rows = append(rows, row{ID: "row-" + strconv.Itoa(i+1), Cells: cells})
	}
	return rows, nil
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
func (s *server) check(ctx context.Context, inputs object, d draft) (pack.Confirmation, []object, error) {
	if len(d.bindings) > 0 && !d.paired(inputs, s.Workflow.PathColumns()) {
		return pack.Confirmation{}, []object{issue("PAIRING_CONFIRMATION_REQUIRED", "samples")}, nil
	}
	if !s.Workflow.ReferenceReady(s.InputSources) {
		missing := issue("REFERENCE_UNAVAILABLE", "environment")
		missing["message"] = "Ask the site administrator to register and bind a compatible reference revision to this workflow before preparing a run."
		return pack.Confirmation{}, []object{missing}, nil
	}
	c, e := s.Workflow.Admit(s.InputSources, inputs, d.bindings)
	// Admission leaves Slots nil when one scalar cannot represent the
	// selected revisions. A confirmation-only site has no parameter file.
	if errors.Is(e, pack.ErrMixedReferenceFlags) || e == nil && c.Slots == nil && s.Environment.HasParameterFile {
		mixed := issue("SINGLE_REFERENCE_REQUIRED", "samples")
		mixed["message"] = "Choose the same reference version for all samples in this run, or start a separate run for each version."
		return c, []object{mixed}, nil
	}
	if e != nil {
		return c, []object{issue("INVALID_INPUTS", "inputs")}, nil
	}
	if _, ok := s.Workflow.Hook("validate"); ok {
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

var packConfirmationRequired = problem{409, "PACK_CONFIRMATION_REQUIRED"}

var contractConflict = problem{409, "CONTRACT_CONFLICT"}

func (s *server) match(d draft, m object) error {
	if d.RequiresPackConfirmation {
		return packConfirmationRequired
	}
	return s.matchRevision(d, m, revision(m["base_revision"]))
}
func (s *server) matchRevision(d draft, m object, base int64) error {
	if d.Contract != s.contract || m["contract_sha256"] != d.Contract {
		return contractConflict
	}
	if base != d.Revision || str(m["draft_id"]) != d.ID {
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
		if s.referenceChanged(d) {
			return nil, run.ErrStale
		}
	}
	inputs := object{"config": m["config"], "options": m["options"], "samples": m["samples"]}
	if m["mode"] == "issue_snapshot" && len(d.bindings) > 0 && d.Pairing == nil {
		return nil, problem{409, "PAIRING_CONFIRMATION_REQUIRED"}
	}
	confirmed, issues, e := s.check(ctx, inputs, d)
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
	expected, e := s.inputs(d)
	if e != nil || !s.Workflow.SameInputs(inputs, expected) {
		return nil, run.ErrStale
	}
	raw, e := json.Marshal(expected)
	if e != nil {
		return nil, e
	}
	snap, e := s.Store.IssueSnapshot(ctx, p, run.SnapshotRequest{Admission: confirmed.Digest, DraftID: d.ID, DraftDigest: d.digest, DraftInput: run.DraftInput{PackLock: d.PackLock, Workflow: d.Pack, Contract: d.Contract, Revision: d.Revision, Payload: raw}}, confirmed.References, time.Now().Add(15*time.Minute))
	if e != nil {
		return nil, e
	}
	res["snapshot_id"], res["snapshot_sha256"] = snap.SnapshotID, snap.Digest
	return res, nil
}

// A metadata edit may complete a scan row. File handles and previously
// assigned sample/lane identities remain attached to the original row ID.
func samePair[V any](before map[string]string, after map[string]V, pathCols []string) bool {
	for _, k := range []string{"sample", "sample_id", "library_id", "lane_id", "layout"} {
		if before[k] != "" && before[k] != str(after[k]) {
			return false
		}
	}
	for _, k := range pathCols {
		if before[k] != str(after[k]) {
			return false
		}
	}
	return true
}

// Validation carries ordered cells without row IDs. Compare them with the
// saved revision before resolving any file, including for shadow requests.
func (d draft) paired(inputs object, pathCols []string) bool {
	samples, _ := inputs["samples"].([]any)
	if d.Pairing == nil || len(samples) != len(d.Rows) {
		return false
	}
	for i, r := range d.Rows {
		cells, _ := samples[i].(object)
		if !samePair(r.Cells, cells, pathCols) {
			return false
		}
	}
	return true
}

// Split a valid JSON number into a signed coefficient and a power of ten.
// The 2 MiB request cannot offset an exponent outside int32 for a nonzero
// int64 or JCS number. Never expand a power to compare decimal values.
func draftDecimal(mantissa string) (string, int64, bool) {
	exponent := "0"
	if i := strings.IndexAny(mantissa, "eE"); i >= 0 {
		mantissa, exponent = mantissa[:i], mantissa[i+1:]
	}
	mantissa, negative := strings.CutPrefix(mantissa, "-")
	whole, fraction, _ := strings.Cut(mantissa, ".")
	digits := strings.TrimLeft(whole+fraction, "0")
	if digits == "" {
		return "0", 0, true
	}
	coefficient := strings.TrimRight(digits, "0")
	exp, err := strconv.ParseInt(exponent, 10, 32)
	exp += int64(len(digits) - len(coefficient) - len(fraction))
	if negative {
		coefficient = "-" + coefficient
	}
	return coefficient, exp, err == nil
}

func putRevision(v any) (int64, bool) {
	n, ok := v.(json.Number)
	if !ok {
		return 0, false
	}
	coefficient, zeros, ok := draftDecimal(n.String())
	if !ok || coefficient[0] == '-' || zeros < 0 || int64(len(coefficient))+zeros > 19 {
		return 0, false
	}
	base, err := strconv.ParseInt(coefficient+strings.Repeat("0", int(zeros)), 10, 64)
	return base, err == nil
}

// JCS can succeed after rounding or underflow. Check its numeric spelling
// against the original token before a patch is validated or a draft saved.
func exactDraftNumbers(v any) bool {
	switch x := v.(type) {
	case object:
		for _, item := range x {
			if !exactDraftNumbers(item) {
				return false
			}
		}
	case []any:
		for _, item := range x {
			if !exactDraftNumbers(item) {
				return false
			}
		}
	case json.Number:
		f, err := x.Float64()
		if err != nil {
			return false
		}
		stored, err := jcs.NumberToJSON(f)
		if err != nil {
			return false
		}
		if stored == x.String() {
			return true
		}
		digits, power, ok := draftDecimal(x.String())
		savedDigits, savedPower, valid := draftDecimal(stored)
		return ok && valid && digits == savedDigits && power == savedPower
	}
	return true
}

func (s *server) edit(ctx context.Context, p run.Principal, m object, bearer bool) (any, error) {
	d, e := s.draft(ctx, p, run.Draft)
	if e != nil {
		return nil, e
	}
	base, ok := putRevision(m["base_revision"])
	if !ok {
		return nil, invalid
	}
	if e = s.matchRevision(d, m, base); e != nil {
		return nil, e
	}
	var appliedPairing bool
	pathCols := s.Workflow.PathColumns()
	patch := m["schema_version"] == "intake-patch-v1"
	confirm, confirming := m["confirm_pack_lock_sha256"]
	if bearer && (!patch || confirming) {
		return nil, problem{403, "PATCH_REQUIRED"}
	}
	commands, present := m["commands"]
	// A site can reassign a fixed revision without changing the Pack lock.
	// Only an explicit manual choice may replace the saved binding.
	reassigned := s.referenceChanged(d)
	if !patch {
		m = maps.Clone(m)
	}
	if ref, ok := m["reference_profile_revision_id"]; ok && !patch {
		d.ReferenceID = boundReference(s.Reference)
		if d.ReferenceID == nil && ref != nil || d.ReferenceID != nil && ref != *d.ReferenceID {
			return nil, problem{422, "REFERENCE_CONFIRMATION_REQUIRED"}
		}
		delete(m, "reference_profile_revision_id")
	} else if reassigned {
		return nil, problem{422, "REFERENCE_CONFIRMATION_REQUIRED"}
	}
	if confirming {
		if !exact(m, "draft_id", "base_revision", "contract_sha256", "confirm_pack_lock_sha256") {
			return nil, invalid
		}
		if (!d.RequiresPackConfirmation && !reassigned) || confirm != d.PackLock {
			return nil, run.ErrConflict
		}
		d.RequiresPackConfirmation = false
	} else if d.RequiresPackConfirmation {
		return nil, packConfirmationRequired
	} else if patch {
		if !exact(m, "schema_version", "proposal_id", "agent_id", "draft_id", "base_revision", "contract_sha256", "commands") || !identifier.MatchString(str(m["proposal_id"])) || !identifier.MatchString(str(m["agent_id"])) {
			return nil, invalid
		}
	} else {
		delete(m, "commands")
		if yaml, ok := m["yaml_text"]; ok {
			value, ok := yaml.(string)
			if !ok || len(value) > 256<<10 {
				return nil, invalid
			}
			d.YAML = value
			delete(m, "yaml_text")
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
		for i, r := range oldRows {
			if i >= len(d.Rows) || r.ID != d.Rows[i].ID || !samePair(r.Cells, d.Rows[i].Cells, pathCols) {
				d.Pairing = nil
				break
			}
		}
	}
	if patch || present {
		list, ok := commands.([]any)
		// IntakePatchV1 has a smaller command budget than manual draft edits.
		if patch && len(list) > 100 {
			return nil, problem{422, "PATCH_LIMIT_EXCEEDED"}
		}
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
					if !pack.SafeField(k) {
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
				// A replacement may remove every row and confirm a fresh scan
				// in the same edit. No handle from the old rows can follow it.
				if len(d.Rows) == 0 {
					d.bindings = nil
				} else if d.Pairing == nil && len(d.bindings) > 0 {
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
					d.bindings = bindings
				} else {
					maps.Copy(d.bindings, bindings)
				}
				appliedPairing = true
				for n, entry := range pair.Entries {
					d.Rows = append(d.Rows, row{ID: "scan-" + id + "-" + strconv.Itoa(n), Cells: entry.Cells, Annotations: entry.Annotations})
				}
				d.Pairing = object{"scan_id": pair.Scan, "pairing_proposal_id": id, "confirmed_at": time.Now().UTC(), "proposal_digest": sha}
				continue
			}
			if col := str(cmd["column"]); cmd["type"] != "set_config" && (cmd["type"] != "set_cell" || slices.Contains(strings.Fields("sample sample_id library_id lane_id layout"), col) || slices.Contains(pathCols, col)) {
				d.Pairing = nil
			}
			if e = apply(&d, cmd); e != nil {
				return nil, e
			}
		}
	}
	if !exactDraftNumbers(d.Config) || !exactDraftNumbers(d.Options) {
		return nil, invalid
	}
	inputs, e := s.inputs(d)
	if e != nil {
		return nil, e
	}
	if patch {
		_, issues, e := s.check(ctx, inputs, d)
		if e != nil {
			return nil, e
		}
		if len(issues) > 0 {
			return nil, invalid
		}
	}
	used := map[string]bool{}
	for _, row := range d.Rows {
		for _, column := range pathCols {
			used[row.Cells[column]] = true
		}
	}
	for ref := range d.bindings {
		if !used[ref] {
			delete(d.bindings, ref)
		}
	}
	if patch && bearer {
		return object{"proposal": m, "preview": d.project(), "requires_human_approval": true}, nil
	}
	d.Updated = time.Now().UTC().Format(time.RFC3339Nano)
	raw, e := json.Marshal(object{"pack_lock_sha256": d.PackLock, "updated_at": d.Updated, "yaml_text": d.YAML, "reference_profile_revision_id": d.ReferenceID, "config": d.Config, "options": d.Options, "sample_rows": d.Rows, "pairing_confirmation": d.Pairing, "bindings": d.bindings})
	if e != nil {
		return nil, e
	}
	if appliedPairing {
		for _, b := range d.bindings {
			if e := s.Scanner.Check(b); e != nil {
				return nil, invalid
			}
		}
	}
	saved, e := s.Store.SaveDraft(ctx, p, run.DraftInput{PackLock: d.PackLock, ReferenceID: d.ReferenceID, Workflow: d.Pack, Revision: d.Revision, Contract: d.Contract, Payload: raw})
	if errors.Is(e, run.ErrInvalidDraft) {
		return nil, invalid
	}
	if e != nil {
		return nil, e
	}
	d.ID, d.Revision, d.digest = saved.SnapshotID, saved.Revision, saved.Digest
	return d.project(), nil
}
func appendRows(d *draft, rows []any) error {
	if len(d.Rows)+len(rows) > pack.MaxDraftRows {
		return invalid
	}
	for _, v := range rows {
		m, _ := v.(object)
		cells := child(m, "cells")
		id := str(m["row_id"])
		if !pack.ValidDraftRow(m) {
			return invalid
		}
		item := row{ID: id, Cells: map[string]string{}}
		for k, v := range cells {
			item.Cells[k] = str(v)
		}
		if notes := child(m, "annotations"); len(notes) > 0 {
			item.Annotations = make(map[string]string, len(notes))
			for k, v := range notes {
				if text := str(v); text != "" {
					item.Annotations[k] = text
				}
			}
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
		v, ok := pack.CellValue(m["value"])
		if !exact(m, "type", "row_id", "column", "value") || i < 0 || !pack.SafeField(col) || !ok {
			return invalid
		}
		d.Rows[i].Cells[col] = v
	case "add_rows":
		rows, ok := m["rows"].([]any)
		if !exact(m, "type", "rows") || !ok || len(rows) == 0 {
			return invalid
		}
		// Agent proposals only describe workflow cells, never private annotations.
		for _, raw := range rows {
			if fields, _ := raw.(object); len(fields) != 2 {
				return invalid
			}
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
			if !pack.SafeField(k) {
				return invalid
			}
			if i == len(path)-1 {
				switch x := m["value"].(type) {
				case string:
					if _, ok := pack.CellValue(x); !ok {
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

// Project only the rows that will be returned, after any proposed edits.
func (d draft) project() draft {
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
		i.Rows = append(i.Rows, r.IntakeRow())
	}
	d.Intake = i
	return d
}
