package httpapi

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"io/fs"
	"net/http"
	"net/url"
	"slices"
	"time"
)

func (s *server) state(ctx context.Context, id string) (st run.State, err error) {
	// The route gate has already checked read access. Edit with an actor
	// requires execute scope, so use only its read callback here.
	err = s.Store.Edit(ctx, id, nil, func(_ run.Tx, r run.State) error { st = r; return nil })
	return
}
func nullable(s string) any {
	if s == "" {
		return nil
	}
	return s
}

// MCP carries the HTTP response as JSON text. Leave room for its envelope.
func intakePageFits(page object) (bool, error) {
	raw, err := json.Marshal(page)
	if err != nil {
		return false, err
	}
	text, err := json.Marshal(string(raw))
	return len(text) <= 60<<10, err
}

func (s *server) scanTarget(ctx context.Context, owner string, m object) (*server, error) {
	_, id := m["draft_id"]
	_, rev := m["base_revision"]
	_, contract := m["contract_sha256"]
	if value, ok := m["workflow_id"]; ok {
		wf := str(value)
		if id || rev || contract || m["view"] != "groups" || str(m["root_id"]) == "" || !identifier.MatchString(wf) {
			return nil, invalid
		}
		target := s.forWorkflow(wf)
		if target == nil {
			return nil, fs.ErrNotExist
		}
		return target, nil
	}
	if !id && !rev && !contract && len(s.active) == 0 && len(s.readOnly) == 0 {
		return s, nil
	}
	if !id || !rev || !contract {
		return nil, invalid
	}
	target, err := s.forDraft(ctx, owner, str(m["draft_id"]))
	if target == nil && err == nil {
		return nil, run.ErrConflict
	}
	return target, err
}

func (s *server) dispatch(w http.ResponseWriter, r *http.Request, op string, user auth.Principal, m object) (any, error) {
	ctx := r.Context()
	p := principal(user)
	id := r.PathValue("run_id")
	selected := r.PathValue("workflow_id")
	// v1 selects by path or by a bound draft/Run, never by query string.
	if r.URL.RawQuery != "" {
		// URL.Query silently drops malformed pairs, including Pack selectors.
		if q, err := url.ParseQuery(r.URL.RawQuery); err != nil || q.Has("workflow_id") || q.Has("pack_id") {
			return nil, invalid
		}
	}
	if selected != "" {
		if active := s.forWorkflow(selected); active != nil {
			s = active
		} else if op != "createRun" {
			return s.readOnlyView(r, op)
		}
	}
	wf := s.Workflow
	switch op {
	case "logout":
		if e := s.Store.Logout(ctx, p); e != nil {
			return nil, e
		}
		for _, cookie := range s.auth.Cookies(auth.Credentials{}) {
			cookie.MaxAge = -1
			http.SetCookie(w, cookie)
		}
		return object{"ok": true}, nil
	case "get_terminal_email_preference", "set_terminal_email_preference":
		var set *bool
		if op == "set_terminal_email_preference" {
			enabled, ok := m["terminal_email_enabled"].(bool)
			if !ok || !exact(m, "terminal_email_enabled") {
				return nil, invalid
			}
			set = &enabled
		}
		enabled, e := s.Store.TerminalEmail(ctx, p, set)
		return object{"terminal_email_enabled": enabled, "address_configured": false}, e
	case "list_accounts", "create_member_account", "set_account_status", "reset_account_password", "revoke_account_sessions":
		if user.Bearer {
			return nil, auth.ErrForbidden
		}
		disabled, ok := m["disabled"].(bool)
		if op == "set_account_status" && (!ok || !exact(m, "disabled")) ||
			op == "create_member_account" && (!exact(m, "username", "password") || !auth.ValidUsername(str(m["username"]))) ||
			op == "reset_account_password" && !exact(m, "password") ||
			op == "revoke_account_sessions" && len(m) != 0 {
			return nil, invalid
		}
		return s.Store.Accounts(ctx, p, op, r.PathValue("user_id"), str(m["username"]), str(m["password"]), !disabled)
	case "createRun":
		if !exact(m, "snapshot_id", "snapshot_sha256", "create_key") || !identifier.MatchString(str(m["create_key"])) {
			return nil, invalid
		}
		req := run.CreateRequest{SnapshotID: str(m["snapshot_id"]), Digest: str(m["snapshot_sha256"]), Key: str(m["create_key"]), Workflow: selected}
		// Only active workflows with their required grants can admit new Runs. An authenticated retry
		// can still read its own receipt after the Pack has been removed.
		if selected == wf.ID() && wf.ReferenceReady(s.InputSources) {
			req.PackLock, req.Contract = wf.LockDigest(), s.contract
		}
		rec, e := s.Store.CreateRun(ctx, p, req)
		if e != nil {
			return nil, e
		}
		return s.Store.Page(ctx, p, "executed_run", rec.RunID, 0, 1)
	case "session_state":
		who, e := s.Store.Identity(ctx, p)
		return object{"ok": true, "setup_required": false, "authenticated": true, "user_id": p.User, "scopes": p.Scopes, "peri_enabled": s.Slot != nil, "principal": who, "issues": []any{}}, e
	case "getViewerConfig":
		slots := []object{}
		if s.Slot != nil {
			slots = append(slots, s.Slot.descriptor())
		}
		return object{"agent_slots": slots, "viewer_url": nil}, nil
	case "runAgentSlot":
		return nil, s.relay(w, r, user, m)
	case "listWorkflows", "getWorkflow":
		return s.workflowView(r, p, op)
	case "getWorkflowSchema":
		schema, err := workflowSchema(wf, s.contract)
		if err != nil {
			return nil, err
		}
		schema["bound_reference_profile_revision_id"] = boundReference(s.Reference)
		return schema, nil
	case "getIntakeDraft":
		d, e := s.draft(ctx, p, run.Read)
		if e != nil {
			return nil, e
		}
		return d.project(), nil
	case "putIntakeDraft":
		return s.edit(ctx, p, m, user.Bearer)
	case "validateWorkflow":
		return s.validate(ctx, p, m)
	case "triggerPreflight", "startRun":
		if s.Executor == nil {
			return nil, unavailable
		}
		n := revision(m["expected_run_revision"])
		if n < 1 {
			return nil, invalid
		}
		var attempt string
		if op == "triggerPreflight" {
			if !exact(m, "expected_run_revision") {
				return nil, invalid
			}
			if e := s.Executor.Preflight(ctx, p, id, n); e != nil {
				return nil, e
			}
		} else {
			if !exact(m, "schema_version", "operation_key", "expected_run_revision", "parent_attempt_id", "cache_envelope_sha256", "mode") || m["schema_version"] != "run-start-v1" || !identifier.MatchString(str(m["operation_key"])) {
				return nil, invalid
			}
			parent, env := str(m["parent_attempt_id"]), str(m["cache_envelope_sha256"])
			switch m["mode"] {
			case "initial":
				if m["parent_attempt_id"] != nil || m["cache_envelope_sha256"] != nil {
					return nil, invalid
				}
			case "resume":
				if !identifier.MatchString(parent) || len(env) != 64 {
					return nil, invalid
				}
			default:
				return nil, invalid
			}
			i, e := s.Executor.Start(ctx, p, id, str(m["operation_key"]), parent, env, n)
			if e != nil {
				return nil, e
			}
			attempt = i.Attempt
		}
		out, e := s.Store.Page(ctx, p, "executed_run", id, 0, 1)
		if e != nil {
			return nil, e
		}
		if attempt != "" {
			out["attempt_id"] = attempt
		}
		return out, e
	case "listRuns":
		return s.page(r, p, "runs")
	case "listRunEvents":
		return s.page(r, p, "events")
	case "listRunGenerations":
		return s.page(r, p, "generations")
	case "getRunTaskEvidence", "listRunLogs":
		return s.evidence(r, p, op == "listRunLogs")
	case "getRun":
		return s.page(r, p, "run")
	case "cancelRun":
		n := revision(m["expected_run_revision"])
		reason := "user_requested"
		if v, exists := m["reason"]; exists {
			reason = str(v)
			if !exact(m, "reason", "expected_run_revision") || reason == "" || len(reason) > 500 {
				return nil, invalid
			}
		} else if !exact(m, "expected_run_revision") {
			return nil, invalid
		}
		if n < 1 {
			return nil, invalid
		}
		if e := s.Runs.Cancel(ctx, p, id, n, reason); e != nil {
			return nil, e
		}
		return s.Store.Page(ctx, p, "executed_run", id, 0, 1)
	case "deleteRun", "deleteGeneration":
		c := run.Cleanup{Run: id, Mode: str(m["mode"]), Manual: true, Operation: str(m["operation_key"]), Revision: revision(m["expected_revision"])}
		keys := []string{"mode", "operation_key", "expected_revision"}
		if op == "deleteGeneration" {
			if c.Mode != "generation" && c.Mode != "artifacts" {
				return nil, invalid
			}
			c.Generation, c.Digest = str(m["generation_id"]), str(m["manifest_sha256"])
			keys = append(keys, "generation_id", "manifest_sha256")
			if c.Mode == "artifacts" {
				field := "artifact_roles"
				if m["artifact_ids"] != nil {
					field = "artifact_ids"
				}
				values, ok := m[field].([]any)
				if !ok || len(values) == 0 || len(values) > 128 {
					return nil, invalid
				}
				names := make([]string, len(values))
				for i, v := range values {
					names[i] = str(v)
				}
				slices.Sort(names)
				if field == "artifact_ids" {
					c.IDs = names
				} else {
					c.Roles = names
				}
				keys = append(keys, field)
			}
		} else if c.Mode != "run" && c.Mode != "work" {
			return nil, invalid
		}
		if !exact(m, keys...) || !c.Valid() {
			return nil, invalid
		}
		if s.Cleanup == nil {
			return nil, unavailable
		}
		if e := s.Cleanup(ctx, &p, c); e != nil {
			return nil, e
		}
		send(w, 202, object{"operation_id": c.Operation, "ok": true})
		return nil, nil
	case "listIntakeScanRoots":
		return object{"roots": s.Scanner.RootsView()}, nil
	case "createIntakeScan":
		_, idGiven := m["draft_id"]
		_, byWorkflow := m["workflow_id"]
		_, query := m["sample_query"]
		_, selection := m["sample_run_id"]
		saved := query || selection
		if saved && !idGiven {
			return nil, invalid
		}
		target, e := s.scanTarget(ctx, p.User, m)
		if e != nil {
			return nil, e
		}
		d, e := target.scanDraft(ctx, p, !saved && m["view"] == "groups" && str(m["cursor"]) != "")
		if e != nil {
			return nil, e
		}
		if byWorkflow {
			if d.RequiresPackConfirmation {
				return nil, packConfirmationRequired
			}
			if d.Contract != target.contract {
				return nil, contractConflict
			}
			delete(m, "workflow_id")
		} else if d.RequiresPackConfirmation && !idGiven {
			return nil, invalid
		}
		if idGiven {
			if e = target.match(d, m); e != nil {
				return nil, e
			}
			delete(m, "draft_id")
			delete(m, "contract_sha256")
			delete(m, "base_revision")
		}
		if saved {
			return target.savedSamples(ctx, p, d, m)
		}
		if str(m["root_id"]) == "" {
			return nil, invalid
		}
		for k, v := range m {
			if k == "view" && v == "groups" {
				continue
			}
			if k != "root_id" && k != "prefix" && k != "cursor" {
				return nil, invalid
			}
			if _, ok := v.(string); !ok {
				return nil, invalid
			}
		}
		var fits pack.GroupPageFit
		if m["view"] == "groups" {
			fits = intakePageFits
		}
		v, e := target.Scanner.Scan(ctx, target.Workflow, p.User, d.ID, d.Contract, d.Revision, str(m["root_id"]), str(m["prefix"]), str(m["cursor"]), fits)
		if errors.Is(e, pack.ErrScanTooLarge) {
			return nil, problem{422, "SCAN_TOO_LARGE"}
		}
		if errors.Is(e, fs.ErrInvalid) {
			return nil, invalid
		}
		return v, e
	case "listCompatibleReferenceProfiles":
		return s.page(r, p, "profiles")
	case "getRunGenerationHandoff", "getRunBrowserSession", "readRunBrowserTrackBytes", "headRunBrowserTrackBytes", "listRunQcMetrics", "listRunArtifacts", "getRunArtifact", "downloadRunArtifact", "prepareRunBrowserTrack", "summarizeRunBrowserTrackRegion":
		return s.result(w, r, p, op, m)
	default:
		return nil, unavailable
	}
}
func (s *server) pin(ctx context.Context, p run.Principal, id, g, artifact string, reconcilePruned bool) (func(), error) {
	pin := run.Pin{Run: id, Generation: g, ID: rand.Text(), Holder: s.Store.ReaderHolder(), Kind: "reader", Artifact: artifact, ReconcilePruned: reconcilePruned}
	if e := s.Store.PinGeneration(ctx, p, pin); e != nil {
		return nil, e
	}
	return func() {
		c, cancel := context.WithTimeout(context.Background(), 3*time.Second)
		defer cancel()
		// The controller retries failed releases during its next sweep.
		_ = s.Store.ReleasePin(c, pin.ID, pin.Holder)
	}, nil
}
