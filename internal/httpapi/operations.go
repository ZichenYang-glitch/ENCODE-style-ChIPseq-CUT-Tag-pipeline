package httpapi

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"io/fs"
	"net/http"
	"slices"
	"time"
)

func (s *server) state(ctx context.Context, id string) (st run.State, err error) {
	// The route gate has already checked read access. Edit with an actor
	// requires execute scope, so use only its read callback here.
	err = s.Store.Edit(ctx, id, nil, func(_ run.Tx, r run.State) error { st = r; return nil })
	return
}
func view(st run.State) object {
	return object{"run_id": st.ID, "state": st.Phase, "revision": st.Revision, "active_attempt_id": nullable(st.Active), "current_generation_id": nullable(st.Generation), "cache_state": st.Cache, "last_attempt_id": nullable(st.Attempt.Intent.Attempt)}
}
func nullable(s string) any {
	if s == "" {
		return nil
	}
	return s
}
func (s *server) dispatch(w http.ResponseWriter, r *http.Request, op string, user auth.Principal, m object) (any, error) {
	ctx := r.Context()
	p := principal(user)
	id := r.PathValue("run_id")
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
		enabled, ok := m["enabled"].(bool)
		if op == "set_account_status" && (!ok || !exact(m, "enabled")) || op == "create_member_account" && (!exact(m, "username", "password") || !identifier.MatchString(str(m["username"]))) || op == "reset_account_password" && !exact(m, "password") {
			return nil, invalid
		}
		return s.Store.Accounts(ctx, p, op, r.PathValue("user_id"), str(m["username"]), str(m["password"]), enabled)
	case "createRun":
		if !exact(m, "snapshot_id", "snapshot_sha256", "create_key") || !identifier.MatchString(str(m["create_key"])) {
			return nil, invalid
		}
		rec, e := s.Store.CreateRun(ctx, p, run.CreateRequest{SnapshotID: str(m["snapshot_id"]), Digest: str(m["snapshot_sha256"]), Key: str(m["create_key"]), Workflow: r.PathValue("workflow_id"), Contract: s.contract})
		return object{"run_id": rec.RunID, "state": rec.State, "revision": rec.Revision}, e
	case "session_state":
		who, e := s.Store.Identity(ctx, p)
		return object{"ok": true, "setup_required": false, "authenticated": true, "user_id": p.User, "scopes": p.Scopes, "peri_enabled": s.Slot != nil, "principal": who, "issues": []any{}}, e
	case "getViewerConfig":
		slots := []object{}
		if s.Slot != nil {
			slots = append(slots, s.Slot.descriptor())
		}
		return object{"agent_slots": slots}, nil
	case "runAgentSlot":
		return nil, s.relay(w, r, user, m)
	case "listWorkflows", "getWorkflow":
		v := object{"workflow_id": wf.ID(), "pack_id": wf.ID(), "version": wf.Version(), "engine": wf.Driver(), "qualification_tier": wf.Tier(), "offline_ready": true, "contract_sha256": s.contract}
		if op == "listWorkflows" {
			return object{"workflows": []object{v}}, nil
		}
		return v, nil
	case "getWorkflowSchema":
		return json.RawMessage(wf.Projection()), nil
	case "getIntakeDraft":
		return s.draft(ctx, p)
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
		st, e := s.state(ctx, id)
		out := view(st)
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
		st, e := s.state(ctx, id)
		if e != nil {
			return nil, e
		}
		out := view(st)
		attempts, e := s.page(r, p, "attempts")
		if e != nil {
			return nil, e
		}
		out["attempts"] = attempts["attempts"]
		out["next_cursor"] = attempts["next_cursor"]
		return out, nil
	case "cancelRun":
		n := revision(m["expected_run_revision"])
		if n < 1 || !exact(m, "expected_run_revision") {
			return nil, invalid
		}
		if e := s.Runs.Cancel(ctx, p, id, n, "user_requested"); e != nil {
			return nil, e
		}
		st, e := s.state(ctx, id)
		return view(st), e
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
		d, e := s.draft(ctx, p)
		if e != nil {
			return nil, e
		}
		for k, v := range m {
			if k != "root_id" && k != "prefix" && k != "cursor" {
				return nil, invalid
			}
			if _, ok := v.(string); !ok {
				return nil, invalid
			}
		}
		v, e := s.Scanner.Scan(ctx, wf, p.User, d.ID, d.Contract, d.Revision, str(m["root_id"]), str(m["prefix"]), str(m["cursor"]))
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
func (s *server) pin(ctx context.Context, p run.Principal, id, g, artifact string) (func(), error) {
	// A bounded session row survives crashes only until expiry. The independent
	// physical reader pin remains held even across expiry during a slow download.
	pin := run.Pin{Run: id, Generation: g, ID: rand.Text(), Holder: rand.Text(), Kind: "session", Artifact: artifact, Until: time.Now().Add(time.Minute)}
	if e := s.Store.PinGeneration(ctx, p, pin); e != nil {
		return nil, e
	}
	return func() {
		c, cancel := context.WithTimeout(context.Background(), 3*time.Second)
		defer cancel()
		_ = s.Store.ReleasePin(c, pin.ID, pin.Holder)
	}, nil
}
