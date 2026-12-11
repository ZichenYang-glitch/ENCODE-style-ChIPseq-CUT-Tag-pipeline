package httpapi

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"io/fs"
	"net/http"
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
	case "session_state":
		return object{"authenticated": true, "user_id": p.User, "scopes": p.Scopes}, nil
	case "getViewerConfig":
		slots := []object{}
		if s.Slot != nil {
			slots = append(slots, s.Slot.descriptor())
		}
		return object{"agent_slots": slots}, nil
	case "runAgentSlot":
		return nil, s.relay(w, r, user, m)
	case "listWorkflows", "getWorkflow":
		v := object{"workflow_id": wf.ID(), "pack_id": wf.ID(), "version": wf.Version(), "engine": wf.Driver(), "contract_sha256": s.contract}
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
	case "getRun":
		st, e := s.state(ctx, id)
		return view(st), e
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
		g := r.PathValue("generation_id")
		mode := "run"
		if g != "" {
			mode = "generation"
			if m["role"] != nil {
				mode = "artifacts"
			}
		}
		c := run.Cleanup{Run: id, Generation: g, Mode: mode, Manual: true, Operation: str(m["operation_key"]), Digest: str(m["manifest_sha256"]), Revision: revision(m["expected_run_revision"]), Role: str(m["role"])}
		if m["confirm_run_id"] != id || !c.Valid() {
			return nil, invalid
		}
		if s.Cleanup == nil {
			return nil, unavailable
		}
		return object{"ok": true}, s.Cleanup(ctx, &p, c)
	case "listIntakeScanRoots":
		return object{"roots": []any{}}, nil
	case "createIntakeScan":
		return nil, fs.ErrNotExist
	case "listCompatibleReferenceProfiles":
		return object{"profiles": []any{}}, nil
	case "getRunGenerationHandoff", "getRunBrowserSession", "readRunBrowserTrackBytes", "headRunBrowserTrackBytes", "listRunQcMetrics", "listRunArtifacts", "getRunArtifact", "downloadRunArtifact", "prepareRunBrowserTrack", "summarizeRunBrowserTrackRegion":
		return s.result(w, r, p, op)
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
