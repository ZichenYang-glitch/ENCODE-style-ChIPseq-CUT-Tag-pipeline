package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"testing/fstest"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

func TestWorkbenchTransport(t *testing.T) {
	f := setupControl(t)
	dir, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	root, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	wf, e := pack.Compile(root)
	requireOK(t, e)
	hooks, e := fixtureSite(wf)
	requireOK(t, e)
	api := httptest.NewUnstartedServer(nil)
	origin := "http://" + api.Listener.Addr().String()
	cred, e := auth.NewSession("u", time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(t.Context(), cred.Record))
	token, e := auth.NewToken("u", auth.Read, time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(t.Context(), token.Record))
	draftToken, e := auth.NewToken("u", auth.Draft, time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(t.Context(), draftToken.Record))
	challenge := make(chan http.Header, 1)
	sidecarStatus := make(chan int, 3)
	for _, code := range []int{200, 302, 415} {
		sidecarStatus <- code
	}
	sidecar := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		challenge <- r.Header.Clone()
		switch <-sidecarStatus {
		case 302:
			w.Header().Set("Location", "/redirect-target")
			w.WriteHeader(302)
			return
		case 415:
			w.Header().Set("Content-Type", "application/json")
			w.WriteHeader(200)
			return
		}
		w.Header().Set("Set-Cookie", "other=1")
		w.Header().Set("Clear-Site-Data", `"cookies"`)
		w.Header().Set("Refresh", "0;url=/private")
		w.Header().Set("Content-Type", "text/event-stream")
		_, _ = io.WriteString(w, "data: {}\n\n")
	}))
	defer sidecar.Close()
	relay, e := httpapi.NewRelay("one", sidecar.URL+"/agent")
	requireOK(t, e)
	c := httpapi.Config{Store: f.db, Runs: f.svc, Workflow: wf, Hooks: hooks, Origin: origin, Static: fstest.MapFS{"index.html": {Data: []byte("workbench")}}, Slot: relay}
	f.db.ProjectDraft = wf.ProjectStoredDraft
	api.Config.Handler, e = httpapi.New(c)
	requireOK(t, e)
	api.Start()
	defer api.Close()
	call := func(method, path string, m any, bearer string, browser bool, csrf, from string) (int, map[string]any) {
		t.Helper()
		var payload io.Reader
		if m != nil {
			data, e := json.Marshal(m)
			requireOK(t, e)
			payload = bytes.NewReader(data)
		}
		req, e := http.NewRequestWithContext(t.Context(), method, api.URL+path, payload)
		requireOK(t, e)
		req.Header.Set("Content-Type", "application/json")
		if from != "" {
			req.Header.Set("Origin", from)
		}
		if csrf != "" {
			req.Header.Set("X-CSRF-Token", csrf)
		}
		if browser {
			for _, v := range (auth.Validator{}).Cookies(cred) {
				req.AddCookie(v)
			}
		}
		if bearer != "" {
			req.Header.Set("Authorization", "Bearer "+bearer)
		}
		res, e := api.Client().Do(req)
		requireOK(t, e)
		defer func() { _ = res.Body.Close() }()
		var out map[string]any
		if strings.Contains(res.Header.Get("Content-Type"), "json") {
			requireOK(t, json.NewDecoder(res.Body).Decode(&out))
		}
		if path == "/api/v1/agent-slots/one/runs" && res.StatusCode == 200 {
			for _, k := range []string{"Refresh", "Set-Cookie", "Clear-Site-Data", "Location"} {
				if res.Header.Get(k) != "" {
					t.Fatal(k)
				}
			}
			data, e := io.ReadAll(res.Body)
			requireOK(t, e)
			if string(data) != "data: {}\n\n" {
				t.Fatal(string(data))
			}
		}
		return res.StatusCode, out
	}
	base := "/api/v1/workflows/sample-count/"
	for _, mode := range []any{nil, "", "unknown", false, map[string]any{}} {
		code, out := call("POST", base+"validate", map[string]any{"mode": mode}, "", false, "", "")
		if code != 422 || out["code"] != "INVALID_VALIDATION_MODE" {
			t.Fatal(code, out)
		}
	}
	for _, bad := range []string{"bad", cred.Value} {
		code, _ := call("GET", base+"intake-draft", nil, bad, true, "", "")
		if code != 401 {
			t.Fatal(code)
		}
	}
	code, d := call("GET", base+"intake-draft", nil, token.Value, false, "", "")
	if code != 200 || d["requires_pack_confirmation"] != true {
		t.Fatal("legacy draft must remain readable until confirmed", code, d)
	}
	confirm := map[string]any{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "confirm_pack_lock_sha256": wf.LockDigest()}
	code, d = call("PUT", base+"intake-draft", confirm, "", true, cred.CSRF, origin)
	if code != 200 || d["requires_pack_confirmation"] == true {
		t.Fatal(code, d)
	}
	validated := map[string]any{"mode": "issue_snapshot", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "config": map[string]any{}, "options": map[string]any{}, "samples": []any{map[string]any{"sample": "A", "fragments": 7}, map[string]any{"sample": "B", "fragments": 4}}}
	if got, _ := call("GET", base+"intake-draft", nil, draftToken.Value, false, "", ""); got != 403 {
		t.Fatalf("draft-only read: %d", got)
	}
	shadow := map[string]any{"mode": "shadow", "config": validated["config"], "options": validated["options"], "samples": validated["samples"]}
	if got, v := call("POST", base+"validate", shadow, token.Value, false, "", ""); got != 200 || v["valid"] != true || v["snapshot_id"] != nil {
		t.Fatal(got, v)
	}
	shadow["draft_id"] = d["draft_id"]
	if got, _ := call("POST", base+"validate", shadow, token.Value, false, "", ""); got != 422 {
		t.Fatal(got)
	}
	code, signed := call("POST", base+"validate", validated, draftToken.Value, false, "", "")
	if code != 200 || signed["snapshot_id"] == nil {
		t.Fatal(code, signed)
	}
	patch := map[string]any{"schema_version": "intake-patch-v1", "agent_id": "agent", "proposal_id": "proposal", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "commands": []any{map[string]any{"type": "set_cell", "row_id": "row-1", "column": "fragments", "value": "9"}}}
	for _, tt := range []struct {
		token, csrf, origin string
		want                int
	}{{"", "", origin, 403}, {"", cred.CSRF, "http://other", 403}, {token.Value, cred.CSRF, origin, 403}, {draftToken.Value, "", "", 200}} {
		code, out := call("PUT", base+"intake-draft", patch, tt.token, true, tt.csrf, tt.origin)
		if code != tt.want {
			t.Fatal(code, out)
		}
	}
	code, d2 := call("GET", base+"intake-draft", nil, token.Value, false, "", "")
	if code != 200 || d2["revision"] != d["revision"] {
		t.Fatal("preview wrote draft", d2)
	}
	good := patch["commands"]
	for _, bad := range []any{map[string]any{"type": "clear_conditional", "confirmed": true}, map[string]any{"type": "set_cell", "row_id": "row-1", "column": "file_ref", "value": "/private/file"}, map[string]any{"type": "set_cell", "row_id": "row-1", "column": "fragments", "value": true}, map[string]any{"type": "apply_pairing", "pairing_proposal_id": "unknown"}} {
		patch["commands"] = []any{bad}
		code, out := call("PUT", base+"intake-draft", patch, "", true, cred.CSRF, origin)
		if code != 422 {
			t.Fatal(code, out)
		}
	}
	patch["commands"] = good
	code, d2 = call("PUT", base+"intake-draft", patch, "", true, cred.CSRF, origin)
	if code != 200 || d2["revision"] == d["revision"] {
		t.Fatal(code, d2)
	}
	code, _ = call("PUT", base+"intake-draft", patch, "", true, cred.CSRF, origin)
	if code != 409 {
		t.Fatal(code)
	}
	validation := map[string]any{"mode": "shadow", "draft_id": d2["draft_id"], "base_revision": d2["revision"], "contract_sha256": d2["contract_sha256"], "config": map[string]any{}, "options": map[string]any{}, "samples": []any{map[string]any{"sample": "A", "fragments": 9}, map[string]any{"sample": "B", "fragments": 4}}}
	code, out := call("POST", base+"validate", validation, token.Value, false, "", "")
	if code != 200 || out["valid"] != true || out["snapshot_id"] != nil {
		t.Fatal(code, out)
	}
	stored, e := f.db.GetDraft(t.Context(), f.p, wf.ID(), lifecycle.Draft)
	requireOK(t, e)
	forged := lifecycle.SnapshotRequest{DraftID: stored.SnapshotID, DraftDigest: stored.Digest, DraftInput: lifecycle.DraftInput{PackLock: wf.LockDigest(), Workflow: wf.ID(), Contract: stored.Contract, Revision: stored.Revision, Payload: []byte(`{"config":{},"options":{},"samples":[{"sample":"B","fragments":4}]}`)}}
	if _, e := f.db.IssueSnapshot(t.Context(), f.p, forged, []byte("[]"), time.Now().Add(time.Minute)); !errors.Is(e, lifecycle.ErrStale) {
		t.Fatal("store signed unrelated samples", e)
	}
	validation["mode"] = "issue_snapshot"
	code, _ = call("POST", base+"validate", validation, token.Value, true, cred.CSRF, origin)
	if code != 403 {
		t.Fatal(code)
	}
	code, out = call("POST", base+"validate", validation, draftToken.Value, false, "", "")
	if code != 200 || out["snapshot_sha256"] == nil {
		t.Fatal(code, out)
	}
	if _, e := f.db.CreateRun(t.Context(), f.p, lifecycle.CreateRequest{PackLock: wf.LockDigest(), Key: "after-edit", Workflow: d["workflow_id"].(string), Contract: d["contract_sha256"].(string), SnapshotID: signed["snapshot_id"].(string), Digest: signed["snapshot_sha256"].(string)}); !errors.Is(e, lifecycle.ErrStale) {
		t.Fatal("stale snapshot", e)
	}
	grant, e := json.Marshal(map[string]any{"draft_id": d2["draft_id"], "revision": d2["revision"], "contract_sha256": d2["contract_sha256"]})
	requireOK(t, e)
	input := map[string]any{"context": []any{map[string]any{"description": "draft", "value": string(grant)}}}
	for _, bad := range []map[string]any{
		{"description": "draft", "value": d2},
		{"description": "draft summary", "value": string(grant)},
	} {
		code, out := call("POST", "/api/v1/agent-slots/one/runs", map[string]any{"context": []any{bad}}, "", true, cred.CSRF, origin)
		if code != 422 || out["ok"] != false {
			t.Fatal(code, out)
		}
	}
	code, _ = call("POST", "/api/v1/agent-slots/one/runs", input, draftToken.Value, true, cred.CSRF, origin)
	if code != 403 {
		t.Fatal(code)
	}
	code, _ = call("POST", "/api/v1/agent-slots/one/runs", input, "", true, cred.CSRF, origin)
	if code != 200 {
		t.Fatal(code)
	}
	h := <-challenge
	for _, k := range []string{"Cookie", "Authorization", "X-CSRF-Token", "Origin", "Forwarded"} {
		if h.Get(k) != "" {
			t.Fatal(k)
		}
	}
	for range 2 {
		code, out := call("POST", "/api/v1/agent-slots/one/runs", input, "", true, cred.CSRF, origin)
		if code != 502 || out["code"] != "INVALID_SIDECAR_RESPONSE" {
			t.Fatal(code, out)
		}
		<-challenge
	}
	c.Slot = nil
	disabled, e := httpapi.New(c)
	requireOK(t, e)
	for _, tt := range []struct {
		method, path string
		want         int
	}{{"POST", "/api/v1/agent-slots/one/runs", 404}, {"GET", "/workflows/sample-count", 200}, {"GET", "/api/no-such-route", 404}} {
		req := httptest.NewRequest(tt.method, origin+tt.path, nil)
		req.Header.Set("Accept", "text/html")
		w := httptest.NewRecorder()
		disabled.ServeHTTP(w, req)
		if w.Code != tt.want {
			t.Fatal(tt, w.Code, w.Body.String())
		}
	}
	exe, e := os.Executable()
	requireOK(t, e)
	ctx := t.Context()
	cmd := exec.CommandContext(ctx, exe, "mcp")
	cmd.Env = append(os.Environ(), "HELIXWEAVE_URL="+origin, "HELIXWEAVE_TOKEN="+token.Value)
	session, e := mcp.NewClient(&mcp.Implementation{Name: "test", Version: "1"}, nil).Connect(ctx, &mcp.CommandTransport{Command: cmd}, nil)
	requireOK(t, e)
	list, e := session.ListTools(ctx, nil)
	requireOK(t, e)
	if len(list.Tools) != 8 {
		t.Fatalf("read scope listed %v", list.Tools)
	}
	res, e := session.CallTool(ctx, &mcp.CallToolParams{Name: "list_packs", Arguments: map[string]any{}})
	requireOK(t, e)
	if res.IsError || !strings.Contains(res.Content[0].(*mcp.TextContent).Text, "sample-count") {
		t.Fatal(res)
	}
	requireOK(t, session.Close())
}
