package main

import (
	"encoding/json"
	"fmt"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
)

// Use the same saved payload for the catalog, the detail view and the draft editor.
func TestDraftSummaryCompatibility(t *testing.T) {
	cfg, store := packListFixture(t, "Draft summary", 1)
	cfg.Origin = "http://localhost"
	handler, err := httpapi.New(cfg)
	requireOK(t, err)
	ctx := t.Context()
	token := catalogMember(t, store.Store, "alice", 1, 0, 0)
	now := time.Now()
	cred, err := auth.NewSession("alice", now, now.Add(time.Hour))
	requireOK(t, err)
	requireOK(t, store.PutSession(ctx, cred.Record))
	alice := lifecycle.Principal{User: "alice", Session: cred.Record.SessionID, Scopes: lifecycle.Draft}
	wf := catalogID(1)
	rows := make([]string, 2001)
	for i := range rows {
		rows[i] = fmt.Sprintf(`{"row_id":"row-%d","cells":{}}`, i)
	}
	var revision int64
	for _, tc := range []struct {
		name, body string
		want       int
	}{
		{"empty", `{"sample_rows":[]}`, 200},
		{"workbench", `{"sample_rows":[{"row_id":"r1","cells":{"s":"A"}}]}`, 200},
		{"annotations", `{"sample_rows":[{"row_id":"r1","cells":{"s":"A"},"annotations":{"source_id":"001"}}]}`, 200},
		{"unknown_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":{"fastq_1":"hello"}}]}`, 422},
		{"null_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":null}]}`, 422},
		{"numeric_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":{"source_id":1}}]}`, 422},
		{"control_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":{"display_name":"bad\tvalue"}}]}`, 422},
		{"path_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":{"source_id":"some/file"}}]}`, 422},
		{"huge_note", `{"sample_rows":[{"row_id":"r1","cells":{},"annotations":{"display_name":"` + strings.Repeat("名", 257) + `"}}]}`, 422},
		{"legacy", `{"samples":[{"s":123}]}`, 200},
		{"missing_array", `{"config":{}}`, 422},
		{"null_row", `{"sample_rows":[null]}`, 422},
		{"missing_cells", `{"sample_rows":[{"row_id":"r1"}]}`, 422},
		{"bad_cell", `{"sample_rows":[{"row_id":"r1","cells":{"s":false}}]}`, 422},
		{"bad_id", `{"sample_rows":[{"row_id":"#","cells":{}}]}`, 422},
		{"reserved", `{"sample_rows":[{"row_id":"r1","cells":{"revision":"a"}}]}`, 422},
		{"extra", `{"sample_rows":[{"row_id":"r1","cells":{},"other":42}]}`, 422},
		{"legacy_scalar", `{"samples":[42]}`, 422},
		{"legacy_bad_cell", `{"samples":[{"s":false}]}`, 422},
		{"max_rows", `{"sample_rows":[` + strings.Join(rows[:2000], ",") + `]}`, 200},
		{"too_many", `{"sample_rows":[` + strings.Join(rows, ",") + `]}`, 422},
	} {
		t.Run(tc.name, func(t *testing.T) {
			saved, err := store.SaveDraft(ctx, alice, lifecycle.DraftInput{
				Workflow: wf, Contract: strings.Repeat("c", 64), Revision: revision, Payload: []byte(tc.body),
			})
			requireOK(t, err)
			revision = saved.Revision
			for _, suffix := range []string{"?limit=1", wf, wf + "/intake-draft"} {
				req := httptest.NewRequest(http.MethodGet, cfg.Origin+"/api/v1/workflows/"+suffix, nil)
				req.Header.Set("Authorization", "Bearer "+token)
				rec := httptest.NewRecorder()
				handler.ServeHTTP(rec, req)
				var got record
				requireOK(t, json.Unmarshal(rec.Body.Bytes(), &got))
				if rec.Code != tc.want || tc.want == 422 && got["code"] != "INVALID_REQUEST" {
					t.Errorf("GET %s returned %d (code=%v), want %d", suffix, rec.Code, got["code"], tc.want)
				}
			}
		})
	}
}
