package main

import (
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"slices"
	"strconv"
	"strings"
	"sync"
	"testing"
)

// Count the HTTP reads behind real stdio tool calls. A new cursor needs
// fresh details, but shrinking that same page must not read them again.
func TestMCPPagedToolReads(t *testing.T) {
	for _, tc := range []struct {
		tool, page, op string
		args           record
		details        map[string]string
	}{
		{
			"get_pack_contract", "workflows/w/reference-profiles", "listCompatibleReferenceProfiles",
			record{"workflow_id": "w"},
			map[string]string{"workflows/w/schema": "getWorkflowSchema", "workflows/w": "getWorkflow"},
		},
		{
			"get_run_evidence", "runs/w/task-evidence", "getRunTaskEvidence",
			record{"run_id": "w", "attempt_id": "first"},
			map[string]string{"runs/w": "getRun"},
		},
	} {
		t.Run(tc.tool, func(t *testing.T) {
			var mu sync.Mutex
			reads := map[string]int{}
			var pages []string
			server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
				mu.Lock()
				defer mu.Unlock()
				path := strings.TrimPrefix(r.URL.Path, "/api/v1/")
				out := json.NewEncoder(w)
				switch path {
				case "auth/session":
					_ = out.Encode(record{"scopes": 1})
				case tc.page:
					q := r.URL.Query()
					cursor, limit := q.Get("cursor"), q.Get("limit")
					pages = append(pages, cursor+"/"+limit)
					if tc.tool == "get_run_evidence" && q.Get("attempt_id") != "first" {
						t.Error("lost attempt on retry")
					}
					page := record{"next_cursor": "100"}
					switch cursor {
					case "100":
						page["next_cursor"] = "200"
					case "200":
						// 100 exceeds the HTTP cap, 50 fits HTTP but not the
						// quoted MCP envelope, 25 fits both.
						n, _ := strconv.Atoi(limit)
						page["padding"] = strings.Repeat(`"`, n*350)
						page["next_cursor"] = nil
					}
					_ = out.Encode(page)
				default:
					key := tc.details[path]
					if key == "" || r.URL.RawQuery != "" {
						t.Errorf("unexpected detail read %s", r.URL)
					}
					reads[key]++
					_ = out.Encode(record{"version": reads[key]})
				}
			}))
			defer server.Close()
			session := parameterSession(t, serviceTest{origin: server.URL}, "read-only", "hw_pat_v1_test")
			for i := 1; i <= 3; i++ {
				result := callMCPTool(t, session, tc.tool, tc.args)
				for _, key := range tc.details {
					if result[key].(record)["version"] != float64(i) {
						t.Fatalf("call %d: expected one fresh %s", i, key)
					}
				}
				tc.args["cursor"] = result[tc.op].(record)["next_cursor"]
			}
			mu.Lock()
			defer mu.Unlock()
			t.Logf("details=%v pages(cursor/limit)=%v", reads, pages)
			if !slices.Equal(pages, []string{"/100", "100/100", "200/100", "200/50", "200/25"}) || tc.args["cursor"] != nil {
				t.Fatal("unexpected page requests or final cursor")
			}
			for _, key := range tc.details {
				if reads[key] != 3 {
					t.Errorf("%s read %d times", key, reads[key])
				}
			}
		})
	}
}
