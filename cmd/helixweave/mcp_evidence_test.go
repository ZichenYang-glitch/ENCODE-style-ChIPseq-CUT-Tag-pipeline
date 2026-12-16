package main

import (
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"reflect"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/modelcontextprotocol/go-sdk/mcp"
)

func evidenceSession(t *testing.T, detail record) *mcp.ClientSession {
	t.Helper()
	server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		out := json.NewEncoder(w)
		switch r.URL.Path {
		case "/api/v1/auth/session":
			_ = out.Encode(record{"scopes": 1})
		case "/api/v1/runs/r":
			if r.URL.RawQuery != "" {
				t.Errorf("task parameters reached getRun: %s", r.URL)
			}
			_ = out.Encode(detail)
		case "/api/v1/runs/other", "/api/v1/runs/other/task-evidence":
			w.WriteHeader(http.StatusForbidden)
			_ = out.Encode(record{"code": "SCOPE_INSUFFICIENT", "message": "private"})
		case "/api/v1/runs/r/task-evidence":
			q := r.URL.Query()
			start, err := strconv.Atoi(q.Get("cursor"))
			if q.Has("cursor") && (err != nil || start < 0) {
				w.WriteHeader(http.StatusUnprocessableEntity)
				_ = out.Encode(record{"code": "INVALID_REQUEST", "message": "private"})
				return
			}
			limit := 100
			if q.Has("limit") {
				limit, _ = strconv.Atoi(q.Get("limit"))
			}
			// After page one, relying on the default would switch attempts.
			attempt := q.Get("attempt_id")
			if attempt == "" {
				attempt = "first"
				if start > 0 {
					attempt = "newer"
				}
			}
			page := record{"run_id": "r", "attempt_id": attempt, "next_cursor": nil, "complete": false, "issues": []record{}}
			if attempt == "missing" {
				page["issues"] = []record{{"code": "TRACE_UNAVAILABLE"}}
				page["items"] = []record{}
				_ = out.Encode(page)
				return
			}
			const total = 205
			end := min(start+limit, total)
			var rows []record
			for i := start; i < end; i++ {
				row := record{
					"task_key": strconv.Itoa(i + 1), "attempt_id": attempt, "produced_by_attempt_id": "parent",
					"execution": "CACHED", "sample_id": nil, "sample_attribution": "UNASSIGNED",
				}
				if attempt == "long" && i >= 100 {
					// 100 rows exceed the HTTP read cap. 50 fit until MCP quotes the JSON.
					row["process"] = strings.Repeat(`"`, 400)
				}
				rows = append(rows, row)
			}
			page["items"], page["complete"] = rows, end == total
			if end < total {
				page["next_cursor"] = strconv.Itoa(end)
			}
			_ = out.Encode(page)
		default:
			t.Errorf("unexpected request %s", r.URL)
			http.NotFound(w, r)
		}
	}))
	t.Cleanup(server.Close)
	return parameterSession(t, serviceTest{origin: server.URL}, "read-only", "hw_pat_v1_test")
}

func TestMCPRunEvidencePages(t *testing.T) {
	const tool = "get_run_evidence"
	detail := record{"run": record{"run_id": "r", "last_attempt_id": "newer"}, "next_cursor": "9"}
	session := evidenceSession(t, detail)
	list, err := session.ListTools(t.Context(), nil)
	requireOK(t, err)
	i := slices.IndexFunc(list.Tools, func(v *mcp.Tool) bool { return v.Name == tool })
	if i < 0 || list.Tools[i].Annotations == nil || !list.Tools[i].Annotations.ReadOnlyHint {
		t.Fatal("expected read-only evidence tool")
	}
	schema := list.Tools[i].InputSchema.(record)
	cursor, _ := schema["properties"].(record)["cursor"].(record)
	if cursor["type"] != "string" || !reflect.DeepEqual(schema["required"], []any{"run_id"}) {
		t.Error("expected optional string cursor and attempt", schema)
	}
	read := func(args record) record {
		t.Helper()
		result := callMCPTool(t, session, tool, args)
		if !reflect.DeepEqual(result["getRun"], detail) {
			t.Fatal("lost Run details")
		}
		return result["getRunTaskEvidence"].(record)
	}
	args := record{"run_id": "r"}
	seen := 0
	for index, count := range []int{100, 100, 5} {
		page := read(args)
		rows := page["items"].([]any)
		if len(rows) != count || page["attempt_id"] != "first" || page["run_id"] != "r" {
			t.Fatal("wrong evidence page", len(rows), page["attempt_id"])
		}
		t.Logf("%v -> tasks=%v..%v next=%v complete=%v", args,
			rows[0].(record)["task_key"], rows[len(rows)-1].(record)["task_key"], page["next_cursor"], page["complete"])
		for _, value := range rows {
			row := value.(record)
			seen++
			if row["task_key"] != strconv.Itoa(seen) || row["attempt_id"] != "first" || row["produced_by_attempt_id"] != "parent" ||
				row["execution"] != "CACHED" || row["sample_id"] != nil || row["sample_attribution"] != "UNASSIGNED" {
				t.Fatal("lost order or attribution", seen, row)
			}
		}
		if (page["next_cursor"] == nil) != (seen == 205) || page["complete"] != (seen == 205) {
			t.Fatal("wrong continuation", seen, page["next_cursor"])
		}
		if index == 0 {
			args["attempt_id"] = page["attempt_id"]
		}
		args["cursor"] = page["next_cursor"]
	}
	long := record{"run_id": "r", "attempt_id": "long"}
	long["cursor"] = read(long)["next_cursor"]
	page := read(long)
	if rows := page["items"].([]any); len(rows) != 25 || rows[0].(record)["task_key"] != "101" || page["next_cursor"] != "125" {
		t.Fatal("oversized page did not retain the server cursor", page["next_cursor"])
	}
	long["cursor"] = page["next_cursor"]
	if read(long)["items"].([]any)[0].(record)["task_key"] != "126" {
		t.Fatal("wrong task after the smaller page")
	}
	page = read(record{"run_id": "r", "attempt_id": "missing"})
	if page["next_cursor"] != nil || page["complete"] != false || page["issues"].([]any)[0].(record)["code"] != "TRACE_UNAVAILABLE" {
		t.Fatal("unavailable evidence reported as complete", page)
	}
	for _, tc := range []struct{ run, cursor, code string }{
		{"r", "../other", "INVALID_REQUEST"}, {"r", "bad", "INVALID_REQUEST"}, {"other", "100", "SCOPE_INSUFFICIENT"},
	} {
		result, err := session.CallTool(t.Context(), &mcp.CallToolParams{Name: tool, Arguments: record{"run_id": tc.run, "attempt_id": "first", "cursor": tc.cursor}})
		if result != nil || err == nil || !strings.Contains(err.Error(), tc.code) || strings.Contains(err.Error(), "private") {
			t.Fatalf("expected only %s, got %v %v", tc.code, result, err)
		}
	}
}
