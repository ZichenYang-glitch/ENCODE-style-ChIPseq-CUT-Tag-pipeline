package main

import (
	"bytes"
	"context"
	"encoding/json"
	"fmt"
	"net/http"
	"net/http/httptest"
	"os"
	"reflect"
	"slices"
	"strings"
	"sync/atomic"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

type catalogDraftReads struct {
	*sqlite.Store
	reads        atomic.Int64
	summaryCalls atomic.Int64
	summaryIDs   atomic.Int64
}

func (s *catalogDraftReads) reset() {
	s.reads.Store(0)
	s.summaryCalls.Store(0)
	s.summaryIDs.Store(0)
}

func (s *catalogDraftReads) GetDraft(ctx context.Context, p lifecycle.Principal, id string, scope uint8) (lifecycle.Snapshot, error) {
	s.reads.Add(1)
	return s.Store.GetDraft(ctx, p, id, scope)
}

func (s *catalogDraftReads) DraftSummaries(ctx context.Context, p lifecycle.Principal, workflows []string) (map[string]map[string]any, error) {
	s.summaryCalls.Add(1)
	s.summaryIDs.Add(int64(len(workflows)))
	return s.Store.DraftSummaries(ctx, p, workflows)
}

func catalogID(i int) string {
	return fmt.Sprintf("shared-facility-general-workflow-sample-count-v1-%03d", i)
}

// Use the synthetic names and IDs from IRENE-418 with the actual catalog handler.
func packListFixture(t *testing.T, name string, n int) (httpapi.Config, *catalogDraftReads) {
	t.Helper()
	dir, err := os.Open(t.TempDir())
	requireOK(t, err)
	defer func() { _ = dir.Close() }()
	db, err := sqlite.Open(t.Context(), dir)
	requireOK(t, err)
	t.Cleanup(func() { _ = db.Close() })
	reads := &catalogDraftReads{Store: db}
	site := httpapi.Environment{Isolation: "subreaper_pgid", Cleanup: "local_controller", Offline: true, Reference: true}
	cfg := httpapi.Config{Store: reads, Environment: site}
	// Only the default has containers. Continuations must still report its environment.
	cfg.Environment.Containers, cfg.Environment.Available = 1, 1
	source, _, _ := observationPack(t, "zero")
	root, err := openReference(source)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	decl := strings.Replace(readFixture(t, source, "workflow.yaml"), "Sample fragment count", name, 1)
	for i := 1; i <= n; i++ {
		writeFixture(t, source, "workflow.yaml", strings.Replace(decl, "id: sample-count", "id: "+catalogID(i), 1))
		wf, err := pack.Compile(root)
		requireOK(t, err)
		if i == 1 {
			cfg.Workflow = wf
		} else {
			requireOK(t, cfg.RegisterActive(httpapi.Config{Workflow: wf, Environment: site}))
		}
	}
	return cfg, reads
}

func catalogMember(t *testing.T, db *sqlite.Store, user string, first, last, count int) string {
	t.Helper()
	ctx := t.Context()
	requireOK(t, db.PutUser(ctx, user, user, "test", "member"))
	now := time.Now()
	cred, err := auth.NewSession(user, now, now.Add(time.Hour))
	requireOK(t, err)
	requireOK(t, db.PutSession(ctx, cred.Record))
	p := lifecycle.Principal{User: user, Session: cred.Record.SessionID, Scopes: lifecycle.Draft}
	payload, err := json.Marshal(record{"samples": make([]struct{}, count)})
	requireOK(t, err)
	for i := first; i <= last; i++ {
		_, err = db.SaveDraft(ctx, p, lifecycle.DraftInput{Workflow: catalogID(i), Contract: strings.Repeat("c", 64), Payload: payload})
		requireOK(t, err)
	}
	token, err := db.IssueToken(ctx, user, auth.Read)
	requireOK(t, err)
	return token
}

func TestMCPListPacks(t *testing.T) {
	const label = "分批计数与质控汇总"
	for _, tc := range []struct {
		name, label string
		n           int
	}{
		{"encoded", label, 100},
		{"body", label + "实验室共享版本", 100},
		{"small", label, 1},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cfg, store := packListFixture(t, tc.label, tc.n)
			server := httptest.NewUnstartedServer(nil)
			cfg.Origin = "http://" + server.Listener.Addr().String()
			handler, err := httpapi.New(cfg)
			requireOK(t, err)
			server.Config.Handler = handler
			server.Start()
			defer server.Close()
			token := catalogMember(t, store.Store, "alice", 1, tc.n, 12)
			client, err := httpapi.NewClient(server.URL, token)
			requireOK(t, err)
			store.reset()
			all, err := client.Call(t.Context(), "listWorkflows", nil, nil, 1<<20)
			requireOK(t, err)
			if store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || store.summaryIDs.Load() != int64(tc.n) {
				t.Fatalf("unpaged listWorkflows reads=%d summaryCalls=%d summaryIDs=%d, want 0/1/%d", store.reads.Load(), store.summaryCalls.Load(), store.summaryIDs.Load(), tc.n)
			}
			var full record
			requireOK(t, json.Unmarshal(all, &full))
			rows := full["workflows"].([]any)
			if _, paged := full["next_cursor"]; paged || len(rows) != tc.n {
				t.Fatal("unpaged catalog changed")
			}
			encoded, err := json.Marshal(&mcp.CallToolResult{Content: []mcp.Content{&mcp.TextContent{Text: string(all)}}})
			requireOK(t, err)
			t.Logf("unpaged HTTP=%d B, encoded=%d B", len(all), len(encoded))
			if (len(all) > 60<<10) != (tc.name == "body") || (len(encoded) > 63<<10) != (tc.n == 100) {
				t.Fatal("fixture does not exercise the intended size limit")
			}
			session := parameterSession(t, serviceTest{origin: server.URL}, "read-only", token)
			args := record{}
			for seen := 0; seen < tc.n; {
				store.reset()
				page := callMCPTool(t, session, "list_packs", args)
				items := page["workflows"].([]any)
				next, ok := page["next_cursor"]
				end := seen + len(items)
				t.Logf("cursor=%v items=%d next=%v full_reads=%d summary_calls=%d summary_ids=%d", args["cursor"], len(items), next, store.reads.Load(), store.summaryCalls.Load(), store.summaryIDs.Load())
				if !ok || len(items) != min(50, tc.n) || end > tc.n || (next == nil) != (end == tc.n) {
					t.Fatal("incorrect workflow page", seen, end, next)
				}
				if !reflect.DeepEqual(page["environment"], full["environment"]) || !reflect.DeepEqual(items, rows[seen:end]) {
					t.Fatal("page differs from the full catalog", seen, end)
				}
				if store.reads.Load() != 0 {
					t.Fatalf("list_packs called GetDraft %d times", store.reads.Load())
				}
				wantCalls, wantIDs := int64(1), int64(len(items))
				if seen == 0 && tc.n == 100 {
					// First page shrinks from limit=100 to limit=50 to fit the MCP/HTTP limit.
					wantCalls, wantIDs = 2, 150
				}
				if store.summaryCalls.Load() != wantCalls || store.summaryIDs.Load() != wantIDs {
					t.Fatalf("unexpected draft summary reads: calls=%d ids=%d, want %d/%d", store.summaryCalls.Load(), store.summaryIDs.Load(), wantCalls, wantIDs)
				}
				for _, item := range items {
					seen++
					row := item.(record)
					if row["review_only"] != false || row["qc_metric_count"] != float64(1) || !reflect.DeepEqual(row["declared_roles"], []any{"counts"}) {
						t.Fatal("missing pack declarations on page", seen, row)
					}
					if row["workflow_id"] != catalogID(seen) || row["name"] != tc.label || row["draft"].(record)["sample_count"] != float64(12) {
						t.Fatal("wrong workflow or draft", seen)
					}
				}
				args["cursor"] = next
			}
			if tc.name == "encoded" {
				requireOK(t, extraPack(t).register(&cfg))
				requireOK(t, handler.ReplaceReadOnly(cfg))
				checkCatalogBoundary(t, server.URL, client, store)
			}
		})
	}
}

func checkCatalogBoundary(t *testing.T, origin string, client *httpapi.Client, store *catalogDraftReads) {
	t.Helper()
	all, err := client.Call(t.Context(), "listWorkflows", nil, nil, 1<<20)
	requireOK(t, err)
	cli, err := client.Command(t.Context(), []string{"pack", "list"})
	requireOK(t, err)
	var full record
	requireOK(t, json.Unmarshal(all, &full))
	if len(full["workflows"].([]any)) != 101 || !bytes.Equal(all, cli.(json.RawMessage)) {
		t.Fatal("unpaged HTTP or CLI lost the last entry")
	}
	store.reset()
	detailRaw, err := client.Call(t.Context(), "getWorkflow", map[string]string{"workflow_id": catalogID(100)}, nil, 4096)
	requireOK(t, err)
	var detail record
	requireOK(t, json.Unmarshal(detailRaw, &detail))
	if store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || store.summaryIDs.Load() != 1 || !reflect.DeepEqual(detail["workflow"], full["workflows"].([]any)[99]) {
		t.Fatalf("getWorkflow mismatch or unexpected reads: reads=%d calls=%d ids=%d", store.reads.Load(), store.summaryCalls.Load(), store.summaryIDs.Load())
	}
	store.reset()
	raw, err := client.Call(t.Context(), "listWorkflows", map[string]string{"cursor": "99", "limit": "2"}, nil, 4096)
	requireOK(t, err)
	var mixed record
	requireOK(t, json.Unmarshal(raw, &mixed))
	if store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || store.summaryIDs.Load() != 1 || !reflect.DeepEqual(mixed["workflows"], full["workflows"].([]any)[99:]) || mixed["next_cursor"] != nil {
		t.Fatal("crossing the read-only boundary read unrelated drafts or lost entries")
	}
	// Bob saved a different draft on the last active workflow only.
	other := parameterSession(t, serviceTest{origin: origin}, "read-only", catalogMember(t, store.Store, "bob", 100, 100, 3))
	list, err := other.ListTools(t.Context(), nil)
	requireOK(t, err)
	i := slices.IndexFunc(list.Tools, func(tool *mcp.Tool) bool { return tool.Name == "list_packs" })
	if i < 0 || !list.Tools[i].Annotations.ReadOnlyHint {
		t.Fatal("missing read-only list_packs")
	}
	schema := list.Tools[i].InputSchema.(record)
	if schema["required"] != nil || schema["properties"].(record)["cursor"].(record)["type"] != "string" {
		t.Fatal("expected optional string cursor", schema)
	}
	store.reset()
	first := callMCPTool(t, other, "list_packs", record{})
	rows := first["workflows"].([]any)
	if store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || store.summaryIDs.Load() != 100 || len(rows) != 100 || first["next_cursor"] != "100" || rows[99].(record)["draft"].(record)["sample_count"] != float64(3) {
		t.Fatal("wrong first page or draft")
	}
	for _, row := range rows[:99] {
		if row.(record)["draft"] != nil {
			t.Fatal("another member's draft was visible")
		}
	}
	store.reset()
	tail := callMCPTool(t, other, "list_packs", record{"cursor": first["next_cursor"]})
	items := tail["workflows"].([]any)
	if len(items) != 1 || store.reads.Load() != 0 || store.summaryCalls.Load() != 0 || store.summaryIDs.Load() != 0 || tail["next_cursor"] != nil || !reflect.DeepEqual(tail["environment"], full["environment"]) {
		t.Fatal("wrong read-only page", tail)
	}
	ro := items[0].(record)
	if ro["workflow_id"] != "extra-count" || ro["draft"] != nil || ro["ready"] != false || !reflect.DeepEqual(ro["readiness_reasons"], []any{"PACK_READ_ONLY"}) {
		t.Fatal("read-only entry changed", ro)
	}
	t.Log("HTTP and CLI 101, mixed page 1 summary batch (1 ID, 0 GetDraft), second member 100+1 with one own draft and no reads on the read-only page")
	for _, cursor := range []string{"../other", "bad", "-1", "9223372036854775808"} {
		_, err := other.CallTool(t.Context(), &mcp.CallToolParams{Name: "list_packs", Arguments: record{"cursor": cursor}})
		if err == nil || !strings.Contains(err.Error(), "INVALID_REQUEST") {
			t.Fatal("invalid cursor accepted", cursor, err)
		}
	}
	checkCatalogAbnormalDraftBoundary(t, client, other, store)
}

func checkCatalogAbnormalDraftBoundary(t *testing.T, aliceClient *httpapi.Client, bob *mcp.ClientSession, store *catalogDraftReads) {
	t.Helper()
	ctx := t.Context()
	now := time.Now()
	cred, err := auth.NewSession("alice", now, now.Add(time.Hour))
	requireOK(t, err)
	requireOK(t, store.Store.PutSession(ctx, cred.Record))
	alice := lifecycle.Principal{User: "alice", Session: cred.Record.SessionID, Scopes: lifecycle.Read | lifecycle.Draft}
	contract := strings.Repeat("c", 64)

	// A saved draft under a read-only workflow ID (even abnormal) must never be read or exposed.
	_, err = store.Store.SaveDraft(ctx, alice, lifecycle.DraftInput{Workflow: "extra-count", Contract: contract, Payload: []byte(`{"config":{}}`)})
	requireOK(t, err)
	store.reset()
	roRaw, err := aliceClient.Call(ctx, "listWorkflows", map[string]string{"cursor": "100", "limit": "5"}, nil, 4096)
	requireOK(t, err)
	var roPage record
	requireOK(t, json.Unmarshal(roRaw, &roPage))
	if store.reads.Load() != 0 || store.summaryCalls.Load() != 0 || roPage["workflows"].([]any)[0].(record)["draft"] != nil {
		t.Fatalf("read-only page exposed or read draft: reads=%d calls=%d page=%v", store.reads.Load(), store.summaryCalls.Load(), roPage)
	}

	// Overwrite Alice's workflow #100 draft with an abnormal payload lacking sample_rows/samples.
	prior, err := store.Store.GetDraft(ctx, alice, catalogID(100), lifecycle.Read)
	requireOK(t, err)
	_, err = store.Store.SaveDraft(ctx, alice, lifecycle.DraftInput{Workflow: catalogID(100), Contract: prior.Contract, Revision: prior.Revision, Payload: []byte(`{"config":{}}`)})
	requireOK(t, err)

	// Alice's page containing #100 and getWorkflow(#100) fail closed with INVALID_REQUEST.
	store.reset()
	if _, err := aliceClient.Call(ctx, "listWorkflows", map[string]string{"cursor": "99", "limit": "2"}, nil, 4096); err == nil || !strings.Contains(err.Error(), "INVALID_REQUEST") || store.reads.Load() != 0 {
		t.Fatalf("expected INVALID_REQUEST on abnormal draft page without GetDraft, got err=%v reads=%d", err, store.reads.Load())
	}
	store.reset()
	if _, err := aliceClient.Call(ctx, "getWorkflow", map[string]string{"workflow_id": catalogID(100)}, nil, 4096); err == nil || !strings.Contains(err.Error(), "INVALID_REQUEST") || store.reads.Load() != 0 {
		t.Fatalf("expected INVALID_REQUEST on abnormal getWorkflow without GetDraft, got err=%v reads=%d", err, store.reads.Load())
	}

	// Off-page active workflows for Alice and Bob's own catalog page remain unaffected.
	store.reset()
	if _, err := aliceClient.Call(ctx, "listWorkflows", map[string]string{"cursor": "0", "limit": "50"}, nil, 60<<10); err != nil || store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || store.summaryIDs.Load() != 50 {
		t.Fatalf("off-page abnormal draft broke earlier page: err=%v reads=%d calls=%d ids=%d", err, store.reads.Load(), store.summaryCalls.Load(), store.summaryIDs.Load())
	}
	store.reset()
	bobPage := callMCPTool(t, bob, "list_packs", record{})
	if store.reads.Load() != 0 || store.summaryCalls.Load() != 1 || bobPage["workflows"].([]any)[99].(record)["draft"].(record)["sample_count"] != float64(3) {
		t.Fatalf("Alice's abnormal draft affected Bob: reads=%d calls=%d", store.reads.Load(), store.summaryCalls.Load())
	}
}

func TestMCPListPacksReadFailure(t *testing.T) {
	for _, tc := range []struct {
		name, code string
		fail       func(http.ResponseWriter)
	}{
		{"short body", "SERVICE_UNAVAILABLE", func(w http.ResponseWriter) {
			w.Header().Set("Content-Length", "128")
			_, _ = fmt.Fprint(w, `{"workflows":[`)
		}},
		{"oversized error", "REQUEST_REJECTED", func(w http.ResponseWriter) {
			w.WriteHeader(http.StatusServiceUnavailable)
			_, _ = fmt.Fprint(w, strings.Repeat("x", (60<<10)+1))
		}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var reads atomic.Int32
			server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
				switch r.URL.Path {
				case "/api/v1/auth/session":
					_, _ = fmt.Fprint(w, `{"scopes":1}`)
				case "/api/v1/workflows/":
					// A second request would mask the failure with a valid last page.
					if reads.Add(1) == 1 {
						tc.fail(w)
						return
					}
					_, _ = fmt.Fprint(w, `{"workflows":[],"environment":{},"next_cursor":null}`)
				default:
					http.NotFound(w, r)
				}
			}))
			defer server.Close()
			session := parameterSession(t, serviceTest{origin: server.URL}, "read-only", "hw_pat_v1_test")
			result, err := session.CallTool(t.Context(), &mcp.CallToolParams{Name: "list_packs", Arguments: record{"cursor": "100"}})
			if reads.Load() != 1 || result != nil || err == nil || !strings.Contains(err.Error(), tc.code) {
				t.Fatalf("expected one failed read (%s), got %d reads, result=%v, err=%v", tc.code, reads.Load(), result != nil, err)
			}
		})
	}
}
