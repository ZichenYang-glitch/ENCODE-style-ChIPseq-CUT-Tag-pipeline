package httpapi

import (
	"context"
	"errors"
	"net/http/httptest"
	"reflect"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

type stubDraftSummaryStore struct {
	Store
	calls     [][]string
	fullCalls int
	summaries map[string]map[string]any
	err       error
}

func (s *stubDraftSummaryStore) GetDraft(context.Context, run.Principal, string, uint8) (run.Snapshot, error) {
	s.fullCalls++
	return run.Snapshot{}, errors.New("unexpected GetDraft call")
}

func (s *stubDraftSummaryStore) DraftSummaries(_ context.Context, _ run.Principal, workflows []string) (map[string]map[string]any, error) {
	copied := append([]string(nil), workflows...)
	s.calls = append(s.calls, copied)
	if s.err != nil {
		return nil, s.err
	}
	out := map[string]map[string]any{}
	for _, id := range workflows {
		if v, ok := s.summaries[id]; ok {
			out[id] = v
		}
	}
	return out, nil
}

func TestWorkflowViewDraftSummaries(t *testing.T) {
	store := &stubDraftSummaryStore{
		summaries: map[string]map[string]any{
			"": {"sample_count": int64(2), "updated_at": "2026-12-21T07:00:00Z"},
		},
	}
	roItem := object{"workflow_id": "ro-1", "draft": nil}
	s := &server{
		Config: Config{
			Store:    store,
			Workflow: &pack.AST{},
			active:   []activePack{{workflow: &pack.AST{}}},
			readOnly: []catalogEntry{{id: "ro-1", item: roItem}},
		},
	}
	p := run.Principal{User: "alice", Session: "sess", Scopes: run.Read}

	// Unpaged listWorkflows issues one batch query for active workflows only and never calls GetDraft.
	list, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/", nil), p, "listWorkflows")
	if err != nil {
		t.Fatal(err)
	}
	if store.fullCalls != 0 || len(store.calls) != 1 || len(store.calls[0]) != 2 {
		t.Fatalf("unexpected store calls: full=%d calls=%v", store.fullCalls, store.calls)
	}
	items := list["workflows"].([]object)
	if len(items) != 3 || !reflect.DeepEqual(items[0]["draft"], store.summaries[""]) || items[2]["draft"] != nil {
		t.Fatalf("unexpected list items: %#v", items)
	}

	// Read-only-only page does not query draft summaries at all.
	store.calls = nil
	roPage, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/?cursor=2&limit=5", nil), p, "listWorkflows")
	if err != nil {
		t.Fatal(err)
	}
	if store.fullCalls != 0 || len(store.calls) != 0 || len(roPage["workflows"].([]object)) != 1 || roPage["workflows"].([]object)[0]["draft"] != nil {
		t.Fatalf("read-only page queried drafts or altered item: calls=%v page=%#v", store.calls, roPage)
	}

	// Past-the-end page does not query draft summaries and returns empty slice.
	emptyPage, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/?cursor=9&limit=5", nil), p, "listWorkflows")
	if err != nil {
		t.Fatal(err)
	}
	if len(store.calls) != 0 || len(emptyPage["workflows"].([]object)) != 0 || emptyPage["next_cursor"] != nil {
		t.Fatalf("unexpected empty page: calls=%v page=%#v", store.calls, emptyPage)
	}

	// getWorkflow uses the same summary path and returns a matching workflow entry.
	detail, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/default", nil), p, "getWorkflow")
	if err != nil {
		t.Fatal(err)
	}
	if store.fullCalls != 0 || len(store.calls) != 1 || len(store.calls[0]) != 1 || !reflect.DeepEqual(detail["workflow"], items[0]) {
		t.Fatalf("getWorkflow diverged from listWorkflows: full=%d calls=%v detail=%#v", store.fullCalls, store.calls, detail)
	}

	// Missing draft leaves draft nil.
	store.summaries = nil
	store.calls = nil
	detail, err = s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/default", nil), p, "getWorkflow")
	if err != nil {
		t.Fatal(err)
	}
	if detail["workflow"].(object)["draft"] != nil {
		t.Fatalf("expected nil draft when missing, got %#v", detail["workflow"])
	}

	// Abnormal drafts map to HTTP 422 INVALID_REQUEST on both listWorkflows and getWorkflow.
	store.err = run.ErrInvalidDraft
	for _, op := range []string{"listWorkflows", "getWorkflow"} {
		_, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/", nil), p, op)
		if !errors.Is(err, invalid) {
			t.Fatalf("%s: got %v, want %v", op, err, invalid)
		}
	}

	// Authorization denials propagate unchanged.
	store.err = run.ErrDenied
	for _, op := range []string{"listWorkflows", "getWorkflow"} {
		_, err := s.workflowView(httptest.NewRequest("GET", "/api/v1/workflows/", nil), p, op)
		if !errors.Is(err, run.ErrDenied) {
			t.Fatalf("%s: got %v, want %v", op, err, run.ErrDenied)
		}
	}
}
