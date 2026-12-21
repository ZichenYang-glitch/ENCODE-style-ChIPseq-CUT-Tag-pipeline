package httpapi

import (
	"encoding/json"
	"fmt"
	"net/http"
	"net/http/httptest"
	"os"
	"reflect"
	"strings"
	"testing"
)

func TestS4Inventory(t *testing.T) {
	// The documentation check already compares the S4 table with OpenAPI.
	data, err := os.ReadFile("../../frontend/openapi.json")
	if err != nil {
		t.Fatal(err)
	}
	var spec struct {
		Paths map[string]map[string]struct {
			ID string `json:"operationId"`
		}
	}
	if err = json.Unmarshal(data, &spec); err != nil {
		t.Fatal(err)
	}
	want := map[string]string{}
	for path, methods := range spec.Paths {
		for method, item := range methods {
			want[strings.ToUpper(method)+" "+path] = item.ID
		}
	}
	got := map[string]string{}
	paths := map[string]bool{}
	for _, op := range operations {
		got[op.method+" "+op.path] = op.id
		paths[op.path] = true
	}
	if len(paths) != 36 || len(operations) != 41 || !reflect.DeepEqual(got, want) {
		t.Fatalf("methods and paths differ from S4\nactual %v\nspec %v", got, want)
	}
}

func TestOperatorInventory(t *testing.T) {
	paths := map[string]bool{}
	for _, op := range operations {
		paths[op.path] = true
	}
	if len(operatorOperations) != 2 {
		t.Fatal(operatorOperations)
	}
	for _, op := range operatorOperations {
		if op.method != "DELETE" || !paths[op.path] {
			t.Fatal("unexpected operator route", op)
		}
	}
}

func TestWorkbenchContentSecurityPolicy(t *testing.T) {
	const want = "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; connect-src 'self'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'"
	handler := sameOriginHandler("localhost", http.HandlerFunc(func(w http.ResponseWriter, _ *http.Request) {
		w.WriteHeader(http.StatusOK)
	}))
	req := httptest.NewRequest(http.MethodGet, "http://localhost/", nil)
	w := httptest.NewRecorder()
	handler.ServeHTTP(w, req)
	resp := w.Result()
	defer func() { _ = resp.Body.Close() }()
	if resp.StatusCode != http.StatusOK {
		t.Fatalf("workbench returned %s", resp.Status)
	}
	if got := resp.Header.Values("Content-Security-Policy"); !reflect.DeepEqual(got, []string{want}) {
		t.Fatalf("Content-Security-Policy = %q, want %q", got, want)
	}
}

func TestCLIEvidenceStatus(t *testing.T) {
	for _, tc := range []struct{ input, want string }{
		{"", ""}, {"failed", "FAILED"}, {"FaIlEd", "FAILED"}, {"FAILED", "FAILED"},
		{"unknown", "UNKNOWN"}, {"faield", "INVALID_EXECUTION_STATUS"},
	} {
		t.Run(tc.input, func(t *testing.T) {
			invalidStatus := tc.want == "INVALID_EXECUTION_STATUS"
			server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
				q := r.URL.Query()
				if invalidStatus || r.URL.Path != "/api/v1/runs/r/task-evidence" || q.Get("attempt_id") != "a" ||
					q.Has("execution") != (tc.want != "") || q.Get("execution") != tc.want {
					t.Errorf("unexpected evidence request %s", r.URL)
				}
				_, _ = fmt.Fprint(w, `{"items":[]}`)
			}))
			defer server.Close()
			client, err := NewClient(server.URL, "hw_pat_v1_test")
			if err != nil {
				t.Fatal(err)
			}
			args := []string{"run", "evidence", "r", "--attempt", "a"}
			if tc.input != "" {
				args = append(args, "--status", tc.input)
			}
			_, err = client.Command(t.Context(), args)
			if invalidStatus {
				if ExitCode(err) != 2 || err.Error() != tc.want {
					t.Fatalf("expected local status error, got %v", err)
				}
			} else if err != nil {
				t.Fatal(err)
			}
		})
	}
}

func TestPrivilegedCLIRequiresConfirmation(t *testing.T) {
	var path string
	var body object
	server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		if r.Method != "DELETE" {
			t.Error(r.Method)
		}
		path = r.URL.Path
		body = nil
		if e := json.NewDecoder(r.Body).Decode(&body); e != nil {
			t.Error(e)
		}
		w.WriteHeader(202)
		_, _ = fmt.Fprint(w, `{"ok":true,"operation_id":"key"}`)
	}))
	defer server.Close()
	client, e := NewClient(server.URL, "hw_pat_v1_test")
	if e != nil {
		t.Fatal(e)
	}
	for _, tc := range []struct{ command, mode, suffix string }{
		{"run delete r --mode work", "work", ""}, {"generation delete r --generation g --manifest-sha256 sha", "generation", "/generations"}, {"generation prune r --role counts --generation g --manifest-sha256 sha", "artifacts", "/generations"},
	} {
		path = ""
		args := append(strings.Fields(tc.command), "--operation-key", "key", "--if-revision", "5")
		if _, e := client.Command(t.Context(), args); e == nil || path != "" {
			t.Fatal("unconfirmed operation sent", path)
		}
		if _, e := client.Command(t.Context(), append(args, "--yes")); e != nil {
			t.Fatal(e)
		}
		if path != "/api/v1/runs/r"+tc.suffix || body["mode"] != tc.mode || body["expected_revision"] != float64(5) {
			t.Fatal(path, body)
		}
	}
}
