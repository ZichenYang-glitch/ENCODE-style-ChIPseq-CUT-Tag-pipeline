package httpapi

import (
	"bufio"
	"encoding/json"
	"fmt"
	"net/http"
	"net/http/httptest"
	"os"
	"reflect"
	"regexp"
	"strings"
	"testing"
)

func TestS4Inventory(t *testing.T) {
	f, e := os.Open("../../docs/architecture/frontend-and-agent-plugin-v1-spec.md")
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = f.Close() }()
	want := map[string]string{}
	section := false
	row := regexp.MustCompile("([A-Z、]+) `(/api/[^`]+)` \\| ([^|]+) \\|")
	agent := regexp.MustCompile("`(POST) (/api/[^`]+)`，operationId `([^\x60]+)`")
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := scanner.Text()
		if strings.HasPrefix(line, "### 4.1 ") {
			section = true
		}
		if strings.HasPrefix(line, "## 5.") {
			break
		}
		if !section {
			continue
		}
		if hit := row.FindStringSubmatch(line); hit != nil {
			methods, names := strings.Split(hit[1], "、"), strings.Split(hit[3], "、")
			if len(methods) != len(names) {
				t.Fatal(line)
			}
			for i, m := range methods {
				want[m+" "+hit[2]] = strings.Trim(names[i], "`")
			}
		}
		if hit := agent.FindStringSubmatch(line); hit != nil {
			want[hit[1]+" "+hit[2]] = hit[3]
		}
	}
	if e := scanner.Err(); e != nil {
		t.Fatal(e)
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
