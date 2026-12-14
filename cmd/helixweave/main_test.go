package main

import (
	"bytes"
	"encoding/json"
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"reflect"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "mcp":
			main()
			os.Exit(0)
		case "__hook_collect":
			os.Exit(hook.Collect(os.Args[2:]))
		case "__hook_filter":
			os.Exit(hook.FilterExec(os.Args[2:]))
		case "__engine":
			os.Exit(runner.Supervise())
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__probe":
			os.Exit(0)
		}
	}
	code := m.Run()
	if serviceDir != "" {
		if err := os.RemoveAll(serviceDir); err != nil {
			panic(err)
		}
	}
	os.Exit(code)
}
func TestCLI(t *testing.T) {
	var out bytes.Buffer
	if code := run([]string{"version", "--json"}, &out); code != 0 || !json.Valid(out.Bytes()) {
		t.Fatal(code, out.String())
	}
	out.Reset()
	args := []string{"doctor", "--json", "--temporary-ci", "--cgroup-parent", t.TempDir()}
	for _, flag := range []string{"--db-root", "--bundle-root", "--work-root", "--reference-root"} {
		args = append(args, flag, t.TempDir())
	}
	code := run(args, &out)
	var d diagnostics
	if err := json.Unmarshal(out.Bytes(), &d); err != nil || code != 0 || !d.Openat2 || len(d.Volumes) != 4 || d.Isolation.Level != "subreaper_pgid" {
		t.Fatal(code, out.String(), err)
	}
	out.Reset()
	dir := t.TempDir()
	if code = run([]string{"bundle", "verify", dir, "--json"}, &out); code == 0 || !json.Valid(out.Bytes()) || strings.Contains(out.String(), dir) {
		t.Fatal(code, out.String())
	}
}

func TestCLIPackVersionConflict(t *testing.T) {
	const missing = `{"code":"SNAPSHOT_STALE","issues":[{"code":"PACK_VERSION_UNAVAILABLE","message":"private","path":"private"},{"code":"OTHER"}],"extra":"private"}`
	for _, tc := range []struct {
		name, state, action, response, code string
		wantMissing                         bool
	}{
		{"preflight", "created", "preflight", missing, "SNAPSHOT_STALE", true},
		{"planned", "planned", "start", missing, "SNAPSHOT_STALE", true},
		{"direct", "", "start", missing, "SNAPSHOT_STALE", true},
		{"no public code", "", "start", `{"Code":"SNAPSHOT_STALE","issues":[{"code":"PACK_VERSION_UNAVAILABLE"}]}`, "REQUEST_REJECTED", false},
		{"alternate issues", "created", "preflight", `{"code":"SNAPSHOT_STALE","issues":[],"Issues":[{"code":"PACK_VERSION_UNAVAILABLE"}]}`, "SNAPSHOT_STALE", false},
		{"alternate issue code", "", "start", `{"code":"SNAPSHOT_STALE","issues":[{"code":"OTHER","Code":"PACK_VERSION_UNAVAILABLE"}]}`, "SNAPSHOT_STALE", false},
		{"extensions first", "planned", "start", `{"Code":"OTHER","code":"SNAPSHOT_STALE","Issues":[],"issues":[{"CODE":"OTHER","code":"PACK_VERSION_UNAVAILABLE"}]}`, "SNAPSHOT_STALE", true},
		{"extensions last", "planned", "start", `{"code":"SNAPSHOT_STALE","Code":"OTHER","issues":[{"code":"PACK_VERSION_UNAVAILABLE","CODE":"OTHER"}],"Issues":[]}`, "SNAPSHOT_STALE", true},
		{"no issues", "", "start", `{"code":"SNAPSHOT_STALE"}`, "SNAPSHOT_STALE", false},
		{"malformed issues", "", "start", `{"code":"SNAPSHOT_STALE","issues":"PACK_VERSION_UNAVAILABLE"}`, "SNAPSHOT_STALE", false},
		{"stale", "", "start", `{"code":"SNAPSHOT_STALE","issues":[{"code":"SNAPSHOT_STALE","message":"PACK_VERSION_UNAVAILABLE"}]}`, "SNAPSHOT_STALE", false},
		{"revision", "", "start", `{"code":"REVISION_CONFLICT","issues":[{"code":"PACK_VERSION_UNAVAILABLE"}]}`, "REVISION_CONFLICT", false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var requests []string
			server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
				requests = append(requests, r.Method+" "+r.URL.Path)
				if tc.state != "" && len(requests) == 1 {
					_ = json.NewEncoder(w).Encode(record{"run": record{"run_id": "r", "state": tc.state, "revision": 1}})
					return
				}
				w.WriteHeader(http.StatusConflict)
				_, _ = io.WriteString(w, tc.response)
			}))
			t.Setenv("HELIXWEAVE_URL", server.URL)
			t.Setenv("HELIXWEAVE_TOKEN", "hw_pat_v1_test")
			args := []string{"run", "start", "r", "--json"}
			want := []string{"POST /api/v1/runs/r/" + tc.action}
			if tc.state != "" {
				args = []string{"run", "submit", "sample-count", "--snapshot-id", "s", "--confirm-snapshot", "digest", "--json"}
				want = append([]string{"POST /api/v1/workflows/sample-count/runs"}, want...)
			}
			var out bytes.Buffer
			exit := run(args, &out)
			server.Close()
			if exit != 4 || !reflect.DeepEqual(requests, want) {
				t.Fatalf("exit=%d requests=%v", exit, requests)
			}
			expected := record{"ok": false, "error": tc.code}
			if tc.wantMissing {
				expected["issues"] = []any{record{"code": "PACK_VERSION_UNAVAILABLE", "severity": "error", "message": "Ask the site administrator to restore the original workflow version, then retry."}}
			}
			var got record
			if json.Unmarshal(out.Bytes(), &got) != nil || !reflect.DeepEqual(got, expected) {
				t.Fatal(out.String())
			}
		})
	}
}

func TestDoctorReferenceAccess(t *testing.T) {
	dir := t.TempDir()
	for _, mode := range []os.FileMode{0000, 0400, 0100, 0500} {
		if err := os.Chmod(dir, mode); err != nil {
			t.Fatal(err)
		}
		accessible := unix.Faccessat(unix.AT_FDCWD, dir, unix.R_OK|unix.X_OK, unix.AT_EACCESS) == nil
		var out bytes.Buffer
		code := run([]string{"doctor", "--json", "--reference-root", dir, "--cgroup-parent", t.TempDir()}, &out)
		var d diagnostics
		if err := json.Unmarshal(out.Bytes(), &d); err != nil {
			t.Fatal(err)
		}
		if d.OK != accessible || (code == 0) != accessible || (d.Volumes[safefs.Reference].Error == "") != accessible {
			t.Fatalf("mode %o: %s", mode, out.String())
		}
	}
}
