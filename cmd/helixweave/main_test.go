package main

import (
	"bytes"
	"encoding/json"
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"reflect"
	"strconv"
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
			main()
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

func TestCLIHelpBeforeSite(t *testing.T) {
	t.Setenv("HELIXWEAVE_URL", "")
	t.Setenv("HELIXWEAVE_TOKEN", "")
	for name, want := range map[string]string{
		"pack list": "--cursor", "ref list": "PACK", "intake scan": "--prefix",
		"run list": "--cursor", "draft get": "PACK", "bundle list": "RUN",
		"pack search": "--offline", "pack refresh": "--source", "pack install": "--profile",
		"doctor": "require-cgroup-v2", "init": "--input-dir", "validate": "--file",
		"run submit": "--confirm-snapshot", "generation prune": "--yes",
	} {
		for _, suffix := range [][]string{{"--help"}, {"-h", "--json"}} {
			var out bytes.Buffer
			args := append(strings.Fields(name), suffix...)
			if code := run(args, &out); code != 0 {
				t.Fatalf("%v: exit %d: %s", args, code, &out)
			}
			usage := out.String()
			if len(suffix) == 2 {
				var reply struct{ Help string }
				requireOK(t, json.Unmarshal(out.Bytes(), &reply))
				usage = reply.Help
			}
			if name == "intake scan" && !strings.Contains(usage, "helixweave intake scan --root intake --workflow extra-count") {
				t.Errorf("missing scan example: %s", usage)
			}
			if !strings.Contains(usage, name) || !strings.Contains(usage, want) {
				t.Errorf("%v: %s", args, usage)
			}
		}
	}
	for _, bad := range []string{"pack list", "pack unknown --help", "pack list --bad -h", "run list --help extra", "doctor --bad -h", "pack install --help extra", "pack search --bad --help"} {
		var out bytes.Buffer
		if run(strings.Fields(bad), &out) == 0 {
			t.Errorf("%s unexpectedly succeeded: %s", bad, &out)
		}
	}
}

func TestCLIIntakePrefix(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := startService(t, t.Context(), buildService(t), dir, 0, func(d *deployment) {
		sub := filepath.Join(d.ScanRoots["intake"], "batch")
		requireOK(t, os.Mkdir(sub, 0700))
		for i := range 101 {
			writeFixture(t, sub, strconv.Itoa(i)+".fq", "fixture")
		}
	})
	defer s.stop()
	d := s.cli("", "draft", "get", "sample-count")
	body := s.write(record{"root_id": "intake", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"]})
	scan := s.cli("", "intake", "scan", "--root", "intake", "--prefix", "batch")
	cursor := scan["next_cursor"].(string)
	next := s.cli("", "intake", "scan", "--file", body, "--prefix", "batch", "--cursor", cursor)
	if scan["scan_id"] != next["scan_id"] || next["complete"] != true || len(next["files"].([]any)) != 1 {
		t.Fatal("expected the last file of the same scan", next)
	}
	for _, file := range append(scan["files"].([]any), next["files"].([]any)...) {
		if !strings.HasPrefix(file.(record)["display_path"].(string), "batch/") {
			t.Fatal("file outside selected directory", file)
		}
	}
	t.Setenv("HELIXWEAVE_URL", s.origin)
	t.Setenv("HELIXWEAVE_TOKEN", s.token)
	for _, bad := range []string{"intake scan --root intake --prefix ../outside", "intake scan --root intake --prefix /batch",
		"intake scan --root intake --cursor " + cursor, "pack list --prefix batch", "intake scan --prefix"} {
		var out bytes.Buffer
		if code := run(strings.Fields(bad), &out); code != 2 {
			t.Errorf("%s: exit %d: %s", bad, code, &out)
		}
	}
}

func TestCLIIntakeWorkflow(t *testing.T) {
	s, site := referencePair(t)
	batch := filepath.Join(site.ScanRoots["intake"], "batch")
	requireOK(t, os.Mkdir(batch, 0700))
	for i := range 101 {
		for _, suffix := range []string{"_R1.fq", "_R2.fq"} {
			writeFixture(t, batch, "S"+strconv.Itoa(i)+suffix, "fixture")
		}
	}
	requireOK(t, os.Rename(s.write(site), s.cfg))
	s.restart()
	t.Setenv("HELIXWEAVE_URL", s.origin)
	t.Setenv("HELIXWEAVE_TOKEN", s.token)
	scan := func(exit int, args ...string) record {
		t.Helper()
		var out bytes.Buffer
		code := run(append([]string{"intake", "scan", "--json"}, args...), &out)
		var got record
		requireOK(t, json.Unmarshal(out.Bytes(), &got))
		if code != exit || exit == 2 && got["error"] != "INVALID_REQUEST" {
			t.Fatalf("%v: exit %d, error %v", args, code, got["error"])
		}
		return got
	}

	missing := scan(2, "--root", "intake")
	if hint, _ := missing["hint"].(string); !strings.Contains(hint, "pack list") || !strings.Contains(hint, "intake scan --root intake --workflow") {
		t.Errorf("missing workflow example: %v", missing)
	}
	d := s.cli("", "draft", "get", "extra-count")
	file := s.write(record{"root_id": "intake", "view": "groups", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"]})
	if got := scan(0, "--file", file); got["total_entries"] != float64(102) {
		t.Errorf("explicit scan: %v entries", got["total_entries"])
	}
	args := []string{"--root", "intake", "--workflow", "extra-count"}
	if got := scan(0, args...); got["total_entries"] != float64(102) {
		t.Errorf("workflow scan: %v entries", got["total_entries"])
	}
	scan(2, "--file", file, "--root", "intake")
	scan(2, "--file", file, "--workflow", "sample-count")
	scan(2, "--workflow", "extra-count")
	scan(2, "--root", "intake", "--workflow", "")
	scan(2, "--root", "intake", "--workflow", "extra-count", "--contract-sha256", "old")
	scan(2, "--root", "intake", "--workflow", "extra-count", "--if-revision", "0")
	scan(5, "--root", "intake", "--workflow", "unknown")

	args = append(args, "--prefix", "batch")
	first := scan(0, args...)
	cursor := first["next_cursor"].(string)
	seen := map[string]bool{}
	for page := first; ; {
		part := page["pairing_page"].(record)
		if part["draft_id"] != d["draft_id"] || part["contract_sha256"] != d["contract_sha256"] || part["base_revision"] != d["revision"] ||
			page["scan_id"] != first["scan_id"] || page["proposal_digest"] != first["proposal_digest"] || page["total_entries"] != float64(101) {
			t.Fatal("wrong draft or scan")
		}
		entries := part["entries"].([]any)
		if len(entries) == 0 || len(page["files"].([]any)) != 2*len(entries) {
			t.Fatal("split group")
		}
		for _, entry := range entries {
			name := entry.(record)["cells"].(record)["sample_id"].(string)
			if seen[name] {
				t.Fatal("duplicate group", name)
			}
			seen[name] = true
		}
		t.Logf("%d groups, %d total, complete=%v", len(entries), len(seen), page["complete"])
		if page["next_cursor"] == nil {
			if page["complete"] != true || len(seen) != 101 {
				t.Fatal("incomplete scan")
			}
			break
		}
		page = scan(0, append(args, "--cursor", page["next_cursor"].(string))...)
	}
	scan(2, "--root", "intake", "--workflow", "sample-count", "--prefix", "batch", "--cursor", cursor)
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	saved := s.request("PUT", "workflows/extra-count/intake-draft", put, true, 200)
	if saved["draft_id"] != d["draft_id"] || saved["revision"] != float64(1) {
		t.Fatal("expected a new revision of the same draft")
	}
	scan(2, append(args, "--cursor", cursor)...)
	scan(4, "--file", file, "--prefix", "batch", "--cursor", cursor)
	fresh := scan(0, args...)
	if fresh["scan_id"] == first["scan_id"] || fresh["pairing_page"].(record)["base_revision"] != saved["revision"] {
		t.Fatal("did not restart with current revision")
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
