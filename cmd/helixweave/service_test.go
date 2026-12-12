package main

import (
	"bytes"
	"context"
	"encoding/json"
	"io"
	"net"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

type serviceTest struct {
	origin, token, cfg string
	volumes            map[safefs.Role]string
	write              func(any) string
	cli                func(string, ...string) map[string]any
	request            func(string, string, any, bool, int) map[string]any
	stop, restart      func()
}

func buildService(t *testing.T) string {
	t.Helper()
	bin := filepath.Join(t.TempDir(), "helixweave")
	ctx, cancel := context.WithTimeout(t.Context(), 2*time.Minute)
	defer cancel()
	if out, e := exec.CommandContext(ctx, "go", "build", "-o", bin, ".").CombinedOutput(); e != nil {
		t.Fatalf("build %v %s", e, out)
	}
	return bin
}

func startService(t *testing.T, ctx context.Context, bin, dir string, wantExit int, configure ...func(*deployment)) serviceTest {
	t.Helper()
	l, e := net.Listen("tcp", "127.0.0.1:0")
	requireOK(t, e)
	addr := l.Addr().String()
	requireOK(t, l.Close())
	origin := "http://" + addr
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	ast, e := pack.Compile(root)
	requireOK(t, e)
	hooks, e := fixtureSite(ast)
	requireOK(t, e)
	volumes := map[safefs.Role]string{}
	for _, role := range []safefs.Role{safefs.Work, safefs.Bundle, safefs.Database, safefs.Reference} {
		volumes[role] = t.TempDir()
	}
	site := runner.Site{Endpoint: "local", Runtime: "local", Program: "/usr/bin/python3", Entry: filepath.Join(dir, ast.Entrypoint()), Profile: strings.Repeat("a", 64), Engine: "custom", Version: "1", Config: proctree.Config{AllowSubreaper: true}}
	write := func(v any) string {
		p := filepath.Join(t.TempDir(), "input.json")
		raw, e := json.Marshal(v)
		requireOK(t, e)
		requireOK(t, os.WriteFile(p, raw, 0600))
		return p
	}
	scanDir := t.TempDir()
	requireOK(t, os.WriteFile(filepath.Join(scanDir, "pair_R1.fq"), []byte("fixture"), 0600))
	config := deployment{Hooks: hooks, Volumes: volumes, PackDir: dir, PackLockSHA256: pack.Digest(ast.Lock()), Listen: addr, Origin: origin, SiteProfile: write(site), TemporaryCI: true, ScanRoots: map[string]string{"intake": scanDir}}
	for _, edit := range configure {
		edit(&config)
	}
	cfg := write(config)
	token := ""
	cli := func(stdin string, args ...string) map[string]any {
		cmd := exec.CommandContext(ctx, bin, append(args, "--json")...)
		cmd.Stdin = strings.NewReader(stdin)
		cmd.Env = append(os.Environ(), "HELIXWEAVE_URL="+origin, "HELIXWEAVE_TOKEN="+token)
		out, e := cmd.CombinedOutput()
		want := 0
		if args[0] == "run" && args[1] == "submit" {
			want = wantExit
		}
		if cmd.ProcessState == nil || cmd.ProcessState.ExitCode() != want {
			t.Fatalf("%s: %v %s (want exit %d)", args[0], e, out, want)
		}
		var m map[string]any
		requireOK(t, json.Unmarshal(out, &m))
		return m
	}
	cli("fixture-password", "auth", "bootstrap", "--username", "tester", "--config", cfg)
	token = cli("", "auth", "token", "--username", "tester", "--scopes", "read,draft,execute", "--config", cfg)["token"].(string)
	cl := http.Client{Timeout: 15 * time.Second}
	start := func() func() {
		server := exec.CommandContext(ctx, bin, "serve", "--config", cfg)
		var diag bytes.Buffer
		server.Stderr = &diag
		requireOK(t, server.Start())
		stop := sync.OnceFunc(func() {
			_ = server.Process.Signal(os.Interrupt)
			_ = server.Wait()
			if t.Failed() {
				t.Log(diag.String())
			}
		})
		t.Cleanup(stop)
		for end := time.Now().Add(10 * time.Second); ; {
			res, e := cl.Get(origin + "/api/v1/auth/session")
			if e == nil {
				_ = res.Body.Close()
				break
			}
			if time.Now().After(end) {
				t.Fatal("server failed to start")
			}
			time.Sleep(20 * time.Millisecond)
		}
		return stop
	}
	stop := start()
	restart := func() {
		stop()
		cl.CloseIdleConnections()
		stop = start()
	}
	var cookies []*http.Cookie
	type obj = map[string]any
	request := func(method, path string, body any, browser bool, want int) obj {
		raw, e := json.Marshal(body)
		requireOK(t, e)
		r, e := http.NewRequestWithContext(ctx, method, origin+"/api/v1/"+path, bytes.NewReader(raw))
		requireOK(t, e)
		r.Header.Set("Content-Type", "application/json")
		if browser {
			r.Header.Set("Origin", origin)
			for _, c := range cookies {
				r.AddCookie(c)
				if c.Name == "helixweave_csrf" {
					r.Header.Set("X-CSRF-Token", c.Value)
				}
			}
		} else {
			r.Header.Set("Authorization", "Bearer "+token)
		}
		res, e := cl.Do(r)
		requireOK(t, e)
		defer func() { _ = res.Body.Close() }()
		b, e := io.ReadAll(res.Body)
		requireOK(t, e)
		if want != res.StatusCode {
			t.Fatalf("%s %s: %d %s", method, path, res.StatusCode, b)
		}
		if path == "auth/login" && want == 200 {
			cookies = res.Cookies()
		}
		var v obj
		if method != "HEAD" && len(b) > 0 {
			requireOK(t, json.Unmarshal(b, &v))
		}
		if want >= 400 && method != "HEAD" {
			issue := v["issues"].([]any)[0].(obj)
			if v["ok"] != false || issue["code"] != v["code"] || issue["message"] != v["code"] || issue["severity"] != "error" {
				t.Fatal(path, v)
			}
		}
		return v
	}
	return serviceTest{origin, token, cfg, volumes, write, cli, request, func() { stop() }, restart}
}

func TestServeSubmitAndHandoff(t *testing.T) {
	type obj = map[string]any
	bin := buildService(t)
	ctx, cancel := context.WithTimeout(t.Context(), 2*time.Minute)
	defer cancel()
	dir, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	s := startService(t, ctx, bin, dir, 0)
	defer s.stop()
	origin, token, volumes, write, cli, request := s.origin, s.token, s.volumes, s.write, s.cli, s.request
	request("POST", "auth/login", obj{"username": "tester", "password": "incorrect"}, true, 401)
	request("POST", "auth/login", obj{"username": "tester", "password": "fixture-password"}, true, 200)
	if v := request("POST", "auth/accounts", obj{"username": "weak", "password": "123"}, true, 422); v["code"] != "INVALID_PASSWORD" {
		t.Fatal(v)
	}
	acc := request("POST", "auth/accounts", obj{"username": "member", "password": "member-pass"}, true, 200)["account"].(obj)["user_id"].(string)
	request("POST", "auth/accounts/"+acc+"/password", obj{"password": "another-pass"}, true, 200)
	request("POST", "auth/accounts/"+acc+"/sessions/revoke", obj{}, true, 200)
	request("POST", "auth/accounts/"+acc+"/status", obj{"disabled": true}, true, 200)
	request("POST", "auth/login", obj{"username": "member", "password": "another-pass"}, true, 401)
	if list := request("GET", "auth/accounts", nil, true, 200); len(list["accounts"].([]any)) != 2 {
		t.Fatal(list)
	}
	pref := "auth/preferences/terminal-email"
	request("PATCH", pref, obj{"terminal_email_enabled": true}, true, 200)
	if request("GET", pref, nil, true, 200)["terminal_email_enabled"] != true {
		t.Fatal("preference disappeared")
	}
	base := "workflows/sample-count/"
	d := request("GET", base+"intake-draft", nil, true, 200)
	d = request("PUT", base+"intake-draft", obj{"base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": obj{}, "options": obj{}, "sample_rows": []obj{{"row_id": "first", "cells": obj{"sample": "A", "fragments": "12"}}}}, true, 200)
	flat := obj{"base_revision": d["revision"], "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": obj{}, "options": obj{}, "sample_rows": d["sample_rows"], "pairing_confirmation": obj{}}
	request("PUT", base+"intake-draft", flat, true, 422)
	request("POST", "intake-scans", obj{"root_id": "intake", "base_revision": d["revision"]}, true, 422)
	request("POST", "intake-scans", obj{"root_id": "intake", "base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"]}, true, 409)
	scan := request("POST", "intake-scans", obj{"root_id": "intake", "base_revision": d["revision"], "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"]}, true, 200)
	proposal := scan["pairing_proposal"].(obj)
	if scan["scan_id"] != proposal["scan_id"] || scan["proposal_digest"] != proposal["proposal_digest"] || scan["files"].([]any)[0].(obj)["display_path"] != "pair_R1.fq" {
		t.Fatal(scan)
	}
	if scan := cli("", "intake", "scan", "--root", "intake"); len(scan["files"].([]any)) != 1 {
		t.Fatal(scan)
	}
	validate := obj{"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"], "config": obj{}, "options": obj{}, "samples": []obj{{"sample": "A", "fragments": 12}}}
	issue := func() obj {
		return cli("", "validate", "sample-count", "--file", write(validate), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
	}
	snap := issue()
	request("POST", base+"runs", obj{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": strings.Repeat("0", 64), "create_key": "submit-key"}, false, 409)
	st := cli("", "run", "submit", "sample-count", "--operation-key", "submit-key", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")
	st = st["run"].(obj)
	for _, key := range strings.Fields("run_id workflow_id revision state active_attempt_id current_generation_id last_attempt_id parent_attempt_id cache_envelope_sha256 cache_state resume_eligible resume_reasons isolation_level cleanup_scope created_at updated_at") {
		if _, ok := st[key]; !ok {
			t.Fatalf("RunRecord lacks %s", key)
		}
	}
	if st["state"] != "succeeded" {
		t.Fatal(st)
	}
	id := st["run_id"].(string)
	path := "runs/" + id + "/"
	replay := request("POST", base+"runs", obj{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "submit-key"}, false, 200)
	if replay["run"].(obj)["run_id"] != id {
		t.Fatal(replay)
	}
	request("POST", base+"runs", obj{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": strings.Repeat("0", 64), "create_key": "submit-key"}, false, 409)
	start := obj{"schema_version": "run-start-v1", "mode": "initial", "operation_key": pack.Digest([]byte("start/submit-key")), "expected_run_revision": 3, "parent_attempt_id": nil, "cache_envelope_sha256": nil}
	replay = request("POST", path+"start", start, false, 200)
	if replay["attempt_id"] != st["last_attempt_id"] {
		t.Fatal(replay)
	}
	start["expected_run_revision"] = 4
	request("POST", path+"start", start, false, 409)
	if v := request("GET", path+"task-evidence", nil, false, 200)["items"].([]any)[0].(obj); v["sample_attribution"] != "UNASSIGNED" || v["execution"] != "SUCCEEDED" {
		t.Fatal(v)
	}
	if v := request("GET", path+"logs?stream_name=.command.err", nil, false, 200); v["artifact_id"] != "stderr" {
		t.Fatal(v)
	}
	if v := request("GET", path+"logs?artifact_id=stdout", nil, false, 200); !strings.Contains(v["text"].(string), "12") {
		t.Fatal(v)
	}
	generation := st["current_generation_id"].(string)
	request("POST", path+"browser-tracks/counts/derivative", obj{"generation_id": generation, "revision": "none"}, false, 404)
	request("GET", path+"browser-tracks/counts/region-summary/"+generation+"/none?chrom=chr1&start=0&end=2", nil, false, 404)
	for _, method := range []string{"GET", "HEAD"} {
		request(method, path+"browser-tracks/counts/bytes/"+generation+"/data", nil, false, 404)
	}
	for _, p := range []string{"intake-scans", "workflows/", "workflows/sample-count", base + "schema", path + "artifacts/counts", "runs", base + "reference-profiles", path + "events?limit=1", path + "generations", path + "qc-metrics", path + "artifacts", path + "browser-session"} {
		request("GET", p, nil, false, 200)
	}
	cmd := exec.CommandContext(ctx, bin, "mcp", "--mode", "execute")
	cmd.Env = append(os.Environ(), "HELIXWEAVE_URL="+origin, "HELIXWEAVE_TOKEN="+token)
	session, e := mcp.NewClient(&mcp.Implementation{Name: "g1", Version: "1"}, nil).Connect(ctx, &mcp.CommandTransport{Command: cmd}, nil)
	requireOK(t, e)
	defer func() { _ = session.Close() }()
	tool := func(name string, args obj) string {
		res, e := session.CallTool(ctx, &mcp.CallToolParams{Name: name, Arguments: args})
		requireOK(t, e)
		if res.IsError {
			t.Fatal(name, res.Content)
		}
		return res.Content[0].(*mcp.TextContent).Text
	}
	if !strings.Contains(tool("inspect_bundle_handoff", obj{"run_id": id, "generation_id": st["current_generation_id"]}), "bundle_json_sha256") {
		t.Fatal("missing canonical handoff")
	}
	logFile := filepath.Join(volumes[safefs.Work], "runs", id, "attempts", st["last_attempt_id"].(string), "stdout")
	logLine := strings.Repeat("diagnostic ", 12) + " API_KEY=fixture_private_value\n"
	requireOK(t, os.WriteFile(logFile, []byte(strings.Repeat(logLine, 1024)), 0600))
	requireOK(t, os.Truncate(logFile, 50<<20))
	excerpt := tool("read_task_log_excerpt", obj{"run_id": id, "artifact_id": "stdout"})
	if !strings.Contains(excerpt, "diagnostic") || strings.Contains(excerpt, "fixture_private_value") || len(excerpt) > 32<<10 {
		t.Fatalf("invalid log excerpt (%d bytes)", len(excerpt))
	}
	snap = issue()
	data := tool("submit_validated_run", obj{"workflow_id": "sample-count", "body": obj{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"]}})
	var next obj
	requireOK(t, json.Unmarshal([]byte(data), &next))
	next = next["run"].(obj)
	if next["run_id"] == id {
		t.Fatal(next)
	}
	if cli("", "run", "get", next["run_id"].(string), "--wait")["run"].(obj)["state"] != "succeeded" {
		t.Fatal(next)
	}
	request("POST", "auth/logout", obj{}, true, 200)
	request("GET", "auth/accounts", nil, true, 401)
}
