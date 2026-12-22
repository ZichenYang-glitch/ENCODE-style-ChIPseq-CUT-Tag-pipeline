package main

import (
	"context"
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func extraPack(t *testing.T) localPack {
	t.Helper()
	dir, _, _ := observationPack(t, "zero")
	decl := strings.NewReplacer("id: sample-count", "id: extra-count", "Sample fragment count", "Extra count",
		"version: \"1.0.0\"", "version: \"2.0.0\"", "sections: []", "sections: [{id: settings, title: Settings, expose: [copies]}]")
	writeFixture(t, dir, "workflow.yaml", decl.Replace(readFixture(t, dir, "workflow.yaml")))
	writeFixture(t, dir, "upstream/params.json", strings.Replace(readFixture(t, dir, "upstream/params.json"),
		`"properties": {`, `"properties": {"copies":{"type":"integer"},`, 1))
	return localPack{dir, pack.Digest(lockInputPack(t, dir).Lock())}
}

// Refresh after routing, while the list handler reads the active draft.
type catalogSwitch struct {
	httpapi.Store
	onRead func()
}

func (s *catalogSwitch) DraftSummaries(ctx context.Context, p lifecycle.Principal, workflows []string) (map[string]map[string]any, error) {
	if s.onRead != nil {
		s.onRead()
		s.onRead = nil
	}
	return s.Store.DraftSummaries(ctx, p, workflows)
}

// Exercise the handler in the test process so -race instruments both readers.
func TestPackCatalogConcurrentReads(t *testing.T) {
	f := setupControl(t)
	const dir = "../../packs/sample-count"
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	wf, err := pack.Compile(root)
	requireOK(t, err)
	c := httpapi.Config{Origin: "http://localhost", Store: f.db, Workflow: wf,
		Environment: httpapi.Environment{Isolation: "subreaper_pgid", Offline: true, Reference: true, Containers: 1, Available: 1}}
	c.Scanner = &pack.Scanner{Roots: map[string]*safefs.Root{"default": f.roots[safefs.Reference]}}
	token := func(scope auth.Scope) string {
		cred, err := auth.NewToken("u", scope, time.Now(), time.Now().Add(time.Hour))
		requireOK(t, err)
		requireOK(t, f.db.PutSession(t.Context(), cred.Record))
		return cred.Value
	}
	read, draft := token(auth.Read), token(auth.Draft)
	get := func(t *testing.T, h http.Handler, path, bearer string, want int) record {
		t.Helper()
		r := httptest.NewRequest("GET", c.Origin+"/api/v1/workflows/"+path, nil)
		r.Header.Set("Authorization", "Bearer "+bearer)
		w := httptest.NewRecorder()
		h.ServeHTTP(w, r)
		if w.Code != want {
			t.Fatalf("GET %s: %d, want %d", path, w.Code, want)
		}
		var v record
		requireOK(t, json.Unmarshal(w.Body.Bytes(), &v))
		return v
	}
	bridge := &catalogSwitch{Store: c.Store}
	c.Store = bridge
	single, err := httpapi.New(c)
	requireOK(t, err)
	original := get(t, single, "", read, 200)["workflows"].([]any)
	if len(original) != 1 || original[0].(record)["ready"] != true || original[0].(record)["draft"].(record)["sample_count"] != float64(2) {
		t.Fatal(original)
	}
	extra := extraPack(t)
	base := deployment{executionSettings: executionSettings{localPack: localPack{dir, pack.Digest(wf.Lock())}}}
	proposed := base
	proposed.ReadOnlyPacks = []localPack{extra}
	cfgDir := t.TempDir()
	conf := filepath.Join(cfgDir, "site.json")
	writeFixture(t, cfgDir, "site.json", proposed)
	// A read-only refresh cannot shadow an additional executable ID.
	execConfig := c
	otherRoot, err := openReference(extra.PackDir)
	requireOK(t, err)
	other, err := pack.Load(otherRoot, extra.PackLockSHA256)
	requireOK(t, otherRoot.Close())
	requireOK(t, err)
	requireOK(t, execConfig.RegisterActive(httpapi.Config{Workflow: other}))
	withActive, err := httpapi.New(execConfig)
	requireOK(t, err)
	if reloadCatalog(conf, base, wf, withActive) == nil {
		t.Fatal("read-only refresh shadowed an active workflow")
	}
	bridge.onRead = func() { requireOK(t, reloadCatalog(conf, base, wf, single)) }
	if got := get(t, single, "", read, 200)["workflows"]; !reflect.DeepEqual(got, original) {
		t.Fatal("in-flight request changed catalog")
	}
	active := get(t, single, "", read, 200)["workflows"].([]any)
	if len(active) != 2 {
		t.Fatal("next request missed catalog")
	}
	changed := base
	changed.PackDir = "other"
	invalid := base
	invalid.ReadOnlyPacks = []localPack{extra, extra}
	wrongLock := base
	wrongLock.ReadOnlyPacks = []localPack{{extra.PackDir, base.PackLockSHA256}}
	for _, bad := range []any{"{", changed, invalid, wrongLock} {
		writeFixture(t, cfgDir, "site.json", bad)
		if reloadCatalog(conf, base, wf, single) == nil || !reflect.DeepEqual(get(t, single, "", read, 200)["workflows"], active) {
			t.Fatal("failed refresh must retain the last good catalog")
		}
	}
	requireOK(t, extra.register(&c))
	// Even a valid replacement with the same ID must leave the first item intact.
	writeFixture(t, extra.PackDir, "workflow.yaml", strings.Replace(readFixture(t, extra.PackDir, "workflow.yaml"), "Extra count", "Replacement", 1))
	extra.PackLockSHA256 = pack.Digest(lockInputPack(t, extra.PackDir).Lock())
	for _, bad := range []localPack{extra, {dir, pack.Digest(wf.Lock())}, {extra.PackDir, pack.Digest(wf.Lock())}, {extra.PackDir, ""}, {}} {
		if bad.register(&c) == nil {
			t.Fatal("accepted invalid catalog entry")
		}
	}
	if c.RegisterReadOnly(&pack.AST{}) == nil || c.RegisterReadOnly(nil) == nil {
		t.Fatal("accepted missing workflow identity")
	}
	h, err := httpapi.New(c)
	requireOK(t, err)
	for _, path := range []string{"", "extra-count", "extra-count/schema", "extra-count/reference-profiles", "unknown"} {
		get(t, h, path, "bad", 401)
		get(t, h, path, draft, 403)
	}
	for _, path := range []string{"unknown", "unknown/schema", "EXTRA-COUNT", "extra-count/intake-draft", "unknown/reference-profiles"} {
		get(t, h, path, read, 404)
	}
	get(t, h, "extra-count/reference-profiles?limit=0", read, 422)
	// Registration has frozen the public views, including the parameter catalog.
	writeFixture(t, extra.PackDir, "workbench.schema.json", "{}")
	for i, tc := range []struct{ id, name, version, dir string }{
		{"sample-count", "Sample fragment count", "1.0.0", dir},
		{"extra-count", "Extra count", "2.0.0", extra.PackDir},
	} {
		t.Run(tc.id, func(t *testing.T) {
			t.Parallel()
			var lock struct {
				Contract string `json:"contract_sha256"`
			}
			requireOK(t, json.Unmarshal([]byte(readFixture(t, tc.dir, "pack.lock.json")), &lock))
			for range 16 {
				list := get(t, h, "", read, 200)["workflows"].([]any)
				detail := get(t, h, tc.id, read, 200)
				item, env := detail["workflow"].(record), detail["environment"].(record)
				if len(list) != 2 || !reflect.DeepEqual(list[0], original[0]) || !reflect.DeepEqual(list[i], item) ||
					item["workflow_id"] != tc.id || item["pack_id"] != tc.id || item["name"] != tc.name || item["version"] != tc.version || item["contract_sha256"] != lock.Contract {
					t.Fatalf("crossed catalog entries: %v", detail)
				}
				if item["review_only"] != false || !reflect.DeepEqual(item["declared_roles"], []any{"counts"}) || item["qc_metric_count"] != float64(1) {
					t.Fatalf("incorrect Pack declaration for %s: %v", tc.id, item)
				}
				if i == 1 && (item["ready"] != false || item["offline_ready"] != false || item["reference_ready"] != false || item["draft"] != nil ||
					!reflect.DeepEqual(item["readiness_reasons"], []any{"PACK_READ_ONLY"}) || len(item["hooks"].([]any)) != 0 || env["intake_root_count"] != float64(0) ||
					env["container_ready"] != float64(0) || env["isolation_level"] != "unavailable" || env["reference_ready"] != false) {
					t.Fatalf("inherited default site: %v", detail)
				}
				schema := get(t, h, tc.id+"/schema", read, 200)
				cfg := schema["config_schema"].(record)
				_, copies := cfg["properties"].(record)["copies"]
				params := cfg["x-helixweave-parameters"].([]any)
				if schema["contract_sha256"] != lock.Contract || copies != (i == 1) || len(params) == 0 || (params[0].(record)["name"] == "copies") != copies {
					t.Fatalf("wrong schema for %s: %v", tc.id, cfg)
				}
			}
		})
	}
}

func startCatalogService(t *testing.T, dir string) (serviceTest, record) {
	t.Helper()
	s := startService(t, t.Context(), buildService(t), dir, 0)
	const draft = countAPI + "intake-draft"
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 200)
	put := editing(s.request("GET", draft, nil, true, 200))
	put["sample_rows"] = []record{{"row_id": "row", "cells": record{"sample": "A", "fragments": "8"}}}
	return s, s.request("PUT", draft, put, true, 200)
}

func TestPackCatalogReload(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s, saved := startCatalogService(t, dir)
	defer s.stop()
	const draft = countAPI + "intake-draft"
	const schema = "workflows/extra-count/schema"

	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	reload := func(packs ...localPack) {
		t.Helper()
		d.ReadOnlyPacks = packs
		requireOK(t, os.Rename(s.write(d), s.cfg))
		s.hup()
		for end := time.Now().Add(5 * time.Second); ; {
			list := s.request("GET", "workflows/", nil, true, 200)["workflows"].([]any)
			if len(list) == 0 || list[0].(record)["workflow_id"] != "sample-count" {
				t.Fatal("lost the active workflow during reload")
			}
			if len(list) == 1+len(packs) {
				break
			}
			if time.Now().After(end) {
				t.Fatalf("after SIGHUP got %d workflows, want %d", len(list), 1+len(packs))
			}
			time.Sleep(10 * time.Millisecond)
		}
		if !reflect.DeepEqual(saved, s.request("GET", draft, nil, true, 200)) {
			t.Fatal("catalog reload changed the active draft")
		}
	}

	s.request("GET", schema, nil, true, 404)
	reload(extraPack(t))
	s.request("GET", schema, nil, true, 200)
	s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 422)
	reload()
	// A stale selector must not fall back to writing the default draft.
	put := editing(saved)
	put["sample_rows"] = []record{}
	s.request("PUT", draft+"?workflow_id=extra-count", put, true, 422)
	if !reflect.DeepEqual(saved, s.request("GET", draft, nil, true, 200)) {
		t.Fatal("removed Pack redirected a draft write")
	}
	s.request("GET", schema, nil, true, 404)
	s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 200)
}

func TestPackCatalogService(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	s, saved := startCatalogService(t, dir)
	defer s.stop()
	const draft = countAPI + "intake-draft"
	const extra = "workflows/extra-count/"
	s.stop()

	var d deployment
	requireOK(t, loadConfig(s.cfg, &d))
	write := func() { writeFixture(t, filepath.Dir(s.cfg), filepath.Base(s.cfg), d) }
	other := extraPack(t)
	d.ReadOnlyPacks = []localPack{{other.PackDir, d.PackLockSHA256}}
	write()
	if s.start() == nil {
		t.Fatal("service accepted wrong lock")
	}
	d.ReadOnlyPacks = []localPack{other}
	write()
	s.restart()
	if list := s.cli("", "pack", "list")["workflows"].([]any); len(list) != 2 || list[1].(record)["workflow_id"] != "extra-count" {
		t.Fatal(list)
	}
	if !reflect.DeepEqual(s.cli("", "pack", "schema", "extra-count"), s.request("GET", extra+"schema", nil, true, 200)) {
		t.Fatal("CLI and browser schemas differ")
	}
	put := editing(saved)
	put["sample_rows"] = []record{}
	s.request("PUT", extra+"intake-draft", put, true, 404)
	s.request("PUT", draft+"?workflow_id=extra-count", put, true, 422)
	s.request("PUT", draft+"?pack_id=extra-count%", put, true, 422)
	scan := record{"root_id": "intake", "draft_id": saved["draft_id"], "contract_sha256": saved["contract_sha256"], "base_revision": saved["revision"]}
	s.request("GET", "intake-scans?workflow_id=extra-count", nil, false, 422)
	s.request("POST", "intake-scans", record{"root_id": "intake", "view": "groups", "workflow_id": "extra-count"}, true, 404)
	s.request("POST", "intake-scans?workflow_id=extra-count", scan, true, 422)
	s.request("POST", "intake-scans?workflow_id=extra-count;pack_id=extra-count", scan, true, 422)
	s.request("POST", "intake-scans", record{"root_id": "intake"}, true, 422)
	s.request("POST", "intake-scans", scan, true, 200)
	scan["draft_id"] = "other"
	s.request("POST", "intake-scans", scan, true, 409)
	validate := editing(saved)
	validate["samples"] = []record{{"sample": "A", "fragments": 8}}
	for _, mode := range []string{"shadow", "issue_snapshot"} {
		validate["mode"] = mode
		s.request("POST", extra+"validate", validate, false, 404)
	}
	snap := s.request("POST", countAPI+"validate", validate, false, 200)
	create := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "catalog"}
	s.request("POST", extra+"runs", create, false, 409)
	db := controlSQL{serviceDB(t, s.volumes[safefs.Database]), t}
	defer func() { _ = db.Close() }()
	if !reflect.DeepEqual(saved, s.request("GET", draft, nil, true, 200)) || db.count("SELECT count(*) FROM input_snapshots") != 2 || db.count("SELECT count(*) FROM runs") != 0 {
		t.Fatal("read-only requests changed a draft, issued a snapshot or created a Run")
	}

	// Move the old default to the catalog. The new default deliberately has
	// the same form digest, so the digest alone cannot protect the old Run.
	run := s.request("POST", countAPI+"runs", create, false, 200)["run"].(record)
	second := s.request("POST", countAPI+"validate", validate, false, 200)
	pending := s.request("POST", countAPI+"runs", record{"snapshot_id": second["snapshot_id"], "snapshot_sha256": second["snapshot_sha256"], "create_key": "pending"}, false, 200)["run"].(record)
	path := "runs/" + run["run_id"].(string)
	preflight := record{"expected_run_revision": run["revision"]}
	s.request("POST", path+"/preflight?workflow_id=extra-count", preflight, false, 422)
	run = s.request("POST", path+"/preflight", preflight, false, 200)["run"].(record)
	s.stop()
	old := t.TempDir()
	requireOK(t, os.CopyFS(old, os.DirFS(dir)))
	d.ReadOnlyPacks = []localPack{{old, d.PackLockSHA256}}
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "id: sample-count", "id: new-count", 1))
	wf := lockInputPack(t, dir)
	if pack.Digest(wf.Projection()) != saved["contract_sha256"] {
		t.Fatal("fixture forms differ")
	}
	d.PackLockSHA256 = pack.Digest(wf.Lock())
	write()
	s.restart()
	if s.request("GET", "workflows/sample-count", nil, false, 200)["workflow"].(record)["draft"] != nil {
		t.Fatal("historical draft exposed through the catalog")
	}
	// Reading a receipt grants neither a new Run nor execution.
	if got := s.request("POST", countAPI+"runs", create, false, 200)["run"]; !reflect.DeepEqual(run, got) {
		t.Fatal("catalog change lost creation receipt")
	}
	create["create_key"] = "unseen"
	s.request("POST", countAPI+"runs", create, false, 409)
	start := record{"schema_version": "run-start-v1", "operation_key": "start", "expected_run_revision": run["revision"], "mode": "initial", "parent_attempt_id": nil, "cache_envelope_sha256": nil}
	for op, body := range map[string]record{"preflight": {"expected_run_revision": run["revision"]}, "start": start} {
		if got := s.request("POST", path+"/"+op, body, false, 409); got["code"] != "SNAPSHOT_STALE" {
			t.Fatal(got)
		}
	}
	if !reflect.DeepEqual(run, s.request("GET", path, nil, false, 200)["run"]) || db.count("SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("read-only workflow reached default executor")
	}

	// Clearing the catalog must not let the new default plan another Pack's Run.
	s.stop()
	d.ReadOnlyPacks = nil
	write()
	s.restart()
	pendingPath := "runs/" + pending["run_id"].(string)
	s.request("POST", pendingPath+"/preflight", record{"expected_run_revision": pending["revision"]}, false, 409)
	if !reflect.DeepEqual(pending, s.request("GET", pendingPath, nil, false, 200)["run"]) {
		t.Fatal("preflight changed the original Run")
	}
}
