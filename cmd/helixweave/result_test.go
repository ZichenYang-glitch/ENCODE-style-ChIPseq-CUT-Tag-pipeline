package main

import (
	"context"
	"encoding/json"
	"fmt"
	"net/http/httptest"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

func TestGenerationTransport(t *testing.T) {
	f := setupControl(t)
	ctx := t.Context()
	intent := f.execute(t)
	pub := f.freeze(t, intent)
	disk := f.disk
	disk.Results = failPointer{disk.Results}
	if e := f.svc.Publish(ctx, disk, pub); e == nil {
		t.Fatal("expected pending publication")
	}
	dir, e := filepath.Abs("../../packs/sample-count")
	requireOK(t, e)
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	ast, e := pack.Compile(root)
	requireOK(t, e)
	token, e := auth.NewToken("u", auth.Read|auth.Execute, time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(ctx, token.Record))
	c := httpapi.Config{Origin: "http://localhost", Store: f.db, Runs: f.svc, Workflow: ast}
	c.Bundle = func(id string) (*bundle.Store, error) { return bundle.New(f.driver.DB, f.roots[safefs.Bundle], id) }
	c.Tracks = func(id string) (*track.Server, error) { return track.New(f.driver.DB, f.roots[safefs.Bundle], id) }
	c.Manifest = func(id, g string) (m bundle.Manifest, sha string, err error) {
		data, e := pack.Read(f.roots[safefs.Bundle], "runs/"+id+"/generations/"+g+"/manifest.json", 1<<20)
		if e != nil {
			return m, "", e
		}
		e = json.Unmarshal(data, &m)
		return m, pack.Digest(data), e
	}
	c.Cleanup = func(ctx context.Context, p *lifecycle.Principal, op lifecycle.Cleanup) error {
		b, e := c.Bundle(op.Run)
		if e != nil {
			return e
		}
		purge, del := cleanupFiles(f.driver, b)
		return lifecycle.Collect(ctx, f.db, b, purge, del, []string{"counts"}, p, op)
	}
	h, e := httpapi.New(c)
	requireOK(t, e)
	request := func(method, path, body, rangeHeader string) *httptest.ResponseRecorder {
		r := httptest.NewRequest(method, c.Origin+"/api/v1/runs/"+f.runID+path, strings.NewReader(body))
		r.Header.Set("Content-Type", "application/json")
		r.Header.Set("Authorization", "Bearer "+token.Value)
		if rangeHeader != "" {
			r.Header.Set("Range", rangeHeader)
		}
		w := httptest.NewRecorder()
		h.ServeHTTP(w, r)
		return w
	}
	w := request("POST", "/cancel", `{"expected_run_revision":1}`, "")
	if w.Code != 409 || !strings.Contains(w.Body.String(), "PUBLISH_IN_PROGRESS") {
		t.Fatal(w.Code, w.Body.String())
	}
	requireOK(t, f.svc.Publish(ctx, f.disk, pub))
	w = request("GET", "/generations/g1/handoff", "", "")
	var handoff struct {
		Text     string `json:"bundle_json"`
		SHA      string `json:"bundle_json_sha256"`
		Manifest string `json:"manifest_sha256"`
	}
	requireOK(t, json.Unmarshal(w.Body.Bytes(), &handoff))
	if w.Code != 200 || handoff.SHA != pack.Digest([]byte(handoff.Text)) || handoff.Manifest != pub.Digest {
		t.Fatal(w.Code, handoff)
	}
	w = request("GET", "/artifacts/counts/download?generation_id=g1", "", "bytes=0-3")
	if w.Code != 206 || w.Body.String() != "frag" {
		t.Fatal(w.Code, w.Body.String())
	}
	rev := f.state(t).Revision
	for _, bad := range []string{
		fmt.Sprintf(`{"mode":"generation","generation_id":"g1","manifest_sha256":"%s","operation_key":"bad","expected_revision":%d,"artifact_roles":["counts"]}`, pub.Digest, rev),
		fmt.Sprintf(`{"mode":"artifacts","generation_id":"g1","manifest_sha256":"%s","operation_key":"bad","expected_revision":%d,"artifact_roles":[]}`, pub.Digest, rev),
	} {
		if w = request("DELETE", "/generations", bad, ""); w.Code != 422 {
			t.Fatal(w.Code, w.Body.String())
		}
	}
	work := fmt.Sprintf(`{"mode":"work","operation_key":"clean","expected_revision":%d}`, rev)
	if w = request("DELETE", "", work, ""); w.Code != 202 || !strings.Contains(w.Body.String(), "clean") {
		t.Fatal(w.Code, w.Body.String())
	}
	if w = request("GET", "/artifacts/counts/download?generation_id=g1", "", "bytes=0-3"); w.Code != 206 {
		t.Fatal("work delete damaged generation", w.Code)
	}
	prune := fmt.Sprintf(`{"mode":"artifacts","generation_id":"g1","manifest_sha256":"%s","operation_key":"prune","expected_revision":%d,"artifact_ids":["counts"]}`, pub.Digest, f.state(t).Revision)
	wrongDigest := strings.Replace(prune, pub.Digest, strings.Repeat("0", 64), 1)
	if w = request("DELETE", "/generations", wrongDigest, ""); w.Code != 409 {
		t.Fatal(w.Code, w.Body.String())
	}
	browser, e := auth.NewSession("u", time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(ctx, browser.Record))
	read := httptest.NewRequest("GET", c.Origin+"/api/v1/runs/"+f.runID+"/browser-session", nil)
	read.AddCookie(auth.Validator{}.Cookies(browser)[0])
	seen := httptest.NewRecorder()
	h.ServeHTTP(seen, read)
	if seen.Code != 200 {
		t.Fatal(seen.Code, seen.Body.String())
	}
	if w = request("DELETE", "/generations", prune, ""); w.Code != 409 {
		t.Fatal("viewer session released between requests", w.Code, w.Body.String())
	}
	sid := browser.Record.SessionID
	requireOK(t, f.db.ReleasePin(ctx, pack.Digest([]byte(sid+"/"+f.runID+"/g1")), sid))
	for range 2 {
		if w = request("DELETE", "/generations", prune, ""); w.Code != 202 {
			t.Fatal(w.Code, w.Body.String())
		}
	}
	w = request("GET", "/artifacts/counts/download?generation_id=g1", "", "bytes=0-3")
	if w.Code != 410 || !strings.Contains(w.Body.String(), "ARTIFACT_PRUNED") {
		t.Fatal(w.Code, w.Body.String())
	}
	del := fmt.Sprintf(`{"mode":"generation","generation_id":"g1","manifest_sha256":"%s","operation_key":"delete-generation","expected_revision":%d}`, pub.Digest, f.state(t).Revision)
	if w = request("DELETE", "/generations", del, ""); w.Code != 202 {
		t.Fatal(w.Code, w.Body.String())
	}
	for _, path := range []string{"/generations/g1/handoff", "/browser-tracks/counts/bytes/g1/data"} {
		w = request("GET", path, "", "")
		if w.Code != 410 {
			t.Fatal(path, w.Code, w.Body.String())
		}
	}
	rev = f.state(t).Revision
	op := lifecycle.Cleanup{Run: f.runID, Mode: "run", Operation: "delete-run", Manual: true, Revision: rev}
	_, _, e = f.db.BeginCleanup(ctx, &f.p, op)
	requireOK(t, e)
	if w = request("GET", "", "", ""); w.Code != 410 || !strings.Contains(w.Body.String(), "RUN_DELETED") {
		t.Fatal("deleting", w.Code, w.Body.String())
	}
	del = fmt.Sprintf(`{"mode":"run","operation_key":"delete-run","expected_revision":%d}`, rev)
	for range 2 {
		if w = request("DELETE", "", del, ""); w.Code != 202 {
			t.Fatal(w.Code, w.Body.String())
		}
	}
	if w = request("GET", "", "", ""); w.Code != 410 || !strings.Contains(w.Body.String(), "RUN_DELETED") {
		t.Fatal("deleted", w.Code, w.Body.String())
	}
	requireOK(t, f.db.PutUser(ctx, "other", "other", "fixture", "user"))
	token, e = auth.NewToken("other", auth.Read|auth.Execute, time.Now(), time.Now().Add(time.Hour))
	requireOK(t, e)
	requireOK(t, f.db.PutSession(ctx, token.Record))
	if w = request("GET", "", "", ""); w.Code != 403 {
		t.Fatal("unrelated principal learned tombstone state", w.Code)
	}
}
