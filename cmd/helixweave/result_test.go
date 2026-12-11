package main

import (
	"encoding/json"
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
	b, e := c.Bundle(f.runID)
	requireOK(t, e)
	op := lifecycle.Cleanup{Run: f.runID, Operation: "test-prune", Mode: "artifacts", Manual: true, Generation: "g1", Role: "counts", Digest: pub.Digest, Revision: f.state(t).Revision}
	requireOK(t, lifecycle.Collect(ctx, f.db, b, nil, nil, []string{"counts"}, &f.p, op))
	w = request("GET", "/artifacts/counts/download?generation_id=g1", "", "bytes=0-3")
	if w.Code != 410 {
		t.Fatal(w.Code, w.Body.String())
	}
	op.Mode, op.Operation, op.Role, op.Revision = "generation", "test-delete", "", f.state(t).Revision
	requireOK(t, lifecycle.Collect(ctx, f.db, b, nil, nil, nil, &f.p, op))
	for _, path := range []string{"/generations/g1/handoff", "/browser-tracks/counts/bytes/g1/data"} {
		w = request("GET", path, "", "")
		if w.Code != 410 {
			t.Fatal(path, w.Code, w.Body.String())
		}
	}
}
