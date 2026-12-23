package main

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

// Start a real competing write transaction after the response has been served.
type busyRelease struct {
	*sqlite.Store
	runID      string
	releaseErr error
}

func (b *busyRelease) ReleasePin(ctx context.Context, id, holder string) error {
	locked, finished := make(chan struct{}), make(chan error, 1)
	go func() {
		finished <- b.Edit(context.Background(), b.runID, nil, func(lifecycle.Tx, lifecycle.State) error {
			close(locked)
			<-ctx.Done()
			return nil
		})
	}()
	select {
	case <-locked:
		b.releaseErr = b.Store.ReleasePin(ctx, id, holder)
		return errors.Join(b.releaseErr, <-finished)
	case err := <-finished:
		return err
	}
}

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
	verified := &bundle.VerifiedFiles{}
	t.Cleanup(verified.Close)
	c.Bundle = func(id string) (*bundle.Store, error) {
		store, err := bundle.New(f.driver.DB, f.roots[safefs.Bundle], id)
		if err == nil {
			store.Verified = verified
		}
		return store, err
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
	request := func(method, path, body, rangeHeader string, ifRange ...string) *httptest.ResponseRecorder {
		r := httptest.NewRequest(method, c.Origin+"/api/v1/runs/"+f.runID+path, strings.NewReader(body))
		r.Header.Set("Content-Type", "application/json")
		r.Header.Set("Authorization", "Bearer "+token.Value)
		if rangeHeader != "" {
			r.Header.Set("Range", rangeHeader)
		}
		if len(ifRange) > 0 {
			r.Header.Set("If-Range", ifRange[0])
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
	t.Run("cancel reason boundary", func(t *testing.T) {
		for _, tc := range []struct{ length, status int }{{500, 200}, {501, 422}} {
			body := fmt.Sprintf(`{"expected_run_revision":%d,"reason":%q}`, f.state(t).Revision, strings.Repeat("a", tc.length))
			if got := request("POST", "/cancel", body, ""); got.Code != tc.status {
				t.Fatalf("%d bytes: %d %s", tc.length, got.Code, got.Body.String())
			}
		}
	})
	t.Run("sealed artifact cursor", func(t *testing.T) {
		for _, cursor := range []string{"bad", "-1"} {
			got := request("GET", "/artifacts?generation_id=g1&cursor="+cursor, "", "")
			if got.Code != 422 {
				t.Fatalf("cursor %s: %d %s", cursor, got.Code, got.Body.String())
			}
		}
		got := request("GET", "/artifacts?generation_id=g1&cursor=1", "", "")
		var page map[string]json.RawMessage
		requireOK(t, json.Unmarshal(got.Body.Bytes(), &page))
		if got.Code != 200 || string(page["artifacts"]) != "[]" || string(page["next_cursor"]) != "null" {
			t.Fatal(got.Code, got.Body.String())
		}
	})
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
	const download = "/artifacts/counts/download?generation_id=g1"
	t.Run("artifact range validator", func(t *testing.T) {
		full := request("GET", download, "", "")
		etag := strconv.Quote(pack.Digest(full.Body.Bytes()))
		if full.Code != 200 || full.Header().Get("ETag") != etag {
			t.Fatalf("full response %d, ETag %q, want %q", full.Code, full.Header().Get("ETag"), etag)
		}
		for _, validator := range []string{"", etag} {
			got := request("GET", download, "", "bytes=0-3", validator)
			if got.Code != 206 || got.Body.String() != "frag" || got.Header().Get("ETag") != etag || got.Header().Get("Content-Range") != fmt.Sprintf("bytes 0-3/%d", full.Body.Len()) {
				t.Fatalf("range %d %q %v", got.Code, got.Body.String(), got.Header())
			}
		}
		got := request("GET", download, "", "bytes=0-3", `"stale"`)
		if got.Code != 200 || got.Body.String() != full.Body.String() || got.Header().Get("ETag") != etag {
			t.Fatalf("stale validator %d %q", got.Code, got.Body.String())
		}
	})
	t.Run("cached download still checks credentials", func(t *testing.T) {
		other, err := auth.NewToken("u", auth.Read, time.Now(), time.Now().Add(time.Hour))
		requireOK(t, err)
		requireOK(t, f.db.PutSession(ctx, other.Record))
		original := token
		token = other
		defer func() { token = original }()
		if got := request("GET", download, "", "bytes=0-3"); got.Code != 206 || got.Body.String() != "frag" {
			t.Fatal(got.Code, got.Body.String())
		}
		requireOK(t, f.db.Logout(ctx, lifecycle.Principal{User: "u", Session: other.Record.SessionID, Scopes: lifecycle.Read}))
		if got := request("GET", download, "", "bytes=0-3"); got.Code != 401 || got.Header().Get("ETag") != "" {
			t.Fatal(got.Code, got.Body.String())
		}
	})
	t.Run("result access follows run ACL and account status", func(t *testing.T) {
		requireOK(t, f.db.PutUser(ctx, "reader", "reader", "fixture", "member"))
		reader, err := auth.NewToken("reader", auth.Read, time.Now(), time.Now().Add(time.Hour))
		requireOK(t, err)
		requireOK(t, f.db.PutSession(ctx, reader.Record))
		original := token
		token = reader
		defer func() { token = original }()
		check := func(status int) {
			t.Helper()
			for _, path := range []string{"/artifacts?generation_id=g1", "/qc-metrics?generation_id=g1", download} {
				got := request("GET", path, "", "")
				if got.Code != status || status != 200 && (got.Header().Get("ETag") != "" || got.Header().Get("Content-Disposition") != "") {
					t.Fatalf("%s: got %d, want %d", path, got.Code, status)
				}
			}
		}
		check(403)
		sql := fixtureSQL(t, f)
		sql.exec("UPDATE runs SET acl_json=? WHERE run_id=?", fmt.Sprintf(`{"reader":%d}`, auth.Read), f.runID)
		defer sql.exec("UPDATE runs SET acl_json='{}' WHERE run_id=?", f.runID)
		check(200)
		sql.exec("UPDATE users SET disabled_at='2026-01-01T00:00:00.000000Z' WHERE user_id='reader'")
		check(401)
	})
	t.Run("changed bytes never carry the sealed ETag", func(t *testing.T) {
		data, err := f.roots[safefs.Bundle].Read("runs/" + f.runID + "/generations/g1/results/counts.tsv")
		requireOK(t, err)
		defer func() { _ = data.Close() }()
		write := func(pair string) {
			t.Helper()
			w, err := os.OpenFile(fmt.Sprintf("/proc/self/fd/%d", data.Fd()), os.O_WRONLY, 0)
			requireOK(t, err)
			_, err = w.WriteAt([]byte(pair), 10)
			requireOK(t, errors.Join(err, w.Close()))
		}
		tag := strconv.Quote(pack.Digest([]byte("fragments\n11\n")))
		get := func() *httptest.ResponseRecorder { return request("GET", download, "", "bytes=10-11", tag) }
		write("11")
		if got := get(); got.Code != 206 || got.Body.String() != "11" || got.Header().Get("ETag") != tag {
			t.Fatal(got.Code, got.Header(), got.Body.String())
		}
		defer write("11")
		write("34")
		for range 2 {
			got := get()
			if got.Code != 500 || got.Header().Get("ETag") != "" || got.Header().Get("Content-Range") != "" || got.Body.String() == "34" {
				t.Fatal(got.Code, got.Header(), got.Body.String())
			}
		}
	})
	t.Run("head mismatch leaves no cleanup intent", func(t *testing.T) {
		root := f.roots[safefs.Bundle]
		current := "runs/" + f.runID + "/CURRENT"
		requireOK(t, root.Rename(current, current+".saved"))
		defer func() { requireOK(t, root.Rename(current+".saved", current)) }()
		revision := f.state(t).Revision
		sql := fixtureSQL(t, f)
		for _, head := range []string{"missing", "different"} {
			if head == "different" {
				requireOK(t, root.Write(current, strings.NewReader("g2\n"), false))
				defer func() { requireOK(t, root.Remove(current, false)) }()
			}
			for _, selector := range []string{`"mode":"generation"`, `"mode":"artifacts","artifact_ids":["counts"]`} {
				body := fmt.Sprintf(`{%s,"operation_key":"head-check","generation_id":"g1","manifest_sha256":"%s","expected_revision":%d}`, selector, pub.Digest, revision)
				got := request("DELETE", "/generations", body, "")
				if got.Code != 409 || !strings.Contains(got.Body.String(), "REVISION_CONFLICT") {
					t.Fatalf("%s CURRENT, %s: %d %s", head, selector, got.Code, got.Body.String())
				}
				if f.state(t).Revision != revision || sql.count("SELECT count(*) FROM run_generations WHERE run_id=? AND generation='g1' AND state='retained'", f.runID) != 1 || sql.count("SELECT count(*) FROM security_audit_events WHERE run_id=? AND kind='lifecycle_intent'", f.runID) != 0 {
					t.Fatalf("%s CURRENT, %s changed lifecycle state", head, selector)
				}
			}
		}
	})
	t.Run("retry closed reader after write timeout", func(t *testing.T) {
		live := lifecycle.Pin{Run: f.runID, Generation: "g1", ID: "other-live-reader", Holder: f.db.ReaderHolder(), Kind: "reader"}
		requireOK(t, f.db.PinGeneration(ctx, f.p, live))
		defer func() { requireOK(t, f.db.ReleasePin(ctx, live.ID, live.Holder)) }()
		blocked := &busyRelease{Store: f.db, runID: f.runID}
		config := c
		config.Store = blocked
		handler, err := httpapi.New(config)
		requireOK(t, err)
		r := httptest.NewRequest("GET", c.Origin+"/api/v1/runs/"+f.runID+download, nil)
		r.Header.Set("Authorization", "Bearer "+token.Value)
		r.Header.Set("Range", "bytes=0-3")
		got := httptest.NewRecorder()
		handler.ServeHTTP(got, r)
		if got.Code != 206 || got.Body.String() != "frag" || !errors.Is(blocked.releaseErr, context.DeadlineExceeded) {
			t.Fatalf("range %d %q, release %v", got.Code, got.Body.String(), blocked.releaseErr)
		}
		sql := fixtureSQL(t, f)
		closedCtx, cancel := context.WithCancel(ctx)
		cancel()
		if _, err = f.db.Due(closedCtx); err == nil || sql.count("SELECT count(*) FROM generation_pins WHERE kind='reader'") != 2 {
			t.Fatalf("failed sweep: %v", err)
		}
		for range 2 {
			_, err = f.db.Due(ctx)
			requireOK(t, err)
			if sql.count("SELECT count(*) FROM generation_pins WHERE kind='reader'") != 1 || sql.count("SELECT count(*) FROM generation_pins WHERE pin_id=?", live.ID) != 1 {
				t.Fatal("sweep must retain exactly the live reader")
			}
		}
	})
	t.Run("slow range holds generation", func(t *testing.T) {
		r := httptest.NewRequest("GET", c.Origin+"/api/v1/runs/"+f.runID+"/artifacts/counts/download?generation_id=g1", nil)
		r.Header.Set("Authorization", "Bearer "+token.Value)
		r.Header.Set("Range", "bytes=0-3")
		slow := &pausedWrite{ResponseRecorder: httptest.NewRecorder(), writing: make(chan struct{}), resume: make(chan struct{})}
		finished := make(chan struct{})
		go func() { defer close(finished); h.ServeHTTP(slow, r) }()
		release := sync.OnceFunc(func() { close(slow.resume); <-finished })
		defer release()
		select {
		case <-slow.writing:
		case <-finished:
			t.Fatalf("no stream: %d", slow.Code)
		case <-time.After(5 * time.Second):
			t.Fatal("stream timeout")
		}
		sql := fixtureSQL(t, f)
		sql.exec("UPDATE generation_pins SET expires_at='2000-01-01T00:00:00.000000Z' WHERE kind='session'")
		_, e := f.db.Due(ctx)
		requireOK(t, e)
		if n := sql.count("SELECT count(*) FROM generation_pins WHERE kind='reader' AND holder_ref=? AND expires_at IS NULL", f.db.ReaderHolder()); n != 1 {
			t.Fatalf("in-flight readers %d", n)
		}
		revision := f.state(t).Revision
		for _, selector := range []string{`"mode":"generation"`, `"mode":"artifacts","artifact_ids":["counts"]`} {
			body := fmt.Sprintf(`{%s,"operation_key":"busy","expected_revision":%d,"generation_id":"g1","manifest_sha256":"%s"}`, selector, revision, pub.Digest)
			if got := request("DELETE", "/generations", body, ""); got.Code != 409 {
				t.Fatal(got.Code, got.Body.String())
			}
		}
		if n := sql.count("SELECT count(*) FROM security_audit_events WHERE operation_id='busy'"); n != 0 {
			t.Fatal("cleanup claimed", n)
		}
		release()
		if slow.Code != 206 || slow.Body.String() != "frag" || sql.count("SELECT count(*) FROM generation_pins WHERE kind='reader'") != 0 {
			t.Fatal(slow.Code, slow.Body.String())
		}
	})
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
	_, _, e = f.db.BeginCleanup(ctx, &f.p, op, func(projected string) error {
		if projected != pub.ID {
			return bundle.ErrHeadMismatch
		}
		return nil
	})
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
