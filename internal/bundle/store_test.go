package bundle

import (
	"encoding/json"
	"errors"
	"io"
	"io/fs"
	"os"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type fixture struct {
	*Store
	state    State
	work     *safefs.Root
	physical string
}

func newFixture(t *testing.T) *fixture {
	t.Helper()
	roots := map[safefs.Role]*safefs.Root{}
	physical := ""
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle} {
		dir := t.TempDir()
		r, err := safefs.Open(role, dir, safefs.Options{TemporaryCI: true})
		if err != nil {
			t.Fatal(err)
		}
		roots[role] = r
		t.Cleanup(func() { _ = r.Close() })
		if role == safefs.Bundle {
			physical = dir
		}
	}
	s, err := New(roots[safefs.Database], roots[safefs.Bundle], "run1")
	if err != nil {
		t.Fatal(err)
	}
	expired := Retention{Ephemeral, time.Now().Add(-time.Hour)}
	return &fixture{s, State{Run: expired, Generations: map[string]Retention{"g1": expired, "g2": expired}, Idle: true, Drained: true, Terminal: true, CacheDue: true}, roots[safefs.Work], physical}
}
func (f *fixture) load(check CheckHead) (State, error) { return f.state, check(f.state.Current) }
func sources(t *testing.T, g string) map[string]Source {
	t.Helper()
	m := map[string]Source{}
	add := func(name, data string) File {
		file, err := digest(strings.NewReader(data))
		if err != nil {
			t.Fatal(err)
		}
		m[name] = Source{strings.NewReader(data), file}
		return file
	}
	bam := add("data/a.bam", "heavy "+g)
	catalog := map[string]any{"artifacts": []map[string]any{{"id": "alignment", "role": "bam", "path": "data/a.bam", "size_bytes": bam.Size, "sha256": bam.SHA256}}}
	sibling := add("data/b.bam", "sibling "+g)
	catalog["artifacts"] = append(catalog["artifacts"].([]map[string]any), map[string]any{"id": "sibling", "role": "bam", "path": "data/b.bam", "size_bytes": sibling.Size, "sha256": sibling.SHA256})
	cat, err := json.Marshal(catalog)
	if err != nil {
		t.Fatal(err)
	}
	docs := map[string]File{"artifacts.json": add("artifacts.json", string(cat))}
	for _, d := range required[1:] {
		docs[d] = add(d, "{}")
	}
	docs["result-contract.json"] = add("result-contract.json", `{"schema_version":"1.0","roles":{},"formats":{},"metrics":{}}`)
	add("lock.json", "{}")
	h, err := json.Marshal(header{Kind: "BundleHandoff", Version: "1.0", Run: "run1", Attempt: "a1", Generation: g, Documents: docs})
	if err != nil {
		t.Fatal(err)
	}
	add("bundle.json", string(h))
	return m
}
func (f *fixture) publish(t *testing.T, g string) {
	t.Helper()
	if err := f.Publish(f.state.Current, g, sources(t, g)); err != nil {
		t.Fatal(err)
	}
	f.state.Current = g
}
func TestPublishAndVerify(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	if err := f.Publish("", "g1", sources(t, "g1")); err != nil {
		t.Fatal(err)
	}
	if err := f.Publish("wrong", "g2", sources(t, "g2")); err == nil {
		t.Fatal("stale publish")
	}
	bad := sources(t, "g2")
	a := bad["data/a.bam"]
	a.Content = strings.NewReader("bad")
	bad["data/a.bam"] = a
	if err := f.Publish("g1", "g2", bad); err == nil {
		t.Fatal("digest not checked")
	}
	if g, _ := f.current(); g != "g1" {
		t.Fatal(g)
	}
	dir := f.physical + "/runs/run1/generations/g1"
	r, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = r.Close() }()
	if v := Verify(r); !v.OK {
		t.Fatal(v)
	}
	if err = os.Symlink("/dev/null", dir+"/unexpected"); err != nil {
		t.Fatal(err)
	}
	if Verify(r).OK {
		t.Fatal("unlisted link accepted")
	}
	if err = os.Remove(dir + "/unexpected"); err != nil {
		t.Fatal(err)
	}
	if err = os.Remove(dir + "/data/a.bam"); err != nil {
		t.Fatal(err)
	}
	if Verify(r).OK {
		t.Fatal("missing file accepted")
	}
	for _, invalid := range []string{`{"path":"/secret"}`, `{"path":"valid","path":"bad"}`, `{"meta":{"key":["C:\\secret"]}}`} {
		if checkJSON([]byte(invalid)) == nil {
			t.Fatal(invalid)
		}
	}
}
func TestPublishedGenerationCAS(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	second, err := New(f.db, f.volume, f.run)
	if err != nil {
		t.Fatal(err)
	}
	src2, src3 := sources(t, "g2"), sources(t, "g3")
	var a, b error
	var wg sync.WaitGroup
	wg.Add(2)
	go func() { defer wg.Done(); a = f.Publish("g1", "g2", src2) }()
	go func() { defer wg.Done(); b = second.Publish("g1", "g3", src3) }()
	wg.Wait()
	if (a == nil) == (b == nil) {
		t.Fatal(a, b)
	}
}
func TestRetentionAndPins(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	if err := f.DeleteGeneration("g1", false, f.load); err == nil {
		t.Fatal("automatic current deletion")
	}
	if err := f.DeleteRun(f.work, false, f.load); err == nil {
		t.Fatal("automatic run deletion")
	}
	session, err := f.Session("g1", time.Now().Add(time.Hour))
	if err != nil {
		t.Fatal(err)
	}
	f.publish(t, "g2")
	if err = f.DeleteGeneration("g1", false, f.load); err == nil {
		t.Fatal("lost session pin")
	}
	reader, err := f.SessionReader("g1", session.ID)
	if err != nil {
		t.Fatal(err)
	}
	if err = session.Close(); err != nil {
		t.Fatal(err)
	}
	if _, err = f.SessionReader("g1", session.ID); err == nil {
		t.Fatal("released session renewed")
	}
	if err = f.DeleteRun(f.work, true, f.load); err == nil {
		t.Fatal("deleted pinned reader")
	}
	if err = f.DeleteGeneration("g1", false, f.load); err == nil {
		t.Fatal("reader lost")
	}
	src, err := reader.Open("data/a.bam")
	if err != nil {
		t.Fatal(err)
	}
	_ = reader.Close()
	if err = f.DeleteGeneration("g1", false, f.load); err == nil {
		t.Fatal("open response lost its independent pin")
	}
	data, err := io.ReadAll(src)
	_ = src.Close()
	if err != nil || string(data) != "heavy g1" {
		t.Fatal(err, string(data))
	}
	for _, policy := range []Retention{{Standard, time.Time{}}, {Pinned, time.Time{}}, {Ephemeral, time.Now().Add(time.Hour)}} {
		f.state.Generations["g1"] = policy
		if err = f.DeleteGeneration("g1", false, f.load); err == nil {
			t.Fatal(policy)
		}
	}
	f.state.Generations["g1"] = f.state.Run
	if err = f.DeleteGeneration("g1", false, f.load); err != nil {
		t.Fatal(err)
	}
	_, err = f.Pin("g1")
	var gone *ErrArtifactGone
	if !errors.As(err, &gone) || gone.Code != "GENERATION_DELETED" {
		t.Fatal(err)
	}
	if err = f.DeleteGeneration("g2", true, f.load); err != nil {
		t.Fatal(err)
	}
	if g, e := f.current(); g != "" || e != nil {
		t.Fatal(g, e)
	}
}
func TestRolePruneAndWorkPurge(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	const dir = "runs/run1/generations/g1/"
	before, err := read(f.volume, dir+"manifest.json", 1<<20)
	if err != nil {
		t.Fatal(err)
	}
	prune := func() error { return f.PruneRole("g1", "bam", []string{"bam"}, true, f.load) }
	f.state.Run = Retention{Policy: Pinned}
	if err = prune(); err == nil {
		t.Fatal("pruned pinned run")
	}
	if err = f.work.EnsureDir("runs/run1/cache"); err != nil {
		t.Fatal(err)
	}
	if err = f.work.EnsureDir("runs/run1/attempts"); err != nil {
		t.Fatal(err)
	}
	f.state.Terminal = false
	if err = f.PurgeWork(f.work, "gc1", f.load); err == nil {
		t.Fatal("purged active cache")
	}
	f.state.Terminal = true
	if err = f.PurgeWork(f.work, "gc1", f.load); err != nil {
		t.Fatal(err)
	}
	if _, err = f.work.Directory("runs/run1/cache"); !errors.Is(err, fs.ErrNotExist) {
		t.Fatal(err)
	}
	if err = f.work.EnsureDir("runs/run1/cache"); err != nil {
		t.Fatal(err)
	}
	if err = f.PurgeWork(f.work, "gc1", f.load); err != nil {
		t.Fatal(err)
	}
	newCache, err := f.work.Directory("runs/run1/cache")
	if err != nil {
		t.Fatal("replayed purge deleted new cache", err)
	}
	_ = newCache.Close()
	keep, err := f.work.Directory("runs/run1/attempts")
	if err != nil {
		t.Fatal(err)
	}
	_ = keep.Close()
	f.state.Run = Retention{Policy: Standard}
	for range 2 {
		if err = prune(); err != nil {
			t.Fatal(err)
		}
	}
	after, err := read(f.volume, dir+"manifest.json", 1<<20)
	if err != nil || string(after) != string(before) {
		t.Fatal("manifest changed", err)
	}
	p, err := f.Pin("g1")
	if err != nil {
		t.Fatal(err)
	}
	_, err = p.Open("data/a.bam")
	var gone *ErrArtifactGone
	if !errors.As(err, &gone) || gone.Code != "ARTIFACT_PRUNED" {
		t.Fatal(err)
	}
	_ = p.Close()
	if v := verify(f.volume, strings.TrimSuffix(dir, "/"), f.run, "g1"); v.OK {
		t.Fatal("pruned generation passed verify")
	}
	if err = f.DeleteRun(f.work, true, f.load); err != nil {
		t.Fatal(err)
	}
	if _, err = f.Pin("g1"); !errors.As(err, &gone) || gone.Code != "RUN_DELETED" {
		t.Fatal(err)
	}
}

func TestDeleteRecovery(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	if err := f.DeleteGeneration("g1", true, f.load); err != nil {
		t.Fatal(err)
	}
	if err := f.DeleteGeneration("g1", true, f.load); err != nil {
		t.Fatal("replay after unlinking CURRENT", err)
	}
	if err := f.Publish("", "g1", sources(t, "g1")); err == nil {
		t.Fatal("reused retired generation")
	}
}
func TestPublishRecovery(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	f.publish(t, "g2")
	if err := f.Publish("g2", "g1", sources(t, "g1")); err == nil {
		t.Fatal("republished history")
	}
	// Simulate the complete target just before atomic CURRENT replacement.
	if err := f.db.Write(f.control+"/published-head", strings.NewReader("g1\n"), true); err != nil {
		t.Fatal(err)
	}
	if err := f.volume.Write(f.base+"/CURRENT", strings.NewReader("g1\n"), true); err != nil {
		t.Fatal(err)
	}
	if err := f.volume.Rename(f.base+"/.staging", f.base+"/held"); err != nil {
		t.Fatal(err)
	}
	if err := f.Publish("g1", "g2", sources(t, "g2")); err == nil {
		t.Fatal("advanced despite unavailable rename source parent")
	}
	if g, err := f.current(); err != nil || g != "g1" {
		t.Fatal(g, err)
	}
	if err := f.volume.Rename(f.base+"/held", f.base+"/.staging"); err != nil {
		t.Fatal(err)
	}
	if err := f.Publish("g1", "g2", sources(t, "g2")); err != nil {
		t.Fatal(err)
	}
	if g, err := f.current(); err != nil || g != "g2" {
		t.Fatal(g, err)
	}
}

func TestWithdrawnHeadNeverBecomesFirstPublication(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	f.publish(t, "g2")
	if err := f.DeleteGeneration("g2", true, f.load); err != nil {
		t.Fatal(err)
	}
	for _, g := range []string{"g1", "fresh"} {
		err := f.Publish("", g, sources(t, g))
		var gone *ErrArtifactGone
		if !errors.As(err, &gone) || gone.Generation != "g2" || gone.Code != "GENERATION_DELETED" {
			t.Fatalf("publish %s: %v", g, err)
		}
		if current, err := f.current(); err != nil || current != "" {
			t.Fatalf("withdrawn head changed to %q: %v", current, err)
		}
	}
	// Pre-receipt control directories still contain the original intents and tombstone.
	if err := f.db.Remove(f.control+"/published-head", false); err != nil {
		t.Fatal(err)
	}
	if err := f.Publish("", "g1", sources(t, "g1")); err == nil {
		t.Fatal("replayed prior-format initial intent")
	}
	if current, err := f.current(); err != nil || current != "" {
		t.Fatal(current, err)
	}
	pin, err := f.Pin("g1")
	if err != nil {
		t.Fatal(err)
	}
	_ = pin.Close()
}

func TestRetireRecoveryRequiresQuarantineParent(t *testing.T) {
	f := newFixture(t)
	const key = "work-gc1"
	source := f.base + "/cache"
	if err := f.work.EnsureDir(source); err != nil {
		t.Fatal(err)
	}
	id, err := identity(f.work, source, true)
	if err != nil {
		t.Fatal(err)
	}
	for _, phase := range []string{".target", ".isolated"} {
		if err = f.record(key+phase, id); err != nil {
			t.Fatal(err)
		}
	}
	if err = f.work.Remove(source, true); err != nil {
		t.Fatal(err)
	}
	if err = f.work.Remove(f.base, true); err != nil {
		t.Fatal(err)
	}
	if err = f.retire(f.work, source, key, true, false); err == nil {
		t.Fatal("completed retirement without quarantine parent")
	}
	if done, err := f.recorded(key + ".done"); done || err != nil {
		t.Fatal(done, err)
	}
	if err = f.work.Mkdir(f.base); err != nil {
		t.Fatal(err)
	}
	if err = f.retire(f.work, source, key, true, false); err != nil {
		t.Fatal(err)
	}
	if done, err := f.recorded(key + ".done"); !done || err != nil {
		t.Fatal(done, err)
	}
}

func TestPruneChecksOriginalManifestBytes(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	dir := f.base + "/generations/g1/"
	b, err := read(f.volume, dir+"manifest.json", 1<<20)
	if err != nil {
		t.Fatal(err)
	}
	// An equivalent JSON document with different bytes still breaks the seal.
	if err = f.volume.Write(dir+"manifest.json", strings.NewReader(string(b)+"\n"), true); err != nil {
		t.Fatal(err)
	}
	if err = f.PruneRole("g1", "bam", []string{"bam"}, true, f.load); err == nil {
		t.Fatal("pruned a generation with a broken manifest seal")
	}
	if marked, err := f.recorded(pruneKey("g1", "data/a.bam")); marked || err != nil {
		t.Fatal(marked, err)
	}
	data, err := read(f.volume, dir+"data/a.bam", 100)
	if err != nil || string(data) != "heavy g1" {
		t.Fatal(string(data), err)
	}
}

func TestPruneExactIDs(t *testing.T) {
	f := newFixture(t)
	f.publish(t, "g1")
	claims := 0
	load := func(check CheckHead) (State, error) { claims++; return f.load(check) }
	for _, bad := range []struct{ ids, heavy []string }{{[]string{"alignment", "unknown"}, []string{"bam"}}, {[]string{"alignment"}, []string{"other"}}} {
		if err := f.PruneArtifacts("g1", "", nil, bad.ids, bad.heavy, true, load); err == nil || claims != 0 {
			t.Fatal("invalid selection reached claim", err, claims)
		}
	}
	for range 2 {
		if err := f.PruneArtifacts("g1", "", nil, []string{"alignment"}, []string{"bam"}, true, load); err != nil {
			t.Fatal(err)
		}
	}
	p, err := f.Pin("g1")
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = p.Close() }()
	var gone *ErrArtifactGone
	if _, err = p.Open("data/a.bam"); !errors.As(err, &gone) || gone.Code != "ARTIFACT_PRUNED" {
		t.Fatal(err)
	}
	r, err := p.Open("data/b.bam")
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = r.Close() }()
	data, err := io.ReadAll(r)
	if err != nil || string(data) != "sibling g1" {
		t.Fatal(string(data), err)
	}
}
