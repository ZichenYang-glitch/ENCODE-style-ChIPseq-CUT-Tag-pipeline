package main

import (
	"bytes"
	"encoding/json"
	"io"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"sync/atomic"
	"testing"
	"testing/fstest"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type searchFixtureSite struct {
	origin string
	token  string
	server *httptest.Server
}

func startSearchSiteFixture(t *testing.T) searchFixtureSite {
	t.Helper()
	f := setupControl(t)

	// Active ready workflow (sample-count)
	readyDir, _, _ := observationPack(t, "zero")
	readyRoot, err := safefs.Open(safefs.Reference, readyDir, safefs.Options{})
	requireOK(t, err)
	defer func() { _ = readyRoot.Close() }()
	readyWF, err := pack.Compile(readyRoot)
	requireOK(t, err)

	// Active unready workflow referencing nf-core/rnaseq with REFERENCE_UNAVAILABLE
	bulkDir := t.TempDir()
	requireOK(t, os.CopyFS(bulkDir, os.DirFS("../../packs/bulk-rnaseq")))
	bulkRoot, err := safefs.Open(safefs.Reference, bulkDir, safefs.Options{})
	requireOK(t, err)
	defer func() { _ = bulkRoot.Close() }()
	bulkWF, err := pack.Compile(bulkRoot)
	requireOK(t, err)

	// Read-only catalog entry with same upstream/name variation
	roDir, _, _ := observationPack(t, "zero")
	roDecl := strings.NewReplacer(
		"id: sample-count", "id: rnaseq-ro",
		"name: Sample fragment count", "name: rnaseq",
		"version: \"1.0.0\"", "version: \"0.9.0\"\nreview_only: true",
		"upstream:\n  name: synthetic-counter", "upstream:\n  name: nf-core/rnaseq",
	).Replace(readFixture(t, roDir, "workflow.yaml"))
	writeFixture(t, roDir, "workflow.yaml", roDecl)
	roRoot, err := safefs.Open(safefs.Reference, roDir, safefs.Options{})
	requireOK(t, err)
	defer func() { _ = roRoot.Close() }()
	roWF, err := pack.Compile(roRoot)
	requireOK(t, err)

	api := httptest.NewUnstartedServer(nil)
	origin := "http://" + api.Listener.Addr().String()
	cfg := httpapi.Config{
		Store:       f.db,
		Runs:        f.svc,
		Workflow:    readyWF,
		Environment: httpapi.Environment{Isolation: "subreaper_pgid", Cleanup: "local_controller", Offline: true, Reference: true},
		Origin:      origin,
		Static:      fstest.MapFS{"index.html": {Data: []byte("workbench")}},
	}
	requireOK(t, cfg.RegisterActive(httpapi.Config{
		Workflow:    bulkWF,
		Environment: httpapi.Environment{Isolation: "subreaper_pgid", Cleanup: "local_controller", Offline: true, Reference: false},
	}))
	requireOK(t, cfg.RegisterReadOnly(roWF))

	handler, err := httpapi.New(cfg)
	requireOK(t, err)
	api.Config.Handler = handler
	api.Start()
	t.Cleanup(api.Close)

	requireOK(t, f.db.PutUser(t.Context(), "alice", "alice", "pw", "member"))
	tok, err := f.db.IssueToken(t.Context(), "alice", auth.Read)
	requireOK(t, err)
	return searchFixtureSite{origin: api.URL, token: tok, server: api}
}

func TestPackRefreshAndSearchEndToEnd(t *testing.T) {
	site := startSearchSiteFixture(t)
	cacheDir := filepath.Join(t.TempDir(), "catalog-cache")

	checkUserAgent := func(ua string) {
		t.Helper()
		version, ok := strings.CutPrefix(ua, "HelixWeave/")
		if !ok || version == "" || strings.ContainsAny(version, " /") {
			t.Errorf("expected only application and version in User-Agent, got %q", ua)
		}
	}
	var nfHits, smHits atomic.Int32
	nfServer := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		nfHits.Add(1)
		checkUserAgent(r.UserAgent())
		if r.URL.RawQuery != "" || r.Header.Get("Authorization") != "" || r.Header.Get("Cookie") != "" {
			t.Errorf("leaked query or credentials to nf-core: query=%q auth=%q", r.URL.RawQuery, r.Header.Get("Authorization"))
		}
		_, _ = io.WriteString(w, `{
		  "remote_workflows": [
		    {
		      "name": "rnaseq",
		      "full_name": "nf-core/rnaseq",
		      "description": "RNA sequencing analysis pipeline",
		      "topics": ["rna-seq", "transcriptomics"],
		      "archived": false,
		      "stargazers_count": 1200,
		      "releases": [
		        {"tag_name": "dev", "published_at": "2026-12-01T00:00:00Z"},
		        {"tag_name": "3.28.0", "published_at": "2026-06-01T00:00:00Z"},
		        {"tag_name": "3.26.0", "published_at": "2025-10-01T00:00:00Z"}
		      ]
		    },
		    {
		      "name": "chipseq",
		      "full_name": "nf-core/chipseq",
		      "description": "ChIP-seq analysis pipeline",
		      "topics": ["chip-seq"],
		      "archived": false,
		      "stargazers_count": 500,
		      "releases": [{"tag_name": "2.1.0", "published_at": "2024-05-01T00:00:00Z"}]
		    }
		  ]
		}`)
	}))
	defer nfServer.Close()

	smServer := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		smHits.Add(1)
		checkUserAgent(r.UserAgent())
		if r.URL.RawQuery != "" || r.Header.Get("Authorization") != "" || r.Header.Get("Cookie") != "" {
			t.Errorf("leaked query or credentials to snakemake: query=%q auth=%q", r.URL.RawQuery, r.Header.Get("Authorization"))
		}
		_, _ = io.WriteString(w, `[
		  {
		    "full_name": "snakemake-workflows/rna-seq-star-deseq2",
		    "description": "RNA-Seq analysis workflow using STAR and DESeq2",
		    "topics": ["rna-seq"],
		    "stars": 142,
		    "standardized": true,
		    "latest_release": {"tag_name": "v1.2.0"}
		  },
		  {
		    "full_name": "community-lab/rnaseq",
		    "description": "Unversioned snakemake rnaseq repo",
		    "topics": ["rnaseq"],
		    "standardized": false,
		    "latest_release": null
		  }
		]`)
	}))
	defer smServer.Close()

	// Set site env BEFORE refresh too, verifying refresh never leaks site URL/token to community.
	t.Setenv("HELIXWEAVE_URL", site.origin)
	t.Setenv("HELIXWEAVE_TOKEN", site.token)

	// 1. Before refresh: pack search reports unrefreshed for community while still querying site.
	var out bytes.Buffer
	if code := run([]string{"pack", "search", "RNA-seq", "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
		t.Fatalf("pre-refresh search exit=%d out=%s", code, out.String())
	}
	var preRep pack.SearchReport
	requireOK(t, json.Unmarshal(out.Bytes(), &preRep))
	if preRep.Total != 2 || preRep.Sources[0].Status != "ok" || preRep.Sources[1].Status != "unrefreshed" || preRep.Sources[2].Status != "unrefreshed" {
		t.Fatalf("unexpected pre-refresh report: %+v", preRep)
	}

	// 2. Explicit refresh fetches both public catalogs into lightweight local index.
	out.Reset()
	if code := run([]string{"pack", "refresh", "--cache-dir", cacheDir, "--nf-core-url", nfServer.URL, "--snakemake-url", smServer.URL, "--json"}, &out); code != 0 {
		t.Fatalf("refresh exit=%d out=%s", code, out.String())
	}
	var refRep refreshReport
	requireOK(t, json.Unmarshal(out.Bytes(), &refRep))
	if !refRep.OK || len(refRep.Sources) != 2 || refRep.Sources[0].Indexed != 2 || refRep.Sources[1].Indexed != 2 {
		t.Fatalf("unexpected refresh report: %+v", refRep)
	}

	// Close both community mock servers so any network access during ordinary search fails.
	nfServer.Close()
	smServer.Close()
	beforeNF, beforeSM := nfHits.Load(), smHits.Load()

	// 3. Ordinary search uses cache offline for community, matches RNA-seq & rnaseq,
	//    keeps local-first order, preserves distinct versions/sources, and marks pure sources non-installable.
	for _, query := range []string{"RNA-seq", "rnaseq"} {
		out.Reset()
		if code := run([]string{"pack", "search", query, "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
			t.Fatalf("search %q exit=%d out=%s", query, code, out.String())
		}
		var rep pack.SearchReport
		requireOK(t, json.Unmarshal(out.Bytes(), &rep))
		if rep.Total != 5 || len(rep.Results) != 5 {
			t.Fatalf("query %q expected 5 unmerged hits, got %d: %+v", query, rep.Total, rep.Results)
		}
		if rep.Results[0].ID != "bulk-rnaseq" || rep.Results[0].Source != pack.SourceSite || rep.Results[0].Version != "1.0.0-alpha.4" || rep.Results[0].SiteStatus != "enabled_unready" {
			t.Fatalf("expected enabled_unready bulk-rnaseq first: %+v", rep.Results[0])
		}
		if rep.Results[1].ID != "rnaseq-ro" || rep.Results[1].Source != pack.SourceSite || rep.Results[1].SiteStatus != "installed_readonly" {
			t.Fatalf("expected readonly site entry second: %+v", rep.Results[1])
		}
		for _, hit := range rep.Results[2:] {
			if hit.Installable {
				t.Fatalf("pure source falsely marked installable: %+v", hit)
			}
		}
	}
	if nfHits.Load() != beforeNF || smHits.Load() != beforeSM {
		t.Fatal("pack search contacted community endpoints")
	}

	// 4. Text and JSON semantic parity check.
	var textOut, jsonOut bytes.Buffer
	if code := run([]string{"pack", "search", "RNA-seq", "--cache-dir", cacheDir}, &textOut); code != 0 {
		t.Fatalf("text search failed: %d %s", code, textOut.String())
	}
	if code := run([]string{"pack", "search", "RNA-seq", "--cache-dir", cacheDir, "--json"}, &jsonOut); code != 0 {
		t.Fatalf("json search failed: %d %s", code, jsonOut.String())
	}
	var jsonRep pack.SearchReport
	requireOK(t, json.Unmarshal(jsonOut.Bytes(), &jsonRep))
	txt := textOut.String()
	for _, want := range []string{"bulk-rnaseq", "rnaseq-ro", "nf-core/rnaseq", "pack_version=1.0.0-alpha.4", "upstream_version=3.28.0", "upstream_versions=3.28.0,3.26.0", "3.26.0", "enabled_unready", "installed_readonly", "installable=false", "pack scaffold", "snakemake-workflows/rna-seq-star-deseq2", "unversioned"} {
		if !strings.Contains(txt, want) {
			t.Fatalf("text output missing %q:\n%s", want, txt)
		}
	}
	if len(jsonRep.Results) != 5 {
		t.Fatalf("unexpected JSON count: %d", len(jsonRep.Results))
	}

	// 5. Preserve pack list original semantics.
	var listOut bytes.Buffer
	if code := run([]string{"pack", "list", "--json"}, &listOut); code != 0 {
		t.Fatalf("pack list failed: %d %s", code, listOut.String())
	}
	var listBody map[string]any
	requireOK(t, json.Unmarshal(listOut.Bytes(), &listBody))
	if len(listBody["workflows"].([]any)) != 3 {
		t.Fatalf("pack list changed: %s", listOut.String())
	}

	// 6. Disconnected / unreachable site still serves cached community catalogs.
	site.server.Close()
	out.Reset()
	if code := run([]string{"pack", "search", "rnaseq", "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
		t.Fatalf("site-down search exit=%d out=%s", code, out.String())
	}
	var downRep pack.SearchReport
	requireOK(t, json.Unmarshal(out.Bytes(), &downRep))
	if downRep.Sources[0].Source != pack.SourceSite || downRep.Sources[0].Status != "unreachable" || downRep.Total != 3 {
		t.Fatalf("expected site unreachable + 3 cached community hits: %+v", downRep)
	}
	for _, hit := range downRep.Results {
		if hit.SiteStatus != "unknown" {
			t.Fatalf("expected unknown site status when site unreachable: %+v", hit)
		}
	}

	// 7. No-match query distinguishes no_match from unrefreshed/unreachable and surfaces local/custom entry points.
	out.Reset()
	if code := run([]string{"pack", "search", "--offline", "--cache-dir", cacheDir, "--json", "zzz-missing-workflow"}, &out); code != 0 {
		t.Fatalf("no-match search exit=%d out=%s", code, out.String())
	}
	var missRep pack.SearchReport
	requireOK(t, json.Unmarshal(out.Bytes(), &missRep))
	if missRep.Total != 0 || missRep.Sources[0].Status != "unrefreshed" || missRep.Sources[1].Status != "no_match" || missRep.Sources[2].Status != "no_match" {
		t.Fatalf("unexpected no-match statuses: %+v", missRep)
	}
	joinedSteps := strings.Join(missRep.NextSteps, "\n")
	for _, entryCmd := range []string{"pack scaffold", "pack compile", "init", "pack install", "pack import"} {
		if !strings.Contains(joinedSteps, entryCmd) {
			t.Fatalf("missing local/custom entry %q in %s", entryCmd, joinedSteps)
		}
	}
}

func TestPackRefreshSnakemakeDownloadLimit(t *testing.T) {
	// Size of the public data.json observed on 2026-12-18, before indexing.
	const snapshotBytes = 64_566_516
	if catalogDownloadLimit(pack.SourceSnakemake) < snapshotBytes || catalogDownloadLimit(pack.SourceNFCore) != 32<<20 || maxCatalogBytes != 32<<20 {
		t.Fatal("only the Snakemake download should admit the larger snapshot")
	}

	// Exercise the inclusive bound with a small body, including ignored metadata.
	const body = `[{"full_name":"demo/small","latest_release":"v1","rulegraph":"graph"}]`
	server := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, body)
	}))
	defer server.Close()
	fetch := func(limit int64) ([]byte, error) {
		return fetchCatalogBytes(t.Context(), server.Client(), server.URL, helixWeaveUserAgent(), limit)
	}
	raw, err := fetch(int64(len(body)))
	requireOK(t, err)
	if string(raw) != body {
		t.Fatal("catalog at the limit was truncated")
	}
	if _, err := fetch(int64(len(body)) - 1); err == nil {
		t.Fatal("accepted oversized catalog")
	}
}

func TestPackRefreshPartialFailurePreservesPriorCache(t *testing.T) {
	cacheDir := filepath.Join(t.TempDir(), "cache")
	prior := pack.CatalogIndex{
		SchemaVersion: pack.CatalogIndexSchema,
		Source:        pack.SourceSnakemake,
		RefreshedAt:   time.Now().UTC().Format(time.RFC3339),
		Entries:       []pack.CatalogEntry{{Source: pack.SourceSnakemake, ID: "lab/saved-smk", Name: "saved-smk", Engine: "snakemake"}},
	}
	requireOK(t, writeCachedCatalog(cacheDir, pack.SourceSnakemake, prior))

	nfOK := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, `{"remote_workflows":[{"name":"atacseq","full_name":"nf-core/atacseq","releases":[{"tag_name":"2.1.2"}]}]}`)
	}))
	defer nfOK.Close()

	smFail := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		w.WriteHeader(http.StatusServiceUnavailable)
	}))
	defer smFail.Close()

	var out bytes.Buffer
	code := run([]string{"pack", "refresh", "--cache-dir", cacheDir, "--nf-core-url", nfOK.URL, "--snakemake-url", smFail.URL, "--json"}, &out)
	if code == 0 {
		t.Fatalf("expected non-zero exit on partial refresh failure: %s", out.String())
	}
	var rep refreshReport
	requireOK(t, json.Unmarshal(out.Bytes(), &rep))
	if rep.OK || rep.Sources[0].Status != "refreshed" || rep.Sources[1].Status != "unreachable" {
		t.Fatalf("unexpected partial refresh report: %+v", rep)
	}

	// Verify healthy source refreshed AND previous valid snakemake cache survived intact.
	out.Reset()
	t.Setenv("HELIXWEAVE_URL", "")
	if code := run([]string{"pack", "search", "saved-smk", "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
		t.Fatalf("search after failed refresh failed: %s", out.String())
	}
	var sRep pack.SearchReport
	requireOK(t, json.Unmarshal(out.Bytes(), &sRep))
	if sRep.Total != 1 || sRep.Results[0].ID != "lab/saved-smk" {
		t.Fatalf("prior valid cache lost after failed refresh: %+v", sRep)
	}
}

func TestPackSearchValidationAndAuthIsolation(t *testing.T) {
	site := startSearchSiteFixture(t)
	cacheDir := filepath.Join(t.TempDir(), "cache")
	requireOK(t, writeCachedCatalog(cacheDir, pack.SourceNFCore, pack.CatalogIndex{
		SchemaVersion: pack.CatalogIndexSchema,
		Source:        pack.SourceNFCore,
		RefreshedAt:   "2026-12-18T00:00:00Z",
		Entries:       []pack.CatalogEntry{{Source: pack.SourceNFCore, ID: "nf-core/rnaseq", Name: "rnaseq", FullName: "nf-core/rnaseq", Engine: "nextflow"}},
	}))

	// Invalid token must reject site visibility without blocking community results or leaking token.
	t.Setenv("HELIXWEAVE_URL", site.origin)
	t.Setenv("HELIXWEAVE_TOKEN", "bad-secret-token")
	var out bytes.Buffer
	if code := run([]string{"pack", "search", "rnaseq", "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
		t.Fatalf("expected community search to succeed when site token invalid: %d %s", code, out.String())
	}
	if strings.Contains(out.String(), "bad-secret-token") || strings.Contains(out.String(), "bulk-rnaseq") {
		t.Fatalf("leaked token or unauthorized site data: %s", out.String())
	}
	var rep pack.SearchReport
	requireOK(t, json.Unmarshal(out.Bytes(), &rep))
	if rep.Sources[0].Status != "unreachable" || rep.Total != 1 || rep.Results[0].ID != "nf-core/rnaseq" {
		t.Fatalf("unexpected auth isolation result: %+v", rep)
	}

	// Corrupt cache file marks only that source unreachable while healthy sources succeed.
	requireOK(t, os.WriteFile(filepath.Join(cacheDir, "snakemake.json"), []byte("{corrupt"), 0600))
	t.Setenv("HELIXWEAVE_URL", "")
	out.Reset()
	if code := run([]string{"pack", "search", "rnaseq", "--cache-dir", cacheDir, "--json"}, &out); code != 0 {
		t.Fatalf("expected healthy source to succeed with corrupt sibling cache: %s", out.String())
	}
	requireOK(t, json.Unmarshal(out.Bytes(), &rep))
	if rep.Sources[2].Source != pack.SourceSnakemake || rep.Sources[2].Status != "unreachable" || rep.Sources[2].Code != "INVALID_CACHE" || rep.Total != 1 {
		t.Fatalf("unexpected corrupt cache report: %+v", rep)
	}

	for _, badArgs := range [][]string{
		{"pack", "search", "--json"},
		{"pack", "search", "rnaseq", "--refresh", "--json"},
		{"pack", "search", "rnaseq", "--source", "unknown", "--json"},
		{"pack", "refresh", "--source", "site", "--json"},
		{"pack", "refresh", "--nf-core-url", "http://example.com/pipelines.json", "--json"},
		{"pack", "refresh", "--nf-core-url", "https://user:pass@nf-co.re/pipelines.json", "--json"},
	} {
		out.Reset()
		if code := run(badArgs, &out); code == 0 {
			t.Fatalf("expected non-zero exit for %v, got 0: %s", badArgs, out.String())
		}
	}

	// Verify positional order invariance and --source filtering.
	out.Reset()
	if code := run([]string{"pack", "search", "--source", "nf-core", "--cache-dir", cacheDir, "--json", "rnaseq"}, &out); code != 0 {
		t.Fatalf("flag-before-query failed: %s", out.String())
	}
	requireOK(t, json.Unmarshal(out.Bytes(), &rep))
	if len(rep.Sources) != 1 || rep.Sources[0].Source != pack.SourceNFCore || !slices.Equal([]string{rep.Results[0].ID}, []string{"nf-core/rnaseq"}) {
		t.Fatalf("unexpected filtered search result: %+v", rep)
	}
}

func TestPackRefreshInvalidPayloadPreservesCache(t *testing.T) {
	cacheDir := filepath.Join(t.TempDir(), "cache")
	nfSeed := pack.CatalogIndex{
		SchemaVersion: pack.CatalogIndexSchema,
		Source:        pack.SourceNFCore,
		RefreshedAt:   time.Now().UTC().Format(time.RFC3339),
		Entries:       []pack.CatalogEntry{{Source: pack.SourceNFCore, ID: "nf-core/rnaseq", Name: "rnaseq", FullName: "nf-core/rnaseq", Engine: "nextflow", Version: "3.28.0"}},
	}
	smSeed := pack.CatalogIndex{
		SchemaVersion: pack.CatalogIndexSchema,
		Source:        pack.SourceSnakemake,
		RefreshedAt:   time.Now().UTC().Format(time.RFC3339),
		Entries:       []pack.CatalogEntry{{Source: pack.SourceSnakemake, ID: "lab/saved-smk", Name: "saved-smk", FullName: "lab/saved-smk", Engine: "snakemake", Version: "v1.0.0"}},
	}
	requireOK(t, writeCachedCatalog(cacheDir, pack.SourceNFCore, nfSeed))
	requireOK(t, writeCachedCatalog(cacheDir, pack.SourceSnakemake, smSeed))
	smBefore, err := os.ReadFile(filepath.Join(cacheDir, "snakemake.json"))
	requireOK(t, err)

	nfOK := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, `{"remote_workflows":[{"name":"atacseq","full_name":"nf-core/atacseq","releases":[{"tag_name":"2.1.2"}]}]}`)
	}))
	defer nfOK.Close()
	smBad := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, `[{"topics":["rnaseq"]}]`)
	}))
	defer smBad.Close()

	var out bytes.Buffer
	if code := run([]string{"pack", "refresh", "--cache-dir", cacheDir, "--nf-core-url", nfOK.URL, "--snakemake-url", smBad.URL, "--json"}, &out); code == 0 {
		t.Fatalf("expected non-zero exit when non-empty catalog has no identifiable workflows: %s", out.String())
	}
	var refRep refreshReport
	requireOK(t, json.Unmarshal(out.Bytes(), &refRep))
	if refRep.OK || refRep.Sources[0].Status != "refreshed" || refRep.Sources[1].Status != "unreachable" || refRep.Sources[1].Code != "INVALID_CATALOG" {
		t.Fatalf("unexpected invalid catalog refresh report: %+v", refRep)
	}
	smAfter, err := os.ReadFile(filepath.Join(cacheDir, "snakemake.json"))
	requireOK(t, err)
	if !bytes.Equal(smBefore, smAfter) {
		t.Fatal("invalid HTTP 200 catalog overwrote prior valid cache")
	}

	out.Reset()
	nfBad := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, `{"remote_workflows":[{"topics":["rnaseq"]}]}`)
	}))
	defer nfBad.Close()
	nfBefore, err := os.ReadFile(filepath.Join(cacheDir, "nf-core.json"))
	requireOK(t, err)
	smOK := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		_, _ = io.WriteString(w, `[{"full_name":"lab/saved-smk","latest_release":"v2.0.0"}]`)
	}))
	defer smOK.Close()
	if code := run([]string{"pack", "refresh", "--cache-dir", cacheDir, "--nf-core-url", nfBad.URL, "--snakemake-url", smOK.URL, "--json"}, &out); code == 0 {
		t.Fatalf("expected non-zero exit when nf-core non-empty payload has no identifiable entries: %s", out.String())
	}
	nfAfter, err := os.ReadFile(filepath.Join(cacheDir, "nf-core.json"))
	requireOK(t, err)
	if !bytes.Equal(nfBefore, nfAfter) {
		t.Fatal("invalid nf-core HTTP 200 payload overwrote prior valid cache")
	}
}
