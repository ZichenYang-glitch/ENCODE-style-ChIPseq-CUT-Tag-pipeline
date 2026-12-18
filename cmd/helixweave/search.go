package main

import (
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"net/http"
	"net/url"
	"os"
	"path/filepath"
	"runtime/debug"
	"slices"
	"strconv"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

const (
	maxCatalogBytes  = 32 << 20
	maxQueryResults  = 200
	defaultHitLimit  = 50
	catalogTimeout   = 30 * time.Second
	searchUsage      = "helixweave pack search <query> [--source all|site|nf-core|snakemake] [--offline] [--cache-dir DIR] [--limit N] [--json]"
	refreshUsage     = "helixweave pack refresh [--source all|nf-core|snakemake] [--cache-dir DIR] [--nf-core-url URL] [--snakemake-url URL] [--json]"
	searchRefreshMsg = "pack search never queries community servers; run helixweave pack refresh explicitly"
)

type textRenderer interface {
	renderText() string
}

type searchView struct {
	pack.SearchReport
}

func (v searchView) renderText() string {
	var b strings.Builder
	fmt.Fprintf(&b, "Search %q  matches=%d  offline=%t\n", v.Query, v.Total, v.Offline)
	b.WriteString("Sources:\n")
	for _, s := range v.Sources {
		fmt.Fprintf(&b, "  %-9s  status=%-11s  matched=%d", s.Source, s.Status, s.Matched)
		if s.Indexed > 0 || s.Status == "ok" || s.Status == "no_match" {
			fmt.Fprintf(&b, "  indexed=%d", s.Indexed)
		}
		if s.RefreshedAt != "" {
			fmt.Fprintf(&b, "  refreshed=%s", s.RefreshedAt)
		}
		if s.Code != "" {
			fmt.Fprintf(&b, "  code=%s", s.Code)
		}
		if s.Message != "" {
			fmt.Fprintf(&b, "  %s", s.Message)
		}
		b.WriteByte('\n')
	}
	if len(v.Results) > 0 {
		b.WriteString("Results:\n")
		for i, hit := range v.Results {
			ver := hit.Version
			if ver == "" {
				ver = "unversioned"
			}
			verLabel := "upstream_version"
			if hit.Source == pack.SourceSite {
				verLabel = "pack_version"
			}
			fmt.Fprintf(&b, "  %d. [%s] %s  name=%q  %s=%s  engine=%s  kind=%s  site_status=%s  installable=%t\n",
				i+1, hit.Source, hit.ID, hit.Name, verLabel, ver, hit.Engine, hit.Kind, hit.SiteStatus, hit.Installable)
			var meta []string
			if hit.Upstream != "" && hit.Upstream != hit.ID {
				meta = append(meta, "upstream="+hit.Upstream)
			}
			if len(hit.Versions) > 1 || (len(hit.Versions) == 1 && hit.Versions[0] != hit.Version) {
				meta = append(meta, "upstream_versions="+strings.Join(hit.Versions, ","))
			}
			if len(hit.ReadinessReasons) > 0 {
				meta = append(meta, "reasons="+strings.Join(hit.ReadinessReasons, ","))
			}
			if hit.ReviewOnly {
				meta = append(meta, "review_only=true")
			}
			if hit.Standardized {
				meta = append(meta, "standardized=true")
			}
			if hit.Archived {
				meta = append(meta, "archived=true")
			}
			if len(hit.Topics) > 0 {
				meta = append(meta, "topics="+strings.Join(hit.Topics, ","))
			}
			if len(hit.SiteMatches) > 0 {
				var sm []string
				for _, m := range hit.SiteMatches {
					sm = append(sm, fmt.Sprintf("%s(pack_version=%s,site_status=%s)", m.WorkflowID, m.Version, m.SiteStatus))
				}
				meta = append(meta, "site_matches="+strings.Join(sm, ","))
			}
			if len(meta) > 0 {
				fmt.Fprintf(&b, "     %s\n", strings.Join(meta, "  "))
			}
			for _, step := range hit.NextSteps {
				fmt.Fprintf(&b, "     next: %s\n", step)
			}
		}
	}
	if len(v.NextSteps) > 0 {
		b.WriteString("Next:\n")
		for _, step := range v.NextSteps {
			fmt.Fprintf(&b, "  - %s\n", step)
		}
	}
	return b.String()
}

type refreshSourceReport struct {
	Source      string `json:"source"`
	Status      string `json:"status"`
	Code        string `json:"code,omitempty"`
	Indexed     int    `json:"indexed_count,omitempty"`
	RefreshedAt string `json:"refreshed_at,omitempty"`
	Message     string `json:"message,omitempty"`
}

type refreshReport struct {
	OK      bool                  `json:"ok"`
	Sources []refreshSourceReport `json:"sources"`
}

func (r refreshReport) renderText() string {
	var b strings.Builder
	fmt.Fprintf(&b, "Catalog refresh  ok=%t\n", r.OK)
	for _, s := range r.Sources {
		fmt.Fprintf(&b, "  %-9s  status=%-11s  indexed=%d", s.Source, s.Status, s.Indexed)
		if s.RefreshedAt != "" {
			fmt.Fprintf(&b, "  refreshed=%s", s.RefreshedAt)
		}
		if s.Code != "" {
			fmt.Fprintf(&b, "  code=%s", s.Code)
		}
		if s.Message != "" {
			fmt.Fprintf(&b, "  %s", s.Message)
		}
		b.WriteByte('\n')
	}
	return b.String()
}

func packSearchCommand(args []string) (any, error) {
	flagArgs, terms, hasRefresh, err := splitSearchArgs(args)
	if err != nil {
		return nil, err
	}
	if hasRefresh {
		return nil, errors.New(searchRefreshMsg)
	}
	f := flag.NewFlagSet("pack search", flag.ContinueOnError)
	f.SetOutput(io.Discard)
	sourceOpt := f.String("source", "all", "comma-separated sources: all, site, nf-core, snakemake")
	offline := f.Bool("offline", false, "skip live site query")
	cacheFlag := f.String("cache-dir", "", "local catalog cache directory")
	limit := f.Int("limit", defaultHitLimit, "maximum results to return")
	if err := f.Parse(flagArgs); err != nil || f.NArg() != 0 {
		return nil, errors.New(searchUsage)
	}
	if *limit < 1 || *limit > maxQueryResults {
		return nil, fmt.Errorf("--limit must be between 1 and %d", maxQueryResults)
	}
	query, err := pack.ValidateSearchQuery(strings.Join(terms, " "))
	if err != nil {
		return nil, fmt.Errorf("%w (%s)", err, searchUsage)
	}
	selected, err := parseSearchSources(*sourceOpt, []string{pack.SourceSite, pack.SourceNFCore, pack.SourceSnakemake})
	if err != nil {
		return nil, err
	}

	cacheDir, cacheErr := resolveCacheDir(*cacheFlag)
	needSite := slices.Contains(selected, pack.SourceSite)
	siteOK, siteRep, siteFlows := loadSiteForSearch(needSite, *offline)

	catalogs := map[string]pack.CatalogIndex{}
	catalogErrs := map[string]pack.SourceReport{}
	for _, src := range selected {
		if src == pack.SourceSite {
			continue
		}
		if cacheErr != nil {
			continue
		}
		idx, errRep := readCachedCatalog(cacheDir, src)
		if errRep != nil {
			catalogErrs[src] = *errRep
		} else if idx != nil {
			catalogs[src] = *idx
		}
	}

	rep := pack.SearchCatalog(pack.SearchInput{
		Query:       query,
		Offline:     *offline,
		Limit:       *limit,
		SiteOK:      siteOK,
		SiteReport:  siteRep,
		SiteFlows:   siteFlows,
		Catalogs:    catalogs,
		CatalogErrs: catalogErrs,
		Selected:    selected,
	})
	return searchView{SearchReport: rep}, nil
}

func packRefreshCommand(args []string) (any, error) {
	f := flag.NewFlagSet("pack refresh", flag.ContinueOnError)
	f.SetOutput(io.Discard)
	sourceOpt := f.String("source", "all", "comma-separated sources: all, nf-core, snakemake")
	cacheFlag := f.String("cache-dir", "", "local catalog cache directory")
	nfURL := f.String("nf-core-url", pack.DefaultNFCoreCatalogURL, "nf-core pipelines.json URL")
	smURL := f.String("snakemake-url", pack.DefaultSnakemakeCatalogURL, "snakemake catalog data.json URL")
	if err := f.Parse(args); err != nil || f.NArg() != 0 {
		return nil, errors.New(refreshUsage)
	}
	selected, err := parseSearchSources(*sourceOpt, []string{pack.SourceNFCore, pack.SourceSnakemake})
	if err != nil {
		return nil, err
	}
	cacheDir, err := resolveCacheDir(*cacheFlag)
	if err != nil {
		return nil, errors.New("cannot resolve local cache directory; pass --cache-dir")
	}
	urls := map[string]string{
		pack.SourceNFCore:    strings.TrimSpace(*nfURL),
		pack.SourceSnakemake: strings.TrimSpace(*smURL),
	}
	for _, src := range selected {
		if err := validateCatalogURL(urls[src]); err != nil {
			return nil, fmt.Errorf("invalid %s catalog URL: %w", src, err)
		}
	}

	rep := refreshReport{OK: true, Sources: make([]refreshSourceReport, 0, len(selected))}
	var failed bool
	ua := helixWeaveUserAgent()
	httpClient := newCatalogHTTPClient()

	for _, src := range selected {
		raw, fetchErr := fetchCatalogBytes(context.Background(), httpClient, urls[src], ua, catalogDownloadLimit(src))
		if fetchErr != nil {
			failed = true
			rep.OK = false
			rep.Sources = append(rep.Sources, refreshSourceReport{
				Source:  src,
				Status:  "unreachable",
				Code:    "CATALOG_UNREACHABLE",
				Message: fetchErr.Error(),
			})
			continue
		}
		now := time.Now().UTC().Format(time.RFC3339)
		var idx pack.CatalogIndex
		var parseErr error
		if src == pack.SourceNFCore {
			idx, parseErr = pack.ParseNFCoreCatalog(raw, urls[src], now)
		} else {
			idx, parseErr = pack.ParseSnakemakeCatalog(raw, urls[src], now)
		}
		if parseErr != nil {
			failed = true
			rep.OK = false
			rep.Sources = append(rep.Sources, refreshSourceReport{
				Source:  src,
				Status:  "unreachable",
				Code:    "INVALID_CATALOG",
				Message: parseErr.Error(),
			})
			continue
		}
		if writeErr := writeCachedCatalog(cacheDir, src, idx); writeErr != nil {
			failed = true
			rep.OK = false
			rep.Sources = append(rep.Sources, refreshSourceReport{
				Source:  src,
				Status:  "unreachable",
				Code:    "CACHE_WRITE_FAILED",
				Message: "failed to save local catalog index",
			})
			continue
		}
		rep.Sources = append(rep.Sources, refreshSourceReport{
			Source:      src,
			Status:      "refreshed",
			Indexed:     len(idx.Entries),
			RefreshedAt: now,
		})
	}
	if failed {
		return rep, errors.New("one or more catalog sources failed to refresh")
	}
	return rep, nil
}

func splitSearchArgs(args []string) (flagArgs, terms []string, hasRefresh bool, err error) {
	valueFlags := map[string]bool{"source": true, "cache-dir": true, "limit": true}
	afterDash := false
	for i := 0; i < len(args); i++ {
		arg := args[i]
		if !afterDash && arg == "--" {
			afterDash = true
			continue
		}
		if !afterDash && strings.HasPrefix(arg, "-") && arg != "-" {
			name := strings.TrimLeft(arg, "-")
			key, _, hasEq := strings.Cut(name, "=")
			if key == "refresh" {
				return nil, nil, true, nil
			}
			flagArgs = append(flagArgs, arg)
			if valueFlags[key] && !hasEq {
				if i+1 >= len(args) {
					return nil, nil, false, errors.New(searchUsage)
				}
				i++
				flagArgs = append(flagArgs, args[i])
			}
			continue
		}
		terms = append(terms, arg)
	}
	return flagArgs, terms, false, nil
}

func parseSearchSources(raw string, allowed []string) ([]string, error) {
	raw = strings.TrimSpace(raw)
	if raw == "" || strings.EqualFold(raw, "all") {
		return slices.Clone(allowed), nil
	}
	var out []string
	for _, part := range strings.Split(raw, ",") {
		s := strings.ToLower(strings.TrimSpace(part))
		if !slices.Contains(allowed, s) {
			return nil, fmt.Errorf("unsupported source %q (allowed: all, %s)", s, strings.Join(allowed, ", "))
		}
		if !slices.Contains(out, s) {
			out = append(out, s)
		}
	}
	return out, nil
}

func resolveCacheDir(override string) (string, error) {
	if strings.TrimSpace(override) != "" {
		return filepath.Abs(strings.TrimSpace(override))
	}
	if env := strings.TrimSpace(os.Getenv("HELIXWEAVE_CACHE_DIR")); env != "" {
		return filepath.Abs(env)
	}
	base, err := os.UserCacheDir()
	if err != nil || strings.TrimSpace(base) == "" {
		return "", errors.New("user cache directory unavailable")
	}
	return filepath.Join(base, "helixweave", "catalog"), nil
}

func loadSiteForSearch(needSite, offline bool) (bool, pack.SourceReport, []pack.SiteWorkflow) {
	if offline {
		return false, pack.SourceReport{
			Source:  pack.SourceSite,
			Status:  "unrefreshed",
			Message: "offline mode skipped live site query",
		}, nil
	}
	origin := strings.TrimSpace(os.Getenv("HELIXWEAVE_URL"))
	token := strings.TrimSpace(os.Getenv("HELIXWEAVE_TOKEN"))
	if origin == "" {
		msg := "HELIXWEAVE_URL is not configured; set HELIXWEAVE_URL and HELIXWEAVE_TOKEN to include site workflows"
		if !needSite {
			msg = ""
		}
		return false, pack.SourceReport{
			Source:  pack.SourceSite,
			Status:  "unrefreshed",
			Message: msg,
		}, nil
	}
	c, err := httpapi.NewClient(origin, token)
	if err != nil {
		return false, pack.SourceReport{
			Source:  pack.SourceSite,
			Status:  "unreachable",
			Code:    safeClientCode(err),
			Message: "site client unavailable; verify HELIXWEAVE_URL and HELIXWEAVE_TOKEN",
		}, nil
	}
	ctx, cancel := context.WithTimeout(context.Background(), catalogTimeout)
	defer cancel()
	raw, err := c.Call(ctx, "listWorkflows", nil, nil, 4<<20)
	if err != nil {
		return false, pack.SourceReport{
			Source:  pack.SourceSite,
			Status:  "unreachable",
			Code:    safeClientCode(err),
			Message: "site catalog request failed",
		}, nil
	}
	flows, err := pack.ParseSiteWorkflows(raw)
	if err != nil {
		return false, pack.SourceReport{
			Source:  pack.SourceSite,
			Status:  "unreachable",
			Code:    "INVALID_SITE_RESPONSE",
			Message: "invalid workflow catalog returned by site",
		}, nil
	}
	return true, pack.SourceReport{Source: pack.SourceSite, Status: "ok"}, flows
}

func safeClientCode(err error) string {
	switch code := err.Error(); code {
	case "BEARER_REQUIRED", "INVALID_REQUEST", "SERVICE_UNAVAILABLE", "RESPONSE_LIMIT", "UNAUTHORIZED", "FORBIDDEN":
		return code
	default:
		if strings.HasPrefix(code, "HTTP_") {
			return code
		}
		return "SITE_UNREACHABLE"
	}
}

func readCachedCatalog(cacheDir, source string) (*pack.CatalogIndex, *pack.SourceReport) {
	root, err := os.OpenRoot(cacheDir)
	if err != nil {
		if errors.Is(err, os.ErrNotExist) {
			return nil, nil
		}
		return nil, &pack.SourceReport{
			Source:  source,
			Status:  "unreachable",
			Code:    "CACHE_UNAVAILABLE",
			Message: "local catalog cache directory unavailable",
		}
	}
	defer func() { _ = root.Close() }()
	f, err := root.Open(source + ".json")
	if err != nil {
		if errors.Is(err, os.ErrNotExist) {
			return nil, nil
		}
		return nil, &pack.SourceReport{
			Source:  source,
			Status:  "unreachable",
			Code:    "INVALID_CACHE",
			Message: fmt.Sprintf("cached %s index unreadable; run: helixweave pack refresh --source %s", source, source),
		}
	}
	defer func() { _ = f.Close() }()
	st, err := f.Stat()
	if err != nil || !st.Mode().IsRegular() {
		return nil, &pack.SourceReport{
			Source:  source,
			Status:  "unreachable",
			Code:    "INVALID_CACHE",
			Message: fmt.Sprintf("cached %s index is not a regular file", source),
		}
	}
	raw, err := io.ReadAll(io.LimitReader(f, maxCatalogBytes+1))
	if err != nil || int64(len(raw)) > maxCatalogBytes {
		return nil, &pack.SourceReport{
			Source:  source,
			Status:  "unreachable",
			Code:    "INVALID_CACHE",
			Message: fmt.Sprintf("cached %s index exceeded size limit", source),
		}
	}
	idx, err := pack.ParseCatalogIndex(raw, source)
	if err != nil {
		return nil, &pack.SourceReport{
			Source:  source,
			Status:  "unreachable",
			Code:    "INVALID_CACHE",
			Message: fmt.Sprintf("cached %s index corrupt; run: helixweave pack refresh --source %s", source, source),
		}
	}
	return &idx, nil
}

func writeCachedCatalog(cacheDir, source string, idx pack.CatalogIndex) error {
	if err := os.MkdirAll(cacheDir, 0700); err != nil {
		return err
	}
	data, err := json.Marshal(idx)
	if err != nil {
		return err
	}
	// Never replace a usable index with one readCachedCatalog would reject.
	if len(data)+1 > maxCatalogBytes {
		return errors.New("catalog index exceeded size limit")
	}
	tmp, err := os.CreateTemp(cacheDir, ".tmp-"+source+"-*.json")
	if err != nil {
		return err
	}
	tmpPath := tmp.Name()
	cleanup := true
	defer func() {
		if cleanup {
			_ = os.Remove(tmpPath)
		}
	}()
	if _, err := tmp.Write(append(data, '\n')); err != nil {
		_ = tmp.Close()
		return err
	}
	if err := tmp.Sync(); err != nil {
		_ = tmp.Close()
		return err
	}
	if err := tmp.Close(); err != nil {
		return err
	}
	if err := os.Rename(tmpPath, filepath.Join(cacheDir, source+".json")); err != nil {
		return err
	}
	cleanup = false
	return nil
}

func validateCatalogURL(raw string) error {
	if raw == "" || strings.ContainsAny(raw, " \t\r\n") {
		return errors.New("empty or malformed URL")
	}
	u, err := url.Parse(raw)
	if err != nil || u.Host == "" || u.User != nil {
		return errors.New("URL must specify host without credentials")
	}
	switch u.Scheme {
	case "https":
		return nil
	case "http":
		host := u.Hostname()
		if host == "127.0.0.1" || host == "::1" || host == "localhost" {
			return nil
		}
		return errors.New("plain HTTP is permitted only for loopback testing")
	default:
		return errors.New("unsupported URL scheme")
	}
}

func newCatalogHTTPClient() *http.Client {
	return &http.Client{
		Timeout: catalogTimeout,
		CheckRedirect: func(req *http.Request, via []*http.Request) error {
			if len(via) >= 5 {
				return errors.New("too many redirects")
			}
			if err := validateCatalogURL(req.URL.String()); err != nil {
				return err
			}
			req.Header.Del("Authorization")
			req.Header.Del("Cookie")
			return nil
		},
	}
}

func catalogDownloadLimit(source string) int64 {
	// Snakemake includes rich metadata (e.g. rule graphs) omitted from our index.
	if source == pack.SourceSnakemake {
		return 96 << 20
	}
	return maxCatalogBytes
}

func fetchCatalogBytes(ctx context.Context, client *http.Client, targetURL, userAgent string, limit int64) ([]byte, error) {
	reqCtx, cancel := context.WithTimeout(ctx, catalogTimeout)
	defer cancel()
	req, err := http.NewRequestWithContext(reqCtx, http.MethodGet, targetURL, nil)
	if err != nil {
		return nil, errors.New("invalid catalog request")
	}
	req.Header.Set("User-Agent", userAgent)
	req.Header.Set("Accept", "application/json")
	res, err := client.Do(req)
	if err != nil {
		return nil, errors.New("catalog endpoint unreachable")
	}
	defer func() { _ = res.Body.Close() }()
	if res.StatusCode != http.StatusOK {
		return nil, errors.New("catalog endpoint returned HTTP " + strconv.Itoa(res.StatusCode))
	}
	raw, err := io.ReadAll(io.LimitReader(res.Body, limit+1))
	if err != nil {
		return nil, errors.New("failed reading catalog response")
	}
	if int64(len(raw)) > limit {
		return nil, errors.New("catalog payload exceeded size limit")
	}
	return raw, nil
}

func helixWeaveUserAgent() string {
	ver := "devel"
	if info, ok := debug.ReadBuildInfo(); ok {
		v := strings.Trim(info.Main.Version, "()")
		if v != "" {
			ver = v
		}
	}
	return "HelixWeave/" + ver
}
