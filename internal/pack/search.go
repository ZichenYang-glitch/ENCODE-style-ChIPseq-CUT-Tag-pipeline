package pack

import (
	"bytes"
	"cmp"
	"encoding/json"
	"errors"
	"fmt"
	"slices"
	"strings"
	"time"
	"unicode"
)

const (
	SourceSite      = "site"
	SourceNFCore    = "nf-core"
	SourceSnakemake = "snakemake"

	CatalogIndexSchema = "catalog-index-v1"

	DefaultNFCoreCatalogURL    = "https://nf-co.re/pipelines.json"
	DefaultSnakemakeCatalogURL = "https://raw.githubusercontent.com/snakemake/snakemake-workflow-catalog/main/data.json"
)

// CatalogEntry stores minimal public metadata for offline workflow discovery.
type CatalogEntry struct {
	Source       string   `json:"source"`
	ID           string   `json:"id"`
	Name         string   `json:"name"`
	FullName     string   `json:"full_name,omitempty"`
	Description  string   `json:"description,omitempty"`
	Topics       []string `json:"topics,omitempty"`
	Version      string   `json:"version,omitempty"`
	Versions     []string `json:"versions,omitempty"`
	RepoURL      string   `json:"repo_url,omitempty"`
	Engine       string   `json:"engine"`
	Standardized bool     `json:"standardized,omitempty"`
	Archived     bool     `json:"archived,omitempty"`
	Stars        int      `json:"stars,omitempty"`
}

// CatalogIndex is the persisted lightweight local index for one community source.
type CatalogIndex struct {
	SchemaVersion string         `json:"schema_version"`
	Source        string         `json:"source"`
	CatalogURL    string         `json:"catalog_url,omitempty"`
	RefreshedAt   string         `json:"refreshed_at"`
	Entries       []CatalogEntry `json:"entries"`
}

// SiteWorkflow mirrors the public listWorkflows item without coupling pack to httpapi.
type SiteWorkflow struct {
	WorkflowID       string   `json:"workflow_id"`
	PackID           string   `json:"pack_id"`
	Name             string   `json:"name"`
	Version          string   `json:"version"`
	Upstream         string   `json:"upstream"`
	Engine           string   `json:"engine"`
	Tier             int      `json:"tier"`
	Ready            bool     `json:"ready"`
	OfflineReady     bool     `json:"offline_ready"`
	ReferenceReady   bool     `json:"reference_ready"`
	ReviewOnly       bool     `json:"review_only"`
	DeclaredRoles    []string `json:"declared_roles"`
	ReadinessReasons []string `json:"readiness_reasons"`
}

// SiteMatch records a site workflow sharing an upstream identifier with a community candidate.
type SiteMatch struct {
	WorkflowID string `json:"workflow_id"`
	Version    string `json:"version"`
	SiteStatus string `json:"site_status"`
}

// SearchHit describes one discovered workflow entry without merging sources or versions.
type SearchHit struct {
	Source           string      `json:"source"`
	ID               string      `json:"id"`
	Name             string      `json:"name"`
	Version          string      `json:"version,omitempty"`
	Versions         []string    `json:"versions,omitempty"`
	Upstream         string      `json:"upstream,omitempty"`
	Engine           string      `json:"engine,omitempty"`
	Kind             string      `json:"kind"`
	Installed        bool        `json:"installed"`
	Enabled          bool        `json:"enabled"`
	Ready            bool        `json:"ready"`
	ReviewOnly       bool        `json:"review_only,omitempty"`
	Installable      bool        `json:"installable"`
	SiteStatus       string      `json:"site_status"`
	ReadinessReasons []string    `json:"readiness_reasons,omitempty"`
	SiteMatches      []SiteMatch `json:"site_matches,omitempty"`
	Description      string      `json:"description,omitempty"`
	Topics           []string    `json:"topics,omitempty"`
	RepoURL          string      `json:"repo_url,omitempty"`
	Standardized     bool        `json:"standardized,omitempty"`
	Archived         bool        `json:"archived,omitempty"`
	NextSteps        []string    `json:"next_steps,omitempty"`
	score            int
	stars            int
}

// SourceReport captures per-source availability and match counts for one query.
type SourceReport struct {
	Source      string `json:"source"`
	Status      string `json:"status"`
	Code        string `json:"code,omitempty"`
	Matched     int    `json:"matched_count"`
	Indexed     int    `json:"indexed_count,omitempty"`
	RefreshedAt string `json:"refreshed_at,omitempty"`
	Message     string `json:"message,omitempty"`
}

// SearchReport is the shared model behind both text and JSON search outputs.
type SearchReport struct {
	OK        bool           `json:"ok"`
	Query     string         `json:"query"`
	Offline   bool           `json:"offline"`
	Sources   []SourceReport `json:"sources"`
	Results   []SearchHit    `json:"results"`
	Total     int            `json:"total_matches"`
	NextSteps []string       `json:"next_steps,omitempty"`
}

// ParseSiteWorkflows decodes the authenticated GET /api/v1/workflows/ payload.
func ParseSiteWorkflows(raw []byte) ([]SiteWorkflow, error) {
	var body struct {
		Workflows []SiteWorkflow `json:"workflows"`
	}
	if err := json.Unmarshal(raw, &body); err != nil || body.Workflows == nil {
		return nil, errors.New("invalid site workflows payload")
	}
	return body.Workflows, nil
}

type catalogRelease struct {
	TagName     string `json:"tag_name"`
	PublishedAt string `json:"published_at"`
}

// ParseNFCoreCatalog extracts public metadata from nf-core pipelines.json.
func ParseNFCoreCatalog(raw []byte, catalogURL, refreshedAt string) (CatalogIndex, error) {
	var payload struct {
		RemoteWorkflows []struct {
			Name        string           `json:"name"`
			FullName    string           `json:"full_name"`
			Description string           `json:"description"`
			Topics      []string         `json:"topics"`
			HTMLURL     string           `json:"html_url"`
			Archived    bool             `json:"archived"`
			Stars       int              `json:"stargazers_count"`
			Releases    []catalogRelease `json:"releases"`
		} `json:"remote_workflows"`
	}
	if err := json.Unmarshal(raw, &payload); err != nil || payload.RemoteWorkflows == nil {
		return CatalogIndex{}, errors.New("invalid nf-core catalog payload")
	}
	entries := make([]CatalogEntry, 0, len(payload.RemoteWorkflows))
	seen := map[string]bool{}
	for _, item := range payload.RemoteWorkflows {
		full := strings.TrimSpace(item.FullName)
		name := strings.TrimSpace(item.Name)
		if full == "" && name != "" {
			full = "nf-core/" + name
		}
		if name == "" && full != "" {
			_, name, _ = strings.Cut(full, "/")
		}
		if full == "" || name == "" {
			continue
		}
		latest, versions := pickReleases(item.Releases)
		key := full + "\x00" + latest
		if seen[key] {
			continue
		}
		seen[key] = true
		entries = append(entries, CatalogEntry{
			Source:      SourceNFCore,
			ID:          full,
			Name:        name,
			FullName:    full,
			Description: strings.TrimSpace(item.Description),
			Topics:      cleanTopics(item.Topics),
			Version:     latest,
			Versions:    versions,
			RepoURL:     safeRepoURL(item.HTMLURL, full),
			Engine:      "nextflow",
			Archived:    item.Archived,
			Stars:       item.Stars,
		})
	}
	if len(payload.RemoteWorkflows) > 0 && len(entries) == 0 {
		return CatalogIndex{}, errors.New("nf-core catalog contains no identifiable workflow entries")
	}
	return CatalogIndex{
		SchemaVersion: CatalogIndexSchema,
		Source:        SourceNFCore,
		CatalogURL:    catalogURL,
		RefreshedAt:   refreshedAt,
		Entries:       entries,
	}, nil
}

// ParseSnakemakeCatalog extracts public metadata from snakemake-workflow-catalog data.json.
func ParseSnakemakeCatalog(raw []byte, catalogURL, refreshedAt string) (CatalogIndex, error) {
	type rawEntry struct {
		Name            string           `json:"name"`
		FullName        string           `json:"full_name"`
		Owner           string           `json:"owner"`
		Repo            string           `json:"repo"`
		Description     string           `json:"description"`
		Topics          []string         `json:"topics"`
		HTMLURL         string           `json:"html_url"`
		Stars           int              `json:"stars"`
		StargazersCount int              `json:"stargazers_count"`
		Standardized    bool             `json:"standardized"`
		IsStandardized  bool             `json:"is_standardized"`
		Archived        bool             `json:"archived"`
		LatestRelease   json.RawMessage  `json:"latest_release"`
		Releases        []catalogRelease `json:"releases"`
		TagName         string           `json:"tag_name"`
		Version         string           `json:"version"`
	}
	var items []rawEntry
	if trimmed := bytes.TrimSpace(raw); len(trimmed) > 0 && trimmed[0] == '[' {
		if err := json.Unmarshal(raw, &items); err != nil {
			return CatalogIndex{}, errors.New("invalid snakemake catalog array")
		}
	} else {
		var wrapped struct {
			Workflows []rawEntry `json:"workflows"`
		}
		if err := json.Unmarshal(raw, &wrapped); err != nil || wrapped.Workflows == nil {
			return CatalogIndex{}, errors.New("invalid snakemake catalog payload")
		}
		items = wrapped.Workflows
	}
	entries := make([]CatalogEntry, 0, len(items))
	seen := map[string]bool{}
	for _, item := range items {
		full := strings.TrimSpace(item.FullName)
		if full == "" && strings.TrimSpace(item.Owner) != "" && strings.TrimSpace(item.Repo) != "" {
			full = strings.TrimSpace(item.Owner) + "/" + strings.TrimSpace(item.Repo)
		}
		name := cmp.Or(strings.TrimSpace(item.Name), strings.TrimSpace(item.Repo))
		if name == "" && full != "" {
			if _, tail, ok := strings.Cut(full, "/"); ok {
				name = tail
			} else {
				name = full
			}
		}
		id := full
		if id == "" || !strings.Contains(id, "/") || name == "" {
			continue
		}
		version := extractSnakemakeVersion(item.LatestRelease, item.Releases, item.TagName, item.Version)
		key := id + "\x00" + version
		if seen[key] {
			continue
		}
		seen[key] = true
		entries = append(entries, CatalogEntry{
			Source:       SourceSnakemake,
			ID:           id,
			Name:         name,
			FullName:     full,
			Description:  strings.TrimSpace(item.Description),
			Topics:       cleanTopics(item.Topics),
			Version:      version,
			RepoURL:      safeRepoURL(item.HTMLURL, full),
			Engine:       "snakemake",
			Standardized: item.Standardized || item.IsStandardized,
			Archived:     item.Archived,
			Stars:        max(item.Stars, item.StargazersCount),
		})
	}
	if len(items) > 0 && len(entries) == 0 {
		return CatalogIndex{}, errors.New("snakemake catalog contains no identifiable workflow entries")
	}
	return CatalogIndex{
		SchemaVersion: CatalogIndexSchema,
		Source:        SourceSnakemake,
		CatalogURL:    catalogURL,
		RefreshedAt:   refreshedAt,
		Entries:       entries,
	}, nil
}

// ParseCatalogIndex validates and loads a persisted lightweight local index.
func ParseCatalogIndex(raw []byte, expectedSource string) (CatalogIndex, error) {
	var idx CatalogIndex
	if err := json.Unmarshal(raw, &idx); err != nil || idx.SchemaVersion != CatalogIndexSchema || idx.Source != expectedSource || idx.Entries == nil {
		return CatalogIndex{}, errors.New("invalid local catalog index")
	}
	for i := range idx.Entries {
		idx.Entries[i].Source = expectedSource
	}
	return idx, nil
}

func pickReleases(releases []catalogRelease) (string, []string) {
	type tagged struct {
		tag string
		ts  time.Time
		has bool
		pos int
	}
	var stable []tagged
	seen := map[string]bool{}
	for i, r := range releases {
		tag := strings.TrimSpace(r.TagName)
		if tag == "" || strings.EqualFold(tag, "dev") || seen[tag] {
			continue
		}
		seen[tag] = true
		ts, err := time.Parse(time.RFC3339, strings.TrimSpace(r.PublishedAt))
		stable = append(stable, tagged{tag: tag, ts: ts, has: err == nil, pos: i})
	}
	if len(stable) == 0 {
		return "", nil
	}
	slices.SortStableFunc(stable, func(a, b tagged) int {
		if a.has && b.has && !a.ts.Equal(b.ts) {
			if a.ts.After(b.ts) {
				return -1
			}
			return 1
		}
		if a.has != b.has {
			if a.has {
				return -1
			}
			return 1
		}
		return cmp.Compare(a.pos, b.pos)
	})
	limit := min(len(stable), 10)
	versions := make([]string, limit)
	for i := range limit {
		versions[i] = stable[i].tag
	}
	return stable[0].tag, versions
}

func extractSnakemakeVersion(latestRaw json.RawMessage, releases []catalogRelease, tagName, version string) string {
	if s := strings.TrimSpace(string(latestRaw)); s != "" && s != "null" {
		var strVal string
		if json.Unmarshal(latestRaw, &strVal) == nil && strings.TrimSpace(strVal) != "" {
			return strings.TrimSpace(strVal)
		}
		var obj catalogRelease
		if json.Unmarshal(latestRaw, &obj) == nil && strings.TrimSpace(obj.TagName) != "" {
			return strings.TrimSpace(obj.TagName)
		}
	}
	if tag, _ := pickReleases(releases); tag != "" {
		return tag
	}
	return cmp.Or(strings.TrimSpace(tagName), strings.TrimSpace(version))
}

func cleanTopics(raw []string) []string {
	out := make([]string, 0, len(raw))
	seen := map[string]bool{}
	for _, topic := range raw {
		t := strings.TrimSpace(topic)
		if t == "" || seen[strings.ToLower(t)] {
			continue
		}
		seen[strings.ToLower(t)] = true
		out = append(out, t)
	}
	return out
}

func safeRepoURL(raw, fullName string) string {
	raw = strings.TrimSpace(raw)
	if strings.HasPrefix(raw, "https://") && !strings.ContainsAny(raw, "@\r\n") {
		return raw
	}
	if strings.Count(fullName, "/") == 1 && !strings.ContainsAny(fullName, " \t\r\n@") {
		return "https://github.com/" + fullName
	}
	return ""
}

// canonicalRepoKey normalizes repo case and GitHub URL/suffix wrappers while
// preserving full owner namespace and hyphens/underscores/dots for upstream matching.
func canonicalRepoKey(raw string) string {
	s := strings.TrimSpace(raw)
	if s == "" {
		return ""
	}
	lower := strings.ToLower(s)
	lower = strings.TrimPrefix(lower, "https://github.com/")
	lower = strings.TrimPrefix(lower, "http://github.com/")
	lower = strings.TrimSuffix(lower, ".git")
	return strings.Trim(lower, "/")
}

// ValidateSearchQuery checks query length and control characters before matching.
func ValidateSearchQuery(raw string) (string, error) {
	q := strings.TrimSpace(raw)
	if q == "" || len(q) > 256 {
		return "", errors.New("search query must be 1 to 256 non-whitespace characters")
	}
	for _, r := range q {
		if r < 0x20 || r == 0x7f {
			return "", errors.New("search query contains control characters")
		}
	}
	return q, nil
}

// NormalizeSearch produces a separator-folded phrase and a compact alphanumeric token
// so equivalent forms like "RNA-seq" and "rnaseq" match symmetrically.
func NormalizeSearch(s string) (folded, compact string) {
	var fb, cb strings.Builder
	needSpace := false
	for _, r := range strings.ToLower(s) {
		switch {
		case unicode.IsLetter(r) || unicode.IsDigit(r):
			if needSpace && fb.Len() > 0 {
				fb.WriteByte(' ')
			}
			needSpace = false
			fb.WriteRune(r)
			cb.WriteRune(r)
		case r == '-' || r == '_' || r == '/' || r == '.' || r == ':' || r == '&' || unicode.IsSpace(r):
			needSpace = true
		default:
			needSpace = true
		}
	}
	return fb.String(), cb.String()
}

type queryMatcher struct {
	rawWords []queryWord
	fullFold string
	fullComp string
}

type queryWord struct {
	lower, fold, comp string
	hasSlash          bool
}

type weightedField struct {
	text         string
	exact, pref  int
	substr       int
	primaryGroup bool
}

func newQueryMatcher(query string) queryMatcher {
	raw := strings.Fields(query)
	words := make([]queryWord, 0, len(raw))
	for _, w := range raw {
		f, c := NormalizeSearch(w)
		words = append(words, queryWord{
			lower:    strings.ToLower(w),
			fold:     f,
			comp:     c,
			hasSlash: strings.Contains(w, "/"),
		})
	}
	ff, fc := NormalizeSearch(query)
	return queryMatcher{rawWords: words, fullFold: ff, fullComp: fc}
}

func (m queryMatcher) match(fields []weightedField) (int, bool) {
	if len(m.rawWords) == 0 {
		return 0, false
	}
	type prepared struct {
		lower, fold, comp string
		weightedField
	}
	prep := make([]prepared, 0, len(fields))
	for _, f := range fields {
		if strings.TrimSpace(f.text) == "" {
			continue
		}
		fl, fc := NormalizeSearch(f.text)
		prep = append(prep, prepared{
			lower:         strings.ToLower(f.text),
			fold:          fl,
			comp:          fc,
			weightedField: f,
		})
	}
	total := 0
	for _, w := range m.rawWords {
		best := -1
		for _, f := range prep {
			var pts int
			switch {
			case f.lower == w.lower || (w.comp != "" && !w.hasSlash && f.comp == w.comp):
				pts = f.exact
			case w.hasSlash && strings.HasPrefix(f.lower, w.lower):
				pts = f.pref
			case !w.hasSlash && ((w.fold != "" && strings.HasPrefix(f.fold, w.fold)) || (w.comp != "" && strings.HasPrefix(f.comp, w.comp))):
				pts = f.pref
			case strings.Contains(f.lower, w.lower) || (!w.hasSlash && ((w.fold != "" && strings.Contains(f.fold, w.fold)) || (w.comp != "" && strings.Contains(f.comp, w.comp)))):
				pts = f.substr
			default:
				continue
			}
			if pts > best {
				best = pts
			}
		}
		if best < 0 {
			return 0, false
		}
		total += best
	}
	for _, f := range prep {
		if !f.primaryGroup {
			continue
		}
		if (m.fullComp != "" && f.comp == m.fullComp) || (m.fullFold != "" && f.fold == m.fullFold) {
			total += 2500
			break
		}
		if (m.fullComp != "" && strings.Contains(f.comp, m.fullComp)) || (m.fullFold != "" && strings.Contains(f.fold, m.fullFold)) {
			total += 1200
			break
		}
	}
	return total, true
}

// SearchInput carries already-loaded local site and cached community catalog data.
type SearchInput struct {
	Query       string
	Offline     bool
	Limit       int
	SiteOK      bool
	SiteReport  SourceReport
	SiteFlows   []SiteWorkflow
	Catalogs    map[string]CatalogIndex
	CatalogErrs map[string]SourceReport
	Selected    []string
}

// SearchCatalog matches and ranks workflows across site and cached community catalogs
// without merging sources/versions or falsely flagging source candidates as installable.
func SearchCatalog(in SearchInput) SearchReport {
	matcher := newQueryMatcher(in.Query)
	report := SearchReport{
		OK:      true,
		Query:   in.Query,
		Offline: in.Offline,
		Sources: make([]SourceReport, 0, len(in.Selected)),
		Results: []SearchHit{},
	}

	siteByUpstream := map[string][]SiteMatch{}
	var allHits []SearchHit

	selected := func(src string) bool {
		return slices.Contains(in.Selected, src)
	}

	if in.SiteOK {
		for _, w := range in.SiteFlows {
			hit := buildSiteHit(w)
			if w.Upstream != "" {
				if key := canonicalRepoKey(w.Upstream); key != "" {
					siteByUpstream[key] = append(siteByUpstream[key], SiteMatch{
						WorkflowID: hit.ID,
						Version:    hit.Version,
						SiteStatus: hit.SiteStatus,
					})
				}
			}
			if !selected(SourceSite) {
				continue
			}
			fields := siteFields(w)
			if score, ok := matcher.match(fields); ok {
				hit.score += score
				allHits = append(allHits, hit)
			}
		}
	}

	for _, src := range in.Selected {
		if src == SourceSite {
			sr := in.SiteReport
			sr.Source = SourceSite
			if in.SiteOK {
				sr.Indexed = len(in.SiteFlows)
				sr.Matched = countBySource(allHits, SourceSite)
				if sr.Matched > 0 {
					sr.Status = "ok"
				} else {
					sr.Status = "no_match"
					sr.Message = "no matching workflows registered on this site"
				}
			}
			report.Sources = append(report.Sources, sr)
			continue
		}
		if errRep, failed := in.CatalogErrs[src]; failed {
			errRep.Source = src
			report.Sources = append(report.Sources, errRep)
			continue
		}
		idx, ok := in.Catalogs[src]
		if !ok {
			report.Sources = append(report.Sources, SourceReport{
				Source:  src,
				Status:  "unrefreshed",
				Message: fmt.Sprintf("local %s index has not been refreshed; run: helixweave pack refresh --source %s", src, src),
			})
			continue
		}
		matched := 0
		for _, entry := range idx.Entries {
			score, ok := matcher.match(communityFields(entry))
			if !ok {
				continue
			}
			matched++
			hit := buildCommunityHit(entry, in.SiteOK, siteByUpstream)
			hit.score += score
			allHits = append(allHits, hit)
		}
		status := "no_match"
		msg := fmt.Sprintf("no matching workflows in cached %s catalog", src)
		if matched > 0 {
			status = "ok"
			msg = ""
		}
		report.Sources = append(report.Sources, SourceReport{
			Source:      src,
			Status:      status,
			Matched:     matched,
			Indexed:     len(idx.Entries),
			RefreshedAt: idx.RefreshedAt,
			Message:     msg,
		})
	}

	slices.SortStableFunc(allHits, func(a, b SearchHit) int {
		if c := cmp.Compare(b.score, a.score); c != 0 {
			return c
		}
		if c := cmp.Compare(b.stars, a.stars); c != 0 {
			return c
		}
		if c := cmp.Compare(sourceRank(a.Source), sourceRank(b.Source)); c != 0 {
			return c
		}
		if c := cmp.Compare(a.ID, b.ID); c != 0 {
			return c
		}
		if c := cmp.Compare(b.Version, a.Version); c != 0 {
			return c
		}
		return cmp.Compare(a.Name, b.Name)
	})

	report.Total = len(allHits)
	if in.Limit > 0 && len(allHits) > in.Limit {
		allHits = allHits[:in.Limit]
	}
	report.Results = allHits
	report.NextSteps = overallNextSteps(report.Sources, report.Total)
	return report
}

func sourceRank(src string) int {
	switch src {
	case SourceSite:
		return 0
	case SourceNFCore:
		return 1
	case SourceSnakemake:
		return 2
	default:
		return 3
	}
}

func countBySource(hits []SearchHit, src string) int {
	n := 0
	for _, h := range hits {
		if h.Source == src {
			n++
		}
	}
	return n
}

func buildSiteHit(w SiteWorkflow) SearchHit {
	id := cmp.Or(w.WorkflowID, w.PackID)
	readOnly := slices.Contains(w.ReadinessReasons, "PACK_READ_ONLY")
	hit := SearchHit{
		Source:           SourceSite,
		ID:               id,
		Name:             w.Name,
		Version:          w.Version,
		Upstream:         w.Upstream,
		Engine:           w.Engine,
		Kind:             "pack",
		Installed:        true,
		Enabled:          !readOnly,
		Ready:            !readOnly && w.Ready,
		ReviewOnly:       w.ReviewOnly,
		Installable:      false,
		ReadinessReasons: slices.Clone(w.ReadinessReasons),
	}
	switch {
	case readOnly:
		hit.SiteStatus = "installed_readonly"
		hit.score = 80000
		hit.NextSteps = []string{fmt.Sprintf("Inspect schema: helixweave pack schema %s --json", id)}
		if w.ReviewOnly {
			hit.NextSteps = append(hit.NextSteps, "Review-only declaration; select or adapt an execution Pack to run.")
		} else if w.Engine == "nextflow" && w.Tier == 1 {
			hit.NextSteps = append(hit.NextSteps, "Enable on site (admin): helixweave pack install <PACK_DIR> --config <site.json>")
		} else {
			hit.NextSteps = append(hit.NextSteps,
				fmt.Sprintf("Read-only registration cannot be promoted directly by add-execution (READ_ONLY_PACK); review and remove it first: helixweave pack disable %s --config <site.json> --out <new-site.json>", id),
				"Then preview or add execution against the updated config: helixweave pack add-execution <entry.json> --config <new-site.json> --version <ver> --lock-sha256 <sha256>",
			)
		}
	case w.Ready:
		hit.SiteStatus = "enabled_ready"
		hit.score = 100000
		hit.NextSteps = []string{
			fmt.Sprintf("Inspect schema: helixweave pack schema %s --json", id),
			fmt.Sprintf("Inspect draft: helixweave draft get %s --json", id),
			fmt.Sprintf("Validate inputs: helixweave validate %s --file <req.json> --json", id),
		}
	default:
		hit.SiteStatus = "enabled_unready"
		hit.score = 90000
		hit.NextSteps = []string{
			fmt.Sprintf("Inspect schema: helixweave pack schema %s --json", id),
			fmt.Sprintf("Author draft: helixweave draft get %s --json", id),
		}
		if slices.Contains(w.ReadinessReasons, "REFERENCE_UNAVAILABLE") {
			hit.NextSteps = append(hit.NextSteps, fmt.Sprintf("Check references (independent of Pack search): helixweave ref list %s --json", id))
		}
		if slices.Contains(w.ReadinessReasons, "RUNTIME_UNAVAILABLE") || slices.Contains(w.ReadinessReasons, "ISOLATION_UNAVAILABLE") {
			hit.NextSteps = append(hit.NextSteps, "Site administrator must resolve runtime/container or isolation readiness before running.")
		}
	}
	return hit
}

func buildCommunityHit(entry CatalogEntry, siteOK bool, siteByUpstream map[string][]SiteMatch) SearchHit {
	hit := SearchHit{
		Source:       entry.Source,
		ID:           entry.ID,
		Name:         entry.Name,
		Version:      entry.Version,
		Versions:     slices.Clone(entry.Versions),
		Upstream:     entry.FullName,
		Engine:       entry.Engine,
		Kind:         "upstream_source",
		Installed:    false,
		Enabled:      false,
		Ready:        false,
		Installable:  false, // Pure upstream source metadata never asserts an installable adapted Pack.
		Description:  entry.Description,
		Topics:       slices.Clone(entry.Topics),
		RepoURL:      entry.RepoURL,
		Standardized: entry.Standardized,
		Archived:     entry.Archived,
		stars:        entry.Stars,
	}
	if !entry.Archived {
		hit.score += 1000
		if entry.Standardized {
			hit.score += 200
		}
	}
	switch {
	case !siteOK:
		hit.SiteStatus = "unknown"
	default:
		key := canonicalRepoKey(cmp.Or(entry.FullName, entry.ID))
		if matches := siteByUpstream[key]; key != "" && len(matches) > 0 {
			hit.SiteStatus = "site_adapted"
			hit.SiteMatches = slices.Clone(matches)
		} else {
			hit.SiteStatus = "not_installed"
		}
	}
	if entry.RepoURL != "" {
		hit.NextSteps = append(hit.NextSteps, "View upstream source: "+entry.RepoURL)
	}
	hit.NextSteps = append(hit.NextSteps,
		"Manual adaptation from a local checkout: helixweave pack scaffold <LOCAL_SOURCE> --out <NEWDIR>",
		"Then compile & install/register: helixweave pack compile <NEWDIR> --write",
	)
	return hit
}

func siteFields(w SiteWorkflow) []weightedField {
	fields := []weightedField{
		{w.WorkflowID, 5000, 2000, 1000, true},
		{w.Name, 5000, 2000, 1000, true},
		{w.Upstream, 5000, 2000, 1000, true},
		{w.Engine, 500, 300, 200, false},
	}
	for _, role := range w.DeclaredRoles {
		fields = append(fields, weightedField{role, 500, 300, 200, false})
	}
	return fields
}

func communityFields(e CatalogEntry) []weightedField {
	fields := []weightedField{
		{e.ID, 5000, 2000, 1000, true},
		{e.FullName, 5000, 2000, 1000, true},
		{e.Name, 5000, 2000, 1000, true},
		{e.Engine, 500, 300, 200, false},
		{e.Description, 100, 100, 100, false},
	}
	for _, topic := range e.Topics {
		fields = append(fields, weightedField{topic, 500, 300, 200, true})
	}
	return fields
}

func overallNextSteps(sources []SourceReport, total int) []string {
	var steps []string
	var unrefreshed []string
	for _, s := range sources {
		if s.Status == "unrefreshed" && (s.Source == SourceNFCore || s.Source == SourceSnakemake) {
			unrefreshed = append(unrefreshed, s.Source)
		}
	}
	if len(unrefreshed) > 0 {
		steps = append(steps, "Refresh community catalog cache: helixweave pack refresh")
	}
	if total == 0 {
		steps = append(steps,
			"Create a Pack from a local or lab-built workflow: helixweave pack scaffold <SOURCE> --out <NEWDIR>",
			"Compile a local Pack draft: helixweave pack compile <PACK_DIR> --write",
			"Install a Standard Nextflow Pack: helixweave init <SITE_DIR> --pack <PACK_DIR> --config <site.json> (or helixweave pack install <PACK_DIR> --config <site.json>)",
			"Register a read-only or custom/Snakemake Pack: helixweave pack import <PACK_DIR> --config <site.json> --lock-sha256 <SHA256>",
		)
	}
	return steps
}
