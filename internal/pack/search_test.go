package pack

import (
	"slices"
	"strings"
	"testing"
)

func TestSearchCatalogRules(t *testing.T) {
	nfRaw := []byte(`{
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
	        {"tag_name": "3.26.0", "published_at": "2025-10-01T00:00:00Z"},
	        {"tag_name": "3.28.0", "published_at": "2026-06-01T00:00:00Z"}
	      ]
	    },
	    {
	      "name": "chipseq",
	      "full_name": "nf-core/chipseq",
	      "description": "ChIP-seq peak calling",
	      "topics": ["chip-seq"],
	      "archived": true,
	      "stargazers_count": 500,
	      "releases": [{"tag_name": "2.1.0", "published_at": "2024-05-01T00:00:00Z"}]
	    }
	  ]
	}`)
	nfIdx, err := ParseNFCoreCatalog(nfRaw, DefaultNFCoreCatalogURL, "2026-12-18T00:00:00Z")
	if err != nil {
		t.Fatal(err)
	}
	if len(nfIdx.Entries) != 2 || nfIdx.Entries[0].Version != "3.28.0" || !slices.Equal(nfIdx.Entries[0].Versions, []string{"3.28.0", "3.26.0"}) {
		t.Fatalf("unexpected nf-core parse: %+v", nfIdx)
	}

	smRaw := []byte(`[
	  {
	    "full_name": "snakemake-workflows/rna-seq-star-deseq2",
	    "description": "RNA-Seq workflow with STAR and DESeq2",
	    "topics": ["rna-seq"],
	    "stars": 140,
	    "standardized": true,
	    "latest_release": {"tag_name": "v1.2.0"}
	  },
	  {
	    "full_name": "lab-org/rnaseq",
	    "description": "Custom rnaseq repo without release tag",
	    "topics": ["rnaseq"],
	    "standardized": false,
	    "latest_release": null
	  }
	]`)
	smIdx, err := ParseSnakemakeCatalog(smRaw, DefaultSnakemakeCatalogURL, "2026-12-18T00:00:00Z")
	if err != nil {
		t.Fatal(err)
	}
	if len(smIdx.Entries) != 2 || smIdx.Entries[0].Version != "v1.2.0" || smIdx.Entries[1].Version != "" {
		t.Fatalf("unexpected snakemake parse: %+v", smIdx)
	}

	siteFlows := []SiteWorkflow{
		{
			WorkflowID:       "bulk-rnaseq",
			Name:             "Bulk RNA-seq",
			Version:          "1.0.0-alpha.4.execution.3.images.1",
			Upstream:         "nf-core/rnaseq",
			Engine:           "nextflow",
			Tier:             1,
			Ready:            false,
			ReadinessReasons: []string{"REFERENCE_UNAVAILABLE"},
			DeclaredRoles:    []string{"salmon_gene_counts"},
		},
		{
			WorkflowID:       "rnaseq-preview",
			Name:             "rnaseq",
			Version:          "0.9.0",
			Upstream:         "nf-core/rnaseq",
			Engine:           "nextflow",
			Tier:             1,
			ReviewOnly:       true,
			ReadinessReasons: []string{"PACK_READ_ONLY"},
		},
	}

	for _, query := range []string{"RNA-seq", "rnaseq"} {
		t.Run(query, func(t *testing.T) {
			rep := SearchCatalog(SearchInput{
				Query:     query,
				SiteOK:    true,
				SiteFlows: siteFlows,
				Catalogs: map[string]CatalogIndex{
					SourceNFCore:    nfIdx,
					SourceSnakemake: smIdx,
				},
				Selected: []string{SourceSite, SourceNFCore, SourceSnakemake},
			})
			if rep.Total != 5 || len(rep.Results) != 5 {
				t.Fatalf("expected 5 unmerged hits across 3 sources, got %d: %+v", rep.Total, rep.Results)
			}
			// Local-first: enabled site workflow, then readonly site workflow, then community.
			if rep.Results[0].Source != SourceSite || rep.Results[0].ID != "bulk-rnaseq" || rep.Results[0].SiteStatus != "enabled_unready" {
				t.Fatalf("expected enabled site first: %+v", rep.Results[0])
			}
			if rep.Results[1].Source != SourceSite || rep.Results[1].ID != "rnaseq-preview" || rep.Results[1].SiteStatus != "installed_readonly" {
				t.Fatalf("expected readonly site second: %+v", rep.Results[1])
			}
			// Community entries keep distinct versions, never merge with site, and never claim installable=true.
			var sawNFCore, sawSmRelease, sawSmUntagged bool
			for _, hit := range rep.Results[2:] {
				if hit.Source == SourceSite {
					t.Fatalf("unexpected site entry after community: %+v", hit)
				}
				if hit.Installable || hit.Kind != "upstream_source" {
					t.Fatalf("source candidate falsely marked installable: %+v", hit)
				}
				switch hit.ID {
				case "nf-core/rnaseq":
					sawNFCore = true
					if hit.Version != "3.28.0" || hit.SiteStatus != "site_adapted" || len(hit.SiteMatches) != 2 {
						t.Fatalf("expected upstream version 3.28.0 + 2 site matches, got %+v", hit)
					}
				case "snakemake-workflows/rna-seq-star-deseq2":
					sawSmRelease = true
					if hit.Version != "v1.2.0" || hit.SiteStatus != "not_installed" {
						t.Fatalf("unexpected snakemake hit: %+v", hit)
					}
				case "lab-org/rnaseq":
					sawSmUntagged = true
					if hit.Version != "" || hit.SiteStatus != "not_installed" {
						t.Fatalf("unexpected untagged snakemake hit: %+v", hit)
					}
				}
			}
			if !sawNFCore || !sawSmRelease || !sawSmUntagged {
				t.Fatalf("missing community hits: nf=%t sm=%t untagged=%t", sawNFCore, sawSmRelease, sawSmUntagged)
			}
		})
	}
}

func TestSearchCatalogPartialAndInvalidCatalogs(t *testing.T) {
	if _, err := ParseNFCoreCatalog([]byte(`{"workflows":[]}`), "", "now"); err == nil {
		t.Fatal("accepted non-nf-core JSON")
	}
	if _, err := ParseSnakemakeCatalog([]byte(`{"remote_workflows":[]}`), "", "now"); err == nil {
		t.Fatal("accepted non-snakemake JSON")
	}
	if _, err := ValidateSearchQuery("   "); err == nil {
		t.Fatal("accepted whitespace query")
	}
	if _, err := ValidateSearchQuery("bad\x00query"); err == nil {
		t.Fatal("accepted control character query")
	}

	rep := SearchCatalog(SearchInput{
		Query:   "nonexistent-pipeline",
		Offline: true,
		SiteOK:  false,
		SiteReport: SourceReport{
			Source:  SourceSite,
			Status:  "unrefreshed",
			Message: "offline mode skipped site query",
		},
		CatalogErrs: map[string]SourceReport{
			SourceSnakemake: {
				Source:  SourceSnakemake,
				Status:  "unreachable",
				Code:    "INVALID_CACHE",
				Message: "cached catalog unreadable",
			},
		},
		Catalogs: map[string]CatalogIndex{}, // nf-core omitted -> unrefreshed
		Selected: []string{SourceSite, SourceNFCore, SourceSnakemake},
	})
	if rep.Total != 0 || len(rep.NextSteps) == 0 {
		t.Fatalf("expected 0 matches with local/self-built next steps: %+v", rep)
	}
	if rep.Sources[0].Status != "unrefreshed" || rep.Sources[1].Status != "unrefreshed" || rep.Sources[2].Status != "unreachable" {
		t.Fatalf("unexpected source statuses: %+v", rep.Sources)
	}
}

func TestSearchCatalogReviewRegressions(t *testing.T) {
	// 1. Repository upstream association preserves full namespace and separators.
	smIdx, err := ParseSnakemakeCatalog([]byte(`[
		{"full_name": "lab/rna-seq", "latest_release": "v2"},
		{"full_name": "lab/rnaseq", "latest_release": "v5"}
	]`), DefaultSnakemakeCatalogURL, "2026-12-18T00:00:00Z")
	if err != nil {
		t.Fatal(err)
	}
	site := []SiteWorkflow{
		{
			WorkflowID: "lab-rna",
			Name:       "RNA-seq",
			Version:    "1.0.0",
			Upstream:   "lab/rna-seq",
			Engine:     "snakemake",
			Tier:       1,
			Ready:      true,
		},
		{
			WorkflowID:       "sample-count",
			Name:             "Sample fragment count",
			Version:          "1.0.0",
			Upstream:         "sample-count-fixture",
			Engine:           "custom",
			Tier:             2,
			ReviewOnly:       false,
			ReadinessReasons: []string{"PACK_READ_ONLY"},
		},
	}
	exactRep := SearchCatalog(SearchInput{
		Query:     "lab/rnaseq",
		SiteOK:    true,
		SiteFlows: site,
		Catalogs:  map[string]CatalogIndex{SourceSnakemake: smIdx},
		Selected:  []string{SourceSite, SourceSnakemake},
	})
	if exactRep.Total != 1 || exactRep.Results[0].ID != "lab/rnaseq" || exactRep.Results[0].SiteStatus != "not_installed" || len(exactRep.Results[0].SiteMatches) != 0 {
		t.Fatalf("lab/rnaseq falsely associated with lab/rna-seq: %+v", exactRep.Results)
	}
	hyphenRep := SearchCatalog(SearchInput{
		Query:     "lab/rna-seq",
		SiteOK:    true,
		SiteFlows: site,
		Catalogs:  map[string]CatalogIndex{SourceSnakemake: smIdx},
		Selected:  []string{SourceSite, SourceSnakemake},
	})
	if hyphenRep.Total != 2 || hyphenRep.Results[1].ID != "lab/rna-seq" || hyphenRep.Results[1].SiteStatus != "site_adapted" || len(hyphenRep.Results[1].SiteMatches) != 1 {
		t.Fatalf("expected lab/rna-seq site_adapted match: %+v", hyphenRep.Results)
	}

	// 2. Custom/non-Tier1 PACK_READ_ONLY guides admin through pack disable before pack add-execution.
	roRep := SearchCatalog(SearchInput{
		Query:     "sample-count",
		SiteOK:    true,
		SiteFlows: site,
		Selected:  []string{SourceSite},
	})
	if roRep.Total != 1 || roRep.Results[0].SiteStatus != "installed_readonly" {
		t.Fatalf("unexpected read-only hit: %+v", roRep)
	}
	steps := roRep.Results[0].NextSteps
	if len(steps) < 3 || !strings.Contains(steps[1], "pack disable sample-count") || !strings.Contains(steps[1], "--out") ||
		!strings.Contains(steps[2], "pack add-execution") || !strings.Contains(steps[2], "--config <new-site.json>") {
		t.Fatalf("read-only next steps missing disable-before-add-execution guidance: %v", steps)
	}

	// 3. Non-empty community payloads containing zero identifiable workflow entries fail validation.
	if _, err := ParseNFCoreCatalog([]byte(`{"remote_workflows":[{"topics":["rnaseq"]}]}`), DefaultNFCoreCatalogURL, "now"); err == nil {
		t.Fatal("expected ParseNFCoreCatalog error for unidentified non-empty remote_workflows")
	}
	for _, badSM := range []string{
		`[{"topics":["rnaseq"]}]`,
		`[{"name":"rnaseq","topics":["rnaseq"]}]`,
		`{"workflows":[{"topics":["rnaseq"]}]}`,
	} {
		if _, err := ParseSnakemakeCatalog([]byte(badSM), DefaultSnakemakeCatalogURL, "now"); err == nil {
			t.Fatalf("expected ParseSnakemakeCatalog error for %s", badSM)
		}
	}
}
