// Opt in with live.json only for an approved, small local test case.
package main

import (
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestEncodeSiteDelivery(t *testing.T) {
	dir, bin := os.Getenv("HELIXWEAVE_ENCODE_CASE"), os.Getenv("HELIXWEAVE_BIN")
	if !filepath.IsAbs(dir) || !filepath.IsAbs(bin) {
		t.Fatal("set HELIXWEAVE_ENCODE_CASE and HELIXWEAVE_BIN to absolute paths")
	}
	samtools, err := exec.LookPath("samtools")
	requireOK(t, err)
	files, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = files.Close() }()
	var entry executionSettings
	var c fixtureCase
	requireOK(t, readFixtureJSON(files, "entry.json", &entry))
	requireOK(t, readFixtureJSON(files, "reference.json", &c.Reference))
	requireOK(t, readFixtureJSON(files, "inputs.json", &c.Inputs))
	var profile runner.Site
	requireOK(t, loadConfig(entry.SiteProfile, &profile))
	if profile.Runtime != "local" || profile.Engine != "snakemake" {
		t.Fatal("expected a local Snakemake profile")
	}
	root, err := openReference(entry.PackDir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Load(root, entry.PackLockSHA256)
	requireOK(t, err)
	if a.ID() != "encode-chipseq" || !a.FileOutputs() {
		t.Fatal("expected the ENCODE site copy")
	}

	// Exercise the actual add-execution path on an isolated, stopped site.
	// The default workflow gets no access to the ENCODE reference.
	first, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := prepareService(t, t.Context(), bin, first, 0, func(d *deployment) {
		d.TemporaryCI = false
		d.ReferenceRevisions, d.Reference = []string{}, c.Reference
		d.Volumes[safefs.Reference] = filepath.Join(dir, "reference")
		d.ScanRoots["intake"] = filepath.Join(dir, "intake")
	})
	candidate := filepath.Join(t.TempDir(), "candidate.json")
	requireOK(t, exec.CommandContext(t.Context(), bin, "pack", "add-execution", filepath.Join(dir, "entry.json"),
		"--config", s.cfg, "--version", a.Version(), "--lock-sha256", entry.PackLockSHA256, "--out", candidate, "--json").Run())
	requireOK(t, os.Rename(candidate, s.cfg))
	s.restart()
	defer s.stop()
	t.Log("add-execution and service startup passed")
	id, owners := planEncode(t, s, c, a)
	base := "runs/" + id + "/"
	s.request("POST", base+"start", initialTrace(), false, 200)
	st := waitTrace(t, s, id, "succeeded")
	attempt := st["last_attempt_id"].(string)
	var receipt runner.Reconciliation
	requireOK(t, loadConfig(filepath.Join(s.volumes[safefs.Database], "locks", id, "executions", attempt, "exit"), &receipt))
	if receipt.Exit == nil || *receipt.Exit != 0 || !receipt.Drained || !receipt.InventoryComplete ||
		len(receipt.Snakemake) != len(owners) || st["resume_eligible"] != false {
		t.Fatal("missing execution evidence or unexpected resume capability")
	}
	t.Log("engine exit 0, drained, named completions", len(owners), "resume disabled")

	// Count mapped records independently of the native idxstats parser.
	work := filepath.Join(s.volumes[safefs.Work], base, "cache/launch", attempt)
	var params record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, work, "plan/params.json")), &params))
	mapped := make([]string, len(owners))
	for i := range owners {
		token := fmt.Sprintf("s%06d", i+1)
		if _, ok := receipt.Snakemake["qc/"+token+".mito_fraction.tsv"]; !ok {
			t.Fatal("no current completion", token)
		}
		bam := filepath.Join(work, ".encode/native", token, "02_align", fmt.Sprintf("%s.mapq%v.bam", token, params["mapq"]))
		out, err := exec.CommandContext(t.Context(), samtools, "view", "-c", "-F", "4", bam).Output()
		requireOK(t, err)
		mapped[i] = strings.TrimSpace(string(out))
	}
	gen := st["current_generation_id"].(string)
	g := filepath.Join(s.volumes[safefs.Bundle], base, "generations", gen)
	requireOK(t, exec.CommandContext(t.Context(), bin, "bundle", "verify", g, "--json").Run())
	verifyEncodeDownloads(t, s, base, gen, work, owners, mapped, params["blacklist_mode"] == "analysis")
	s.stop()
	s.restart()
	t.Log("bundle verified, rereading the same generation after service restart")
	verifyEncodeDownloads(t, s, base, gen, work, owners, mapped, params["blacklist_mode"] == "analysis")
}
