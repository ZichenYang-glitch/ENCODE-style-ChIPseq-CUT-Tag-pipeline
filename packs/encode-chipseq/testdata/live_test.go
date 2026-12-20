// Opt in with live.json only for an approved, small local test case.
package main

import (
	"encoding/csv"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
	"time"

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
	// Whole-genome CPM can exceed the trace fixture's 50-second limit
	// even with a small intake. Stop immediately on any terminal failure.
	var st record
	for end := time.Now().Add(20 * time.Minute); ; time.Sleep(time.Second) {
		st = s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
		switch st["state"] {
		case "failed", "retryable", "verification_failed":
			t.Fatal("ENCODE run", st["state"])
		}
		if st["state"] == "succeeded" {
			break
		}
		if time.Now().After(end) {
			t.Fatal("ENCODE timeout", st["state"])
		}
	}
	attempt := st["last_attempt_id"].(string)
	var receipt runner.Reconciliation
	requireOK(t, loadConfig(filepath.Join(s.volumes[safefs.Database], "locks", id, "executions", attempt, "exit"), &receipt))
	if receipt.Exit == nil || *receipt.Exit != 0 || !receipt.Drained || !receipt.InventoryComplete ||
		st["resume_eligible"] != false {
		t.Fatal("missing execution evidence or unexpected resume capability")
	}
	t.Log("engine exit 0, drained, named completions", len(receipt.Snakemake), "resume disabled")

	// Count mapped records independently of the native idxstats parser.
	work := filepath.Join(s.volumes[safefs.Work], base, "cache/launch", attempt)
	var params record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, work, "plan/params.json")), &params))
	mapped := make([]string, len(owners))
	filtered := params["blacklist_mode"] == "analysis"
	native := "native"
	if filtered {
		native += "/analysis_filtered"
	}
	samples := map[string]record{}
	for _, v := range c.Inputs.(record)["samples"].([]any) {
		sample := v.(record)
		samples[sample["sample_id"].(string)] = sample
	}
	extra := map[string]encodeDownload{}
	for i, owner := range owners {
		token := fmt.Sprintf("s%06d", i+1)
		if _, ok := receipt.Snakemake["qc/"+token+".mito_fraction.tsv"]; !ok {
			t.Fatal("no current completion", token)
		}
		bam := filepath.Join(work, ".encode/native", token, "02_align", fmt.Sprintf("%s.mapq%v.bam", token, params["mapq"]))
		out, err := exec.CommandContext(t.Context(), samtools, "view", "-c", "-F", "4", bam).Output()
		requireOK(t, err)
		mapped[i] = strings.TrimSpace(string(out))
		dir := filepath.Join(work, native, token)
		add := func(role, filename, data string) {
			if _, ok := receipt.Snakemake["analysis/"+filename]; !ok {
				t.Fatal("no current completion", role, token)
			}
			extra[role+"."+token] = encodeDownload{owner, data}
		}
		track := token + ".CPM.bw"
		bw := readFixture(t, dir, "03_bigwig/"+track)
		if !strings.HasPrefix(bw, "\x26\xfc\x8f\x88") {
			t.Fatal("missing BigWig magic", token)
		}
		add("cpm_bigwig", track, bw)
		if samples[owner]["role"] == "control" {
			continue
		}
		if samples[owner]["assay"] == "cuttag" {
			name := token + ".cuttag_fragment_size.tsv"
			raw := readFixture(t, dir, "01_qc/"+name)
			if !strings.Contains(raw, "\n2\t"+token+"\t") || !strings.Contains(raw, "\tanalysis_bam\t") {
				t.Fatal("wrong fragment owner or stage", token)
			}
			add("cuttag_fragment_size", name, raw)
		}
		mode := samples[owner]["peak_mode"].(string)
		folder, stem, role := token, token+"_peaks.", "macs3_"
		if filtered {
			folder, stem, role = folder+"_blacklist_filtered", stem+"blacklist_filtered.", "filtered_"
		}
		peak := stem + mode + "Peak"
		peakPath := filepath.Join(dir, "04_peaks", folder, peak)
		data := readFixture(t, filepath.Dir(peakPath), peak)
		add(role+mode, peak, data)
		analysis := filepath.Join(work, ".encode", native, token, "02_align", token+".analysis.bam")
		count := func(args ...string) string {
			cmd := append([]string{"view", "-c"}, args...)
			out, err := exec.CommandContext(t.Context(), samtools, append(cmd, analysis)...).Output()
			requireOK(t, err)
			return strings.TrimSpace(string(out))
		}
		total, hits := count(), "0"
		if len(data) > 0 {
			hits = count("-L", peakPath)
		}
		qc := csv.NewReader(strings.NewReader(readFixture(t, dir, "01_qc/"+token+".qc_summary.tsv")))
		qc.Comma = '\t'
		rows, err := qc.ReadAll()
		requireOK(t, err)
		if len(rows) != 2 {
			t.Fatal("expected one native summary")
		}
		row := map[string]string{}
		for j, name := range rows[0] {
			row[name] = rows[1][j]
		}
		if row["sample"] != token || row["total_reads"] != total || row["reads_in_peaks"] != hits ||
			row["delivered_peak_count"] != strconv.Itoa(strings.Count(data, "\n")) {
			t.Fatal("wrong analysis owner, peak or FRiP count", token)
		}
		columns := strings.Fields("sample assay layout peak_mode control_type analysis_input_stage duplicate_analysis blacklist_mode raw_peak_count delivered_peak_count total_reads reads_in_peaks frip")
		var values []string
		for _, name := range columns {
			values = append(values, row[name])
		}
		add("analysis_qc", token+".analysis.tsv", strings.Join(columns, "\t")+"\n"+strings.Join(values, "\t")+"\n")
		t.Log(token, "analysis counts verified, empty peaks", len(data) == 0)
	}
	if params["chipseq_idr"] == true {
		seen := map[string]bool{}
		for _, sample := range samples {
			if sample["role"] == "control" || sample["assay"] != "chipseq" || sample["peak_mode"] != "narrow" {
				continue
			}
			exp := sample["experiment_id"].(string)
			if seen[exp] {
				continue
			}
			seen[exp] = true
			dir := filepath.Join(work, native, "experiments", exp, "06_idr")
			for _, name := range []string{"conservative.narrowPeak", "optimal.narrowPeak", "reproducibility_summary.tsv"} {
				if _, ok := receipt.Snakemake["idr/"+exp+"."+name]; !ok {
					t.Fatal("missing IDR completion", exp, name)
				}
				stem, _, _ := strings.Cut(name, ".")
				extra["idr_"+stem+"."+exp] = encodeDownload{exp, readFixture(t, dir, "final/"+name)}
			}
		}
	}
	if len(receipt.Snakemake) != len(owners)+len(extra) {
		t.Fatal("unexpected completion count")
	}
	gen := st["current_generation_id"].(string)
	g := filepath.Join(s.volumes[safefs.Bundle], base, "generations", gen)
	requireOK(t, exec.CommandContext(t.Context(), bin, "bundle", "verify", g, "--json").Run())
	verifyEncodeDownloads(t, s, base, gen, work, owners, mapped, filtered, extra)
	s.stop()
	s.restart()
	t.Log("bundle verified, rereading the same generation after service restart")
	verifyEncodeDownloads(t, s, base, gen, work, owners, mapped, filtered, extra)
}
