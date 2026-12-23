package main

import (
	"encoding/json"
	"fmt"
	"io"
	"maps"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Each service uses a private test lock. Append a producer for the native
// inputs without changing the delivery rule, dictionary or public contract.
func TestEncodeDelivery(t *testing.T) {
	program := os.Getenv("HELIXWEAVE_TEST_SNAKEMAKE")
	if program == "" {
		t.Fatal("set HELIXWEAVE_TEST_SNAKEMAKE to an installed Snakemake executable")
	}
	version, err := exec.CommandContext(t.Context(), program, "--version").Output()
	requireOK(t, err)
	t.Log("Snakemake", strings.TrimSpace(string(version)))
	fixtures, err := openReference(encodeDir + "/fixtures")
	requireOK(t, err)
	defer func() { _ = fixtures.Close() }()
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(fixtures, "conformance.json", &cases))
	path, err := filepath.Abs(encodeDir + "/testdata")
	requireOK(t, err)
	// The runner isolates its environment. Pass the checkout only to the synthetic producer.
	native := os.Getenv("ENCODE_PIPELINE_REPO_ROOT")
	if native != "" {
		native, err = filepath.Abs(native)
		requireOK(t, err)
	}
	lock, err := pack.JSON([]byte(readFixture(t, encodeDir, "pack.lock.json")))
	requireOK(t, err)
	bin := buildService(t)
	for _, tc := range []struct {
		which       int
		fault, want string
	}{
		{1, "fresh", "succeeded"}, {0, "fresh", "succeeded"}, {1, "copies", "succeeded"},
		{0, "wrong-row", "verification_failed"}, {0, "wrong-manifest", "failed"},
		{0, "wrong-branch", "failed"}, {1, "wrong-stage", "failed"},
		{1, "private", "verification_failed"},
		{1, "residual", "failed"}, {1, "stale", "failed"},
	} {
		c := cases[tc.which]
		t.Run(c.ID+"/"+tc.fault, func(t *testing.T) {
			if tc.fault == "copies" {
				inputs := maps.Clone(c.Inputs.(record))
				config := maps.Clone(inputs["config"].(record))
				config["blacklist_mode"] = "copies"
				inputs["config"], c.Inputs = config, inputs
			}
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(encodeDir)))
			const entry = "workflow/Snakefile"
			orig := readFixture(t, dir, entry)
			rule := orig + fmt.Sprintf("\nfixture_dir = %q\nnative_checkout = %q\nfault = %q\n", path, native, tc.fault) + readFixture(t, dir, "testdata/native.smk")
			writeFixture(t, dir, entry, rule)
			writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), pack.Digest([]byte(orig)), pack.Digest([]byte(rule)), 1))
			a := lockInputPack(t, dir)
			if pack.Digest(a.ResultContract()) != lock.(record)["result_contract_sha256"] {
				t.Fatal("test producer changed public contract")
			}
			reads := t.TempDir()
			requireOK(t, os.Mkdir(filepath.Join(reads, "reads"), 0700))
			for _, v := range c.Inputs.(record)["samples"].([]any) {
				for _, key := range []string{"fastq_1", "fastq_2"} {
					if name, _ := v.(record)[key].(string); name != "" {
						writeFixture(t, reads, name, readFixture(t, dir, "fixtures/"+name))
					}
				}
			}
			s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
				var site runner.Site
				requireOK(t, loadConfig(d.SiteProfile, &site))
				site.Engine, site.Program, site.Version = "snakemake", program, strings.TrimSpace(string(version))
				writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
				d.ScanRoots["intake"], d.EngineParams, d.Reference = reads, c.EngineParams, c.Reference
				requireOK(t, os.CopyFS(filepath.Join(d.Volumes[safefs.Reference], "index"), os.DirFS(dir+"/fixtures/index")))
			})
			defer s.stop()
			id, owners := planEncode(t, s, c, a)
			if !slices.IsSorted(owners) {
				t.Fatal("unexpected fixture scan order")
			}
			base := "runs/" + id + "/"
			launch := filepath.Join(s.volumes[safefs.Work], base, "cache/launch")
			// The previous output must not be visible as a sibling of work/.
			requireOK(t, os.MkdirAll(filepath.Join(launch, "results/qc"), 0700))
			writeFixture(t, launch, firstReport, oldReport)
			s.request("POST", base+"start", initialTrace(), false, 200)
			st := waitTrace(t, s, id, tc.want)
			attempt := st["last_attempt_id"].(string)
			dirDB := s.volumes[safefs.Database]
			var receipt runner.Reconciliation
			requireOK(t, json.Unmarshal([]byte(readFixture(t, dirDB, "locks/"+id+"/executions/"+attempt+"/exit")), &receipt))
			if receipt.Exit == nil || !receipt.Drained || !receipt.InventoryComplete || (*receipt.Exit != 0) != (tc.want == "failed") || st["resume_eligible"] != false {
				t.Fatal(st)
			}
			if receipt.Snakemake != nil || !receipt.SnakemakeStartedAt.IsZero() {
				t.Fatal("unexpected native metadata dependency")
			}
			t.Log("engine", *receipt.Exit, "files", len(receipt.FileStamps), st["state"])
			work := filepath.Join(launch, attempt, "work")
			if tc.want != "succeeded" {
				db := serviceDB(t, dirDB)
				defer func() { _ = db.Close() }()
				ctrl := controlSQL{db, t}
				if st["current_generation_id"] != nil || ctrl.count("SELECT count(*) FROM run_artifacts") != 0 || ctrl.count("SELECT count(*) FROM run_generations") != 0 {
					t.Fatal("unexpected publication")
				}
				stderr := readFixture(t, s.volumes[safefs.Work], base+"attempts/"+attempt+"/stderr")
				switch tc.fault {
				case "residual":
					if _, err := os.Stat(filepath.Join(work, firstReport)); !os.IsNotExist(err) || len(receipt.FileStamps) != 0 ||
						readFixture(t, launch, firstReport) != oldReport || !strings.Contains(stderr, "FileNotFoundError") {
						t.Fatal("expected the old report to be outside the attempt")
					}
				case "stale":
					if !strings.Contains(stderr, "Permission denied") || readFixture(t, work, firstReport) != readFixture(t, work, "native/s000001/05_qc/s000001.mito_fraction.tsv") {
						t.Fatal("expected protected output to reject overwrite")
					}
				case "private":
					if len(receipt.FileStamps) != len(owners)+1 || receipt.FileStamps["multiqc/result_manifest.tsv"] == "" {
						t.Fatal("missing extra file in the final inventory")
					}
				case "wrong-row":
					if len(receipt.FileStamps) != len(owners) || !strings.Contains(readFixture(t, work, firstReport), "\ts000002\t") {
						t.Fatal("expected wrong owner under correct path")
					}
				case "wrong-stage":
					if !strings.Contains(stderr, "unexpected organelle schema") {
						t.Fatal("expected rejection of final BAM counts")
					}
				case "wrong-manifest", "wrong-branch":
					if !strings.Contains(stderr, "unexpected organelle report") {
						t.Fatal("expected a manifest mismatch")
					}
				}
				t.Log("artifacts 0 generations 0")
				return
			}
			if len(receipt.FileStamps) != len(owners) {
				t.Fatal("expected one recorded output per sample")
			}
			gen := st["current_generation_id"].(string)
			verifyEncodeDownloads(t, s, base, gen, work, owners, []string{"20", "0", "22", "23"}, c.ID == "chip-idr", nil)
			g := filepath.Join(s.volumes[safefs.Bundle], base, "generations", gen)
			requireOK(t, exec.CommandContext(t.Context(), bin, "bundle", "verify", g, "--json").Run())
			t.Log("bundle verified")
		})
	}
}

const firstReport = "results/qc/s000001.mito_fraction.tsv"
const oldReport = "schema_version\tsample\torganelle_reads\ttotal_mapped_reads\tfraction\tmode\tstatus\tinput_stage\tmatched_contigs\torganelle_chroms_explicit\n2\ts000001\t0\t99\t0.000000\texclude\tok\tpre_duplicate_mapq_bam\tchrM\tfalse\n"

func planEncode(t *testing.T, s serviceTest, c fixtureCase, a *pack.AST) (string, []string) {
	t.Helper()
	const base = "workflows/encode-chipseq/"
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	d := s.request("GET", base+"intake-draft", nil, true, 200)
	scan := record{"root_id": "intake", "draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"]}
	proposal := s.request("POST", "intake-scans", scan, true, 200)["pairing_proposal"].(record)
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": proposal["proposal_id"], "proposal_digest": proposal["proposal_digest"]}}
	d = s.request("PUT", base+"intake-draft", put, true, 200)
	byID := map[string]record{}
	expected := c.Inputs.(record)["samples"].([]any)
	for _, v := range expected {
		sample := v.(record)
		byID[sample["sample_id"].(string)] = sample
	}
	var samples, bound []any
	// Keep the confirmed scan order. Input sorts ahead of S.
	rows := d["sample_rows"].([]any)
	if len(rows) == 0 || len(rows) != len(byID) || len(rows) != len(expected) {
		t.Fatal("scan did not find the expected samples")
	}
	for _, v := range rows {
		cells := v.(record)["cells"].(record)
		original := byID[cells["sample_id"].(string)]
		if original == nil {
			t.Fatal("unexpected sample in scan")
		}
		bound = append(bound, original)
		sample := maps.Clone(original)
		for k, val := range sample {
			if strings.HasPrefix(k, "fastq_") {
				sample[k] = cells[k]
			} else {
				cells[k] = fmt.Sprint(val)
			}
		}
		samples = append(samples, sample)
	}
	put = editing(d)
	put["sample_rows"], put["config"] = rows, c.Inputs.(record)["config"]
	d = s.request("PUT", base+"intake-draft", put, true, 200)
	req := editing(d)
	req["config"], req["samples"], req["mode"] = put["config"], samples, "issue_snapshot"
	snap := s.request("POST", base+"validate", req, true, 200)
	inputs := maps.Clone(c.Inputs.(record))
	inputs["samples"] = bound
	sheet, err := a.SampleSheet(inputs)
	requireOK(t, err)
	if snap["valid"] != true || snap["samplesheet_sha256"] != pack.Digest(sheet) {
		t.Fatal("invalid snapshot or unexpected samplesheet digest")
	}
	create := record{"snapshot_id": snap["snapshot_id"], "snapshot_sha256": snap["snapshot_sha256"], "create_key": "encode"}
	id := s.request("POST", base+"runs", create, false, 200)["run"].(record)["run_id"].(string)
	s.request("POST", "runs/"+id+"/preflight", record{"expected_run_revision": 1}, false, 200)
	return id, pack.SampleIDs(inputs)
}

type encodeDownload struct{ owner, body string }

func verifyEncodeDownloads(t *testing.T, s serviceTest, base, gen, work string, owners, mapped []string, filtered bool, extra map[string]encodeDownload) {
	t.Helper()
	q := "?generation_id=" + gen
	items := s.request("GET", base+"artifacts"+q, nil, false, 200)["artifacts"].([]any)
	view := s.request("GET", base+"qc-metrics"+q, nil, false, 200)
	if len(items) != len(owners)+len(extra) || len(view["metrics"].([]any)) != len(owners) || view["ready_handoff"] != false {
		t.Fatal("wrong artifact count, metric count or handoff")
	}
	values := map[string]record{}
	for _, v := range view["metrics"].([]any) {
		m := v.(record)
		values[m["sample_id"].(string)] = m
	}
	native := "native/"
	if filtered {
		native += "analysis_filtered/"
	}
	want := map[string]encodeDownload{}
	maps.Copy(want, extra)
	for i, owner := range owners {
		token := fmt.Sprintf("s%06d", i+1)
		want["mito_fraction."+token] = encodeDownload{owner, readFixture(t, work, native+token+"/05_qc/"+token+".mito_fraction.tsv")}
	}
	keys := slices.Sorted(maps.Keys(want))
	for i, item := range items {
		a := item.(record)
		key := keys[i]
		role, _, _ := strings.Cut(key, ".")
		file := want[key]
		kind := "sample"
		if strings.HasPrefix(role, "idr_") {
			kind = "experiment"
		}
		if a["artifact_id"] != key || a["role"] != role || !pack.EqualJSON(a["scope"], record{"kind": kind, "id": file.owner}) || a["availability"] != "present" {
			t.Fatal("wrong scope, role or availability", key)
		}
		req, err := http.NewRequestWithContext(t.Context(), "GET", s.origin+"/api/v1/"+base+"artifacts/"+key+"/download"+q, nil)
		requireOK(t, err)
		req.Header.Set("Authorization", "Bearer "+s.token)
		res, err := serviceClient().Do(req)
		requireOK(t, err)
		data, err := io.ReadAll(res.Body)
		requireOK(t, err)
		requireOK(t, res.Body.Close())
		if res.StatusCode != 200 || string(data) != file.body || a["sha256"] != pack.Digest(data) {
			t.Fatal("wrong download", key)
		}
		t.Log("GET", res.StatusCode, key, "scope, bytes and digest verified")
	}
	for i, owner := range owners {
		token := fmt.Sprintf("s%06d", i+1)
		key := "mito_fraction." + token
		expected := want[key].body
		_, row, _ := strings.Cut(expected, "\n")
		fields := strings.Split(strings.TrimSuffix(row, "\n"), "\t")
		if len(fields) != 10 || fields[0] != "2" || fields[1] != token || fields[3] != mapped[i] || fields[7] != "pre_duplicate_mapq_bam" {
			t.Fatal("wrong native schema, owner, count or stage", key)
		}
		metric := values[owner]
		if metric["source_artifact_id"] != key || metric["metric"] != "pre_duplicate_mapped_reads" || metric["value"] != mapped[i] {
			t.Fatal("wrong metric source, name or count", key)
		}
		if mapped[i] == "0" && !strings.Contains(expected, "\tNA\t0\tNA\t") {
			t.Fatal("undefined fraction lost")
		}
	}
	for _, private := range []string{"manifest", "frip.s000001", "qc_summary.s000001", "mito_fraction.s999999"} {
		s.request("GET", base+"artifacts/"+private+"/download"+q, nil, false, 404)
	}
	t.Log("GET 404 manifest, FRiP, native summary and foreign token")
}
