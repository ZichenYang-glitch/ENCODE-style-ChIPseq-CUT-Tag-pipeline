package main

import (
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type record = map[string]any

func readFixture(t *testing.T, dir, name string) string {
	t.Helper()
	b, err := os.ReadFile(filepath.Join(dir, name))
	requireOK(t, err)
	return string(b)
}
func writeFixture(t *testing.T, dir, name string, v any) {
	t.Helper()
	s, ok := v.(string)
	if !ok {
		raw, err := json.Marshal(v)
		requireOK(t, err)
		s = string(raw)
	}
	requireOK(t, os.WriteFile(filepath.Join(dir, name), []byte(s), 0600))
}

// Keep the engine golden in sync even for malformed tables. A rejection must
// come from the evidence reader, not a missing fixture or a stale Pack lock.
func observationPack(t *testing.T, mode string) (string, record, string) {
	t.Helper()
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS("../../packs/sample-count")))
	var cases []record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "fixtures/conformance.json")), &cases))
	c := cases[0]
	results := c["results"].(record)
	qc := results["qc"].(record)
	metric := qc["metrics"].([]any)[0].(record)
	header, hooks, ok := strings.Cut(readFixture(t, dir, "workflow.yaml"), "hooks:\n")
	if !ok || c["case_id"] != "two-samples" {
		t.Fatal("unexpected fixture")
	}
	decl := header + "hooks:\n" + hooks
	table := readFixture(t, dir, "fixtures/counts.tsv")
	script := readFixture(t, dir, "hooks/oneshot.py")
	switch mode {
	case "extract", "qc":
		for line := range strings.Lines(hooks) {
			if strings.HasPrefix(line, "  "+mode+":") {
				decl = header + "hooks:\n" + line
			}
		}
	case "zero", "missing-column", "empty-value", "duplicate-row", "ambiguous", "missing-role",
		"numeric-role", "optional-sample", "required-sample", "prefix", "legacy-prefix", "track-prefix":
		decl = strings.Replace(header, "qualification_tier: qualified", "qualification_tier: standard", 1)
		engine := c["engine"].(record)
		item := results["extract"].(record)["artifacts"].([]any)[0].(record)
		switch mode {
		case "numeric-role":
			decl = strings.ReplaceAll(decl, "role: counts,", "role: 3prime,")
			raw := readFixture(t, dir, "dictionary.json")
			writeFixture(t, dir, "dictionary.json", strings.Replace(raw, `"source_role": "counts"`, `"source_role": "3prime"`, 1))
			engine["role"], item["output_type"] = "3prime", "3prime"
			engine["artifact_id"], metric["source_artifact_id"] = "counts1", "counts1"
		case "optional-sample", "required-sample":
			cardinality := "optional"
			if mode == "required-sample" {
				cardinality = "one"
			}
			decl = strings.Replace(decl, "\nqc:", "\n    - {role: extra, glob: 'extra/{sample}.tsv', scope: sample, cardinality: "+cardinality+", format_profile: counts-v1}\nqc:", 1)
		case "prefix", "legacy-prefix", "track-prefix":
			root := map[string]string{"prefix": "results", "legacy-prefix": "data", "track-prefix": "tracks"}[mode]
			name := root + "/counts.tsv"
			decl = strings.ReplaceAll(decl, "counts.tsv", name)
			engine["output"], item["relative_path"] = name, "results/"+name
		case "missing-column":
			table = "other\n17\n"
		case "empty-value":
			table = "fragments\n\n"
		case "duplicate-row":
			table = "fragments\n17\n17\n"
		case "ambiguous", "missing-role":
			glob := "counts.tsv"
			if mode == "missing-role" {
				glob = "absent.tsv"
			}
			decl = strings.Replace(decl, "\nqc:", fmt.Sprintf("\n    - {role: other, glob: %s, scope: run, cardinality: one, format_profile: counts-v1}\nqc:", glob), 1)
		}
		if mode == "missing-column" || mode == "empty-value" || mode == "duplicate-row" {
			engine := fmt.Sprintf("import sys\nsys.stdin.read()\nsys.stdout.write(%q)\n", table)
			decl = strings.Replace(decl, pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), pack.Digest([]byte(engine)), 1)
			writeFixture(t, dir, "upstream/count.py", engine)
			writeFixture(t, dir, "fixtures/counts.tsv", table)
		}
	case "wrong-value":
		script = strings.Replace(script, `value=row["fragments"]`, `value="99"`, 1)
		metric["value"] = "99"
	case "empty":
		script = strings.Replace(script, `{"metrics": metrics}`, `{"metrics": []}`, 1)
		qc["metrics"] = []any{}
	case "wrong-source":
		script = strings.Replace(script, `source_artifact_id=src["artifact_id"]`, `source_artifact_id="foreign"`, 1)
		metric["source_artifact_id"] = "foreign"
	case "double-claim":
		script = strings.Replace(script, `in payload["artifacts"]]`, `in payload["artifacts"]] * 2`, 1)
		extract := results["extract"].(record)
		item := extract["artifacts"].([]any)[0]
		extract["artifacts"] = []any{item, item}
	case "rejected":
		script = strings.Replace(script, `    metrics = []`, "    sys.exit(3)", 1)
	case "all":
	default:
		t.Fatal(mode)
	}
	writeFixture(t, dir, "workflow.yaml", decl)
	writeFixture(t, dir, "hooks/oneshot.py", script)
	root, e := openReference(dir)
	requireOK(t, e)
	defer func() { _ = root.Close() }()
	a, e := pack.Compile(root)
	requireOK(t, e)
	writeFixture(t, dir, "pack.lock.json", string(a.Lock()))
	writeFixture(t, dir, "workbench.schema.json", string(a.Projection()))
	return dir, c, table
}

func TestPackObservation(t *testing.T) {
	t.Parallel()
	bin := buildService(t)
	for _, tc := range []struct{ mode, phase string }{
		{"zero", ""}, {"extract", ""}, {"qc", ""}, {"all", ""},
		{"numeric-role", "extract"}, {"optional-sample", ""}, {"required-sample", "extract"},
		{"prefix", "extract"}, {"legacy-prefix", "extract"}, {"track-prefix", "extract"},
		{"missing-column", "qc"}, {"empty-value", "qc"}, {"duplicate-row", "qc"},
		{"ambiguous", "extract"}, {"missing-role", "extract"}, {"wrong-source", "qc"},
		{"double-claim", "extract"}, {"wrong-value", "qc"}, {"empty", "qc"}, {"rejected", "qc"},
	} {
		t.Run(tc.mode, func(t *testing.T) {
			ctx, cancel := context.WithTimeout(t.Context(), 60*time.Second)
			defer cancel()
			dir, c, table := observationPack(t, tc.mode)
			check := func(ok bool) {
				t.Helper()
				writeFixture(t, dir, "fixtures/conformance.json", []record{c})
				b, e := exec.CommandContext(ctx, bin, "pack", "conformance", dir, "--json").CombinedOutput()
				var report suiteReport
				if json.Unmarshal(b, &report) != nil || (e == nil) != ok || report.OK != ok || len(report.Cases) < 2 || report.Cases[0].Status != "pass" || (report.Cases[1].Status == "pass") != ok {
					t.Fatalf("conformance %v %s", e, b)
				}
			}
			check(tc.phase == "")
			if tc.mode == "zero" {
				engine := c["engine"].(record)
				metric := c["results"].(record)["qc"].(record)["metrics"].([]any)[0].(record)
				// Even a matching golden cannot rename the admitted source.
				engine["artifact_id"], metric["source_artifact_id"] = "Counts", "Counts"
				check(false)
				engine["artifact_id"], metric["source_artifact_id"] = "counts", "counts"
			}
			want := 4
			if tc.phase == "" {
				want = 0
				qc := c["results"].(record)["qc"].(record)
				qc["metrics"].([]any)[0].(record)["value"] = "99"
				check(false)
			}
			s := startService(t, ctx, bin, dir, want)
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			d := s.request("GET", "workflows/sample-count/intake-draft", nil, true, 200)
			rows := []record{{"row_id": "first", "cells": record{"sample": "A", "fragments": "8"}}, {"row_id": "second", "cells": record{"sample": "B", "fragments": "9"}}}
			d = s.request("PUT", "workflows/sample-count/intake-draft", record{"base_revision": 0, "draft_id": d["draft_id"], "contract_sha256": d["contract_sha256"], "config": record{}, "options": record{}, "sample_rows": rows}, true, 200)
			inputs := c["inputs"].(record)
			inputs["draft_id"], inputs["base_revision"], inputs["contract_sha256"] = d["draft_id"], d["revision"], d["contract_sha256"]
			snap := s.cli("", "validate", "sample-count", "--file", s.write(inputs), "--issue-snapshot", "--if-revision", "1", "--contract-sha256", d["contract_sha256"].(string))
			st := s.cli("", "run", "submit", "sample-count", "--operation-key", "test", "--snapshot-id", snap["snapshot_id"].(string), "--confirm-snapshot", snap["snapshot_sha256"].(string), "--wait")["run"].(record)
			id, attempt := st["run_id"].(string), st["last_attempt_id"].(string)
			base := filepath.Join(s.volumes[safefs.Bundle], "runs", id)
			if got := readFixture(t, s.volumes[safefs.Work], "runs/"+id+"/attempts/"+attempt+"/stdout"); got != table {
				t.Fatalf("source %q", got)
			}
			db, e := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, e)
			defer func() { _ = db.Close() }()
			db.SetMaxIdleConns(0)
			ctrl := controlSQL{db, t}
			if tc.phase != "" {
				if st["state"] != "verification_failed" || st["current_generation_id"] != nil || ctrl.count("SELECT count(*) FROM run_attempts WHERE failure_phase=?", tc.phase) != 1 {
					t.Fatal(st)
				}
				for _, name := range []string{"run_generations", "run_artifacts", "run_qc_metrics"} {
					if ctrl.count("SELECT count(*) FROM "+name) != 0 {
						t.Fatalf("premature %s", name)
					}
				}
				if _, e = os.Stat(filepath.Join(base, "CURRENT")); !os.IsNotExist(e) {
					t.Fatal("unexpected CURRENT", e)
				}
				return
			}
			if st["state"] != "succeeded" {
				t.Fatal(st)
			}
			g := st["current_generation_id"].(string)
			gen := filepath.Join(base, "generations", g)
			if string(readManifest(t, gen).Tracks) != "[]" {
				t.Fatal("new generations require explicit empty tracks")
			}
			if readFixture(t, base, "CURRENT") != g+"\n" || readFixture(t, gen, "results/counts.tsv") != "fragments\n17\n" {
				t.Fatal("wrong published evidence")
			}
			metrics := s.request("GET", "runs/"+id+"/qc-metrics?generation_id="+g, nil, false, 200)["metrics"].([]any)
			if len(metrics) != 1 {
				t.Fatal(metrics)
			}
			m := metrics[0].(record)
			if m["metric"] != "fragments" || m["value"] != "17" || m["unit"] != "count" || m["status"] != "measured" || m["source_artifact_id"] != "counts" || m["scope"].(record)["kind"] != "run" {
				t.Fatal(m)
			}
			if tracks := s.request("GET", "runs/"+id+"/browser-session", nil, false, 200)["tracks"].([]any); len(tracks) != 0 {
				t.Fatal(tracks)
			}
			s.stop()
			checkRows := func() {
				if ctrl.count(`SELECT count(*) FROM run_qc_metrics WHERE metric_id='run/fragments' AND value_text='17' AND unit='count' AND source_artifact_id='counts'`) != 1 {
					t.Fatal("QC projection drift")
				}
			}
			checkRows()
			if tc.mode == "zero" {
				ctrl.exec("DELETE FROM run_qc_metrics")
				for range 2 {
					b, e := exec.CommandContext(ctx, bin, "admin", "reindex", "--config", s.cfg, "--run", id, "--generation", g, "--json").CombinedOutput()
					if e != nil {
						t.Fatalf("%v %s", e, b)
					}
					checkRows()
				}
				checkCopy(t, bin, gen, true)
			}
		})
	}
}

func TestInputFixturesCannotQualifyPublication(t *testing.T) {
	bin := buildService(t)
	dir, c, _ := observationPack(t, "zero")
	check := func(ok bool, options ...string) suiteReport {
		t.Helper()
		writeFixture(t, dir, "fixtures/conformance.json", []record{c})
		args := append([]string{"pack", "conformance", dir, "--json"}, options...)
		b, err := exec.CommandContext(t.Context(), bin, args...).CombinedOutput()
		var report suiteReport
		if json.Unmarshal(b, &report) != nil || report.OK != ok || (err == nil) != ok {
			t.Fatal(err, string(b))
		}
		return report
	}
	check(false, "--inputs-only")
	originalID := c["case_id"]
	c["case_id"] = "publication"
	check(true)
	c["case_id"] = originalID
	delete(c, "engine")
	delete(c["results"].(record), "extract")
	delete(c["results"].(record), "qc")
	report := check(false)
	if last := report.Cases[len(report.Cases)-1]; last.ID != "publication" || last.Status != "unverified" {
		t.Fatal(report)
	}
	check(true, "--inputs-only")
}

func readManifest(t *testing.T, dir string) bundle.Manifest {
	t.Helper()
	var m bundle.Manifest
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "manifest.json")), &m))
	return m
}

// Recompute every seal from the mutated copy. A failure must be semantic.
func resealCopy(t *testing.T, dir string, manifest bundle.Manifest) {
	t.Helper()
	var h pack.BundleHandoff
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "bundle.json")), &h))
	digest := func(name string) bundle.File {
		b := []byte(readFixture(t, dir, name))
		return bundle.File{Size: int64(len(b)), SHA256: pack.Digest(b)}
	}
	for name := range h.Documents {
		f := digest(name)
		h.Documents[name] = pack.FileDigest{Size: f.Size, SHA: f.SHA256}
	}
	writeFixture(t, dir, "bundle.json", h)
	for name := range manifest.Files {
		manifest.Files[name] = digest(name)
	}
	writeFixture(t, dir, "manifest.json", manifest)
}

func checkCopy(t *testing.T, bin, src string, current bool) {
	t.Helper()
	base := t.TempDir()
	requireOK(t, os.CopyFS(base, os.DirFS(src)))
	var h pack.BundleHandoff
	requireOK(t, json.Unmarshal([]byte(readFixture(t, base, "bundle.json")), &h))
	if _, err := pack.ParseHandoff([]byte(readFixture(t, base, "bundle.json")), map[string]bool{"counts": true}); err != nil || h.Version != "1.0" {
		t.Fatal(h, err)
	}
	// Use a fresh network namespace on hosts that allow user namespaces.
	// The empty environment and cache are required in either case.
	isolated := exec.CommandContext(t.Context(), "unshare", "-Urn", "true").Run() == nil
	verify := func(t *testing.T, dir string, ok bool) bundle.Verification {
		t.Helper()
		home := t.TempDir()
		args := []string{bin, "bundle", "verify", dir, "--json"}
		if isolated {
			args = append([]string{"unshare", "-Urn"}, args...)
		}
		cmd := exec.CommandContext(t.Context(), args[0], args[1:]...)
		cmd.Dir = home
		cmd.Env = []string{"HOME=" + home, "PATH=/usr/bin:/bin"}
		b, e := cmd.CombinedOutput()
		var report bundle.Verification
		if json.Unmarshal(b, &report) != nil || (e == nil) != ok || report.OK != ok || ok && report.Generation != h.Generation {
			t.Fatalf("verify want %v, got %v %s", ok, e, b)
		}
		return report
	}
	check := func(dir string, ok bool) { verify(t, dir, ok) }
	check(base, true)
	contract := readFixture(t, base, "result-contract.json")
	version, path := "1.0", "data"
	if current {
		version, path = "1.1", "results"
	}
	if !strings.Contains(contract, `"schema_version":"`+version+`"`) || readFixture(t, base, path+"/counts.tsv") != "fragments\n17\n" {
		t.Fatal(contract)
	}
	copyDir := func() string {
		dir := t.TempDir()
		requireOK(t, os.CopyFS(dir, os.DirFS(base)))
		return dir
	}
	// The same resealed copy must pass without edits and reject any 1.2
	// field on either historical version, even when it decodes to zero.
	for _, field := range []string{"unchanged", "glob", "owner_evidence_role", "required_anchors", "owners"} {
		t.Run("version/"+field, func(t *testing.T) {
			dir := copyDir()
			load := func(name string) record {
				var doc record
				requireOK(t, loadConfig(filepath.Join(dir, name), &doc))
				return doc
			}
			d, s := load("result-contract.json"), load("samples.json")
			switch field {
			case "glob", "owner_evidence_role":
				d["roles"].(record)["counts"].(record)[field] = ""
			case "required_anchors":
				d[field] = nil
			case "owners":
				s[field] = nil
			}
			writeFixture(t, dir, "result-contract.json", d)
			writeFixture(t, dir, "samples.json", s)
			if current {
				lock := load("lock.json")
				lock["result_contract_sha256"] = pack.Digest([]byte(readFixture(t, dir, "result-contract.json")))
				writeFixture(t, dir, "lock.json", lock)
			}
			resealCopy(t, dir, readManifest(t, dir))
			report := verify(t, dir, field == "unchanged")
			if !report.OK && (len(report.Issues) != 1 || report.Issues[0] != "invalid result evidence") {
				t.Fatal(report)
			}
		})
	}
	dir := copyDir()
	writeFixture(t, dir, "result-contract.json", strings.Replace(contract, `"unit":"count"`, `"unit":"ratio"`, 1))
	check(dir, false)
	dir = copyDir()
	writeFixture(t, dir, "manifest.json", strings.Replace(readFixture(t, dir, "manifest.json"), `"files":`, `"FILES":`, 1))
	check(dir, false)
	dir = copyDir()
	other := "results"
	if current {
		other = "data"
	}
	requireOK(t, os.Rename(filepath.Join(dir, path), filepath.Join(dir, other)))
	check(dir, false)
	dir = copyDir()
	requireOK(t, os.Remove(filepath.Join(dir, path, "counts.tsv")))
	check(dir, false)

	// These copies have intact byte seals. Only the handoff or track binding changes.
	dir = copyDir()
	manifest := readManifest(t, dir)
	for _, member := range []string{"counts", "foreign"} {
		h.Handoffs = []pack.Profile{{Profile: "consumer", Status: "ready", Members: []string{member}}}
		writeFixture(t, dir, "bundle.json", h)
		resealCopy(t, dir, manifest)
		check(dir, member == "counts")
	}
	dir = copyDir()
	manifest = readManifest(t, dir)
	for _, source := range []string{h.Generation, "foreign"} {
		inv := []record{{"artifact_id": "demo", "role": "signal", "kind": "signal", "content_format": "bigwig",
			"converter_id": "native", "coordinate_convention": "0-based-half-open", "source_generation": source,
			"source_revision": "r1", "status": "deferred", "reason_code": "ON_DEMAND"}}
		raw, err := json.Marshal(inv)
		requireOK(t, err)
		manifest.Tracks = raw
		writeFixture(t, dir, "manifest.json", manifest)
		check(dir, source == h.Generation)
	}
	t.Run("tracks-by-version", func(t *testing.T) {
		dir := copyDir()
		m := readManifest(t, dir)
		if !current && m.Tracks != nil {
			t.Fatal("the G1 fixture should exercise an absent inventory")
		}
		for _, raw := range []string{"[]", "null", ""} {
			m.Tracks = json.RawMessage(raw)
			writeFixture(t, dir, "manifest.json", m)
			check(dir, raw == "[]" || raw == "" && !current)
		}
		writeFixture(t, dir, "track-inventory.json", `{"schema_version":"1.0","tracks":[]}`)
		m.Files["track-inventory.json"] = bundle.File{}
		resealCopy(t, dir, m)
		check(dir, !current)
		m.Tracks = json.RawMessage("[]")
		resealCopy(t, dir, m)
		check(dir, false)
	})
	if !current {
		return
	}
	for _, name := range []string{"data/counts.tsv", "results/extra.tsv", "tracks/other/extra.tsv"} {
		t.Run("unclaimed/"+name, func(t *testing.T) {
			dir := copyDir()
			m := readManifest(t, dir)
			requireOK(t, os.MkdirAll(filepath.Join(dir, filepath.Dir(name)), 0700))
			writeFixture(t, dir, name, "fragments\n99\n")
			m.Files[name] = bundle.File{}
			resealCopy(t, dir, m)
			check(dir, false)
		})
	}
	for _, name := range []string{"results/results/counts.tsv", "results/data/counts.tsv", "results/tracks/counts.tsv", "results/Case/Counts.tsv"} {
		t.Run("catalog/"+name, func(t *testing.T) {
			dir := copyDir()
			m := readManifest(t, dir)
			const original = "results/counts.tsv"
			requireOK(t, os.MkdirAll(filepath.Join(dir, filepath.Dir(name)), 0700))
			requireOK(t, os.Rename(filepath.Join(dir, original), filepath.Join(dir, name)))
			delete(m.Files, original)
			m.Files[name] = bundle.File{}
			writeFixture(t, dir, "artifacts.json", strings.Replace(readFixture(t, dir, "artifacts.json"), original, name, 1))
			resealCopy(t, dir, m)
			check(dir, name == "results/Case/Counts.tsv")
		})
	}
	t.Run("case-sensitive-identifiers", func(t *testing.T) {
		dir := copyDir()
		for _, name := range []string{"artifacts.json", "qc.json", "result-contract.json"} {
			raw := strings.NewReplacer(`"counts"`, `"Counts"`, `"counts-v1"`, `"Counts-v1"`,
				`"fragments":{`, `"Fragments":{`, `"metric_key":"fragments"`, `"metric_key":"Fragments"`).Replace(readFixture(t, dir, name))
			writeFixture(t, dir, name, raw)
		}
		sha := pack.Digest([]byte(readFixture(t, dir, "result-contract.json")))
		writeFixture(t, dir, "lock.json", strings.Replace(readFixture(t, dir, "lock.json"), h.Documents["result-contract.json"].SHA, sha, 1))
		resealCopy(t, dir, readManifest(t, dir))
		check(dir, true)
	})
	const g1 = "testdata/g1"
	qc := readFixture(t, base, "qc.json")
	wrongQC := strings.Replace(qc, `"value_decimal":"17"`, `"value_decimal":"99"`, 1)
	t.Run("mixed/downgrade", func(t *testing.T) {
		dir := copyDir()
		writeFixture(t, dir, "result-contract.json", readFixture(t, g1, "result-contract.json"))
		var lock record
		requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "lock.json")), &lock))
		delete(lock, "result_contract_sha256")
		writeFixture(t, dir, "lock.json", lock)
		writeFixture(t, dir, "qc.json", wrongQC)
		resealCopy(t, dir, readManifest(t, dir))
		check(dir, false)
	})
	// Substitute one real 1.1 document at a time. Keep G1's paths, lock and
	// dictionary intact so a path check alone cannot reject the copy.
	catalog := readFixture(t, base, "artifacts.json")
	for _, tc := range []struct{ name, doc, content string }{
		{"qc-17", "qc.json", qc},
		{"qc-99", "qc.json", wrongQC},
		{"artifacts", "artifacts.json", strings.Replace(catalog, "results/counts.tsv", "data/counts.tsv", 1)},
	} {
		t.Run("mixed/"+tc.name, func(t *testing.T) {
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(g1)))
			writeFixture(t, dir, tc.doc, tc.content)
			resealCopy(t, dir, readManifest(t, dir))
			check(dir, false)
		})
	}
	t.Run("mixed/path-only", func(t *testing.T) {
		dir := t.TempDir()
		requireOK(t, os.CopyFS(dir, os.DirFS(g1)))
		m := readManifest(t, dir)
		requireOK(t, os.Rename(filepath.Join(dir, "data"), filepath.Join(dir, "results")))
		m.Files["results/counts.tsv"] = m.Files["data/counts.tsv"]
		delete(m.Files, "data/counts.tsv")
		writeFixture(t, dir, "artifacts.json", strings.Replace(readFixture(t, g1, "artifacts.json"), "data/", "results/", 1))
		resealCopy(t, dir, m)
		check(dir, false)
	})
	for _, tc := range []struct{ name, doc, from, to string }{
		{"lying", "qc.json", `"value_decimal":"17"`, `"value_decimal":"99"`},
		{"alias", "qc.json", `"value_decimal":"17"`, `"value_decimal":"99","VALUE_DECIMAL":"17"`},
		{"alias-only", "qc.json", `"value_decimal":`, `"VALUE_DECIMAL":`},
		{"alias-source", "qc.json", `"source_artifact_ids":`, `"SOURCE_ARTIFACT_IDS":`},
		{"alias-artifact", "artifacts.json", `"role":`, `"ROLE":`},
		{"alias-samples", "samples.json", `"samples":`, `"SAMPLES":`},
		{"alias-dictionary", "result-contract.json", `"reader":`, `"READER":`},
		{"alias-lock", "lock.json", `"generation":`, `"GENERATION":`},
		{"changed-cell", "results/counts.tsv", "17", "18"},
		{"foreign", "qc.json", `["counts"]`, `["foreign"]`},
		{"multiple", "qc.json", `["counts"]`, `["counts","other"]`},
		{"wrong-owner", "qc.json", `"kind":"run"`, `"kind":"sample","id":"unknown"`},
		{"missing", "qc.json", "", "[]"},
		{"foreign-owner", "artifacts.json", `"kind":"run"`, `"kind":"sample","id":"unknown"`},
		{"unknown-reader", "result-contract.json", `"reader":"tsv"`, `"reader":"other"`},
		{"wrong-unit", "result-contract.json", `"unit":"count"`, `"unit":"ratio"`},
		{"unknown-version", "result-contract.json", `"schema_version":"1.1"`, `"schema_version":"9.9"`},
		{"no-downgrade", "result-contract.json", `"schema_version":"1.1"`, `"schema_version":"1.0"`},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := copyDir()
			raw := readFixture(t, dir, tc.doc)
			s := strings.Replace(raw, tc.from, tc.to, 1)
			if tc.name == "missing" {
				s = `{"kind":"QC","schema_version":"1.0","metrics":[]}`
			}
			if s == raw {
				t.Fatal(raw)
			}
			writeFixture(t, dir, tc.doc, s)
			manifest := readManifest(t, dir)
			if tc.doc == "results/counts.tsv" {
				old := manifest.Files[tc.doc]
				catalog := readFixture(t, dir, "artifacts.json")
				writeFixture(t, dir, "artifacts.json", strings.Replace(catalog, old.SHA256, pack.Digest([]byte(s)), 1))
			}
			if tc.doc == "result-contract.json" {
				writeFixture(t, dir, "lock.json", strings.Replace(readFixture(t, dir, "lock.json"), h.Documents[tc.doc].SHA, pack.Digest([]byte(s)), 1))
			}
			resealCopy(t, dir, manifest)
			check(dir, false)
		})
	}
}

// An incomplete portable Pack header is tolerated only by historical recovery.
func checkRecoveryHandoff(t *testing.T, src string, allowIncomplete bool) {
	t.Helper()
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(src)))
	var h pack.BundleHandoff
	requireOK(t, loadConfig(filepath.Join(dir, "bundle.json"), &h))
	h.Pack.ID = ""
	writeFixture(t, dir, "bundle.json", h)
	resealCopy(t, dir, readManifest(t, dir))
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	check := func(verifier bundle.Verifier, allow bool) {
		t.Helper()
		v := verifier.Verify(root)
		if v.OK != allow || !v.OK && (len(v.Issues) != 1 || v.Issues[0] != "invalid handoff") {
			t.Fatalf("incomplete handoff: want OK=%v, got %v", allow, v.Issues)
		}
	}
	check(controlVerifier, allowIncomplete)
	check(generationVerifier, false)
}

func TestG1Offline(t *testing.T) {
	checkRecoveryHandoff(t, "testdata/g1", true)
	checkCopy(t, buildService(t), "testdata/g1", false)
}
