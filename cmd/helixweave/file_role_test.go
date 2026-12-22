package main

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const byteScript = "from pathlib import Path\nPath(\"results\").mkdir(exist_ok=True)\nPath(\"results/result.txt\").write_bytes(b\"ok\")\n"

func scaffoldResult(t *testing.T, name, script, id string) string {
	t.Helper()
	src := t.TempDir()
	dir := filepath.Join(src, id)
	writeFixture(t, src, name, script)
	_, err := scaffoldCommand([]string{filepath.Join(src, name), "--out", dir})
	requireOK(t, err)
	decl := readFixture(t, dir, "workflow.yaml")
	writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "- role: result", "- role: result\n      artifact_role: primary_result", 1))
	return dir
}

func TestFileRolePublication(t *testing.T) {
	bin := buildService(t)
	for name, script := range map[string]string{
		"report.py": byteScript,
		"Snakefile": "rule all:\n    output: \"results/result.txt\"\n    shell: \"printf ok > {output}\"\n",
	} {
		t.Run(name, func(t *testing.T) {
			dir := scaffoldResult(t, name, script, "sample-count")
			_, err := packCommand([]string{"compile", dir, "--write"})
			requireOK(t, err)
			s := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
				d.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
				if name == "Snakefile" {
					var site runner.Site
					requireOK(t, loadConfig(d.SiteProfile, &site))
					site.Engine, site.Program = "snakemake", os.Getenv("HELIXWEAVE_TEST_SNAKEMAKE")
					if site.Program == "" {
						site.Program = filepath.Join(t.TempDir(), "simulator")
						requireOK(t, os.WriteFile(site.Program, []byte("#!/usr/bin/python3\n"+byteScript), 0700))
					}
					writeFixture(t, filepath.Dir(d.SiteProfile), filepath.Base(d.SiteProfile), site)
				}
			})
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			draft := countAPI + "intake-draft"
			body := editing(s.request("GET", draft, nil, true, 200))
			body["sample_rows"] = []record{{"row_id": "first", "cells": record{"sample": "A"}}}
			inputs := editing(s.request("PUT", draft, body, true, 200))
			inputs["samples"] = []record{{"sample": "A"}}
			id, st := startTrace(t, s, inputs, "result", "", "succeeded")
			gen := st["current_generation_id"].(string)
			s.request("GET", "runs/"+id+"/generations/"+gen+"/handoff", nil, false, 200)
			g := filepath.Join(s.volumes[safefs.Bundle], "runs", id, "generations", gen)
			contract := readFixture(t, g, "result-contract.json")
			lock := readFixture(t, g, "lock.json")
			if !strings.Contains(contract, `"schema_version":"1.11"`) || strings.Contains(contract, `"validation"`) ||
				!strings.Contains(lock, `"validator_id":"helixweave-sha256"`) || strings.Contains(lock, "tables_sha256") || readFixture(t, g, "results/result.txt") != "ok" {
				t.Fatal(contract, lock)
			}
			var cat struct{ Artifacts []bundle.Artifact }
			requireOK(t, json.Unmarshal([]byte(readFixture(t, g, "artifacts.json")), &cat))
			if len(cat.Artifacts) != 1 || cat.Artifacts[0].Role != "result" || string(cat.Artifacts[0].Class) != `"primary_result"` || cat.Artifacts[0].Scope.Kind != "run" {
				t.Fatal(cat)
			}
			checkTraceCopy(t, bin, g, nil)
			checkRecoveryHandoff(t, g, false)
			view := offlineDelivery(t, bin, g, "inspect", true)
			item := view["artifacts"].(record)["artifacts"].([]any)[0].(record)
			if item["artifact_role"] != "primary_result" || item["role"] != "result" {
				t.Fatal(item)
			}
			for _, edit := range []func(*bundle.Artifact){
				func(a *bundle.Artifact) { a.Class = nil },
				func(a *bundle.Artifact) { a.Class = json.RawMessage(`"evidence"`) },
				func(a *bundle.Artifact) { a.Scope = bundle.Scope{Kind: "sample", ID: "A"} },
			} {
				checkTraceCopy(t, bin, g, func(dst string) {
					item := cat.Artifacts[0]
					edit(&item)
					writeFixture(t, dst, "artifacts.json", record{"artifacts": []bundle.Artifact{item}})
				})
			}
		})
	}
}

func TestFileRoleOriginalLock(t *testing.T) {
	dir := scaffoldResult(t, "report.py", byteScript, "demo-python")
	a := lockInputPack(t, dir)
	// The baseline compiler (54151253) produced this result and Pack digest
	// for the identical scaffold. Only the result digest differs in the lock.
	const oldResult = "6dc2e52c0c8a1a66468e35dc96b5983744f1503d43e429711fe440095b3fc218"
	const oldLock = "f5ba91a8c4f822acf03bdebeed5a113ca0300db9af010cbc52a5703a5d589f7b"
	writeFixture(t, dir, "pack.lock.json", strings.Replace(string(a.Lock()), pack.Digest(a.ResultContract()), oldResult, 1))
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	legacy, err := pack.Load(root, oldLock)
	requireOK(t, err)
	if !legacy.Tables() || pack.Digest(legacy.ResultContract()) != oldResult || lifecycle.AdmitValidator(legacy, runner.Site{}) == nil {
		t.Fatal("old approval lost its validator requirement")
	}
	if _, err := pack.Load(root, a.LockDigest()); err == nil {
		t.Fatal("accepted a different approval")
	}
	if lockInputPack(t, dir).LockDigest() != oldLock {
		t.Fatal("recompiled old lock drifted")
	}
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "0.1.0", "0.1.1", 1))
	if _, err := pack.Load(root, oldLock); err == nil {
		t.Fatal("reused previous approval")
	}
	if lockInputPack(t, dir).Tables() {
		t.Fatal("new release retained stale validation")
	}
}

func TestFileRoleBoundaries(t *testing.T) {
	dir := scaffoldResult(t, "report.py", byteScript, "report")
	plain := readFixture(t, dir, "workflow.yaml")
	raw := string(lockInputPack(t, dir).ResultContract())
	for _, change := range [][2]string{
		{"1.11", "1.2"}, {"1.11", "1.3"}, {"1.11", "1.6"},
		{`"primary_result"`, "null"}, {`"reader":"bytes"`, `"reader":"tsv"`},
		{`"artifact_role"`, `"inventory_id":"item","artifact_role"`},
		{`"handoffs":[]`, `"handoffs":[{"profile":"export","required":true,"include_roles":["result"]}]`},
		{`"tracks":[]`, `"tracks":[{"source_role":"result","content_format":"bed","converter_id":"bed-bgzip-tabix-v1"}]`},
		{`"metrics":{}`, `"metrics":{},"validation":null`},
	} {
		if bundle.CheckContract([]byte(strings.Replace(raw, change[0], change[1], 1))) == nil {
			t.Errorf("accepted %v", change)
		}
	}
	for _, decl := range []string{
		strings.Replace(plain, "- role: result", "- role: result\n      inventory_id: item", 1),
		plain + "\nhandoffs: [{profile: export, required: true, include_roles: [result]}]\n",
		plain + "\ntracks: [{source_role: result, content_format: bed, converter_id: bed-bgzip-tabix-v1}]\n",
	} {
		writeFixture(t, dir, "workflow.yaml", decl)
		a := lockInputPack(t, dir)
		requireOK(t, bundle.CheckContract(a.ResultContract()))
		if !a.Tables() || lifecycle.AdmitValidator(a, runner.Site{}) == nil {
			t.Fatal("lost validator", decl)
		}
		writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "driver: custom", "driver: snakemake", 1))
		if _, err := packCommand([]string{"compile", dir}); err == nil {
			t.Fatal("Snakemake accepted mapped delivery", decl)
		}
	}
}
