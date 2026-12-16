package main

import (
	"context"
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestNextflowProfileSelection(t *testing.T) {
	for _, raw := range []string{`""`, `null`, `false`, `"standard"`, `" test"`, `"a,b"`, `"a -c x"`, `"../x"`, `"-resume"`} {
		var site runner.Site
		if decodeManifest([]byte(`{"NextflowProfile":`+raw+`}`), &site) == nil {
			t.Errorf("accepted %s", raw)
		}
	}
	var site runner.Site
	requireOK(t, decodeManifest([]byte(`{"NextflowProfile":"demo-v1","IncludeNextflowConfig":true}`), &site))
	if site.NextflowProfile != "demo-v1" || !site.IncludeNextflowConfig {
		t.Fatal("lost site selection")
	}
}

// Keep the real snapshot replay, plan locks and reservation without a server or accounts.
type profileRun struct {
	lifecycle.ExecutionStore
	lifecycle.Tx
	lifecycle.State
	snapshot lifecycle.Snapshot
}

func (r *profileRun) SnapshotForRun(context.Context, lifecycle.Principal, string) (lifecycle.Snapshot, error) {
	return r.snapshot, nil
}
func (r *profileRun) Edit(_ context.Context, _ string, _ *lifecycle.Principal, edit func(lifecycle.Tx, lifecycle.State) error) error {
	return edit(r, r.State)
}
func (r *profileRun) Save(c lifecycle.Change, _ string) error {
	r.State = c.State
	r.Revision++
	return nil
}
func (r *profileRun) Replay(lifecycle.Start) (runner.LaunchIntent, bool, error) {
	return runner.LaunchIntent{}, false, nil
}

func profileExecutor(t *testing.T, name runner.NextflowProfile, program string) (*lifecycle.Executor, *profileRun, string) {
	t.Helper()
	dir, c, _ := observationPack(t, "zero")
	src := filepath.Join(dir, "source")
	requireOK(t, os.Mkdir(src, 0700))
	writeFixture(t, src, "main.nf", `workflow { log.info "MARKER=" + params.marker }`)
	// Some parsers validate includes even in inactive profiles.
	config := `profiles { example { includeConfig 'selected.config' } }`
	if name == "broken" {
		config = `profiles { broken { includeConfig 'missing.config' } }`
	}
	writeFixture(t, src, "nextflow.config", "params.marker = 'default'\n"+config)
	writeFixture(t, src, "selected.config", `params.marker = 'selected'
process.executor = 'queue'
docker.enabled = true
apptainer.enabled = false
`)
	gitFixture(t, src, "init", "-q", "-b", "fixture")
	gitFixture(t, src, "add", ".")
	gitFixture(t, src, "commit", "-qm", "test")
	decl := strings.NewReplacer(
		"revision: "+pack.Digest([]byte(readFixture(t, dir, "upstream/count.py"))), "git_root: source\n  revision: "+gitFixture(t, src, "rev-parse", "HEAD"),
		"entrypoint: upstream/count.py", "entrypoint: main.nf",
		"driver: custom", "driver: nextflow\n  output_mode: files",
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: COUNT, glob:",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	writeFixture(t, dir, "workflow.yaml", decl)
	root, err := openReference(dir)
	requireOK(t, err)
	t.Cleanup(func() { _ = root.Close() })
	a, err := pack.Compile(root)
	requireOK(t, err)
	payload, err := json.Marshal(record{"schema_version": 1, "pack_lock_sha256": a.LockDigest(), "inputs": c["inputs"], "references": []string{}})
	requireOK(t, err)
	var lock struct {
		Contract string `json:"contract_sha256"`
	}
	requireOK(t, json.Unmarshal(a.Lock(), &lock))
	r := &profileRun{snapshot: lifecycle.Snapshot{Workflow: a.ID(), Contract: lock.Contract, Payload: payload, Digest: pack.Digest(payload)}}
	work := t.TempDir()
	roots, err := safefs.OpenVolumes(map[safefs.Role]string{safefs.Database: t.TempDir(), safefs.Work: work, safefs.Bundle: t.TempDir(), safefs.Reference: t.TempDir()}, safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	t.Cleanup(func() {
		for _, v := range roots {
			_ = v.Close()
		}
	})
	if program == "" {
		program = filepath.Join(dir, "probe")
		writeFixture(t, dir, "probe", `#!/bin/sh
set -eu
test "$NXF_OFFLINE" = true
test -d "$NXF_HOME" && test -d "$NXF_TEMP" && test -d "$NXF_CACHE_DIR" || exit 1
test "$1" = -C && test "$3" = config && test "$7" = -profile && test "$8" = example || exit 1
test "$2" = "${4%/*}/nextflow.config,${PWD%/*}/config/nextflow.config"
echo local
`)
		requireOK(t, os.Chmod(program, 0700))
	}
	writeFixture(t, dir, "image.sif", "fixture")
	site := runner.Site{
		Program: program, Entry: filepath.Join(src, "main.nf"), Engine: "nextflow", Runtime: "apptainer",
		Version: "fixture", Endpoint: "local", Profile: pack.Digest([]byte("site")), NextflowProfile: name,
		TaskImages: map[string]runner.TaskImage{"COUNT": {Image: filepath.Join(dir, "image.sif"), SHA256: pack.Digest([]byte("fixture"))}},
	}
	site.Config.AllowSubreaper = true
	settings := executionSettings{localPack: localPack{PackDir: dir}}
	if name != "" && settings.checkEntry(root, a, site) == nil {
		t.Fatal("admitted profile without IncludeNextflowConfig")
	}
	site.IncludeNextflowConfig = true
	requireOK(t, settings.checkEntry(root, a, site))
	d := &runner.Local{Site: site, Source: a.GitSource(), DB: roots[safefs.Database], Work: roots[safefs.Work]}
	svc := lifecycle.Service{Driver: d, Store: r}
	d.CheckMaterialize, d.Permit = svc.CheckMaterialize, svc.CheckPermit
	r.State = lifecycle.State{ID: "run", Phase: "created", Cache: "ready", Revision: 1}
	x := &lifecycle.Executor{Local: d, Service: svc, Workflow: a, Store: r, Disk: lifecycle.Disk{Control: d.DB, Work: d.Work}}
	return x, r, work
}

func TestNextflowProfilePreflight(t *testing.T) {
	program := os.Getenv("HELIXWEAVE_TEST_NEXTFLOW")
	ctx, p := t.Context(), lifecycle.Principal{}
	for _, name := range []runner.NextflowProfile{"missing", "broken"} {
		t.Run(string(name), func(t *testing.T) {
			x, r, _ := profileExecutor(t, name, program)
			if err := x.Preflight(ctx, p, r.ID, 1); err == nil || r.Phase != "failed" {
				t.Fatal("invalid profile preflight", err, r.Phase)
			}
			if _, err := x.Local.DB.Read("locks/run/trace-plan.json"); !os.IsNotExist(err) {
				t.Fatal("installed invalid plan", err)
			}
		})
	}
	for _, tc := range []struct {
		profile, other runner.NextflowProfile
		marker         string
	}{{"", "example", "default"}, {"example", "", "selected"}} {
		t.Run(tc.marker, func(t *testing.T) {
			x, r, work := profileExecutor(t, tc.profile, program)
			requireOK(t, x.Preflight(ctx, p, r.ID, 1))
			start := func() (runner.LaunchIntent, error) { return x.Start(ctx, p, r.ID, "start", "", "", r.Revision) }
			x.Local.Site.NextflowProfile = tc.other
			if _, err := start(); !errors.Is(err, lifecycle.ErrStale) {
				t.Fatal("reused another profile's plan", err)
			}
			x.Local.Site.NextflowProfile = tc.profile
			intent, err := start()
			requireOK(t, err)
			if program == "" {
				return
			}
			requireOK(t, x.Step(ctx, r.ID))
			diag := filepath.Join(work, "runs", r.ID, "attempts", intent.Attempt)
			deadline := time.Now().Add(time.Minute)
			for time.Now().Before(deadline) {
				obs, err := x.Local.Observe(ctx, *r.Attempt.Handle)
				requireOK(t, err)
				if obs.Exit != nil {
					out := readFixture(t, diag, "stdout")
					if *obs.Exit != 0 || !strings.Contains(out, "MARKER="+tc.marker) {
						t.Fatalf("native launch exit %d: %s %s", *obs.Exit, out, readFixture(t, diag, "stderr"))
					}
					t.Log("native launch MARKER=" + tc.marker)
					return
				}
				time.Sleep(50 * time.Millisecond)
			}
			t.Fatal("native launch timed out")
		})
	}
}
