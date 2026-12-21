package main

import (
	"bytes"
	"log"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

func TestPlanMountSelection(t *testing.T) {
	for _, tc := range []struct {
		engine, runtime string
		files, need     bool
	}{
		{"custom", "local", false, true},
		{"custom", "docker", true, false},
		{"custom", "apptainer", true, false},
		{"nextflow", "docker", false, true},
		{"nextflow", "apptainer", false, true},
		{"snakemake", "local", false, false},
		{"snakemake", "local", true, true},
		{"snakemake", "docker", true, false},
	} {
		d := runner.Local{Site: runner.Site{Engine: tc.engine, Runtime: tc.runtime}, FileOutputs: tc.files}
		if d.NeedsPlanMount() != tc.need {
			t.Error(tc)
		}
	}
}

func TestPlanMountSiteDiagnostic(t *testing.T) {
	f := setupControl(t)
	makeSettings := func(p localPack) executionSettings {
		site := f.driver.Site
		site.Entry = filepath.Join(p.PackDir, "upstream/count.py")
		writeFixture(t, p.PackDir, "site.json", site)
		return executionSettings{localPack: p, SiteProfile: filepath.Join(p.PackDir, "site.json")}
	}
	dir, _, _ := observationPack(t, "zero")
	first := makeSettings(localPack{dir, lockInputPack(t, dir).LockDigest()})
	second := makeSettings(extraPack(t))
	d := deployment{executionSettings: first, ExecutionPacks: []executionPack{{executionSettings: second}}}
	var out bytes.Buffer
	defer log.SetOutput(log.Writer())
	log.SetOutput(&out)
	// Fail only the temporary mount probe, without changing host policy.
	tmp := t.TempDir()
	t.Setenv("TMPDIR", filepath.Join(tmp, "absent"))
	c, _, err := d.executors(t.Context(), f.roots, nil)
	requireOK(t, err)
	if c.Environment.Isolation != "unavailable" || strings.Count(out.String(), "mount_setattr") != 1 || !strings.Contains(out.String(), "doctor") || strings.Contains(out.String(), dir) {
		t.Fatal(c.Environment, out.String())
	}

	// A new site load probes afresh and the server retains its writable view.
	out.Reset()
	t.Setenv("TMPDIR", tmp)
	c, _, err = d.executors(t.Context(), f.roots, nil)
	requireOK(t, err)
	if c.Environment.Isolation == "unavailable" || out.Len() != 0 {
		t.Fatal(c.Environment, out.String())
	}
	entries, err := os.ReadDir(tmp)
	requireOK(t, err)
	if len(entries) != 0 {
		t.Fatal("mount probe leaked scratch directory")
	}
}
