// Loaded only by check_test_source.py via go test -overlay.
package main

import (
	"errors"
	"io/fs"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// Check the entry in isolation without approving a lock or starting a site.
func TestBulkSourceReview(t *testing.T) {
	bin, err := os.ReadFile("/proc/self/exe")
	requireOK(t, err)
	for _, name := range []string{"draft", "source review"} {
		t.Run(name, func(t *testing.T) {
			var d deployment
			var site runner.Site
			requireOK(t, loadConfig(filepath.Join(os.Getenv("BULK_SOURCE_FIXTURE"), name, "site.json"), &d))
			requireOK(t, loadConfig(d.SiteProfile, &site))
			// This test runs in a different executable. Only adapt its own validator digest in memory.
			site.TableValidator.SHA256 = pack.Digest(bin)
			root, err := openReference(d.PackDir)
			requireOK(t, err)
			defer func() { _ = root.Close() }()
			wf, err := pack.Compile(root)
			requireOK(t, err)
			check := func() error { return d.checkEntry(root, wf, site) }
			if name == "draft" {
				if err := check(); !errors.Is(err, fs.ErrNotExist) {
					t.Fatalf("expected missing entry, got %v", err)
				}
				site.Entry = filepath.Join(d.PackDir, "main.nf")
				writeFixture(t, d.PackDir, "main.nf", emptyEntry)
				writeFixture(t, d.PackDir, "nextflow.config", "// marker\n")
				if err := check(); err == nil || !strings.Contains(err.Error(), "upstream.git_root") {
					t.Fatalf("expected missing Git source, got %v", err)
				}
				return
			}
			requireOK(t, check())
			writeFixture(t, filepath.Dir(site.Entry), "nextflow.config", "// changed\n")
			// Like startup, measure the installed tree once per admission.
			if _, err := pack.Compile(root); err == nil || !strings.Contains(err.Error(), "source tree mismatch") {
				t.Fatalf("expected source mismatch at the next admission, got %v", err)
			}
		})
	}
}
