// Added to cmd/helixweave by check_prepare_pack.py -overlay only.
package main

import (
	"maps"
	"os"
	"path/filepath"
	"slices"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestPreparedDockerImages(t *testing.T) {
	for _, tc := range []struct {
		name         string
		keys, images int
		flags        []string
	}{{"bulk-exec", 55, 24, []string{"--include-nextflow-config"}}, {"test-exec", 68, 27, []string{"--nextflow-profile", "test"}}} {
		t.Run(tc.name, func(t *testing.T) {
			dir := filepath.Join(os.Getenv("PREPARED_FIXTURES"), tc.name)
			src, err := openReference(dir)
			requireOK(t, err)
			wf, err := pack.PreviewInstalled(src)
			requireOK(t, err)
			coords := wf.TaskCoordinates()
			requireOK(t, src.Close())
			counts := map[string]int{}
			var shared string
			for _, tag := range coords {
				counts[tag]++
				if counts[tag] > counts[shared] {
					shared = tag
				}
			}
			if len(counts) != tc.images || len(coords) != tc.keys || counts[shared] < 2 {
				t.Fatal(counts)
			}
			d, cfg := countSite(t)
			root, err := openReference(d.Volumes["reference_root"])
			requireOK(t, err)
			_, slots := wf.ReferenceRequirements()
			files := map[string]string{}
			for _, slot := range slots {
				files[slot] = slot + ".txt"
				writeFixture(t, d.Volumes["reference_root"], files[slot], "synthetic")
			}
			d.Reference, err = wf.PrepareReference(root, "synth", "ref2", "synth", files, map[string]string{"annotation_style": "gencode"})
			requireOK(t, err)
			requireOK(t, root.Close())
			d.References = nil
			writeFixture(t, filepath.Dir(cfg), "site.json", d)
			f := newDockerFixture(t, slices.Collect(maps.Keys(counts))...)
			args := append([]string{filepath.Join(t.TempDir(), "new"), "--pack", dir, "--config", cfg, "--reference", "ref2", "--local-admin"}, tc.flags...)
			if wf.Tables() {
				missing := f.run(false, true, false, args...)
				if !slices.Contains(missing.Missing, "TableValidator") {
					t.Fatal("missing validator did not block preview", missing.Missing)
				}
				tableSite(t, "/proc/self/exe")(&d)
			}
			hot := f.run(false, true, true, args...)
			if hot.hasGaps() || len(hot.Images) != tc.images || len(hot.Filled.TaskImages) != tc.keys {
				t.Fatal("incomplete hot cache")
			}
			for key, tag := range coords {
				if hot.Filled.TaskImages[key].Image != fixturePin(tag) {
					t.Fatal("wrong full-name binding", key)
				}
			}
			delete(f.cache, fixturePin(shared))
			off := f.run(false, true, false, append(slices.Clone(args), "--offline")...)
			if !slices.Equal(off.Missing, []string{shared}) || len(f.pulls)+len(f.queries) != 0 {
				t.Fatal(off.Missing)
			}
			gap := f.run(false, true, true, args...)
			f.decision = "approve " + wf.ID() + "@" + wf.Version()
			saved := f.run(false, false, true, onlineConfirmation(t, args, gap)...)
			if !saved.Written || !slices.Equal(f.pulls, []string{fixturePin(shared)}) || !maps.Equal(saved.Filled.TaskImages, hot.Filled.TaskImages) {
				t.Fatal(f.pulls)
			}
			t.Logf("%d full keys, %d unique, %d keys share the one missing image", tc.keys, tc.images, counts[shared])
		})
	}
}
