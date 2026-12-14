package runner

import (
	"os"
	"path/filepath"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestImageAdmissionIdentity(t *testing.T) {
	d, i, _ := traceSetup(t)
	ref := d.Site.TaskImages["COUNT"]
	processes := map[string]bool{"COUNT": true}
	var images ImageAdmission
	check := func() error { return images.CheckTasks(t.Context(), d.Site, processes) }

	// A digest mismatch must not poison a repaired retry.
	traceOK(t, os.WriteFile(ref.Image, []byte("changed"), 0600))
	if check() == nil {
		t.Fatal("accepted wrong bytes")
	}
	traceOK(t, os.WriteFile(ref.Image, []byte("fixture"), 0600))
	traceOK(t, check())
	if images.CheckTasks(t.Context(), d.Site, map[string]bool{"OTHER": true}) == nil {
		t.Fatal("reused a different Pack's process inventory")
	}
	wrongRuntime := d.Site
	wrongRuntime.Runtime = "docker"
	if images.CheckTasks(t.Context(), wrongRuntime, processes) == nil {
		t.Fatal("reused an Apptainer image as a Docker reference")
	}
	other := filepath.Join(t.TempDir(), filepath.Base(ref.Image))
	traceOK(t, os.WriteFile(other, []byte("changed"), 0600))
	for _, bad := range []TaskImage{
		{Image: ref.Image, SHA256: pack.Digest([]byte("changed"))},
		{Image: other, SHA256: ref.SHA256},
	} {
		d.Site.TaskImages["COUNT"] = bad
		if check() == nil {
			t.Fatal("accepted different image or lock", bad)
		}
	}
	d.Site.TaskImages["COUNT"] = ref
	traceOK(t, check())

	// Even identical bytes at a replaced path require a fresh admission.
	before, err := os.Stat(ref.Image)
	traceOK(t, err)
	traceOK(t, os.WriteFile(other, []byte("fixture"), 0600))
	traceOK(t, os.Chtimes(other, before.ModTime(), before.ModTime()))
	traceOK(t, os.Rename(other, ref.Image))
	if check() == nil {
		t.Fatal("accepted a replaced SIF during admission")
	}
	traceOK(t, d.Site.CheckImages(t.Context(), processes))
	raw, err := pack.Read(d.DB, "locks/run/trace-plan.json", 1<<20)
	traceOK(t, err)
	traceOK(t, d.CheckLaunch(i.Run, pack.Digest(raw)))
	traceOK(t, os.WriteFile(ref.Image, []byte("changed"), 0600))
	if d.CheckLaunch(i.Run, pack.Digest(raw)) == nil {
		t.Fatal("launch reused a prior image check")
	}
}

func TestImageAdmissionSingleSIF(t *testing.T) {
	dir := t.TempDir()
	target := filepath.Join(dir, "fixture.sif")
	traceOK(t, os.WriteFile(target, []byte("fixture"), 0600))
	s := Site{Runtime: "apptainer", Image: filepath.Join(dir, "alias.sif"), ImageSHA: pack.Digest([]byte("fixture"))}
	traceOK(t, os.Symlink(target, s.Image))
	var images ImageAdmission
	traceOK(t, images.CheckSingleSIF(s))
	// A legacy single-image probe cannot waive the task image path checks.
	site := Site{Engine: "nextflow", Version: "test", Runtime: s.Runtime, TaskImages: map[string]TaskImage{"ONE": {s.Image, s.ImageSHA}}}
	if images.CheckTasks(t.Context(), site, map[string]bool{"ONE": true}) == nil {
		t.Fatal("reused a symlink for a Nextflow task")
	}
	s.ImageSHA = pack.Digest([]byte("other"))
	if images.CheckSingleSIF(s) == nil {
		t.Fatal("accepted a conflicting single-image lock")
	}
}
