package runner

import (
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

func launchFile(t *testing.T, dir, name, data, alias string) pack.LaunchFile {
	t.Helper()
	p := filepath.Join(dir, name)
	traceOK(t, os.MkdirAll(filepath.Dir(p), 0700))
	traceOK(t, os.WriteFile(p, []byte(data), 0600))
	st, err := os.Stat(p)
	traceOK(t, err)
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	traceOK(t, err)
	t.Cleanup(func() { _ = root.Close() })
	return pack.LaunchFile{AdmittedFile: pack.AdmittedFile{Root: root, RootID: alias, Path: name, Size: st.Size(), SHA256: pack.Digest([]byte(data))}, Stamp: pack.FileStamp(st)}
}

func TestNextflowInputConflicts(t *testing.T) {
	ref := launchFile(t, t.TempDir(), "nested/ref", "content", "")
	read := launchFile(t, t.TempDir(), ref.Path, "content", "reads")
	if _, err := SelectFiles("nextflow", []pack.LaunchFile{ref, ref}); err != nil {
		t.Fatal("shared reference member", err)
	}
	for _, name := range []string{ref.Path, "nested", ref.Path + "/child", "plan", "plan/samples.csv", "results/old", ".nextflow/history", "nextflow.config", "envelope", "/abs", "a/../ref", "./ref"} {
		read.Path = name
		if _, err := SelectFiles("nextflow", []pack.LaunchFile{read, ref}); err == nil {
			t.Errorf("accepted conflicting path %q", name)
		}
	}
	read.Path = "nested/foreign.fq"
	if _, err := SelectFiles("nextflow", []pack.LaunchFile{read, ref}); err != nil {
		t.Fatal("independent files may share a parent", err)
	}
	ref.Slot = pack.ReferenceSlot{Kind: "directory", Path: "nested"}
	if _, err := SelectFiles("nextflow", []pack.LaunchFile{ref, read}); err == nil {
		t.Fatal("read added to an exact reference directory")
	}
	ref.Slot = pack.ReferenceSlot{Kind: "prefix", Path: "nested/index"}
	ref.Path = "nested/index.1.bt2"
	for _, name := range []string{"nested/index/read.fq", "nested/index.1.bt2l/lane/read.fq", "nested/index.extra.bt2/read.fq", "nested/index.bt2l"} {
		read.Path = name
		if _, err := SelectFiles("nextflow", []pack.LaunchFile{read, ref}); err == nil {
			t.Errorf("read alters the reference prefix inventory: %q", name)
		}
	}
	for _, name := range []string{"nested/index2.1.bt2l/read.fq", "nested/index.v2/read.fq", "nested/index.other/child.bt2/read.fq"} {
		read.Path = name
		if _, err := SelectFiles("nextflow", []pack.LaunchFile{ref, read}); err != nil {
			t.Errorf("read outside the index prefix rejected: %q: %v", name, err)
		}
	}
}

func TestNextflowInputDrift(t *testing.T) {
	for _, mode := range []string{"hash", "size", "source-missing", "source-replaced", "source-link", "source-after-copy", "rebound", "preexisting", "premature-output", "copy-missing", "copy-replaced", "copy-edited", "copy-link", "copy-aliased", "extra", "directory", "no-seal", "unbound"} {
		t.Run(mode, func(t *testing.T) {
			d, i, base := setup(t, "nextflow", "apptainer")
			inputs := traceInputs(t, d)
			dir := t.TempDir()
			const value = "fixture"
			f := launchFile(t, dir, "data/nested/item", value, "root")
			src := filepath.Join(dir, f.Path)
			dest := filepath.Join(base, "runs/run/cache/launch", f.Path)
			replace := func(name string, link bool) {
				t.Helper()
				st, err := os.Stat(name)
				traceOK(t, err)
				other := filepath.Join(t.TempDir(), "same")
				traceOK(t, os.WriteFile(other, []byte(value), st.Mode()))
				traceOK(t, os.Chtimes(other, st.ModTime(), st.ModTime()))
				if link {
					traceOK(t, os.Remove(name))
					traceOK(t, os.Symlink(other, name))
					return
				}
				traceOK(t, os.Rename(other, name))
			}
			switch mode {
			case "hash":
				f.SHA256 = strings.Repeat("a", 64)
			case "size":
				f.Size++
			case "source-missing":
				traceOK(t, os.Remove(src))
			case "source-replaced", "source-link":
				replace(src, mode == "source-link")
			case "preexisting":
				traceOK(t, os.MkdirAll(filepath.Dir(dest), 0700))
				traceOK(t, os.WriteFile(dest, []byte(value), 0400))
			}
			sel, err := SelectFiles("nextflow", []pack.LaunchFile{f})
			traceOK(t, err)
			local := d.WithFiles(sel)
			err = local.Materialize(i, inputs)
			switch mode {
			case "hash", "size", "source-missing", "source-replaced", "source-link", "preexisting":
				if err == nil {
					t.Fatal("accepted invalid source or destination")
				}
				return
			}
			traceOK(t, err)
			if mode == "premature-output" {
				traceOK(t, os.Mkdir(filepath.Join(base, "runs/run/cache/launch/results"), 0700))
				if local.stagePlan(i) == nil {
					t.Fatal("adopted outputs before the first launch")
				}
				return
			}
			traceOK(t, local.stagePlan(i))
			r := traceFixture(t, d, i, base, 1, "COMPLETED", nil)
			checkTraceSession(t, d, i, r) // also works after losing the invocation-local selection
			traceOK(t, local.CheckResume(i, session))
			switch mode {
			case "source-after-copy":
				replace(src, false)
			case "rebound":
				other := launchFile(t, t.TempDir(), f.Path, value, f.RootID)
				changed, err := SelectFiles("nextflow", []pack.LaunchFile{other})
				traceOK(t, err)
				local = d.WithFiles(changed)
			case "copy-missing":
				traceOK(t, os.Remove(dest))
			case "copy-replaced", "copy-link":
				replace(dest, mode == "copy-link")
			case "copy-edited":
				st, err := os.Stat(dest)
				traceOK(t, err)
				traceOK(t, os.Chmod(dest, 0600))
				traceOK(t, os.WriteFile(dest, []byte("changed"), 0400))
				traceOK(t, os.Chmod(dest, 0400))
				traceOK(t, os.Chtimes(dest, st.ModTime(), st.ModTime()))
			case "copy-aliased":
				traceOK(t, os.Link(dest, filepath.Join(t.TempDir(), "alias")))
			case "extra":
				traceOK(t, os.WriteFile(dest+".extra", []byte(value), 0400))
			case "directory":
				traceOK(t, os.Mkdir(dest+".dir", 0700))
			case "no-seal":
				traceOK(t, d.DB.Remove("locks/run/cache.json", false))
			case "unbound":
				local = d
			}
			if local.CheckResume(i, session) == nil {
				t.Fatal("accepted drifted view before reservation")
			}
			i.Parent, i.Attempt, i.Number, i.Epoch, i.Session = i.Attempt, "a2", 2, 2, session
			if local.Materialize(i, inputs) == nil {
				t.Fatal("rematerialized or accepted drift on resume")
			}
		})
	}
}

func TestNextflowInputReopen(t *testing.T) {
	d, i, base := setup(t, "nextflow", "apptainer")
	inputs := traceInputs(t, d)
	dir := t.TempDir()
	f := launchFile(t, dir, "index/a", "synthetic", "")
	sel, err := SelectFiles("nextflow", []pack.LaunchFile{f, f})
	traceOK(t, err)
	local := d.WithFiles(sel)
	traceOK(t, local.Materialize(i, inputs))
	src, dest := filepath.Join(dir, f.Path), filepath.Join(base, "runs/run/cache/launch", f.Path)
	source, err := os.Stat(src)
	traceOK(t, err)
	staged, err := os.Stat(dest)
	traceOK(t, err)
	if os.SameFile(source, staged) || staged.Mode().Perm() != 0400 {
		t.Fatal("expected a private read-only copy")
	}
	fd, err := unix.InotifyInit1(unix.IN_NONBLOCK | unix.IN_CLOEXEC)
	traceOK(t, err)
	defer func() { _ = unix.Close(fd) }()
	for _, name := range []string{src, dest} {
		_, err = unix.InotifyAddWatch(fd, name, unix.IN_ACCESS|unix.IN_MODIFY|unix.IN_ATTRIB|unix.IN_DELETE_SELF)
		traceOK(t, err)
	}
	traceOK(t, local.Materialize(i, inputs)) // controller replay before claim
	traceOK(t, local.stagePlan(i))
	checkTraceSession(t, local, i, traceFixture(t, d, i, base, 1, "COMPLETED", nil))
	traceOK(t, local.CheckResume(i, session))
	i.Parent, i.Attempt, i.Number, i.Epoch, i.Session = i.Attempt, "a2", 2, 2, session
	traceOK(t, local.Materialize(i, inputs))
	argv, _, err := local.command(i)
	traceOK(t, err)
	traceOK(t, local.stagePlan(i))
	if strings.Contains(strings.Join(argv, "\n"), dir) {
		t.Fatal("source leaked to engine")
	}
	if _, err := unix.Read(fd, make([]byte, 1024)); !errors.Is(err, unix.EAGAIN) {
		t.Fatal("materialization replay read or modified a sealed file", err)
	}
}

func TestSnakemakeInputConflicts(t *testing.T) {
	f := launchFile(t, t.TempDir(), "item", "marker", "reads")
	for _, name := range []string{"plan/samples.tsv", "results/previous", ".snakemake", ".snakemake/metadata/old", "envelope"} {
		f.Path = name
		if _, err := SelectFiles("snakemake", []pack.LaunchFile{f}); err == nil {
			t.Errorf("accepted reserved path %q", name)
		}
	}
	f.Path = ".snakemake/item"
	_, err := SelectFiles("nextflow", []pack.LaunchFile{f})
	traceOK(t, err) // only the current engine reserves its native directory
}

func TestSnakemakeInputSeal(t *testing.T) {
	for _, mode := range []string{"preexisting", "wrong-attempt", "no-seal", "extra", "early-results", "replaced", "missing-after-drain", "extra-after-drain"} {
		t.Run(mode, func(t *testing.T) {
			d, i, work := setup(t, "snakemake", "local")
			f := launchFile(t, t.TempDir(), "item", "marker", "reads")
			ref := launchFile(t, t.TempDir(), "refs/value", "marker", "")
			sel, err := SelectFiles(i.Engine, []pack.LaunchFile{f, ref})
			traceOK(t, err)
			if d.WithFiles(sel).Materialize(i, nil) == nil {
				t.Fatal("legacy Snakemake accepted selected files")
			}
			d.FileOutputs = true
			local := d.WithFiles(sel)
			inputs := map[string][]byte{"params.json": []byte("{}"), "samples.tsv": []byte("sample\nA\n")}
			const base = "runs/run/cache/launch/a1/work/"
			if mode == "preexisting" {
				putTrace(t, d.Work, base+f.Path, "marker")
				if local.Materialize(i, inputs) == nil {
					t.Fatal("adopted a preexisting attempt directory")
				}
				return
			}
			traceOK(t, local.Materialize(i, inputs))
			traceOK(t, local.Materialize(i, inputs)) // same reservation, no new attempt
			if _, _, err := d.command(i); err == nil {
				t.Fatal("missing selection at launch")
			}
			switch mode {
			case "wrong-attempt", "no-seal":
				if mode == "wrong-attempt" {
					i.Attempt = "a2"
					traceOK(t, os.Rename(filepath.Join(work, "runs/run/cache/launch/a1"), filepath.Join(work, "runs/run/cache/launch/a2")))
				} else {
					traceOK(t, d.DB.Remove("locks/run/cache.json", false))
				}
				if local.Materialize(i, inputs) == nil {
					t.Fatal("accepted a view without this attempt's seal")
				}
				return
			}
			putTrace(t, d.DB, "locks/run/plan.json", "{}")
			putTrace(t, d.DB, "locks/run/plan.sha256", pack.Digest([]byte("{}")))
			traceOK(t, d.DB.EnsureDir(area(handle(i))))
			_, _, err = local.command(i)
			traceOK(t, err)
			switch mode {
			case "extra":
				traceOK(t, d.Work.Mkdir(base+".nextflow"))
			case "early-results":
				traceOK(t, d.Work.Mkdir(base+"results"))
			case "replaced":
				name := filepath.Join(work, base, f.Path)
				info, err := os.Stat(name)
				traceOK(t, err)
				traceOK(t, os.Rename(name, filepath.Join(work, "previous")))
				traceOK(t, os.WriteFile(name, []byte("marker"), 0400))
				traceOK(t, os.Chtimes(name, info.ModTime(), info.ModTime()))
			case "missing-after-drain", "extra-after-drain":
				traceOK(t, local.stagePlan(i))
				putTrace(t, d.Work, base+"scratch/value", "private")
				traceOK(t, d.checkPlan(i, false)) // verification no longer has the source roots
				if mode == "extra-after-drain" {
					traceOK(t, os.WriteFile(filepath.Join(work, base, "refs/extra"), []byte("marker"), 0400))
				} else {
					traceOK(t, d.Work.Remove(base+f.Path, false))
				}
				if d.checkPlan(i, false) == nil {
					t.Fatal("verified a changed input inventory")
				}
				return
			}
			if local.stagePlan(i) == nil {
				t.Fatal("accepted a changed input view before launch")
			}
		})
	}
}

func TestSnakemakeInputBinds(t *testing.T) {
	for _, rt := range []string{"docker", "apptainer"} {
		t.Run(rt, func(t *testing.T) {
			d, i, work := setup(t, "snakemake", rt)
			d.FileOutputs = true
			d.Site.Image = "site/image@sha256:" + strings.Repeat("a", 64)
			if rt == "apptainer" {
				d.Site.Image = filepath.Join(t.TempDir(), "marker.sif")
				d.Site.ImageSHA = pack.Digest([]byte("marker"))
				traceOK(t, os.WriteFile(d.Site.Image, []byte("marker"), 0600))
			}
			root := t.TempDir()
			files := []pack.LaunchFile{launchFile(t, root, "item", "one", "reads"), launchFile(t, root, "refs/a", "two", ""), launchFile(t, root, "refs/b", "three", "")}
			selected, err := SelectFiles(i.Engine, files)
			traceOK(t, err)
			local := d.WithFiles(selected)
			traceOK(t, local.Materialize(i, nil))
			args, _, err := local.command(i)
			traceOK(t, err)
			cmd := strings.Join(args, "\n")
			if strings.Contains(cmd, root) {
				t.Fatal("source path leaked to runtime")
			}
			for _, name := range []string{"item", "refs", "plan"} {
				p := filepath.Join(work, "runs/run/cache/launch/a1/work", name)
				bind := "type=bind,src=" + p + ",dst=" + p + ",readonly"
				if rt == "apptainer" {
					bind = p + ":" + p + ":ro"
				}
				if strings.Count(cmd, bind) != 1 {
					t.Fatal("expected one read-only mount for", name)
				}
			}
			i.Run = "ambiguous"
			selected, err = SelectFiles(i.Engine, []pack.LaunchFile{launchFile(t, root, "a,b/file", "marker", "reads")})
			traceOK(t, err)
			local = d.WithFiles(selected)
			traceOK(t, local.Materialize(i, nil))
			if _, _, err := local.command(i); err == nil {
				t.Fatal("accepted ambiguous bind syntax")
			}
		})
	}
}
