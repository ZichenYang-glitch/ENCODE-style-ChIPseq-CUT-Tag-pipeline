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
	if _, err := SelectFiles([]pack.LaunchFile{ref, ref}); err != nil {
		t.Fatal("shared reference member", err)
	}
	for _, name := range []string{ref.Path, "nested", ref.Path + "/child", "plan", "plan/samples.csv", "results/old", ".nextflow/history", "nextflow.config", "envelope", "/abs", "a/../ref", "./ref"} {
		read.Path = name
		if _, err := SelectFiles([]pack.LaunchFile{read, ref}); err == nil {
			t.Errorf("accepted conflicting path %q", name)
		}
	}
	read.Path = "nested/foreign.fq"
	if _, err := SelectFiles([]pack.LaunchFile{read, ref}); err != nil {
		t.Fatal("independent files may share a parent", err)
	}
	ref.Slot = pack.ReferenceSlot{Kind: "directory", Path: "nested"}
	if _, err := SelectFiles([]pack.LaunchFile{ref, read}); err == nil {
		t.Fatal("read added to an exact reference directory")
	}
	ref.Slot = pack.ReferenceSlot{Kind: "prefix", Path: "nested/index"}
	ref.Path = "nested/index.1.bt2"
	for _, name := range []string{"nested/index/read.fq", "nested/index.1.bt2l/lane/read.fq", "nested/index.extra.bt2/read.fq", "nested/index.bt2l"} {
		read.Path = name
		if _, err := SelectFiles([]pack.LaunchFile{read, ref}); err == nil {
			t.Errorf("read alters the reference prefix inventory: %q", name)
		}
	}
	for _, name := range []string{"nested/index2.1.bt2l/read.fq", "nested/index.v2/read.fq", "nested/index.other/child.bt2/read.fq"} {
		read.Path = name
		if _, err := SelectFiles([]pack.LaunchFile{ref, read}); err != nil {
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
			sel, err := SelectFiles([]pack.LaunchFile{f})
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
			traceOK(t, d.checkpoint(i, r)) // also works after losing the invocation-local selection
			traceOK(t, local.CheckResume(i, session))
			switch mode {
			case "source-after-copy":
				replace(src, false)
			case "rebound":
				other := launchFile(t, t.TempDir(), f.Path, value, f.RootID)
				changed, err := SelectFiles([]pack.LaunchFile{other})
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
	sel, err := SelectFiles([]pack.LaunchFile{f, f})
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
	traceOK(t, local.checkpoint(i, traceFixture(t, d, i, base, 1, "COMPLETED", nil)))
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
