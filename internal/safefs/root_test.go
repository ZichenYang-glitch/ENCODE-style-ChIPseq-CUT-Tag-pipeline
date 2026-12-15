package safefs

import (
	"errors"
	"io/fs"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"golang.org/x/sys/unix"
)

func TestMountAdmission(t *testing.T) {
	for _, r := range []Role{Database, Work, Bundle, Reference} {
		if err := admit(r, "ext4", unix.EXT4_SUPER_MAGIC, Options{}); err != nil {
			t.Fatal(err)
		}
	}
	for typ, magic := range map[string]int64{"nfs": unix.NFS_SUPER_MAGIC, "lustre": 0x0bd00bd0, "gpfs": 0x47504653, "cifs": 0xff534d42, "ceph": 0x00c36400, "fuse": unix.FUSE_SUPER_MAGIC, "ext4": unix.NFS_SUPER_MAGIC} {
		if admit(Database, typ, magic, Options{true, true}) == nil {
			t.Fatal(typ)
		}
	}
	for _, r := range []Role{Work, Bundle} {
		if admit(r, "nfs", unix.NFS_SUPER_MAGIC, Options{}) == nil || admit(r, "nfs", unix.NFS_SUPER_MAGIC, Options{SiteVerified: true}) != nil {
			t.Fatal(r)
		}
	}
	for typ, magic := range map[string]int64{"overlay": unix.OVERLAYFS_SUPER_MAGIC, "tmpfs": unix.TMPFS_MAGIC} {
		if admit(Database, typ, magic, Options{}) == nil || admit(Database, typ, magic, Options{TemporaryCI: true}) != nil {
			t.Fatal(typ)
		}
	}
}
func TestBoundRoot(t *testing.T) {
	dir := t.TempDir()
	outside := t.TempDir()
	if err := os.Symlink(outside, dir+"/link"); err != nil {
		t.Fatal(err)
	}
	if r, err := Open(Work, dir+"/link", Options{TemporaryCI: true}); err == nil {
		_ = r.Close()
		t.Fatal("followed root symlink")
	}
	r, err := Open(Work, dir, Options{TemporaryCI: true})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = r.Close() }()
	if r.Mount().ID == 0 {
		t.Fatal("missing mount ID")
	}
	if err = r.Write("file", strings.NewReader("saved"), false); err != nil {
		t.Fatal(err)
	}
	if err = r.Write("file", strings.NewReader("overwrite"), false); !errors.Is(err, fs.ErrExist) {
		t.Fatal(err)
	}
	if err = r.Write("file", strings.NewReader("new"), true); err != nil {
		t.Fatal(err)
	}
	for _, name := range []string{"../outside", "/file", ".", "a//x", "link/x", "bad\x00"} {
		if err = r.Write(name, strings.NewReader("x"), false); err == nil {
			t.Fatal(name)
		}
	}
	if err = unix.Mkfifo(dir+"/fifo", 0600); err != nil {
		t.Fatal(err)
	}
	if _, err = r.Read("fifo"); err == nil {
		t.Fatal("accepted FIFO")
	}
	ref, err := Open(Reference, dir, Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = ref.Close() }()
	if err = ref.Remove("file", false); err == nil {
		t.Fatal("writable reference")
	}
	if _, err = ref.StageReadOnly("item", strings.NewReader("data")); !errors.Is(err, fs.ErrPermission) {
		t.Fatal("staged on a reference root", err)
	}
	for _, name := range []string{"file", "link/item", "../item"} {
		if _, err = r.StageReadOnly(name, strings.NewReader("data")); err == nil {
			t.Fatal("accepted unsafe or occupied staging path", name)
		}
	}
	if err = pairCheck(t, dir, dir); err == nil {
		t.Fatal("aliased roots")
	}
	base := filepath.Dir(dir)
	if err = pairCheck(t, base, dir); err == nil {
		t.Fatal("nested roots")
	}
	// /proc is a registered, distinct mount; '/' must not silently traverse it.
	top, err := Open(Reference, "/", Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = top.Close() }()
	if f, err := top.Read("proc/version"); err == nil {
		_ = f.Close()
		t.Fatal("crossed mount")
	}
}

func TestWritePairPreservesFirstOnPreparationFailure(t *testing.T) {
	dir := t.TempDir()
	root, err := Open(Work, dir, Options{TemporaryCI: true})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()
	if err := root.Write("form", strings.NewReader("old"), false); err != nil {
		t.Fatal(err)
	}
	if err := os.Symlink("form", dir+"/link"); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(dir+"/source", []byte("unchanged"), 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.Link(dir+"/source", dir+"/hard"); err != nil {
		t.Fatal(err)
	}
	if err := root.Mkdir("directory"); err != nil {
		t.Fatal(err)
	}
	for _, name := range []string{"link", "directory", "hard", "../escape", "form"} {
		if err := root.WritePair("form", []byte("new"), name, []byte("lock")); err == nil {
			t.Errorf("accepted %s", name)
		}
	}
	if data, err := os.ReadFile(dir + "/form"); err != nil || string(data) != "old" {
		t.Fatalf("first file changed: %q, %v", data, err)
	}
	if names, err := os.ReadDir(dir); err != nil || len(names) != 5 {
		t.Fatalf("unexpected staging residue: %v, %v", names, err)
	}
}

func pairCheck(t *testing.T, db, work string) error {
	t.Helper()
	roots, err := OpenVolumes(map[Role]string{Database: db, Work: work, Bundle: t.TempDir(), Reference: t.TempDir()}, Options{TemporaryCI: true})
	for _, r := range roots {
		_ = r.Close()
	}
	return err
}
func TestOpenVolumes(t *testing.T) {
	if err := pairCheck(t, t.TempDir(), t.TempDir()); err != nil {
		t.Fatal(err)
	}
}
