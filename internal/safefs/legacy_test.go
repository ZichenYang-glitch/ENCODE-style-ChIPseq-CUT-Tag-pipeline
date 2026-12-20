package safefs

import (
	"errors"
	"io/fs"
	"os"
	"testing"

	"golang.org/x/sys/unix"
)

func TestLegacyWalkBoundaries(t *testing.T) {
	d := t.TempDir()
	if err := os.Mkdir(d+"/sub", 0700); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(d+"/sub/value", []byte("ok"), 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.Symlink(d+"/sub", d+"/link"); err != nil {
		t.Fatal(err)
	}
	if err := os.Symlink("value", d+"/sub/alias"); err != nil {
		t.Fatal(err)
	}
	fd, err := unix.Open(d, unix.O_DIRECTORY|unix.O_PATH|unix.O_CLOEXEC, 0)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = unix.Close(fd) }()
	open := func(name string) error {
		f, err := walkAt(fd, name, unix.O_RDONLY|unix.O_NONBLOCK, 0, beneath|unix.RESOLVE_NO_XDEV)
		if err == nil {
			return f.Close()
		}
		return err
	}
	if err := open("sub/value"); err != nil {
		t.Fatal(err)
	}
	for _, bad := range []string{"sub/alias", "link/value", "sub/../sub/value", "/sub/value", "sub//value"} {
		if open(bad) == nil {
			t.Fatal("unexpected path admission", bad)
		}
	}
	if err := os.Chmod(d+"/sub", 0777); err != nil {
		t.Fatal(err)
	}
	if err := open("sub/value"); !errors.Is(err, fs.ErrPermission) {
		t.Fatal("untrusted parent", err)
	}
	root, err := unix.Open("/", unix.O_DIRECTORY|unix.O_PATH|unix.O_CLOEXEC, 0)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = unix.Close(root) }()
	if f, err := walkAt(root, "proc/version", unix.O_RDONLY, 0, beneath|unix.RESOLVE_NO_XDEV); !errors.Is(err, unix.EXDEV) {
		if f != nil {
			_ = f.Close()
		}
		t.Fatal("unexpected mount boundary result", err)
	}
}
