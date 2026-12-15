package safefs

import (
	"bytes"
	"crypto/rand"
	"errors"
	"io"
	"io/fs"
	"os"
	"path"
	"strings"

	"golang.org/x/sys/unix"
)

// SyncDirectory makes already-observed directory entry changes durable on retry.
func (r *Root) SyncDirectory(name string) error {
	dir, err := r.Directory(name)
	if err != nil {
		return err
	}
	return errors.Join(dir.Sync(), dir.Close())
}

// Mkdir creates a private directory and syncs its entry.
func (r *Root) Mkdir(name string) error {
	parent, leaf, err := r.parent(name)
	if err != nil {
		return err
	}
	defer func() { _ = parent.Close() }()
	if err = unix.Mkdirat(int(parent.Fd()), leaf, 0700); err != nil {
		return err
	}
	return parent.Sync()
}
func (r *Root) EnsureDir(name string) error {
	if !Valid(name) || r.role == Reference {
		return fs.ErrInvalid
	}
	prefix := "."
	for _, part := range strings.Split(name, "/") {
		prefix = path.Join(prefix, part)
		err := r.Mkdir(prefix)
		if errors.Is(err, fs.ErrExist) {
			f, e := r.Directory(prefix)
			if e != nil {
				return e
			}
			err = f.Close()
		}
		if err != nil {
			return err
		}
	}
	return nil
}

// Write copies independent bytes, syncs them, then commits the name.
// Without replace an existing entry is never overwritten.
func (r *Root) Write(name string, src io.Reader, replace bool) error {
	parent, leaf, err := r.parent(name)
	if err != nil {
		return err
	}
	defer func() { _ = parent.Close() }()
	fd := int(parent.Fd())
	tmp := ".tmp-" + rand.Text()
	f, err := openAt(fd, tmp, unix.O_WRONLY|unix.O_CREAT|unix.O_EXCL, 0600, beneath|unix.RESOLVE_NO_XDEV)
	if err != nil {
		return err
	}
	defer func() { _ = unix.Unlinkat(fd, tmp, 0) }()
	_, err = io.Copy(f, src)
	if err == nil {
		err = f.Sync()
	}
	if err = errors.Join(err, f.Close()); err != nil {
		return err
	}
	flags := uint(unix.RENAME_NOREPLACE)
	if replace {
		flags = 0
	}
	if err = unix.Renameat2(fd, tmp, fd, leaf, flags); err != nil {
		return err
	}
	return parent.Sync()
}

// StageReadOnly is for an exclusively created, unpublished work tree.
// Return the identity of the actual writer FD, never a reopened pathname.
// The caller seals the whole tree or abandons it on any error.
func (r *Root) StageReadOnly(name string, src io.Reader) (fs.FileInfo, error) {
	if r.role != Work {
		return nil, fs.ErrPermission
	}
	parent, leaf, err := r.parent(name)
	if err != nil {
		return nil, err
	}
	defer func() { _ = parent.Close() }()
	f, err := openAt(int(parent.Fd()), leaf, unix.O_WRONLY|unix.O_CREAT|unix.O_EXCL, 0400, beneath|unix.RESOLVE_NO_XDEV)
	if err != nil {
		return nil, err
	}
	_, err = io.Copy(f, src)
	if err == nil {
		err = f.Sync()
	}
	st, statErr := f.Stat()
	return st, errors.Join(err, statErr, f.Close(), parent.Sync())
}

// WritePair stages both root files before installing them in order.
// Each rename is atomic. Readers must validate the pair after a crash.
func (r *Root) WritePair(first string, a []byte, last string, b []byte) error {
	if first == last || r.role == Reference {
		return fs.ErrInvalid
	}
	dir, err := r.Directory(".")
	if err != nil {
		return err
	}
	defer func() { _ = dir.Close() }()
	fd := int(dir.Fd())
	if err := unix.Flock(fd, unix.LOCK_EX|unix.LOCK_NB); err != nil {
		return err
	}

	staged := ".tmp-" + rand.Text() + "-"
	files := [...]struct {
		name string
		data []byte
		flag uint
	}{{first, a, 0}, {last, b, 0}}
	for i := range files {
		name := files[i].name
		if !Valid(name) || path.Base(name) != name {
			return fs.ErrInvalid
		}
		var st unix.Stat_t
		err := unix.Fstatat(fd, name, &st, unix.AT_SYMLINK_NOFOLLOW)
		switch {
		case errors.Is(err, fs.ErrNotExist):
			files[i].flag = unix.RENAME_NOREPLACE
		case err != nil:
			return err
		case st.Mode&unix.S_IFMT != unix.S_IFREG || st.Nlink != 1:
			return errors.New("expected a regular output file without links")
		default:
			files[i].flag = unix.RENAME_EXCHANGE
		}
		if err := r.Write(staged+name, bytes.NewReader(files[i].data), false); err != nil {
			return err
		}
		defer func() { _ = unix.Unlinkat(fd, staged+name, 0) }()
	}
	// Exchange keeps the previous first file available until the second commits.
	swap := func(i int) error {
		f := files[i]
		return unix.Renameat2(fd, staged+f.name, fd, f.name, f.flag)
	}
	if err := swap(0); err != nil {
		return err
	}
	if err := swap(1); err != nil {
		if files[0].flag == unix.RENAME_EXCHANGE {
			return errors.Join(err, swap(0))
		}
		return errors.Join(err, unix.Unlinkat(fd, first, 0))
	}
	return dir.Sync()
}

// Rename performs a same-volume no-replace move between bound directories.
func (r *Root) Rename(from, to string) error {
	src, leaf, err := r.parent(from)
	if err != nil {
		return err
	}
	defer func() { _ = src.Close() }()
	dst, target, err := r.parent(to)
	if err != nil {
		return err
	}
	defer func() { _ = dst.Close() }()
	if err = unix.Renameat2(int(src.Fd()), leaf, int(dst.Fd()), target, unix.RENAME_NOREPLACE); err != nil {
		return err
	}
	return errors.Join(src.Sync(), dst.Sync())
}
func (r *Root) Remove(name string, directory bool) error {
	p, leaf, err := r.parent(name)
	if err != nil {
		return err
	}
	defer func() { _ = p.Close() }()
	flags := 0
	if directory {
		flags = unix.AT_REMOVEDIR
	}
	if err = unix.Unlinkat(int(p.Fd()), leaf, flags); err != nil {
		return err
	}
	return p.Sync()
}

// Lock returns an independent open file description. Close releases it.
// Place stable lock files in the admitted local control volume.
func (r *Root) Lock(name string, shared, nonblock bool) (*os.File, error) {
	if r.role != Database {
		return nil, fs.ErrPermission
	}
	f, err := r.file(name, unix.O_RDWR|unix.O_CREAT, 0600)
	if err != nil {
		return nil, err
	}
	op := unix.LOCK_EX
	if shared {
		op = unix.LOCK_SH
	}
	if nonblock {
		op |= unix.LOCK_NB
	}
	for {
		err = unix.Flock(int(f.Fd()), op)
		if !errors.Is(err, unix.EINTR) {
			break
		}
	}
	if err != nil {
		_ = f.Close()
		return nil, err
	}
	return f, nil
}
