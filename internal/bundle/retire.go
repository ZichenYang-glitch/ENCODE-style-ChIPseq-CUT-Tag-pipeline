package bundle

import (
	"errors"
	"fmt"
	"os"
	"path"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type targetIdentity struct{ Device, Inode uint64 }

func identity(root *safefs.Root, name string, directory bool) (targetIdentity, error) {
	var f *os.File
	var err error
	if directory {
		f, err = root.Directory(name)
	} else {
		f, err = root.Read(name)
	}
	if err != nil {
		return targetIdentity{}, err
	}
	defer func() { _ = f.Close() }()
	st, err := f.Stat()
	if err != nil {
		return targetIdentity{}, err
	}
	id := st.Sys().(*syscall.Stat_t)
	return targetIdentity{id.Dev, id.Ino}, nil
}

func (s *Store) recorded(key string) (bool, error) {
	f, err := s.db.Read(s.control + "/" + key)
	if missing(err) {
		return false, nil
	}
	if err != nil {
		return false, err
	}
	return true, f.Close()
}

// retire binds one operation to the original inode, then durably records its
// same-volume quarantine before unlinking. Only that evidence permits recovery
// to accept a missing target. Replaying an old cache purge cannot delete a new cache.
func (s *Store) retire(root *safefs.Root, source, key string, directory, optional bool) error {
	done, err := s.recorded(key + ".done")
	if err != nil || done {
		return err
	}
	dst := path.Dir(source) + "/.retired-" + key
	var want targetIdentity
	err = metadata(s.db, s.control+"/"+key+".target", &want)
	if missing(err) {
		want, err = identity(root, source, directory)
		if missing(err) && optional {
			return s.record(key+".done", "absent")
		}
		if err != nil {
			return err
		}
		if err = s.record(key+".target", want); err != nil {
			return err
		}
	} else if err != nil {
		return err
	}
	isolated, err := s.recorded(key + ".isolated")
	if err != nil {
		return err
	}
	got, err := identity(root, dst, directory)
	if missing(err) {
		if isolated {
			if err = root.SyncDirectory(path.Dir(dst)); err != nil {
				return err
			}
			return s.record(key+".done", "removed")
		}
		got, err = identity(root, source, directory)
		if err != nil {
			return fmt.Errorf("retirement source unavailable: %w", err)
		}
		if got != want {
			return errors.New("retirement source changed")
		}
		if err = root.Rename(source, dst); err != nil {
			return err
		}
		got, err = identity(root, dst, directory)
	}
	if err != nil {
		return err
	}
	if got != want {
		return errors.New("quarantine identity mismatch")
	}
	// Retry the directory fsync as well when recovering a rename observed after
	// a crash, before creating any positive evidence that the move is durable.
	if err = root.SyncDirectory(path.Dir(dst)); err != nil {
		return err
	}
	if err = s.record(key+".isolated", want); err != nil {
		return err
	}
	if directory {
		err = removeTree(root, dst)
	} else {
		err = root.Remove(dst, false)
	}
	if err != nil {
		return err
	}
	return s.record(key+".done", "removed")
}
