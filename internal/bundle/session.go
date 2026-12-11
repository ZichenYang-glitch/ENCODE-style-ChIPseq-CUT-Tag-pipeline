package bundle

import (
	"crypto/rand"
	"errors"
	"io/fs"
	"os"
	"time"
)

// A session spans requests, including controller restarts. Its independent
// response pins remain held even when the session expires.
type Session struct {
	store          *Store
	Generation, ID string
}

func (s *Store) Session(g string, until time.Time) (*Session, error) {
	guard, err := s.lock()
	if err != nil {
		return nil, err
	}
	defer func() { _ = guard.Close() }()
	if err = s.checkGone(g); err != nil {
		return nil, err
	}
	f, err := s.volume.Directory(s.base + "/generations/" + g)
	if err != nil {
		return nil, err
	}
	_ = f.Close()
	if !until.After(time.Now()) {
		return nil, fs.ErrInvalid
	}
	p := &Session{s, g, rand.Text()}
	if err = s.db.EnsureDir(p.directory()); err != nil {
		return nil, err
	}
	if err = writeJSON(s.db, p.directory()+"/"+p.ID, until.UTC()); err != nil {
		return nil, err
	}
	return p, nil
}
func (p Session) directory() string { return p.store.control + "/sessions-" + p.Generation }
func (p Session) Close() error {
	if !identifier.MatchString(p.ID) || !identifier.MatchString(p.Generation) {
		return fs.ErrInvalid
	}
	lock, err := p.store.lock()
	if err != nil {
		return err
	}
	defer func() { _ = lock.Close() }()
	err = p.store.db.Remove(p.directory()+"/"+p.ID, false)
	if missing(err) {
		return nil
	}
	return err
}

// Reader validates a previously registered session and atomically acquires a
// distinct response pin before releasing the publication lock.
func (s *Store) SessionReader(g, id string) (*Pin, error) {
	if !identifier.MatchString(id) || !identifier.MatchString(g) {
		return nil, fs.ErrInvalid
	}
	lock, err := s.lock()
	if err != nil {
		return nil, err
	}
	defer func() { _ = lock.Close() }()
	p := Session{s, g, id}
	var until time.Time
	if err = metadata(s.db, p.directory()+"/"+id, &until); err != nil {
		return nil, err
	}
	if !time.Now().Before(until) {
		return nil, fs.ErrPermission
	}
	return s.pinLocked(g)
}
func (s *Store) exclusive(g string) (*os.File, error) {
	p := Session{store: s, Generation: g}
	f, err := s.db.Directory(p.directory())
	if err == nil {
		entries, e := f.ReadDir(-1)
		_ = f.Close()
		if e != nil {
			return nil, e
		}
		for _, entry := range entries {
			n := p.directory() + "/" + entry.Name()
			var until time.Time
			if e = metadata(s.db, n, &until); e != nil {
				return nil, e
			}
			if time.Now().Before(until) {
				return nil, errors.New("active generation session")
			}
			if e = s.db.Remove(n, false); e != nil {
				return nil, e
			}
		}
	} else if !missing(err) {
		return nil, err
	}
	return s.db.Lock(s.control+"/pin-"+g, false, true)
}
