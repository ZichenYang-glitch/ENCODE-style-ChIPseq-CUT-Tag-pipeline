package bundle

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"os"
	"path"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Store binds one run on the controlled database and scientific volumes.
// Locks and tombstones outlive all scientific generations.
type Store struct {
	db, volume         *safefs.Root
	run, base, control string
}

func New(db, volume *safefs.Root, run string) (*Store, error) {
	if !identifier.MatchString(run) || db == nil || volume == nil || db.Role() != safefs.Database || volume.Role() != safefs.Bundle || db.Overlaps(volume) {
		return nil, fs.ErrInvalid
	}
	s := &Store{db, volume, run, "runs/" + run, "locks/" + run}
	if err := db.EnsureDir(s.control); err != nil {
		return nil, err
	}
	return s, nil
}
func (s *Store) lock() (*os.File, error) { return s.db.Lock(s.control+"/publish.lock", false, false) }
func (s *Store) current() (string, error) {
	data, err := read(s.volume, s.base+"/CURRENT", 130)
	if missing(err) {
		return "", nil
	}
	if err != nil {
		return "", err
	}
	g, ok := strings.CutSuffix(string(data), "\n")
	if !ok || !identifier.MatchString(g) {
		return "", errors.New("invalid CURRENT")
	}
	return g, nil
}

type ErrArtifactGone struct{ Code, Generation, Path string }

func (e *ErrArtifactGone) Error() string { return e.Code }

func (s *Store) checkGone(g string) error {
	if !identifier.MatchString(g) {
		return fs.ErrInvalid
	}
	for _, item := range []struct{ name, code string }{{"run.deleted", "RUN_DELETED"}, {"deleted-" + g, "GENERATION_DELETED"}} {
		f, err := s.db.Read(s.control + "/" + item.name)
		if err == nil {
			_ = f.Close()
			return &ErrArtifactGone{item.code, g, ""}
		}
		if !missing(err) {
			return err
		}
	}
	return nil
}

// Source binds each stream to its previously frozen byte count and digest.
type Source struct {
	Content  io.Reader
	Expected File
}

func (s *Store) Publish(previous, g string, sources map[string]Source) error {
	if !identifier.MatchString(g) || previous == g || previous != "" && !identifier.MatchString(previous) {
		return fs.ErrInvalid
	}
	guard, err := s.lock()
	if err != nil {
		return err
	}
	defer func() { _ = guard.Close() }()
	if err = s.checkGone(g); err != nil {
		return err
	}
	current, err := s.current()
	if err != nil {
		return err
	}
	if current != previous && current != g {
		return errors.New("CURRENT changed")
	}
	m := Manifest{"1.0", make(map[string]File, len(sources))}
	for name, src := range sources {
		if !validPath(name) || name == "manifest.json" || src.Content == nil {
			return fs.ErrInvalid
		}
		m.Files[name] = src.Expected
	}
	target := s.base + "/generations/" + g
	expected, err := json.Marshal(m)
	if err != nil {
		return err
	}
	intent := struct{ Previous, Manifest string }{previous, fmt.Sprintf("%x", sha256.Sum256(expected))}
	if err = s.record("publish-"+g, intent); err != nil {
		return err
	}
	f, err := s.volume.Directory(target)
	switch {
	case err == nil:
		_ = f.Close()
		b, err := read(s.volume, target+"/manifest.json", 32<<20)
		if err != nil {
			return err
		}
		if !bytes.Equal(b, expected) {
			return errors.New("immutable generation conflict")
		}
	case missing(err) && current != g:
		// The durable intent binds retries to the same frozen bytes.
		if err = s.volume.EnsureDir(s.base + "/.staging"); err != nil {
			return err
		}
		if err = s.volume.EnsureDir(s.base + "/generations"); err != nil {
			return err
		}
		stage := s.base + "/.staging/" + g
		if err := removeTree(s.volume, stage); err != nil && !missing(err) {
			return err
		}
		if err = s.volume.Mkdir(stage); err != nil {
			return err
		}
		defer func() { _ = removeTree(s.volume, stage) }()
		for name, src := range sources {
			if err = s.volume.EnsureDir(path.Dir(stage + "/" + name)); err != nil {
				return err
			}
			if err = s.volume.Write(stage+"/"+name, src.Content, false); err != nil {
				return err
			}
		}
		if err = writeJSON(s.volume, stage+"/manifest.json", m); err != nil {
			return err
		}
		if check := verify(s.volume, stage, s.run, g); !check.OK {
			return fmt.Errorf("verification failed: %v", check.Issues)
		}
		if err = s.volume.Rename(stage, target); err != nil {
			return err
		}
	default:
		return err
	}
	if check := verify(s.volume, target, s.run, g); !check.OK {
		return errors.New("published generation verification failed")
	}
	return s.volume.Write(s.base+"/CURRENT", strings.NewReader(g+"\n"), true)
}

type Pin struct {
	guard      *os.File
	store      *Store
	generation string
}

func (p *Pin) Close() error { return p.guard.Close() }

// Pin holds a shared kernel lock across the entire reader or session lifetime.
// Each overlapping response takes its own pin; controller exit releases its FDs.
func (s *Store) Pin(g string) (*Pin, error) {
	guard, err := s.lock()
	if err != nil {
		return nil, err
	}
	defer func() { _ = guard.Close() }()
	return s.pinLocked(g)
}

func (s *Store) pinLocked(g string) (*Pin, error) {
	if err := s.checkGone(g); err != nil {
		return nil, err
	}
	f, err := s.volume.Directory(s.base + "/generations/" + g)
	if err != nil {
		return nil, err
	}
	_ = f.Close()
	pin, err := s.db.Lock(s.control+"/pin-"+g, true, false)
	if err != nil {
		return nil, err
	}
	return &Pin{pin, s, g}, nil
}

// Reader owns an independent pin until its file closes.
type Reader struct {
	*os.File
	pin *Pin
}

func (r *Reader) Close() error { return errors.Join(r.File.Close(), r.pin.Close()) }
func (p *Pin) Open(name string) (*Reader, error) {
	if _, err := p.guard.Stat(); err != nil {
		return nil, err
	}
	pin, err := p.store.Pin(p.generation)
	if err != nil {
		return nil, err
	}
	file, err := pin.openFile(name)
	if err != nil {
		_ = pin.Close()
		return nil, err
	}
	return &Reader{file, pin}, nil
}
func (p *Pin) openFile(name string) (*os.File, error) {
	if !validPath(name) {
		return nil, fs.ErrInvalid
	}
	s := p.store
	// Independent reader lock from Pin() must stay held until the FD is closed.
	dir := s.base + "/generations/" + p.generation
	var m Manifest
	if err := metadata(s.volume, dir+"/manifest.json", &m); err != nil {
		return nil, err
	}
	if _, ok := m.Files[name]; !ok {
		return nil, fs.ErrNotExist
	}
	if err := s.pruned(p.generation, name); err != nil {
		return nil, err
	}
	return s.volume.Read(dir + "/" + name)
}

func removeTree(root *safefs.Root, name string) error {
	dir, err := root.Directory(name)
	if err != nil {
		return err
	}
	entries, err := dir.ReadDir(-1)
	_ = dir.Close()
	if err != nil {
		return err
	}
	for _, e := range entries {
		n := name + "/" + e.Name()
		if e.IsDir() {
			err = removeTree(root, n)
		} else {
			err = root.Remove(n, false)
		}
		if err != nil {
			return err
		}
	}
	return root.Remove(name, true)
}
