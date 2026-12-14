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
	"golang.org/x/sys/unix"
)

// Store binds one run on the controlled database and scientific volumes.
// Locks and tombstones outlive all scientific generations.
type Store struct {
	Verifier           Verifier
	Verified           *VerifiedFiles
	db, volume         *safefs.Root
	run, base, control string
}

func New(db, volume *safefs.Root, run string) (*Store, error) {
	if !identifier.MatchString(run) || db == nil || volume == nil || db.Role() != safefs.Database || volume.Role() != safefs.Bundle || db.Overlaps(volume) {
		return nil, fs.ErrInvalid
	}
	s := &Store{db: db, volume: volume, run: run, base: "runs/" + run, control: "locks/" + run}
	if err := db.EnsureDir(s.control); err != nil {
		return nil, err
	}
	return s, nil
}
func (s *Store) lock() (*os.File, error) { return s.db.Lock(s.control+"/publish.lock", false, false) }
func (s *Store) current() (string, error) {
	return readHead(s.volume, s.base+"/CURRENT")
}
func readHead(root *safefs.Root, name string) (string, error) {
	data, err := read(root, name, 130)
	if missing(err) {
		return "", nil
	}
	if err != nil {
		return "", err
	}
	g, ok := strings.CutSuffix(string(data), "\n")
	if !ok || !identifier.MatchString(g) {
		return "", errors.New("invalid generation pointer")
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

type PublishIntent struct{ Previous, Manifest string }

// PublishedManifest binds the pinned generation to the control-side receipt.
// Always hash the original bytes, including for pre-upgrade generations.
func (s *Store) PublishedManifest(g string) (m Manifest, seal PublishIntent, err error) {
	if !identifier.MatchString(g) {
		return m, seal, fs.ErrInvalid
	}
	raw, err := read(s.volume, s.base+"/generations/"+g+"/manifest.json", 32<<20)
	if err != nil {
		return m, seal, err
	}
	b, err := read(s.db, s.control+"/publish-"+g, 4096)
	if err != nil || checkJSON(b) != nil || json.Unmarshal(b, &seal) != nil || fmt.Sprintf("%x", sha256.Sum256(raw)) != seal.Manifest {
		return m, PublishIntent{}, ErrManifestChanged
	}
	if checkJSON(raw) != nil || json.Unmarshal(raw, &m) != nil || m.Version != "1.0" {
		return m, PublishIntent{}, fs.ErrInvalid
	}
	return m, seal, nil
}

// Earlier stores have publication intents but no control-side head receipt.
// A missing CURRENT can be the first rename-to-pointer gap only if there
// is no evidence of a different publication or a retired generation.
func (s *Store) checkFirstIntent(g string) error {
	dir, err := s.db.Directory(s.control)
	if err != nil {
		return err
	}
	defer func() { _ = dir.Close() }()
	entries, err := dir.ReadDir(-1)
	if err != nil {
		return err
	}
	for _, e := range entries {
		name := e.Name()
		if strings.HasPrefix(name, "deleted-") || strings.HasPrefix(name, "publish-") && name != "publish-"+g {
			return errors.New("missing CURRENT with existing publication history")
		}
	}
	return nil
}

// The control-side receipt is written only after CURRENT is durable.
// An empty disk head following a committed publication cannot restart the run.
func (s *Store) checkPublicationHeads(previous, g, current, committed string) error {
	if current != "" {
		if err := s.checkGone(current); err != nil {
			return err
		}
	} else if committed != "" {
		if err := s.checkGone(committed); err != nil {
			return err
		}
		return errors.New("missing committed CURRENT")
	} else if err := s.checkFirstIntent(g); err != nil {
		return err
	}
	if current != previous && current != g {
		return errors.New("CURRENT changed")
	}
	// After CURRENT is switched, only its own pending receipt may catch up.
	awaitingReceipt := current == g && committed == previous
	if committed != "" && committed != current && !awaitingReceipt {
		return errors.New("publication heads disagree")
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
	committed, err := readHead(s.db, s.control+"/published-head")
	if err != nil {
		return err
	}
	if err = s.checkPublicationHeads(previous, g, current, committed); err != nil {
		return err
	}
	m := Manifest{Version: "1.0", Files: make(map[string]File, len(sources))}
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
	intent := PublishIntent{previous, fmt.Sprintf("%x", sha256.Sum256(expected))}
	f, err := s.volume.Directory(target)
	switch {
	case err == nil:
		_ = f.Close()
		var recorded PublishIntent
		if err = metadata(s.db, s.control+"/publish-"+g, &recorded); err != nil {
			return err
		}
		if recorded != intent {
			return errors.New("publication intent conflict")
		}
		b, err := read(s.volume, target+"/manifest.json", 32<<20)
		if err != nil {
			return err
		}
		if !bytes.Equal(b, expected) {
			return errors.New("immutable generation conflict")
		}
		err = errors.Join(
			s.volume.SyncDirectory(s.base+"/.staging"),
			s.volume.SyncDirectory(s.base+"/generations"),
		)
		if err != nil {
			return err
		}
	case missing(err) && current != g:
		if err = s.record("publish-"+g, intent); err != nil {
			return err
		}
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
	if current == g && committed == g {
		return s.db.SyncDirectory(s.control)
	}
	if err = s.volume.Write(s.base+"/CURRENT", strings.NewReader(g+"\n"), true); err != nil {
		return err
	}
	return s.commitHead(g)
}

func (s *Store) commitHead(g string) error {
	return s.db.Write(s.control+"/published-head", strings.NewReader(g+"\n"), true)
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

// Reader retains the generation lock even if the caller closes its Pin.
type Reader struct {
	*os.File
	pin *Pin
}

func (r *Reader) Close() error { return errors.Join(r.File.Close(), r.pin.Close()) }
func (p *Pin) Open(name string) (*Reader, error) {
	if !validPath(name) {
		return nil, fs.ErrInvalid
	}
	if _, err := p.guard.Stat(); err != nil {
		return nil, err
	}
	s := p.store
	var m Manifest
	if err := metadata(s.volume, s.base+"/generations/"+p.generation+"/manifest.json", &m); err != nil {
		return nil, err
	}
	if _, ok := m.Files[name]; !ok {
		return nil, fs.ErrNotExist
	}
	if err := s.pruned(p.generation, name); err != nil {
		return nil, err
	}
	return p.openRetained(name)
}

// The caller has checked membership and prune evidence under p. A duplicate
// shares the existing flock without re-entering publish.lock or taking a new pin.
func (p *Pin) openRetained(name string) (*Reader, error) {
	conn, err := p.guard.SyscallConn()
	if err != nil {
		return nil, err
	}
	var fd int
	if e := conn.Control(func(src uintptr) {
		fd, err = unix.FcntlInt(src, unix.F_DUPFD_CLOEXEC, 0)
	}); e != nil {
		return nil, e
	}
	if err != nil {
		return nil, err
	}
	pin := &Pin{os.NewFile(uintptr(fd), p.guard.Name()), p.store, p.generation}
	file, err := p.store.volume.Read(p.store.base + "/generations/" + p.generation + "/" + name)
	if err != nil {
		_ = pin.Close()
		return nil, err
	}
	return &Reader{file, pin}, nil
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
