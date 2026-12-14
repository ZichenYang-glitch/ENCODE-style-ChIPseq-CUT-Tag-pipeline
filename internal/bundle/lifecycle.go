package bundle

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"slices"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Policy string

const (
	Ephemeral Policy = "ephemeral"
	Standard  Policy = "standard"
	Pinned    Policy = "pinned"
)

type Retention struct {
	Policy  Policy
	Expires time.Time
}

func (p Retention) valid() bool {
	return p.Policy == Standard || p.Policy == Pinned || p.Policy == Ephemeral && !p.Expires.IsZero()
}

type State struct {
	Run         Retention
	Generations map[string]Retention
	// Idle means no active writer, publication, recovery or lifecycle conflict.
	Idle, Drained, Terminal, CacheDue bool
	// The control-plane projection must agree with disk before destructive work.
	Current string
}

var ErrHeadMismatch = errors.New("projected generation differs from disk CURRENT")

// CheckHead compares the SQL projection with CURRENT captured under publish.lock.
// A missing head is valid during replay after a tombstoned deletion.
type CheckHead func(projected string) error

// LoadState must call check inside the claim transaction before writing an intent.
type LoadState func(check CheckHead) (State, error)

func (s *Store) state(load LoadState) (State, error) {
	if load == nil {
		return State{}, fs.ErrInvalid
	}
	current, err := s.current()
	if err != nil {
		return State{}, err
	}
	check := func(projected string) error {
		if projected == current {
			return nil
		}
		if current == "" && identifier.MatchString(projected) {
			var gone *ErrArtifactGone
			err := s.checkGone(projected)
			if errors.As(err, &gone) {
				return nil
			}
			if err != nil {
				return err
			}
		}
		return ErrHeadMismatch
	}
	state, err := load(check)
	if err == nil {
		err = check(state.Current)
	}
	if err == nil && (!state.Idle || !state.Drained || !state.Run.valid()) {
		err = errors.New("lifecycle preconditions unsatisfied")
	}
	return state, err
}
func (st State) authorize(g string, human bool, now time.Time) error {
	generation := st.Generations[g]
	for _, p := range []Retention{st.Run, generation} {
		if !p.valid() || p.Policy == Pinned {
			return fs.ErrPermission
		}
		if !human && (p.Policy != Ephemeral || now.Before(p.Expires)) {
			return fs.ErrPermission
		}
	}
	if !human && (!st.Terminal || st.Current == g) {
		return fs.ErrPermission
	}
	return nil
}

// record creates immutable control-side evidence. Only identical retries succeed.
func (s *Store) record(name string, obj any) error {
	b, err := json.Marshal(obj)
	if err != nil {
		return err
	}
	name = s.control + "/" + name
	err = s.db.Write(name, bytes.NewReader(b), false)
	if errors.Is(err, fs.ErrExist) {
		old, e := read(s.db, name, 1<<20)
		if e != nil {
			return e
		}
		if bytes.Equal(old, b) {
			return s.db.SyncDirectory(s.control)
		}
		return errors.New("lifecycle record conflict")
	}
	return err
}
func pruneKey(g, name string) string {
	return fmt.Sprintf("pruned-%s-%x", g, sha256.Sum256([]byte(name)))
}

type pruneRecord struct{ Generation, ArtifactID, Path, Role, ManifestSHA256 string }

// A tombstone is evidence only for an absent original. In particular, a
// restored file cannot become readable or be reported as a clean removal.
func (s *Store) tombstone(g, name string) (*pruneRecord, error) {
	var record pruneRecord
	err := metadata(s.db, s.control+"/"+pruneKey(g, name), &record)
	if missing(err) {
		return nil, nil
	}
	if err != nil || record.Path != name || record.Generation != g || !validPath(name) ||
		slices.Contains(required, name) || name == "bundle.json" || name == "lock.json" || name == "manifest.json" {
		return nil, ErrInventory
	}
	f, err := s.volume.Read(s.base + "/generations/" + g + "/" + name)
	if err == nil {
		_ = f.Close()
	}
	if !missing(err) {
		return nil, ErrInventory
	}
	return &record, nil
}

// Low-level readers have no SQL access. Online reads additionally reconcile
// completed claims under the same generation pin before opening any member.
func (s *Store) pruned(g, name string) error {
	record, err := s.tombstone(g, name)
	if err != nil || record == nil {
		return err
	}
	m, seal, err := s.PublishedManifest(g)
	if err != nil || record.ManifestSHA256 != seal.Manifest {
		return ErrInventory
	}
	cat, _, err := s.sealedCatalog(g, m)
	if err != nil {
		return err
	}
	for _, a := range cat.Artifacts {
		if a.Path == name && record.ArtifactID == a.ID && record.Role == a.Role && m.Files[name] == a.File {
			return &ErrArtifactGone{"ARTIFACT_PRUNED", g, name}
		}
	}
	return ErrInventory
}

type PruneTarget struct {
	ID   string `json:"id"`
	Role string `json:"role"`
	Path string `json:"path"`
	File
}

// ClaimReader returns completed removals after checking the selected SQL
// projections against the sealed entries for this run and generation.
type ClaimReader func(digest string, selected []PruneTarget) (map[string]string, error)

// CheckSelected checks only the requested originals. Reconcile every peer
// before the caller decides whether a track is unavailable.
func (p *Pin) CheckSelected(m Manifest, digest string, load ClaimReader, targets ...PruneTarget) (map[string]bool, error) {
	if _, err := p.guard.Stat(); err != nil {
		return nil, err
	}
	if load == nil || len(targets) == 0 {
		return nil, ErrInventory
	}
	claims, err := load(digest, targets)
	if err != nil {
		return nil, err
	}
	absent := map[string]bool{}
	for _, a := range targets {
		pruned, err := p.checkClaim(m, digest, claims, a)
		if err != nil {
			return nil, err
		}
		if pruned {
			absent[a.Path] = true
		}
	}
	return absent, nil
}

func (p *Pin) checkClaim(m Manifest, digest string, claims map[string]string, a PruneTarget) (bool, error) {
	if f, ok := m.Files[a.Path]; !ok || f != a.File || !validPath(a.Path) {
		return false, ErrInventory
	}
	record, err := p.store.tombstone(p.generation, a.Path)
	if err != nil {
		return false, err
	}
	_, claimed := claims[a.ID]
	if claimed != (record != nil) || claimed && *record != (pruneRecord{p.generation, a.ID, a.Path, a.Role, digest}) {
		return false, ErrInventory
	}
	return claimed, nil
}

type catalog struct {
	Artifacts []PruneTarget `json:"artifacts"`
}

func (s *Store) sealedCatalog(g string, m Manifest) (catalog, []byte, error) {
	var cat catalog
	raw, err := read(s.volume, s.base+"/generations/"+g+"/artifacts.json", 32<<20)
	if err != nil {
		return cat, nil, err
	}
	got, err := digest(bytes.NewReader(raw))
	if err != nil || got != m.Files["artifacts.json"] || checkJSON(raw) != nil || json.Unmarshal(raw, &cat) != nil {
		return cat, nil, ErrInventory
	}
	return cat, raw, nil
}

var ErrManifestChanged = errors.New("generation manifest confirmation is stale")

// PruneRole expands a role using the sealed catalog. heavyRoles is the trusted
// site's eligible role set; passing a path cannot authorize file deletion.
func (s *Store) PruneRole(g, role string, heavyRoles []string, human bool, load LoadState) error {
	if !identifier.MatchString(role) || !slices.Contains(heavyRoles, role) {
		return fs.ErrPermission
	}
	return s.PruneArtifacts(g, "", []string{role}, nil, heavyRoles, human, load)
}

// PruneArtifacts validates the entire selector against the sealed generation
// before load may claim a durable intent. All selected files share one lock.
func (s *Store) PruneArtifacts(g, expectedDigest string, roles, ids, heavyRoles []string, human bool, load LoadState) error {
	if load == nil {
		return fs.ErrInvalid
	}
	return s.PruneSelection(g, expectedDigest, roles, ids, heavyRoles, human, false, func(_ []PruneTarget, check CheckHead) (State, error) { return load(check) })
}

// PruneSelection hands the sealed identity of every target to the transaction.
// Recovery uses only IDs read from that operation's committed claims.
func (s *Store) PruneSelection(g, expectedDigest string, roles, ids, heavyRoles []string, human, recovering bool, claim func([]PruneTarget, CheckHead) (State, error)) error {
	if claim == nil {
		return fs.ErrInvalid
	}
	if !human || !identifier.MatchString(g) || (len(roles) == 0) == (len(ids) == 0) {
		return fs.ErrPermission
	}
	pending := map[string]bool{}
	for _, key := range slices.Concat(roles, ids) {
		if !identifier.MatchString(key) || pending[key] {
			return fs.ErrInvalid
		}
		pending[key] = true
	}
	guard, err := s.lock()
	if err != nil {
		return err
	}
	defer func() { _ = guard.Close() }()
	if err = s.checkGone(g); err != nil {
		return err
	}
	pin, err := s.exclusive(g)
	if err != nil {
		return err
	}
	defer func() { _ = pin.Close() }()
	dir := s.base + "/generations/" + g
	m, seal, err := s.PublishedManifest(g)
	if err != nil {
		return err
	}
	if expectedDigest != "" && expectedDigest != seal.Manifest {
		return ErrManifestChanged
	}
	cat, _, err := s.sealedCatalog(g, m)
	if err != nil {
		return err
	}
	var d dictionary
	raw, err := read(s.volume, dir+"/result-contract.json", 32<<20)
	if err != nil {
		return err
	}
	actual, err := digest(bytes.NewReader(raw))
	if err != nil || actual != m.Files["result-contract.json"] || !d.decode(raw) {
		return errors.New("role policy integrity error")
	}
	var targets []PruneTarget
	seen := map[string]bool{}
	seenIDs := map[string]bool{}
	for _, a := range cat.Artifacts {
		if !identifier.MatchString(a.ID) || !validPath(a.Path) || seen[a.Path] || seenIDs[a.ID] || a.Path == "manifest.json" || a.Path == "lock.json" || a.Path == "bundle.json" || slices.Contains(required, a.Path) {
			return errors.New("invalid artifact catalog")
		}
		seen[a.Path], seenIDs[a.ID] = true, true
		if !slices.Contains(roles, a.Role) && !slices.Contains(ids, a.ID) {
			continue
		}
		if !recovering && (!slices.Contains(heavyRoles, a.Role) || !d.prunable(a.Role)) {
			return fs.ErrPermission
		}
		if len(ids) > 0 {
			delete(pending, a.ID)
		} else {
			delete(pending, a.Role)
		}
		expected, ok := m.Files[a.Path]
		if !ok || expected != a.File {
			return errors.New("artifact manifest mismatch")
		}
		f, e := s.volume.Read(dir + "/" + a.Path)
		if e != nil {
			var gone *ErrArtifactGone
			if !missing(e) || !errors.As(s.pruned(g, a.Path), &gone) {
				return e
			}
			if !recovering {
				continue
			}
		} else {
			got, e := digest(f)
			_ = f.Close()
			if e != nil || got != expected {
				return errors.New("artifact digest mismatch")
			}
		}
		targets = append(targets, a)
	}
	if len(pending) != 0 {
		return fs.ErrNotExist
	}
	st, err := s.state(func(check CheckHead) (State, error) { return claim(targets, check) })
	if err != nil {
		return err
	}
	if err = st.authorize(g, human, time.Now()); err != nil {
		return err
	}
	for _, a := range targets {
		if err = s.record(pruneKey(g, a.Path), pruneRecord{g, a.ID, a.Path, a.Role, seal.Manifest}); err != nil {
			return err
		}
		if err = s.retire(s.volume, dir+"/"+a.Path, pruneKey(g, a.Path), false, false); err != nil {
			return err
		}
	}
	return nil
}

func (s *Store) DeleteGeneration(g string, human bool, load LoadState) error {
	if !identifier.MatchString(g) {
		return fs.ErrInvalid
	}
	guard, err := s.lock()
	if err != nil {
		return err
	}
	defer func() { _ = guard.Close() }()
	pin, err := s.exclusive(g)
	if err != nil {
		return err
	}
	defer func() { _ = pin.Close() }()
	st, err := s.state(load)
	if err != nil {
		return err
	}
	if err = st.authorize(g, human, time.Now()); err != nil {
		return err
	}
	dir := s.base + "/generations/" + g
	if err = s.checkGone(g); err != nil {
		var gone *ErrArtifactGone
		if !errors.As(err, &gone) || gone.Code != "GENERATION_DELETED" {
			return err
		}
	} else {
		f, e := s.volume.Directory(dir)
		if e != nil {
			return e
		}
		_ = f.Close()
		if err = s.record("deleted-"+g, g); err != nil {
			return err
		}
	}
	if st.Current == g {
		// Includes runs first published before control-side head receipts.
		if err = s.commitHead(g); err != nil {
			return err
		}
		err = s.volume.Remove(s.base+"/CURRENT", false)
		if missing(err) {
			err = s.volume.SyncDirectory(s.base)
		}
		if err != nil {
			return err
		}
	}
	return s.retire(s.volume, dir, "generation-"+g, true, false)
}

// PurgeWork removes the run's engine cache only, retaining attempts and generations.
// work is the admitted work volume with the run-scoped cache at runs/<id>/cache.
func (s *Store) validWork(work *safefs.Root) bool {
	return work != nil && work.Role() == safefs.Work && !s.db.Overlaps(work) && !s.volume.Overlaps(work)
}
func (s *Store) PurgeWork(work *safefs.Root, operation string, load LoadState) error {
	if !s.validWork(work) || !identifier.MatchString(operation) {
		return fs.ErrInvalid
	}
	guard, err := s.lock()
	if err != nil {
		return err
	}
	defer func() { _ = guard.Close() }()
	lock, err := s.db.Lock(s.control+"/work.lock", false, true)
	if err != nil {
		return err
	}
	defer func() { _ = lock.Close() }()
	st, err := s.state(load)
	if err != nil {
		return err
	}
	if !st.Terminal || !st.CacheDue {
		return fs.ErrPermission
	}
	return s.retire(work, s.base+"/cache", "work-"+operation, true, false)
}

func (s *Store) DeleteRun(work *safefs.Root, human bool, load LoadState) error {
	if !human || !s.validWork(work) {
		return fs.ErrPermission
	}
	guard, err := s.lock()
	if err != nil {
		return err
	}
	defer func() { _ = guard.Close() }()
	lock, err := s.db.Lock(s.control+"/work.lock", false, true)
	if err != nil {
		return err
	}
	defer func() { _ = lock.Close() }()
	var pins []*os.File
	defer func() {
		for _, pin := range pins {
			_ = pin.Close()
		}
	}()
	// Lock all on-disk generations before the callback can claim deletion.
	var generations []string
	dir, err := s.volume.Directory(s.base + "/generations")
	if err == nil {
		entries, e := dir.ReadDir(-1)
		_ = dir.Close()
		if e != nil {
			return e
		}
		for _, entry := range entries {
			g := entry.Name()
			if !identifier.MatchString(g) {
				return fs.ErrInvalid
			}
			pin, err := s.exclusive(g)
			if err != nil {
				return err
			}
			pins = append(pins, pin)
			generations = append(generations, g)
		}
	} else if !missing(err) {
		return err
	}
	st, err := s.state(load)
	if err != nil {
		return err
	}
	if st.Run.Policy == Pinned {
		return fs.ErrPermission
	}
	for _, g := range generations {
		if _, ok := st.Generations[g]; !ok {
			return errors.New("unknown generation")
		}
	}
	for g := range st.Generations {
		if err = st.authorize(g, human, time.Now()); err != nil {
			return err
		}
	}
	if err = s.record("run.deleted", s.run); err != nil {
		return err
	}
	for _, vol := range []*safefs.Root{s.volume, work} {
		if err = s.retire(vol, s.base, "run-"+string(vol.Role())+"-"+s.run, true, true); err != nil {
			return err
		}
	}
	return nil
}
