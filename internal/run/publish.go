package run

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"hash"
	"io"
	"io/fs"
	"maps"
	"os"
	"path"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// Volume uses only root-relative, no-follow operations on already admitted volumes.
type Volume interface {
	Read(string) (*os.File, error)
	Directory(string) (*os.File, error)
	Write(string, io.Reader, bool) error
	EnsureDir(string) error
	Mkdir(string) error
	Rename(string, string) error
	SyncDirectory(string) error
	Lock(string, bool, bool) (*os.File, error)
}
type Disk struct {
	Control, Work, Results Volume
	Verify                 func(Volume, string) error
	PrepareTracks          func(context.Context, string, []bundle.TrackInput, func(string) (*os.File, error)) (json.RawMessage, map[string]bundle.Source, error)
}
type Publication struct {
	Run, Attempt, Previous, ID, Digest string
	Epoch, Revision                    int64
}

// A content mismatch is never a revision race. Keep the durable intent and
// the active Attempt so cancellation, new work and GC cannot bypass it.
var errIntegrity = errors.New("publication integrity check failed")

const publishFailure = "publish_integrity"

type PublicationQuarantined struct{ Run, Generation string }

func (e *PublicationQuarantined) Error() string {
	return "PUBLICATION_QUARANTINED run=" + e.Run + " generation=" + e.Generation
}

func (p Publication) valid() bool {
	return runner.ID.MatchString(p.Run) && runner.ID.MatchString(p.Attempt) && runner.ID.MatchString(p.ID) && p.ID != p.Previous && (p.Previous == "" || runner.ID.MatchString(p.Previous)) && p.Epoch > 0 && runner.SHA.MatchString(p.Digest)
}
func bytesAt(v Volume, name string, limit int64) ([]byte, error) {
	f, e := v.Read(name)
	if e != nil {
		return nil, e
	}
	defer func() { _ = f.Close() }()
	b, e := io.ReadAll(io.LimitReader(f, limit+1))
	if int64(len(b)) > limit {
		return nil, fs.ErrInvalid
	}
	return b, e
}
func writeOnce(v Volume, name string, data []byte) error {
	err := v.Write(name, bytes.NewReader(data), false)
	if !errors.Is(err, fs.ErrExist) {
		return err
	}
	old, err := bytesAt(v, name, int64(len(data)))
	if err != nil {
		return err
	}
	if !bytes.Equal(old, data) {
		return ErrConflict
	}
	return v.SyncDirectory(path.Dir(name))
}
func head(v Volume, name string) (string, error) {
	b, e := bytesAt(v, name, 130)
	if errors.Is(e, fs.ErrNotExist) {
		return "", nil
	}
	if e != nil {
		return "", e
	}
	g, ok := strings.CutSuffix(string(b), "\n")
	if !ok || !runner.ID.MatchString(g) {
		return "", fs.ErrInvalid
	}
	return g, nil
}
func frozen(p Publication) string { return "runs/" + p.Run + "/frozen/" + p.Attempt + "/" + p.ID }

// Freeze copies admitted sources before arbitration. Only the controller can
// write frozen/, which is outside every engine mount. A manifest seals the set.
func (d Disk) Freeze(p Publication, sources map[string]bundle.Source, tracks json.RawMessage) (Publication, error) {
	return d.freeze(p, sources, tracks, nil)
}

func (d Disk) freeze(p Publication, sources map[string]bundle.Source, tracks json.RawMessage, originals []bundle.Artifact) (Publication, error) {
	m := bundle.Manifest{Version: "1.0", Files: map[string]bundle.File{}, Tracks: tracks}
	// The runner has already installed each private original under results/.
	for _, a := range originals {
		m.Files[a.Path] = a.File
	}
	for name, src := range sources {
		if !pack.ReferencePath(name) || name == "manifest.json" || src.Content == nil || !runner.SHA.MatchString(src.Expected.SHA256) || src.Expected.Size < 0 {
			return p, fs.ErrInvalid
		}
		m.Files[name] = src.Expected
	}
	raw, e := json.Marshal(m)
	if e != nil {
		return p, e
	}
	p.Digest = pack.Digest(raw)
	if !p.valid() {
		return p, fs.ErrInvalid
	}
	base := frozen(p)
	for name, src := range sources {
		dst := base + "/" + name
		if e = d.Work.EnsureDir(path.Dir(dst)); e != nil {
			return p, e
		}
		e = copyMember(d.Work, dst, src)
		if e != nil && !errors.Is(e, fs.ErrExist) {
			return p, e
		}
	}
	if e = writeOnce(d.Work, base+"/manifest.json", raw); e != nil {
		return p, e
	}
	_, e = d.inspect(d.Work, base, p)
	return p, e
}
func (d Disk) inspect(v Volume, dir string, p Publication) (Generation, error) {
	g := Generation{ID: p.ID, Previous: p.Previous, Digest: p.Digest}
	if d.Verify == nil {
		return g, errors.New("bundle verifier required")
	}
	if e := d.Verify(v, dir); e != nil {
		return g, e
	}
	return readProjection(v, dir, p)
}
func readProjection(v Volume, dir string, p Publication) (Generation, error) {
	g := Generation{ID: p.ID, Previous: p.Previous, Digest: p.Digest}
	raw, e := bytesAt(v, dir+"/manifest.json", 32<<20)
	if e != nil || pack.Digest(raw) != p.Digest {
		return g, errIntegrity
	}
	var manifest bundle.Manifest
	if e = json.Unmarshal(raw, &manifest); e != nil {
		return g, e
	}
	read := func(name string, value any) error {
		b, e := bytesAt(v, dir+"/"+name, 32<<20)
		if e != nil {
			return e
		}
		if f := manifest.Files[name]; f.Size != int64(len(b)) || f.SHA256 != pack.Digest(b) {
			return errIntegrity
		}
		return json.Unmarshal(b, value)
	}
	var h struct {
		Run        string `json:"run_id"`
		Attempt    string `json:"attempt_id"`
		Generation string `json:"generation_id"`
	}
	if e = read("bundle.json", &h); e != nil || h.Run != p.Run || h.Attempt != p.Attempt || h.Generation != p.ID {
		return g, errIntegrity
	}
	var cat struct{ Artifacts []bundle.PruneTarget }
	if e = read("artifacts.json", &cat); e != nil {
		return g, e
	}
	ids := map[string]bool{}
	for _, a := range cat.Artifacts {
		f, ok := manifest.Files[a.Path]
		if !ok || !pack.ValidArtifactID(a.ID) || ids[a.ID] || f != a.File || a.Role == "" {
			return g, errIntegrity
		}
		ids[a.ID] = true
		g.Artifacts = append(g.Artifacts, Artifact{a.ID, a.Path, a.Role, f.SHA256, f.Size})
	}
	var contract struct {
		Version string `json:"schema_version"`
	}
	if e = read("result-contract.json", &contract); e != nil {
		return g, e
	}
	if slices.Contains([]string{"1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8", "1.9", "1.10", "1.11"}, contract.Version) {
		var qc struct{ Metrics []bundle.Measurement }
		if e = read("qc.json", &qc); e != nil {
			return g, e
		}
		seen := map[string]bool{}
		for _, m := range qc.Metrics {
			key := path.Join(m.Scope.Kind, m.Scope.ID, m.Key)
			if seen[key] || len(m.Sources) > 1 || len(m.Sources) == 1 && !ids[m.Sources[0]] {
				return g, errIntegrity
			}
			seen[key] = true
			if m.Status != "measured" {
				continue
			}
			if len(m.Sources) != 1 || m.Value == "" || m.Unit == "" {
				return g, errIntegrity
			}
			g.Metrics = append(g.Metrics, Metric{key, m.Sources[0], m.Value, m.Unit})
		}
		return g, nil
	}
	if contract.Version != "1.0" {
		return g, errIntegrity
	}
	var qc bundle.LegacyQC
	if e = read("qc.json", &qc); e != nil {
		return g, e
	}
	seen := map[string]bool{}
	for _, m := range qc.Metrics {
		if m.ID == "" || seen[m.ID] || !ids[m.Source] || m.Value == "" || m.Unit == "" {
			return g, errIntegrity
		}
		seen[m.ID] = true
		g.Metrics = append(g.Metrics, Metric{m.ID, m.Source, m.Value, m.Unit})
	}
	return g, nil
}

// Return a non-EOF error to the atomic writer before it can sync and rename
// a truncated, extended or substituted member. Never trust a short consumer.
type checkedReader struct {
	src      io.Reader
	hash     hash.Hash
	want     bundle.File
	n        int64
	complete bool
}

func (r *checkedReader) Read(b []byte) (int, error) {
	n, err := r.src.Read(b)
	r.n += int64(n)
	_, _ = r.hash.Write(b[:n])
	if r.n > r.want.Size {
		return n, errIntegrity
	}
	if err == io.EOF {
		if r.n != r.want.Size || hex.EncodeToString(r.hash.Sum(nil)) != r.want.SHA256 {
			return n, errIntegrity
		}
		r.complete = true
	}
	return n, err
}

func copyMember(v Volume, dst string, src bundle.Source) error {
	r := &checkedReader{src: src.Content, want: src.Expected, hash: sha256.New()}
	if err := v.Write(dst, r, false); err != nil {
		return err
	}
	if !r.complete {
		return errors.Join(errIntegrity, io.ErrUnexpectedEOF)
	}
	return nil
}

func (d Disk) install(p Publication, dir string) (Generation, error) {
	v := d.Results
	stage := "runs/" + p.Run + "/.staging/" + p.ID
	var g Generation
	if err := v.EnsureDir(path.Dir(dir)); err != nil {
		return g, err
	}
	// The manifest is written last. A sealed stage must verify in full.
	// Preserve an interrupted tree as a unit, in a single no-replace slot
	// per intent. Never accumulate anonymous copies or delete unknown files.
	if existing, err := v.Directory(stage); err == nil {
		_ = existing.Close()
		if seal, err := v.Read(stage + "/manifest.json"); err == nil {
			_ = seal.Close()
			if g, err = d.inspect(v, stage, p); err != nil {
				return g, errIntegrity
			}
			if err = v.SyncDirectory(stage); err != nil {
				return g, err
			}
			return g, v.Rename(stage, dir)
		} else if !errors.Is(err, fs.ErrNotExist) {
			return g, err
		}
		if err = v.Rename(stage, path.Dir(stage)+"/.incomplete-"+p.ID); err != nil {
			return g, err
		}
	} else if !errors.Is(err, fs.ErrNotExist) {
		return g, err
	}
	src := frozen(p)
	raw, e := bytesAt(d.Work, src+"/manifest.json", 32<<20)
	if e != nil {
		return g, e
	}
	var m bundle.Manifest
	if pack.Digest(raw) != p.Digest || json.Unmarshal(raw, &m) != nil {
		return g, errIntegrity
	}
	// BeginPublish verified this exact manifest and its semantic projection.
	// Only this writer owns a fresh directory under publish.lock.
	if e = v.EnsureDir(path.Dir(stage)); e != nil {
		return g, e
	}
	if e = v.Mkdir(stage); e != nil {
		return g, e
	}
	for _, name := range slices.Sorted(maps.Keys(m.Files)) {
		if !pack.ReferencePath(name) || name == "manifest.json" {
			return g, fs.ErrInvalid
		}
		dst := stage + "/" + name
		if e = v.EnsureDir(path.Dir(dst)); e != nil {
			return g, e
		}
		f, e := d.Work.Read(src + "/" + name)
		if e != nil {
			return g, e
		}
		e = copyMember(v, dst, bundle.Source{Content: f, Expected: m.Files[name]})
		if e = errors.Join(e, f.Close()); e != nil {
			return g, e
		}
	}
	if e = v.Write(stage+"/manifest.json", bytes.NewReader(raw), false); e != nil {
		return g, e
	}
	g, e = readProjection(v, stage, p)
	if e != nil {
		return g, e
	}
	return g, v.Rename(stage, dir)
}

// quarantine runs under publish.lock. Only the exact committed intent may
// suspend automatic recovery. The prior generation remains readable.
func (s Service) quarantine(ctx context.Context, p Publication) error {
	ctx, cancel := context.WithTimeout(context.WithoutCancel(ctx), 5*time.Second)
	defer cancel()
	err := s.Store.Edit(ctx, p.Run, nil, func(tx Tx, r State) error {
		if r.Phase != "publishing" || r.Active != p.Attempt || r.Epoch != p.Epoch {
			return ErrConflict
		}
		if err := tx.CheckIntent(p); err != nil {
			return err
		}
		if r.Attempt.Failure == publishFailure {
			return nil
		}
		r.Attempt.Failure = publishFailure
		return tx.Save(Change{State: r}, "publication_quarantined")
	})
	if err != nil {
		return errors.Join(errIntegrity, err)
	}
	return &PublicationQuarantined{p.Run, p.ID}
}

// Publish holds the stable per-run kernel lock across both SQL decisions.
// Retrying a committed intent verifies existing bytes and never starts a driver.
func (s Service) Publish(ctx context.Context, d Disk, p Publication) error {
	return s.publish(ctx, d, p, false)
}

// Only Step can hand off directly from VerifyAndFreeze. The manifest digest
// binds the checked projection, and install hashes every byte while copying.
// No persisted state or external caller can claim this fast path.
func (s Service) publish(ctx context.Context, d Disk, p Publication, justVerified bool) error {
	if !p.valid() {
		return fs.ErrInvalid
	}
	control := "locks/" + p.Run
	base := "runs/" + p.Run
	if e := d.Control.EnsureDir(control); e != nil {
		return e
	}
	lock, e := d.Control.Lock(control+"/publish.lock", false, false)
	if e != nil {
		return e
	}
	defer func() { _ = lock.Close() }()
	var before State
	if e = s.Store.Edit(ctx, p.Run, nil, func(_ Tx, r State) error { before = r; return nil }); e != nil {
		return e
	}
	if before.Attempt.Intent.Mode != "local" {
		return ErrDenied
	}
	if before.Phase == "publishing" && before.Attempt.Failure == publishFailure {
		return s.quarantine(ctx, p)
	}
	current, e := head(d.Results, base+"/CURRENT")
	var committed string
	if e == nil {
		committed, e = head(d.Control, control+"/published-head")
	}
	if e != nil {
		if before.Phase == "publishing" && errors.Is(e, fs.ErrInvalid) {
			return s.quarantine(ctx, p)
		}
		return e
	}
	awaitingReceipt := current == p.ID && committed == p.Previous
	if current != p.ID && current != p.Previous || committed != "" && committed != current && !awaitingReceipt {
		if before.Phase == "publishing" {
			return s.quarantine(ctx, p)
		}
		return ErrConflict
	}
	if before.Phase == "verifying" {
		if !justVerified {
			if _, e = d.inspect(d.Work, frozen(p), p); e != nil {
				return e
			}
		}
		for _, name := range []string{base + "/.staging/" + p.ID, base + "/generations/" + p.ID} {
			dir, e := d.Results.Directory(name)
			if e == nil {
				_ = dir.Close()
				return errors.New("orphan publication directory")
			}
			if !errors.Is(e, fs.ErrNotExist) {
				return e
			}
		}
	}
	var complete bool
	e = s.Store.Edit(ctx, p.Run, nil, func(tx Tx, r State) error {
		if r.Epoch != p.Epoch || r.Attempt.Intent.Attempt != p.Attempt {
			return ErrConflict
		}
		if r.Phase == "succeeded" && r.Generation == p.ID && current == p.ID {
			complete = true
			return nil
		}
		if r.Active != p.Attempt || !r.CancelAt.IsZero() || r.Generation != p.Previous {
			return ErrConflict
		}
		if r.Phase == "publishing" {
			return tx.CheckIntent(p)
		}
		if r.Phase != "verifying" || !r.Attempt.Drained || r.Revision != p.Revision || current != p.Previous {
			return ErrConflict
		}
		r.Phase = "publishing"
		r.Attempt.Phase = r.Phase
		return tx.Save(Change{State: r, Begin: &Generation{ID: p.ID, Previous: p.Previous, Digest: p.Digest}}, "publishing")
	})
	if e != nil {
		return e
	}
	dir := base + "/generations/" + p.ID
	// Share the Stage 1 control-side seal format with manual prune/delete.
	seal, _ := json.Marshal(struct{ Previous, Manifest string }{p.Previous, p.Digest})
	if e = writeOnce(d.Control, control+"/publish-"+p.ID, seal); e != nil {
		if !complete && (errors.Is(e, ErrConflict) || errors.Is(e, fs.ErrInvalid)) {
			return s.quarantine(ctx, p)
		}
		return e
	}
	var g Generation
	fd, e := d.Results.Directory(dir)
	if errors.Is(e, fs.ErrNotExist) && !complete && current != p.ID {
		g, e = d.install(p, dir)
	} else if e == nil {
		_ = fd.Close()
		if !complete {
			e = d.Results.SyncDirectory(dir)
		}
		if e == nil {
			g, e = d.inspect(d.Results, dir, p)
			if e != nil && !complete {
				return s.quarantine(ctx, p)
			}
		}
	}
	if e != nil {
		if !complete && (errors.Is(e, errIntegrity) || errors.Is(e, fs.ErrNotExist) || errors.Is(e, fs.ErrInvalid) || errors.Is(e, fs.ErrExist) || errors.Is(e, io.ErrShortWrite)) {
			return s.quarantine(ctx, p)
		}
		return e
	}
	if complete {
		return nil
	}
	if e = errors.Join(d.Results.SyncDirectory(base+"/.staging"), d.Results.SyncDirectory(base+"/generations")); e != nil {
		return e
	}
	if e = d.Results.Write(base+"/CURRENT", strings.NewReader(p.ID+"\n"), true); e != nil {
		return e
	}
	if e = d.Control.Write(control+"/published-head", strings.NewReader(p.ID+"\n"), true); e != nil {
		return e
	}
	return s.Store.Edit(ctx, p.Run, nil, func(tx Tx, r State) error {
		if r.Phase != "publishing" || r.Active != p.Attempt || r.Epoch != p.Epoch {
			return ErrConflict
		}
		if e := tx.CheckIntent(p); e != nil {
			return e
		}
		r.Generation = p.ID
		s.finish(&r, "succeeded", "succeeded", time.Now())
		return tx.Save(Change{State: r, Project: &g}, "published")
	})
}
