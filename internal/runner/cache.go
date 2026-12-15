package runner

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"encoding/json/jsontext"
	jsonv2 "encoding/json/v2"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"regexp"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/gowebpki/jcs"
)

// CacheAbsent is sampled by the GC claim while PurgeWork owns work.lock.
// A prior retirement must replay its own inode-bound receipt; an allocated
// cache which disappeared otherwise is an error, even before the input seal.
func (d *Local) CacheAbsent(run, operation string) (bool, error) {
	if !ID.MatchString(run) || !ID.MatchString(operation) {
		return false, fs.ErrInvalid
	}
	dir, err := d.Work.Directory("runs/" + run + "/cache")
	if err == nil {
		return false, dir.Close()
	}
	if !errors.Is(err, fs.ErrNotExist) {
		return false, err
	}
	control := "locks/" + run + "/"
	for _, name := range []string{"work-" + operation + ".target", "cache-created", "cache.json"} {
		f, err := d.DB.Read(control + name)
		if errors.Is(err, fs.ErrNotExist) {
			continue
		}
		if err != nil {
			return false, err
		}
		if err = f.Close(); err != nil {
			return false, err
		}
		if name == "work-"+operation+".target" {
			return false, nil
		}
		return false, errors.New("allocated work cache is missing")
	}
	return true, nil
}

func (d *Local) createCache(i LaunchIntent, base string) error {
	if err := d.Work.EnsureDir(base); err != nil {
		return err
	}
	control := "locks/" + i.Run
	err := d.DB.Write(control+"/cache-created", strings.NewReader(i.Run), false)
	if errors.Is(err, fs.ErrExist) {
		return d.DB.SyncDirectory(control)
	}
	return err
}

type fileStamp struct {
	Size, Modified int64
	SHA            string
	Identity       string `json:",omitempty"`
}
type viewSeal struct {
	Sources, Tree string
	Attempt       string   `json:",omitempty"` // Nextflow alone shares the view across attempts
	Mounts        []string `json:",omitempty"`
}
type cacheSeal struct {
	Version                                                                              int
	Run, Envelope, Site, Engine, EngineVersion, Program, Entry, Image, ImageSHA, Runtime string
	Files                                                                                map[string]fileStamp
	Directory                                                                            string    `json:",omitempty"`
	TraceSHA                                                                             string    `json:",omitempty"`
	View                                                                                 *viewSeal `json:",omitempty"`
}

func (d *Local) measure(i LaunchIntent, rel string) (cacheSeal, error) {
	s := d.Site
	result := cacheSeal{1, i.Run, i.Envelope, i.Profile, i.Engine, i.Version, s.Program, s.Entry, s.Image, s.ImageSHA, s.Runtime, map[string]fileStamp{}, "", "", nil}
	if i.Engine == "nextflow" {
		b, e := pack.Read(d.DB, "locks/"+i.Run+"/trace-plan.json", 16<<20)
		if e != nil {
			return result, e
		}
		result.TraceSHA = pack.Digest(b)
	}
	base := "runs/" + i.Run + "/" + rel
	dir, e := d.Work.Directory(base)
	if e != nil {
		return result, e
	}
	defer func() { _ = dir.Close() }()
	if d.stagesPlan() {
		st, err := dir.Stat()
		if err != nil {
			return result, err
		}
		result.Directory = pack.FileStamp(st)
	}
	entries, e := dir.ReadDir(1025)
	if e != nil && !errors.Is(e, io.EOF) {
		return result, e
	}
	if len(entries) > 1024 {
		return result, fs.ErrInvalid
	}
	for _, entry := range entries {
		if !ID.MatchString(entry.Name()) {
			return result, fs.ErrInvalid
		}
		f, e := d.Work.Read(base + "/" + entry.Name())
		if e != nil {
			return result, e
		}
		st, e := f.Stat()
		if e != nil || st.Size() > 64<<20 {
			_ = f.Close()
			return result, fs.ErrInvalid
		}
		h := sha256.New()
		n, e := io.Copy(h, io.LimitReader(f, st.Size()+1))
		after, statErr := f.Stat()
		_ = f.Close()
		if e != nil || n != st.Size() || statErr != nil || pack.FileStamp(st) != pack.FileStamp(after) {
			return result, fs.ErrInvalid
		}
		stamp := fileStamp{Size: n, Modified: st.ModTime().UnixNano(), SHA: fmt.Sprintf("%x", h.Sum(nil))}
		if d.stagesPlan() {
			stamp.Identity = pack.FileStamp(st)
		}
		result.Files[entry.Name()] = stamp
	}
	return result, nil
}
func (d *Local) sealInputs(i LaunchIntent, files map[string][]byte, view *viewSeal, initial bool) error {
	result, e := d.measure(i, "cache/config")
	result.View = view
	if e != nil {
		return e
	}
	if len(files) != len(result.Files) {
		return errors.New("unexpected configuration inventory")
	}
	for name, b := range files {
		if result.Files[name].SHA != pack.Digest(b) {
			return errors.New("cache input changed")
		}
	}
	data, e := json.Marshal(result)
	if e != nil {
		return e
	}
	control := "locks/" + i.Run
	if e = d.DB.EnsureDir(control); e != nil {
		return e
	}
	if initial {
		e = d.DB.Write(control+"/cache.json", bytes.NewReader(data), false)
		if e == nil {
			return nil
		}
		if !errors.Is(e, fs.ErrExist) {
			return e
		}
	}
	raw, _, e := d.readSeal(i)
	if e != nil || !bytes.Equal(raw, data) {
		return errors.New("cache provenance changed")
	}
	return nil
}
func (d *Local) readSeal(i LaunchIntent) ([]byte, *viewSeal, error) {
	raw, err := pack.Read(d.DB, "locks/"+i.Run+"/cache.json", 4<<20)
	if err != nil {
		return nil, nil, err
	}
	var seal cacheSeal
	if json.Unmarshal(raw, &seal) != nil || seal.Envelope != i.Envelope {
		return nil, nil, fs.ErrInvalid
	}
	if v := seal.View; v != nil {
		bound := v.Attempt == "" && len(v.Mounts) == 0
		if d.FileOutputs {
			bound = v.Attempt == i.Attempt && len(v.Mounts) > 0
		}
		if !d.permitsView(i) || !bound {
			return nil, nil, fs.ErrInvalid
		}
	}
	if d.selected != nil && (seal.View == nil || seal.View.Sources != d.selected.digest || !slices.Equal(seal.View.Mounts, d.selected.mounts)) {
		return nil, nil, fs.ErrInvalid
	}
	return raw, seal.View, nil
}
func (d *Local) checkInputs(i LaunchIntent) (cacheSeal, error) {
	result, e := d.measure(i, "cache/config")
	if e != nil {
		return result, e
	}
	raw, view, e := d.readSeal(i)
	if e != nil {
		return result, e
	}
	result.View = view
	data, e := json.Marshal(result)
	if e != nil || !bytes.Equal(data, raw) {
		return result, errors.New("cache provenance changed")
	}
	return result, nil
}

// The launch view contains the exact sealed inputs except the private
// envelope. Pin its own identities too, even for a byte-identical replacement.
func (d *Local) checkPlan(i LaunchIntent, initial bool) error {
	cache, err := d.checkInputs(i)
	if err != nil {
		return err
	}
	view, err := d.measure(i, d.planDir(i))
	if err != nil {
		return err
	}
	delete(cache.Files, "envelope")
	if i.Engine == "nextflow" {
		delete(cache.Files, "nextflow.config")
	}
	if cache.View != nil {
		var sealed []string
		if d.FileOutputs && !initial {
			sealed = cache.View.Mounts
		}
		// Snakemake already owns .snakemake. prepareSnakeDirs creates results exclusively below.
		if _, err := d.checkView(i, cache.View.Tree, !initial || d.FileOutputs, sealed); err != nil {
			return err
		}
		view.View = cache.View
	}
	if len(view.Files) != len(cache.Files) {
		return errors.New("launch plan inventory changed")
	}
	for name, file := range cache.Files {
		if view.Files[name].SHA != file.SHA {
			return errors.New("launch plan differs from cache")
		}
	}
	raw, err := json.Marshal(view)
	if err != nil {
		return err
	}
	name, digest := area(handle(i))+"/plan.sha256", pack.Digest(raw)
	if i.Engine == "nextflow" {
		name = "locks/" + i.Run + "/launch-plan.sha256"
	}
	if initial {
		if i.Engine == "snakemake" && d.FileOutputs {
			if err := d.prepareSnakeDirs(i); err != nil {
				return err
			}
		}
		return d.DB.Write(name, strings.NewReader(digest), false)
	}
	if b, err := pack.Read(d.DB, name, 64); err != nil || string(b) != digest {
		return errors.New("launch plan provenance changed")
	}
	return nil
}

// Plan is the retained preflight document. Preserve field order: its JSON
// encoding is part of the Attempt envelope, including for pre-Git Runs.
type Plan struct {
	PackLock   string
	Argv       []string
	SiteSHA    string
	TraceSHA   string `json:",omitempty"`
	Inputs     map[string][]byte
	Anchors    []string
	Digest     string
	Samples    json.RawMessage
	References json.RawMessage
	Bound      []byte   `json:",omitempty"`
	SnakeDirs  []string `json:",omitempty"`
}

func DecodePlan(raw []byte) (plan Plan, err error) {
	err = jsonv2.Unmarshal(raw, &plan, jsonv2.RejectUnknownMembers(true))
	// Plan serialization can HTML-escape strings in the canonical reference
	// array. Undo JSON escaping without rounding numbers or changing key order.
	if err == nil {
		err = (*jsontext.Value)(&plan.References).Format()
	}
	return
}

// Envelope uses the same encoding at reservation and on historical reads.
func (p Plan) Envelope(engine, profile, entry string, src pack.GitSource, full bool) (string, error) {
	var data any = p.Inputs
	if full {
		data = p
	}
	frozen, err := json.Marshal(data)
	if err != nil {
		return "", err
	}
	env := Envelope{Version: 1, Pack: p.PackLock, Upstream: entry, Inputs: p.Digest, Engine: engine, Site: profile, References: pack.Digest(p.References), Configuration: pack.Digest(frozen)}
	if src != (pack.GitSource{}) {
		if src.EntrySHA256 != entry {
			return "", fs.ErrInvalid
		}
		env.Version, env.Upstream, env.Entry = 2, src.Commit, entry
	}
	return env.Digest()
}

// Envelope binds the admitted Pack, immutable input/reference revisions, site
// profile and scientific configuration. Attempts and diagnostics are excluded.
type Envelope struct {
	Entry                                                           string `json:",omitempty"`
	Version                                                         int    `json:"version"`
	Pack, Upstream, Engine, Site, Inputs, References, Configuration string
}

func (e Envelope) Digest() (string, error) {
	legacy := e.Version == 1 && e.Entry == ""
	verified := e.Version == 2 && SHA.MatchString(e.Entry)
	if !legacy && !verified || e.Engine == "" || e.Upstream == "" {
		return "", fs.ErrInvalid
	}
	for _, h := range []string{e.Pack, e.Site, e.Inputs, e.References, e.Configuration} {
		if !SHA.MatchString(h) {
			return "", fs.ErrInvalid
		}
	}
	raw, err := json.Marshal(e)
	if err != nil {
		return "", err
	}
	raw, err = jcs.Transform(raw)
	if err != nil {
		return "", err
	}
	return pack.Digest(raw), nil
}

var manifestName = regexp.MustCompile(`^MANIFEST-[0-9]{6,}$`)
var tableName = regexp.MustCompile(`^[0-9]{6,}\.(log|sst|ldb)$`)

// A LevelDB open can create a new database or rotate the journal. Keep the
// engine's drained inventory instead. Directory renames used to restore the
// original database do not change the identities of the files inside it.
func (d *Local) sessionDB(run, session string) (string, error) {
	base := "runs/" + run + "/cache/nfmeta/cache/" + session + "/db"
	ptr, e := pack.Read(d.Work, base+"/CURRENT", 128)
	current, ok := strings.CutSuffix(string(ptr), "\n")
	if e != nil || !ok || !manifestName.MatchString(current) {
		return "", fs.ErrInvalid
	}
	dir, e := d.Work.Directory(base)
	if e != nil {
		return "", e
	}
	names, e := dir.Readdirnames(4097)
	_ = dir.Close()
	if e != nil || len(names) > 4096 {
		return "", fs.ErrInvalid
	}
	files := map[string]string{}
	var manifest, data bool
	for _, name := range names {
		f, err := d.Work.Read(base + "/" + name)
		if err != nil {
			return "", err
		}
		st, err := f.Stat()
		_ = f.Close()
		if err != nil {
			return "", err
		}
		files[name] = fmt.Sprintf("%d:%s", st.Size(), pack.FileStamp(st))
		if st.Size() > 0 {
			manifest = manifest || name == current
			data = data || tableName.MatchString(name)
		}
	}
	if !manifest || !data || files["CURRENT"] == "" || files["LOCK"] == "" {
		return "", fs.ErrInvalid
	}
	raw, e := json.Marshal(files)
	return pack.Digest(raw), e
}
