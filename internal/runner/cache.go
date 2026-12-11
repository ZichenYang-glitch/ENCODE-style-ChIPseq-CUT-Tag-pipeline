package runner

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/gowebpki/jcs"
)

type fileStamp struct {
	Size, Modified int64
	SHA            string
}
type cacheSeal struct {
	Version                                                                              int
	Run, Envelope, Site, Engine, EngineVersion, Program, Entry, Image, ImageSHA, Runtime string
	Files                                                                                map[string]fileStamp
}

func (d *Local) measure(i LaunchIntent) (cacheSeal, error) {
	s := d.Site
	result := cacheSeal{1, i.Run, i.Envelope, i.Profile, i.Engine, i.Version, s.Program, s.Entry, s.Image, s.ImageSHA, s.Runtime, map[string]fileStamp{}}
	base := "runs/" + i.Run + "/cache/config"
	dir, e := d.Work.Directory(base)
	if e != nil {
		return result, e
	}
	defer func() { _ = dir.Close() }()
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
		_ = f.Close()
		if e != nil || n != st.Size() {
			return result, fs.ErrInvalid
		}
		result.Files[entry.Name()] = fileStamp{n, st.ModTime().UnixNano(), fmt.Sprintf("%x", h.Sum(nil))}
	}
	return result, nil
}
func (d *Local) sealInputs(i LaunchIntent, files map[string][]byte) error {
	result, e := d.measure(i)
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
	if i.Parent == "" {
		e = d.DB.Write(control+"/cache.json", bytes.NewReader(data), false)
		if e == nil {
			return nil
		}
		if !errors.Is(e, fs.ErrExist) {
			return e
		}
	}
	return d.matchSeal(i, data)
}
func (d *Local) matchSeal(i LaunchIntent, data []byte) error {
	raw, e := pack.Read(d.DB, "locks/"+i.Run+"/cache.json", 4<<20)
	if e != nil {
		return e
	}
	if !bytes.Equal(raw, data) {
		return errors.New("cache provenance changed")
	}
	return nil
}
func (d *Local) checkInputs(i LaunchIntent) error {
	result, e := d.measure(i)
	if e != nil {
		return e
	}
	data, e := json.Marshal(result)
	if e != nil {
		return e
	}
	return d.matchSeal(i, data)
}

// Envelope binds the admitted Pack, immutable input/reference revisions, site
// profile and scientific configuration. Attempts and diagnostics are excluded.
type Envelope struct {
	Version                                                         int `json:"version"`
	Pack, Upstream, Engine, Site, Inputs, References, Configuration string
}

func (e Envelope) Digest() (string, error) {
	if e.Version != 1 || e.Engine == "" || e.Upstream == "" {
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
