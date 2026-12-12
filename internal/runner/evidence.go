package runner

import (
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"os"
	"path"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Evidence copies the exact sources selected by this invocation into a private
// frozen inventory. Nextflow reads task workdirs from this attempt's trace.
func (d *Local) Evidence(i LaunchIntent, a *pack.AST, outputs []TraceOutput, anchors []string, generation string) (hook.Call, error) {
	var call hook.Call
	if a == nil || a.Driver() != i.Engine || !d.admissible(i) || len(outputs) == 0 || !ID.MatchString(generation) || !a.AllAnchors(len(anchors)) {
		return call, fs.ErrInvalid
	}
	r, e := d.proof(handle(i))
	if e != nil || !r.Drained || r.Exit == nil || *r.Exit != 0 {
		return call, ErrUnknown
	}
	receipt, e := json.Marshal(r)
	if e != nil {
		return call, e
	}
	call.Receipt = pack.Digest(receipt)
	var trace []pack.EvidenceSource
	if i.Engine == "nextflow" {
		trace, e = d.Trace(i, outputs)
		if e != nil {
			return call, e
		}
	}
	base := "runs/" + i.Run
	frozen := base + "/frozen/" + i.Attempt + "/" + generation + "/results"
	seen := map[string]bool{}
	ids := map[string]bool{}
	for n, item := range outputs {
		proof := item.Evidence
		if !pack.ValidArtifactID(proof.ID) || ids[proof.ID] || !pack.ReferencePath(proof.Path) || seen[proof.Path] || !a.Matches(proof.Role, proof.Path, proof.PathOwner()) {
			return call, fs.ErrInvalid
		}
		seen[proof.Path] = true
		ids[proof.ID] = true
		var src string
		switch i.Engine {
		case "custom":
			if a.FileOutputs() {
				src = base + "/cache/launch/" + i.Attempt + "/results/" + proof.Path
				break
			}
			if len(outputs) != 1 {
				return call, fs.ErrInvalid
			}
			src = base + "/attempts/" + i.Attempt + "/stdout"
		case "nextflow":
			if item.Member != proof.Path && item.Member != path.Base(proof.Path) {
				return call, errors.New("trace member differs from declared output")
			}
			src = base + "/cache/work/" + trace[n].Path
		case "snakemake":
			src = base + "/cache/launch/" + proof.Path
		}
		dst := frozen + "/" + proof.Path
		if e = d.Work.EnsureDir(path.Dir(dst)); e != nil {
			return call, e
		}
		if e = d.snapshot(src, dst, &proof); e != nil {
			return call, e
		}
		if trace != nil && (trace[n].SHA != proof.SHA || trace[n].Size != proof.Size) {
			return call, errors.New("trace source changed")
		}
		call.Sources = append(call.Sources, proof)
	}
	for _, name := range anchors {
		if !a.Anchored(name) || !seen[name] {
			return call, errors.New("required anchor missing")
		}
		delete(seen, name)
	}
	dir, e := d.Work.Directory(frozen)
	if e != nil {
		return call, e
	}
	defer func() { _ = dir.Close() }()
	absolute, e := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	if e != nil {
		return call, e
	}
	call.Root, e = safefs.Open(safefs.Reference, absolute, safefs.Options{})
	return call, e
}

// A re-verification may encounter an earlier private snapshot. Only accept
// identical bytes, and never open more than one original and its destination.
func (d *Local) snapshot(src, dst string, s *pack.EvidenceSource) error {
	f, e := d.Work.Read(src)
	if e != nil {
		return e
	}
	info, e := f.Stat()
	if e != nil {
		_ = f.Close()
		return e
	}
	srcBytes := &io.LimitedReader{R: f, N: info.Size() + 1}
	h := sha256.New()
	e = d.Work.Write(dst, io.TeeReader(srcBytes, h), false)
	if err := f.Close(); err != nil {
		return err
	}
	if e != nil && !errors.Is(e, fs.ErrExist) {
		return e
	}
	if srcBytes.N != 1 {
		return errors.New("source size changed")
	}
	s.Size, s.SHA = info.Size(), fmt.Sprintf("%x", h.Sum(nil))
	if e != nil {
		old, err := d.Work.Read(dst)
		if err != nil {
			return err
		}
		h.Reset()
		n, err := io.Copy(h, old)
		if err = errors.Join(err, old.Close()); err != nil {
			return err
		}
		if n != s.Size || fmt.Sprintf("%x", h.Sum(nil)) != s.SHA {
			return errors.New("frozen evidence changed")
		}
		return d.Work.SyncDirectory(path.Dir(dst))
	}
	return nil
}
