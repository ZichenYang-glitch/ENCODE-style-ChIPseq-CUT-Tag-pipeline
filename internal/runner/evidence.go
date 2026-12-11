package runner

import (
	"bytes"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"path"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Evidence copies the exact sources selected by this invocation into a private
// immutable hook view. Nextflow reads task workdirs from this attempt's trace.
func (d *Local) Evidence(i LaunchIntent, a *pack.AST, outputs []TraceOutput, anchors []string) (hook.Call, error) {
	var call hook.Call
	if a == nil || a.Driver() != i.Engine || !d.admissible(i) || len(outputs) == 0 || len(anchors) == 0 {
		return call, fs.ErrInvalid
	}
	r, e := d.proof(handle(i))
	if e != nil || !r.Drained || r.Exit == nil || *r.Exit != 0 {
		return call, ErrUnknown
	}
	var trace []pack.EvidenceSource
	if i.Engine == "nextflow" {
		trace, e = d.Trace(i, outputs)
		if e != nil {
			return call, e
		}
	}
	base := "runs/" + i.Run
	frozen := base + "/evidence/" + i.Attempt
	seen := map[string]bool{}
	ids := map[string]bool{}
	for n, item := range outputs {
		proof := item.Evidence
		if !pack.ValidArtifactID(proof.ID) || ids[proof.ID] || !pack.ReferencePath(proof.Path) || seen[proof.Path] || !a.Matches(proof.Role, proof.Path, proof.Sample) {
			return call, fs.ErrInvalid
		}
		seen[proof.Path] = true
		ids[proof.ID] = true
		var src string
		switch i.Engine {
		case "custom":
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
		b, e := pack.Read(d.Work, src, 16<<20)
		if e != nil {
			return call, e
		}
		proof.Size = int64(len(b))
		proof.SHA = pack.Digest(b)
		if trace != nil && (trace[n].SHA != proof.SHA || trace[n].Size != proof.Size) {
			return call, errors.New("trace source changed")
		}
		dst := frozen + "/" + proof.Path
		if e = d.Work.EnsureDir(path.Dir(dst)); e != nil {
			return call, e
		}
		e = d.Work.Write(dst, bytes.NewReader(b), false)
		if errors.Is(e, fs.ErrExist) {
			var prior []byte
			prior, e = pack.Read(d.Work, dst, proof.Size)
			if e == nil && !bytes.Equal(prior, b) {
				return call, errors.New("frozen evidence changed")
			}
		}
		if e != nil {
			return call, e
		}
		call.Sources = append(call.Sources, proof)
	}
	for _, name := range anchors {
		if !a.Anchored(name) || !seen[name] {
			return call, errors.New("required anchor missing")
		}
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
