package runner

import (
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"maps"
	"os"
	"path"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Only the current, drained invocation can supply named results.
func (d *Local) OutputNames(i LaunchIntent) ([]string, error) {
	if !d.admissible(i) || !d.FileOutputs || i.Engine != "custom" && i.Engine != "snakemake" {
		return nil, fs.ErrInvalid
	}
	receipt, err := d.success(i)
	if err != nil {
		return nil, err
	}
	if i.Engine == "snakemake" {
		return slices.Collect(maps.Keys(receipt.Snakemake)), nil
	}
	return outputNames(d.Work, "runs/"+i.Run+"/"+d.launchDir(i)+"/results/")
}

func (d *Local) success(i LaunchIntent) (Reconciliation, error) {
	r, err := d.proof(handle(i))
	if err != nil || !r.Drained || r.Exit == nil || *r.Exit != 0 {
		return r, ErrUnknown
	}
	if i.Engine == "snakemake" && d.FileOutputs {
		// Earlier receipts lack the per-output execution evidence.
		if i.Parent != "" || r.Status != "exited" || !r.InventoryComplete || len(r.Snakemake) == 0 ||
			r.SnakemakeStartedAt.IsZero() || !r.SnakemakeStartedAt.Before(r.ObservedAt) {
			return r, ErrUnknown
		}
		for _, file := range r.Snakemake {
			if !file.Events.complete() {
				return r, ErrUnknown
			}
		}
	}
	return r, nil
}

// Close the directory before descending, and bound both depth and fan-out.
func outputNames(root *safefs.Root, base string) ([]string, error) {
	var names []string
	dirs := []string{""}
	budget := 4096 * 32
	for len(dirs) > 0 {
		prefix := dirs[len(dirs)-1]
		dirs = dirs[:len(dirs)-1]
		f, err := root.Directory(strings.TrimSuffix(base+prefix, "/"))
		if err != nil {
			return nil, err
		}
		entries, err := f.ReadDir(4097)
		_ = f.Close()
		budget -= len(entries)
		if err != nil && !errors.Is(err, io.EOF) || budget < 0 || len(entries) > 4096 {
			return nil, fs.ErrInvalid
		}
		for _, entry := range entries {
			name := prefix + entry.Name()
			if !pack.ReferencePath(name) || strings.Count(name, "/") >= 32 || len(name) > 4095 {
				return nil, fs.ErrInvalid
			}
			switch {
			case entry.IsDir() && len(dirs) < 4096:
				dirs = append(dirs, name+"/")
			case entry.Type().IsRegular() && len(names) < 4096:
				names = append(names, name)
			default:
				return nil, fs.ErrInvalid
			}
		}
	}
	return names, nil
}

// Evidence copies the exact sources selected by this invocation into a private
// frozen inventory. Nextflow reads task workdirs from this attempt's trace.
func (d *Local) Evidence(i LaunchIntent, a *pack.AST, outputs []TraceOutput, anchors []string, generation string) (hook.Call, error) {
	var call hook.Call
	if a == nil || a.Driver() != i.Engine || !d.admissible(i) || len(outputs) == 0 || !ID.MatchString(generation) || !a.AllAnchors(len(anchors)) {
		return call, fs.ErrInvalid
	}
	r, e := d.success(i)
	if e != nil {
		return call, e
	}
	if i.Engine != "nextflow" && a.FileOutputs() != d.FileOutputs {
		return call, fs.ErrInvalid
	}
	if i.Engine == "snakemake" && d.FileOutputs && len(r.Snakemake) != len(outputs) {
		return call, fs.ErrInvalid
	}
	if i.Engine == "custom" || d.FileOutputs {
		if e := d.checkPlan(i, false); e != nil {
			return call, e
		}
	}
	receipt, e := json.Marshal(r)
	if e != nil {
		return call, e
	}
	call.Receipt = pack.Digest(receipt)
	var trace map[string]TraceOutput
	if i.Engine == "nextflow" {
		report, err := d.report(i.Run, i.Attempt, false)
		if err != nil || report.Intent != i || report.Receipt != call.Receipt || report.Source != a.GitSource() {
			return call, ErrUnknown
		}
		trace = report.Sources()
		if len(trace) != len(outputs) {
			return call, fs.ErrInvalid
		}
	}
	base := "runs/" + i.Run
	frozen := base + "/frozen/" + i.Attempt + "/" + generation + "/results"
	seen := map[string]bool{}
	ids := map[string]bool{}
	for _, item := range outputs {
		proof := item.Evidence
		if !pack.ValidArtifactID(proof.ID) || ids[proof.ID] || !pack.ReferencePath(proof.Path) || seen[proof.Path] || !a.Matches(proof.Role, proof.Path, proof.PathOwner()) {
			return call, fs.ErrInvalid
		}
		seen[proof.Path] = true
		ids[proof.ID] = true
		var src, stamp string
		switch {
		case i.Engine == "nextflow":
			bound, ok := trace[proof.Path]
			if !ok || bound.Evidence.Role != proof.Role || bound.TaskID != item.TaskID || bound.Process != item.Process || bound.Tag != item.Tag || bound.Member != item.Member {
				return call, fs.ErrInvalid
			}
			src = bound.Member
		case d.FileOutputs:
			src = base + "/" + d.launchDir(i) + "/results/" + proof.Path
			if i.Engine == "snakemake" {
				task := r.Snakemake[proof.Path]
				if task.Stamp == "" || !SHA.MatchString(task.MetadataSHA) {
					return call, fs.ErrInvalid
				}
				stamp = task.Stamp
			}
		case i.Engine == "custom":
			if len(outputs) != 1 {
				return call, fs.ErrInvalid
			}
			src = base + "/attempts/" + i.Attempt + "/stdout"
		case i.Engine == "snakemake":
			src = base + "/cache/launch/" + proof.Path
		}
		dst := frozen + "/" + proof.Path
		if e = d.Work.EnsureDir(path.Dir(dst)); e != nil {
			return call, e
		}
		if e = d.snapshot(src, dst, &proof, stamp); e != nil {
			return call, e
		}
		if trace != nil && (trace[proof.Path].Evidence.SHA != proof.SHA || trace[proof.Path].Evidence.Size != proof.Size) {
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
func (d *Local) snapshot(src, dst string, s *pack.EvidenceSource, stamp string) error {
	f, e := d.Work.Read(src)
	if e != nil {
		return e
	}
	info, e := f.Stat()
	if e == nil && stamp != "" && pack.FileStamp(info) != stamp {
		e = errors.New("source changed since drain")
	}
	if e != nil {
		_ = f.Close()
		return e
	}
	srcBytes := &io.LimitedReader{R: f, N: info.Size() + 1}
	h := sha256.New()
	e = d.Work.Write(dst, io.TeeReader(srcBytes, h), false)
	if stamp != "" {
		after, err := f.Stat()
		if err != nil || pack.FileStamp(after) != stamp {
			_ = f.Close()
			return errors.New("source changed during snapshot")
		}
	}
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
