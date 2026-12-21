package runner

import (
	"encoding/json/v2"
	"io/fs"
	"strings"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// Only historical receipts and recorded fixtures refer to native events.
type snakeOutput struct {
	Stamp, MetadataSHA string
	Events             snakeEvents
}

// Ordinals in one supervisor's private queue, keyed by native output path.
// An older receipt with only the three metadata events has no write witness.
type snakeEvents struct{ Marked, Written, Recorded, Cleared uint32 }

func (e snakeEvents) complete() bool {
	return e.Marked != 0 && e.Marked < e.Written && e.Written < e.Recorded && e.Recorded < e.Cleared
}

// Stage only empty output parents from the sealed plan.
func (d *Local) prepareSnakeDirs(i LaunchIntent) error {
	base := "locks/" + i.Run + "/"
	raw, err := pack.Read(d.DB, base+"plan.json", 16<<20)
	if err != nil {
		return err
	}
	digest, err := pack.Read(d.DB, base+"plan.sha256", 64)
	var plan struct{ SnakeDirs []string }
	if err != nil || pack.Digest(raw) != string(digest) || json.Unmarshal(raw, &plan) != nil || len(plan.SnakeDirs) > 4096 {
		return fs.ErrInvalid
	}
	root := "runs/" + i.Run + "/" + d.launchDir(i) + "/"
	if err := d.Work.Mkdir(root + "results"); err != nil {
		return err
	}
	for _, dir := range plan.SnakeDirs {
		if dir == "results" {
			continue
		}
		if !pack.ReferencePath(dir) || !strings.HasPrefix(dir, "results/") || strings.Count(dir, "/") >= 32 {
			return fs.ErrInvalid
		}
		if err := d.Work.EnsureDir(root + dir); err != nil {
			return err
		}
	}
	return nil
}

// The supervisor checks the empty tree just before exec and captures the
// final inventory under work.lock after drain. No workload path supplies
// a completion marker. Payloads are streamed once when taking the snapshot.
func (d *Local) snakeFiles(i LaunchIntent) (map[string]string, error) {
	base := "runs/" + i.Run + "/" + d.launchDir(i) + "/results/"
	names, err := outputNames(d.Work, base)
	if err != nil {
		return nil, err
	}
	files := make(map[string]string, len(names))
	budget := 4 << 20 // fit the escaped names within the receipt limit
	for _, name := range names {
		budget -= len(name)
		if budget < 0 {
			return nil, fs.ErrInvalid
		}
		f, err := d.Work.Read(base + name)
		if err != nil {
			return nil, err
		}
		st, err := f.Stat()
		_ = f.Close()
		if err != nil || st.Sys().(*syscall.Stat_t).Nlink != 1 {
			return nil, fs.ErrInvalid
		}
		files[name] = pack.FileStamp(st)
	}
	return files, nil
}

// Do not translate a legacy receipt in place. Its exact JSON is hashed.
func (r Reconciliation) fileStamps() map[string]string {
	if r.FileStamps != nil {
		if r.Snakemake != nil || !r.SnakemakeStartedAt.IsZero() {
			return nil
		}
		return r.FileStamps
	}
	if r.SnakemakeStartedAt.IsZero() || !r.SnakemakeStartedAt.Before(r.ObservedAt) {
		return nil
	}
	files := make(map[string]string, len(r.Snakemake))
	for name, file := range r.Snakemake {
		if !file.Events.complete() || !SHA.MatchString(file.MetadataSHA) || file.Stamp == "" {
			return nil
		}
		files[name] = file.Stamp
	}
	return files
}
