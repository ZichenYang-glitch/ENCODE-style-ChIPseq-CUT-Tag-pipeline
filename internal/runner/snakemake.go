package runner

import (
	"encoding/base64"
	"encoding/json/v2"
	"errors"
	"io"
	"io/fs"
	"strings"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"golang.org/x/sys/unix"
)

// Only the supervisor writes these private facts. The portable proof binds
// the digest of the entire receipt, never native commands or input paths.
type snakeOutput struct{ Stamp, MetadataSHA string }

// Snakemake keys its completion and incomplete records by the exact rule
// output, splitting long URL-safe base64 keys into @-prefixed directories.
func snakeKey(output string) string {
	const chunk = unix.NAME_MAX - 1
	key := base64.URLEncoding.EncodeToString([]byte(output))
	var prefix strings.Builder
	for len(key) > chunk {
		prefix.WriteString("@" + key[:chunk] + "/")
		key = key[chunk:]
	}
	return prefix.String() + key
}

// Match Python stat().st_mtime, which Snakemake records as endtime for
// local outputs. Converting the entire UnixNano value first loses precision.
func snakeSeconds(t time.Time) float64 {
	return float64(t.Unix()) + float64(t.Nanosecond())/1e9
}

// Read the completion bytes and their write time from the same regular file.
func (d *Local) snakeRecord(name string, limit int64) ([]byte, time.Time) {
	f, err := d.Work.Read(name)
	if err != nil {
		return nil, time.Time{}
	}
	defer func() { _ = f.Close() }()
	info, err := f.Stat()
	if err != nil || info.Size() > limit || info.Sys().(*syscall.Stat_t).Nlink != 1 {
		return nil, time.Time{}
	}
	raw, err := io.ReadAll(io.LimitReader(f, info.Size()+1))
	if err != nil || int64(len(raw)) != info.Size() {
		return nil, time.Time{}
	}
	return raw, info.ModTime()
}

// Capture all or nothing under work.lock at drain. A missing native record
// cannot be supplied later, even if a file appears before verification.
func (d *Local) snakeOutputs(i LaunchIntent, started, drained time.Time) map[string]snakeOutput {
	from, to := snakeSeconds(started), snakeSeconds(drained)
	base := "runs/" + i.Run + "/" + d.launchDir(i) + "/"
	names, err := outputNames(d.Work, base+"results/")
	if err != nil || len(names) == 0 {
		return nil
	}
	files := make(map[string]snakeOutput, len(names))
	budget := int64(64 << 20)
	// Even with 6x JSON escaping the receipt must fit proof's 32 MiB limit.
	nameBudget := 4 << 20
	for _, name := range names {
		nameBudget -= len(name)
		if nameBudget < 0 {
			return nil
		}
		output := "results/" + name
		key := snakeKey(output)
		marker, err := d.Work.Read(base + ".snakemake/incomplete/" + key)
		if err == nil {
			_ = marker.Close()
			return nil
		}
		if !errors.Is(err, fs.ErrNotExist) {
			return nil
		}
		raw, recorded := d.snakeRecord(base+".snakemake/metadata/"+key, min(budget, 2<<20))
		var task struct {
			Version    int     `json:"record_format_version"`
			Rule       string  `json:"rule"`
			Job        *int64  `json:"job_hash"`
			Incomplete *bool   `json:"incomplete"`
			Start      float64 `json:"starttime"`
			End        float64 `json:"endtime"`
		}
		if json.Unmarshal(raw, &task) != nil || task.Version != 5 && task.Version != 6 || strings.TrimSpace(task.Rule) == "" ||
			task.Job == nil || task.Incomplete == nil || *task.Incomplete {
			return nil
		}
		// Format 6 can fill starttime at finalization, after the output's
		// endtime. Both timestamps must still be inside this invocation.
		if recorded.Before(started) || recorded.After(drained) || task.Start < from || task.Start > to ||
			task.End < from || task.End > to || task.Version == 5 && task.Start > task.End {
			return nil
		}
		budget -= int64(len(raw))
		f, err := d.Work.Read(base + output)
		if err != nil {
			return nil
		}
		info, err := f.Stat()
		_ = f.Close()
		if err != nil || snakeSeconds(info.ModTime()) != task.End {
			return nil
		}
		// A later rule can overwrite the file and restore its mtime. The
		// inode change time must not postdate the native completion record.
		st := info.Sys().(*syscall.Stat_t)
		if st.Nlink != 1 || time.Unix(st.Ctim.Unix()).After(recorded) {
			return nil
		}
		files[name] = snakeOutput{pack.FileStamp(info), pack.Digest(raw)}
	}
	return files
}
