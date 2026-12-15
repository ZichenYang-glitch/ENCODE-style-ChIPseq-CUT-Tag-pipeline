package runner

import (
	"encoding/base64"
	"encoding/json/v2"
	"errors"
	"io/fs"
	"strings"
	"syscall"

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

// Capture all or nothing under work.lock at drain. A missing native record
// cannot be supplied later, even if a file appears before verification.
func (d *Local) snakeOutputs(i LaunchIntent) map[string]snakeOutput {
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
		raw, err := pack.Read(d.Work, base+".snakemake/metadata/"+key, min(budget, 2<<20))
		var task struct {
			Version    int    `json:"record_format_version"`
			Rule       string `json:"rule"`
			Job        *int64 `json:"job_hash"`
			Incomplete *bool  `json:"incomplete"`
		}
		if err != nil || json.Unmarshal(raw, &task) != nil || task.Version != 5 && task.Version != 6 ||
			strings.TrimSpace(task.Rule) == "" || task.Job == nil || task.Incomplete == nil || *task.Incomplete {
			return nil
		}
		budget -= int64(len(raw))
		f, err := d.Work.Read(base + output)
		if err != nil {
			return nil
		}
		info, err := f.Stat()
		_ = f.Close()
		if err != nil || info.Sys().(*syscall.Stat_t).Nlink != 1 {
			return nil
		}
		files[name] = snakeOutput{pack.FileStamp(info), pack.Digest(raw)}
	}
	return files
}
