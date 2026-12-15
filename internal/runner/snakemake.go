package runner

import (
	"encoding/base64"
	"encoding/binary"
	"encoding/json/v2"
	"errors"
	"io"
	"io/fs"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"golang.org/x/sys/unix"
)

// Only the supervisor writes these private facts. The portable proof binds
// the digest of the entire receipt, never native commands or input paths.
type snakeOutput struct {
	Stamp, MetadataSHA string
	Events             snakeEvents
}

// Ordinals in one supervisor's private queue, keyed by native output path.
// A valid sequence spans rule execution, metadata publication and cleanup.
type snakeEvents struct{ Marked, Recorded, Cleared uint32 }

func (e snakeEvents) complete() bool {
	return e.Marked != 0 && e.Marked < e.Recorded && e.Recorded < e.Cleared
}

type snakeWatch struct{ fd, incomplete, metadata int }

func (w *snakeWatch) close() {
	if w != nil {
		_ = unix.Close(w.fd)
	}
}

func (d *Local) watchSnake(i LaunchIntent) *snakeWatch {
	fd, err := unix.InotifyInit1(unix.IN_CLOEXEC | unix.IN_NONBLOCK)
	if err != nil {
		return nil
	}
	base := "runs/" + i.Run + "/" + d.launchDir(i)
	watch := func(name string, mask uint32) int {
		dir, err := d.Work.Directory(base + name)
		if err != nil {
			return -1
		}
		mask |= unix.IN_MOVE_SELF | unix.IN_DELETE_SELF
		wd, err := unix.InotifyAddWatch(fd, "/proc/self/fd/"+strconv.Itoa(int(dir.Fd())), mask)
		_ = dir.Close()
		if err != nil {
			return -1
		}
		return wd
	}
	// Moving a parent would leave watches attached to the old subtree.
	const changes = unix.IN_MODIFY | unix.IN_MOVED_TO | unix.IN_MOVED_FROM | unix.IN_DELETE
	w := &snakeWatch{fd: fd}
	if watch("", 0) < 0 || watch("/.snakemake", 0) < 0 {
		w.close()
		return nil
	}
	w.incomplete = watch("/.snakemake/incomplete", changes)
	w.metadata = watch("/.snakemake/metadata", changes)
	if w.incomplete < 0 || w.metadata < 0 {
		w.close()
		return nil
	}
	return w
}

// Drain after the process tree exits. Format 5 renames temporary files
// into place, format 6 writes directly. Never infer a key from a directory
// prefix, or trust a partial stream after overflow or watch loss.
func (w *snakeWatch) events() map[string]snakeEvents {
	if w == nil {
		return nil
	}
	events := make(map[string]snakeEvents)
	var seq uint32
	var buf [64 << 10]byte
	for {
		n, err := unix.Read(w.fd, buf[:])
		if err == unix.EAGAIN {
			return events
		}
		if err == unix.EINTR {
			continue
		}
		if err != nil || n == 0 {
			return nil
		}
		for b := buf[:n]; len(b) != 0; {
			var e unix.InotifyEvent
			size, err := binary.Decode(b, binary.NativeEndian, &e)
			seq++
			// Overflow, watch invalidation and moves of watched roots
			// are nameless events. Discard the entire inventory.
			if err != nil || e.Len == 0 || int(e.Len) > len(b)-size || seq > 4096*32 {
				return nil
			}
			key := unix.ByteSliceToString(b[size : size+int(e.Len)])
			b = b[size+int(e.Len):]
			if e.Mask&unix.IN_ISDIR != 0 || strings.Contains(key, ".") {
				continue
			}
			s := events[key]
			if s.Cleared != 0 {
				s = snakeEvents{}
			}
			switch {
			case int(e.Wd) == w.incomplete && e.Mask == unix.IN_DELETE:
				s.Cleared = seq
			case e.Mask == unix.IN_MOVED_FROM || e.Mask == unix.IN_DELETE:
				s = snakeEvents{}
			case int(e.Wd) == w.incomplete:
				s = snakeEvents{Marked: seq}
			case int(e.Wd) == w.metadata:
				s.Recorded = seq
			default:
				return nil
			}
			events[key] = s
		}
	}
}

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
func (d *Local) snakeOutputs(i LaunchIntent, started, drained time.Time, events map[string]snakeEvents) map[string]snakeOutput {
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
		if !events[key].complete() {
			return nil
		}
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
		files[name] = snakeOutput{pack.FileStamp(info), pack.Digest(raw), events[key]}
	}
	return files
}
