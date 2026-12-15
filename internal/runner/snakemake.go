package runner

import (
	"encoding/base64"
	"encoding/binary"
	"encoding/json/v2"
	"errors"
	"io"
	"io/fs"
	"path"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

// Only the supervisor writes these private facts. The portable proof binds
// the digest of the entire receipt, never native commands or input paths.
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

// Stage only empty output parents from the sealed plan. A very short rule
// can finish before a user-space observer handles its first marker.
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

// The supervisor takes the stamp with the watch still live. A delayed
// reader cannot certify a substitution: later events in this same queue
// still invalidate the entire attempt before handoff.
type snakeCompletion struct {
	snakeEvents
	name, stamp string
}

type snakeWatch struct {
	work                             *safefs.Root
	base                             string
	fd, launch, incomplete, metadata int
	dirs                             map[int]string
	armed                            map[string]bool
	done                             chan map[string]snakeCompletion
}

func snakeStat(work *safefs.Root, name string) fs.FileInfo {
	f, err := work.Read(name)
	if err != nil {
		return nil
	}
	info, err := f.Stat()
	_ = f.Close()
	if err != nil || info.Sys().(*syscall.Stat_t).Nlink != 1 {
		return nil
	}
	return info
}

func (w *snakeWatch) watch(name string, mask uint32) int {
	dir, err := w.work.Directory(w.base + name)
	if err != nil {
		return -1
	}
	mask |= unix.IN_MOVE_SELF | unix.IN_DELETE_SELF
	wd, err := unix.InotifyAddWatch(w.fd, "/proc/self/fd/"+strconv.Itoa(int(dir.Fd())), mask)
	_ = dir.Close()
	if err != nil {
		return -1
	}
	return wd
}

func (w *snakeWatch) close() {
	if w != nil {
		if w.done != nil {
			w.events()
		}
		_ = unix.Close(w.fd)
	}
}

// Remove the launch watch after drain. Its IN_IGNORED is a fence in the
// same queue as the native records and output writes. Join even on abort.
func (w *snakeWatch) events() map[string]snakeCompletion {
	if w == nil || w.done == nil {
		return nil
	}
	_, err := unix.InotifyRmWatch(w.fd, uint32(w.launch))
	events := <-w.done
	w.done = nil
	if err != nil {
		return nil
	}
	return events
}

func (d *Local) watchSnake(i LaunchIntent) *snakeWatch {
	// Remote writers need evidence beyond a local inotify stream.
	switch d.Work.Mount().Type {
	case "nfs", "nfs4", "lustre":
		return nil
	}
	fd, err := unix.InotifyInit1(unix.IN_CLOEXEC)
	if err != nil {
		return nil
	}
	base := "runs/" + i.Run + "/" + d.launchDir(i)
	w := &snakeWatch{work: d.Work, base: base, fd: fd, dirs: map[int]string{}, armed: map[string]bool{}}
	const changes = unix.IN_MODIFY | unix.IN_MOVED_TO | unix.IN_MOVED_FROM | unix.IN_DELETE
	w.launch = w.watch("", 0)
	native := w.watch("/.snakemake", 0)
	w.incomplete = w.watch("/.snakemake/incomplete", changes)
	w.metadata = w.watch("/.snakemake/metadata", changes)
	if w.launch < 0 || native < 0 || w.incomplete < 0 || w.metadata < 0 || !w.arm("results", true) {
		w.close()
		return nil
	}
	w.done = make(chan map[string]snakeCompletion, 1)
	go func() { w.done <- w.collect() }()
	return w
}

// Watch all ancestors. A rename can otherwise leave an intact watch on
// the old subtree while a different file appears at the original path.
func (w *snakeWatch) arm(dir string, initial bool) bool {
	if w.armed[dir] {
		return true
	}
	if len(w.armed) >= 4096*32 || strings.Count(dir, "/") >= 32 ||
		(dir != "results" && !w.arm(path.Dir(dir), false)) {
		return false
	}
	const changes = unix.IN_MODIFY | unix.IN_CLOSE_WRITE | unix.IN_ATTRIB |
		unix.IN_MOVED_FROM | unix.IN_MOVED_TO | unix.IN_CREATE | unix.IN_DELETE
	wd := w.watch("/"+dir, changes)
	if wd < 0 {
		return false
	}
	w.armed[dir], w.dirs[wd] = true, dir+"/"
	if !initial {
		return true
	}
	// Before exec there are only empty parents. Never scan a running job.
	f, err := w.work.Directory(w.base + "/" + dir)
	if err != nil {
		return false
	}
	entries, err := f.ReadDir(4097)
	_ = f.Close()
	if err != nil && !errors.Is(err, io.EOF) || len(entries) > 4096 {
		return false
	}
	for _, entry := range entries {
		if !entry.IsDir() || !w.arm(dir+"/"+entry.Name(), true) {
			return false
		}
	}
	return true
}

func (w *snakeWatch) collect() map[string]snakeCompletion {
	events := make(map[string]snakeCompletion)
	var seq uint32
	var buf [64 << 10]byte
	for {
		n, err := unix.Read(w.fd, buf[:])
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
			wd := int(e.Wd)
			if err != nil || int(e.Len) > len(b)-size || seq > 4096*32 {
				return nil
			}
			if wd == w.launch && e.Mask == unix.IN_IGNORED {
				return events
			}
			if e.Len == 0 { // overflow, lost watch or moved ancestor
				return nil
			}
			key := unix.ByteSliceToString(b[size : size+int(e.Len)])
			b = b[size+int(e.Len):]
			if !w.event(events, wd, e.Mask, key, seq) {
				return nil
			}
		}
	}
}

// Format 5 renames records into place, format 6 writes directly. A
// directory watch alone is insufficient: the queue must prove a write
// to the exact pending name before its native record. If a watch came
// too late, Written remains zero and the inventory cannot be accepted.
func (w *snakeWatch) event(events map[string]snakeCompletion, wd int, mask uint32, key string, seq uint32) bool {
	if mask&unix.IN_ISDIR != 0 {
		return true // directory moves/loss also invalidate their own watches
	}
	if prefix, ok := w.dirs[wd]; ok {
		key = snakeKey(prefix + key)
		s, pending := events[key]
		if !pending {
			return true
		}
		if s.Recorded != 0 {
			return false // even if the writer restores the bytes, name or mtime
		}
		switch mask {
		case unix.IN_CREATE, unix.IN_MODIFY, unix.IN_MOVED_TO:
			s.Written = seq
		case unix.IN_DELETE, unix.IN_MOVED_FROM:
			s.Written = 0
		}
		events[key] = s
		return true
	}
	if strings.Contains(key, ".") {
		return true // native temporary record
	}
	s, pending := events[key]
	switch {
	case wd == w.incomplete && (mask == unix.IN_MODIFY || mask == unix.IN_MOVED_TO):
		raw, err := base64.URLEncoding.DecodeString(key)
		name := string(raw)
		if err != nil || !strings.HasPrefix(name, "results/") || !pack.ReferencePath(name) {
			return true
		}
		if !pending && len(events) >= 4096 || !w.arm(path.Dir(name), false) {
			return false
		}
		s = snakeCompletion{snakeEvents: snakeEvents{Marked: seq}, name: name}
	case !pending:
		return true
	case s.Cleared != 0 || mask == unix.IN_MOVED_FROM:
		return false
	case wd == w.incomplete && mask == unix.IN_DELETE:
		s.Cleared = seq
		if !s.complete() {
			return false
		}
		info := snakeStat(w.work, w.base+"/"+s.name)
		if info == nil {
			return false
		}
		s.stamp = pack.FileStamp(info)
	case wd == w.metadata && mask != unix.IN_DELETE:
		s.Recorded = seq
	default:
		return false
	}
	events[key] = s
	return true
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
func (d *Local) snakeOutputs(i LaunchIntent, started, drained time.Time, events map[string]snakeCompletion) map[string]snakeOutput {
	if len(events) == 0 {
		return nil
	}
	from, to := snakeSeconds(started), snakeSeconds(drained)
	base := "runs/" + i.Run + "/" + d.launchDir(i) + "/"
	names, err := outputNames(d.Work, base+"results/")
	if err != nil || len(names) != len(events) {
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
		done := events[key]
		if !done.complete() || done.name != output {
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
		info := snakeStat(d.Work, base+output)
		if info == nil || pack.FileStamp(info) != done.stamp || snakeSeconds(info.ModTime()) != task.End {
			return nil
		}
		// A later rule can overwrite the file and restore its mtime. The
		// inode change time must not postdate the native completion record.
		st := info.Sys().(*syscall.Stat_t)
		if time.Unix(st.Ctim.Unix()).After(recorded) {
			return nil
		}
		files[name] = snakeOutput{done.stamp, pack.Digest(raw), done.snakeEvents}
	}
	return files
}
