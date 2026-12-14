package bundle

import (
	"bytes"
	"io"
	"io/fs"
	"strconv"
	"sync"
	"syscall"

	"golang.org/x/sys/unix"
)

// VerifiedFiles remembers successful reads of immutable, pinned members within
// one service. It never replaces authorization, manifest checks or offline verification.
type VerifiedFiles struct {
	mu      sync.Mutex
	entries map[syscall.Stat_t]receipt
	watches *watchSet
	closed  bool
}

type receipt struct {
	run, generation string
	file            File
	format          string // empty for a byte-only check
}

// A single queue covers the bounded cache. Any event (including watch loss
// or overflow) or poll error invalidates the set. Never consume an event
// here: another hash or lookup may still depend on it.
type watchSet struct {
	fd, count int
}

func (w *watchSet) quiet() bool {
	n, err := unix.Poll([]unix.PollFd{{Fd: int32(w.fd), Events: unix.POLLIN}}, 0)
	return err == nil && n == 0
}

func (c *VerifiedFiles) discard() {
	if c.watches != nil {
		_ = unix.Close(c.watches.fd)
		c.watches, c.entries = nil, nil
	}
}

// Close releases all watches. Later calls to Verify always read the file.
func (c *VerifiedFiles) Close() {
	c.mu.Lock()
	defer c.mu.Unlock()
	c.closed = true
	c.discard()
}

// A live writable mapping can change bytes without IN_MODIFY. Probe for
// outstanding writers, then check the queue for writers that already closed.
// Never keep a lease across a hash, a response or the gap between requests.
func noWriter(fd uintptr) bool {
	if _, err := unix.FcntlInt(fd, unix.F_SETLEASE, unix.F_RDLCK); err != nil {
		return false
	}
	_, err := unix.FcntlInt(fd, unix.F_SETLEASE, unix.F_UNLCK)
	return err == nil
}

// Observe the pinned inode before hashing. File timestamps alone can collide
// even for successive closed writes on a local filesystem.
func (c *VerifiedFiles) observe(fd uintptr, key syscall.Stat_t, want receipt) (*watchSet, bool) {
	c.mu.Lock()
	defer c.mu.Unlock()
	if c.closed {
		return nil, false
	}
	if c.watches != nil {
		got, ok := c.entries[key]
		hit := ok && got.run == want.run && got.generation == want.generation && got.file == want.file &&
			(want.format == "" || got.format == want.format)
		if hit && !noWriter(fd) {
			c.discard()
			return nil, false
		}
		if !c.watches.quiet() || (!hit && c.watches.count >= 128) {
			c.discard()
		} else if hit {
			return nil, true
		}
	}
	if c.watches == nil {
		queue, err := unix.InotifyInit1(unix.IN_CLOEXEC | unix.IN_NONBLOCK)
		if err != nil {
			return nil, false
		}
		c.watches = &watchSet{fd: queue}
		c.entries = make(map[syscall.Stat_t]receipt)
	}
	const changes = unix.IN_ONESHOT | unix.IN_MODIFY | unix.IN_CLOSE_WRITE | unix.IN_ATTRIB | unix.IN_MOVE_SELF | unix.IN_DELETE_SELF
	if _, err := unix.InotifyAddWatch(c.watches.fd, "/proc/self/fd/"+strconv.Itoa(int(fd)), changes); err != nil {
		return nil, false
	}
	c.watches.count++ // Bound failed and in-flight verifications too.
	return c.watches, false
}

func (r *Reader) stamp() (syscall.Stat_t, error) {
	info, err := r.Stat()
	if err != nil {
		return syscall.Stat_t{}, err
	}
	key := *info.Sys().(*syscall.Stat_t)
	key.Atim = syscall.Timespec{} // Serving a read can change atime.
	return key, nil
}

func (r *Reader) checkBytes(key syscall.Stat_t, expected File, validate func([]byte) error) error {
	var src io.Reader = io.NewSectionReader(r, 0, expected.Size)
	var raw bytes.Buffer
	if validate != nil {
		raw.Grow(int(expected.Size))
		src = io.TeeReader(src, &raw)
	}
	got, err := digest(src)
	if err != nil || got != expected {
		return fs.ErrInvalid
	}
	if after, err := r.stamp(); err != nil || after != key {
		return fs.ErrInvalid
	}
	if validate != nil {
		return validate(raw.Bytes())
	}
	return nil
}

// Verify checks the same descriptor the caller will serve, without moving its offset.
// A nil cache forces a full read. Never hold the cache lock over hashing.
func (c *VerifiedFiles) Verify(r *Reader, expected File) error {
	return c.verify(r, expected, "", nil)
}

// A successful Range read cannot attest to the format of a display source.
// Validate the exact bounded bytes hashed on a miss, outside the cache lock.
func (c *VerifiedFiles) verify(r *Reader, expected File, format string, validate func([]byte) error) error {
	if (validate == nil) != (format == "") || validate != nil && expected.Size > 32<<20 {
		return fs.ErrInvalid
	}
	key, err := r.stamp()
	if err != nil || key.Size != expected.Size {
		return fs.ErrInvalid
	}
	want := receipt{r.pin.store.run, r.pin.generation, expected, format}
	var watches *watchSet
	if c != nil {
		// Remote changes are invisible to a local inotify queue.
		switch r.pin.store.volume.Mount().Type {
		case "ext4", "xfs", "btrfs", "tmpfs":
			conn, err := r.SyscallConn()
			if err != nil {
				return err
			}
			var hit bool
			if err := conn.Control(func(fd uintptr) { watches, hit = c.observe(fd, key, want) }); err != nil || hit {
				return err
			}
		}
	}
	if err := r.checkBytes(key, expected, validate); err != nil || watches == nil {
		return err
	}
	// A concurrent invalidation must not resurrect a pre-change receipt.
	c.mu.Lock()
	current := watches == c.watches && watches.quiet()
	if current {
		c.entries[key] = want
	}
	c.mu.Unlock()
	if !current {
		return r.checkBytes(key, expected, validate)
	}
	return nil
}
