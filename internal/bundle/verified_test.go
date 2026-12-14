package bundle

import (
	"errors"
	"io"
	"io/fs"
	"os"
	"strings"
	"sync"
	"testing"
	"time"

	"golang.org/x/sys/unix"
)

const verifiedPath = "data/a.bam"

func verifiedMember(t *testing.T) (*fixture, *Pin, *Reader, File) {
	t.Helper()
	var mount unix.Statfs_t
	if unix.Statfs(os.TempDir(), &mount) == nil && mount.Type == unix.OVERLAYFS_SUPER_MAGIC {
		// Exercise the monitored path on a local volume in container CI.
		t.Setenv("TMPDIR", "/dev/shm")
	}
	f := newFixture(t)
	f.publish(t, "g1")
	pin, err := f.Pin("g1")
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { _ = pin.Close() })
	r, err := pin.Open(verifiedPath)
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { _ = r.Close() })
	want, err := digest(strings.NewReader("heavy g1"))
	if err != nil {
		t.Fatal(err)
	}
	return f, pin, r, want
}

func TestVerifiedFilesIdenticalStamp(t *testing.T) {
	for _, mode := range []string{"closed writer", "live shared mapping", "released shared mapping"} {
		t.Run(mode, func(t *testing.T) {
			f, _, r, want := verifiedMember(t)
			var cache VerifiedFiles
			t.Cleanup(cache.Close)
			if err := cache.Verify(r, want); err != nil {
				t.Fatal(err)
			}
			before, err := r.stamp()
			if err != nil || cache.entries[before].file != want {
				t.Fatal("missing initial verification", err)
			}
			w, err := os.OpenFile(f.physical+"/runs/run1/generations/g1/"+verifiedPath, os.O_RDWR, 0)
			if err != nil {
				t.Fatal(err)
			}
			if mode == "closed writer" {
				_, err = w.WriteAt([]byte("X"), 0)
			} else {
				var data []byte
				data, err = unix.Mmap(int(w.Fd()), 0, int(want.Size), unix.PROT_READ|unix.PROT_WRITE, unix.MAP_SHARED)
				if err != nil {
					_ = w.Close()
					t.Fatal(err)
				}
				data[0] = 'X'
				if mode == "live shared mapping" {
					defer func() { _ = unix.Munmap(data) }()
				} else {
					err = unix.Munmap(data)
				}
			}
			if closeErr := w.Close(); err != nil || closeErr != nil {
				t.Fatal(err, closeErr)
			}
			after, err := r.stamp()
			if err != nil {
				t.Fatal(err)
			}
			// Model a same-tick collision even on kernels that advance ctime on
			// every write. Only the stat key is forced. The write and FD are real.
			cache.entries[after] = cache.entries[before]
			if mode == "closed writer" {
				// Concurrent completions must not consume another reader's signal.
				for range 3 {
					if cache.watches.quiet() {
						t.Fatal("lost notification for closed writer")
					}
				}
			}
			for range 2 {
				if cache.Verify(r, want) == nil {
					t.Fatal("served changed content with identical file metadata")
				}
			}
		})
	}
}

func TestVerifiedFilesClose(t *testing.T) {
	_, _, r, want := verifiedMember(t)
	var cache VerifiedFiles
	if err := cache.Verify(r, want); err != nil {
		t.Fatal(err)
	}
	watches := cache.watches
	cache.Close()
	if watches == nil || watches.quiet() {
		t.Fatal("verification queue still open or never created")
	}
	if err := cache.Verify(r, want); err != nil || cache.watches != nil || cache.entries != nil {
		t.Fatal("closed cache must fall back to full verification", err)
	}
}

func TestVerifiedFiles(t *testing.T) {
	f, pin, r, want := verifiedMember(t)
	var verified VerifiedFiles
	t.Cleanup(verified.Close)
	if _, err := r.Seek(2, io.SeekStart); err != nil {
		t.Fatal(err)
	}
	var wg sync.WaitGroup
	for range 8 {
		wg.Go(func() {
			if e := verified.Verify(r, want); e != nil {
				t.Error(e)
			}
		})
	}
	wg.Wait()
	if pos, err := r.Seek(0, io.SeekCurrent); err != nil || pos != 2 || len(verified.entries) != 1 {
		t.Fatalf("offset=%d entries=%d err=%v", pos, len(verified.entries), err)
	}
	for _, wrong := range []File{{SHA256: strings.Repeat("0", 64), Size: want.Size}, {SHA256: want.SHA256, Size: want.Size + 1}} {
		if verified.Verify(r, wrong) == nil {
			t.Fatal("accepted conflicting seal")
		}
	}
	// An equal-length overwrite may leave even ctime unchanged.
	info, err := r.Stat()
	if err != nil {
		t.Fatal(err)
	}
	name := f.physical + "/runs/run1/generations/g1/" + verifiedPath
	if err := os.WriteFile(name, []byte("other g1"), 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.Chtimes(name, info.ModTime(), info.ModTime()); err != nil {
		t.Fatal(err)
	}
	if verified.Verify(r, want) == nil {
		t.Fatal("reused receipt after overwrite")
	}
	if err := f.volume.Write("runs/run1/generations/g1/"+verifiedPath, strings.NewReader("wrong g1"), true); err != nil {
		t.Fatal(err)
	}
	replaced, err := pin.Open(verifiedPath)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = replaced.Close() }()
	if verified.Verify(replaced, want) == nil {
		t.Fatal("reused receipt after replacement")
	}
}

func TestReadCacheChecksFormat(t *testing.T) {
	_, _, f, want := verifiedMember(t)
	var c VerifiedFiles
	t.Cleanup(c.Close)
	if err := c.Verify(f, want); err != nil {
		t.Fatal(err)
	}
	// A successful Range check does not attest to either format.
	fail := func([]byte) error { return fs.ErrInvalid }
	for range 2 {
		if !errors.Is(c.verify(f, want, "bedpe", fail), fs.ErrInvalid) {
			t.Fatal("accepted a failed source check")
		}
	}
	calls := 0
	check := func(raw []byte) error {
		calls++
		if int64(len(raw)) != want.Size {
			t.Fatalf("unexpected length %d", len(raw))
		}
		return nil
	}
	for range 2 {
		if c.verify(f, want, "bed", check) != nil || c.Verify(f, want) != nil {
			t.Fatal("rejected valid source")
		}
	}
	if calls != 1 || !errors.Is(c.verify(f, want, "bedpe", fail), fs.ErrInvalid) {
		t.Fatal("receipt not scoped to the validated format", calls)
	}
}

func TestReadCacheImmediateMutation(t *testing.T) {
	f, _, r, want := verifiedMember(t)
	var c VerifiedFiles
	t.Cleanup(c.Close)
	if err := c.Verify(r, want); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(f.physical+"/runs/run1/generations/g1/"+verifiedPath, []byte("heavy g2"), 0600); err != nil {
		t.Fatal(err)
	}
	if !errors.Is(c.Verify(r, want), fs.ErrInvalid) {
		t.Fatal("same-size mutation reused a receipt")
	}
}

// Opening a member under a live pin cannot depend on a second acquisition of
// publish.lock. The reader must keep the original pin alive across a prune.
func TestVerifiedReaderRetainsPin(t *testing.T) {
	f, pin, first, want := verifiedMember(t)
	f.Verified = &VerifiedFiles{}
	t.Cleanup(f.Verified.Close)
	if err := f.Verified.Verify(first, want); err != nil {
		t.Fatal(err)
	}
	if err := first.Close(); err != nil {
		t.Fatal(err)
	}
	lock, err := f.lock()
	if err != nil {
		t.Fatal(err)
	}
	opened := make(chan struct{})
	var reader *Reader
	go func() {
		reader, err = pin.Open(verifiedPath)
		close(opened)
	}()
	select {
	case <-opened:
		_ = lock.Close()
	case <-time.After(3 * time.Second):
		_ = lock.Close()
		<-opened
		if reader != nil {
			_ = reader.Close()
		}
		t.Fatal("opening an already pinned member waited on publish.lock")
	}
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = reader.Close() }()
	if err := pin.Close(); err != nil {
		t.Fatal(err)
	}
	prune := func() error { return f.PruneRole("g1", "bam", []string{"bam"}, true, f.load) }
	if prune() == nil || f.Verified.Verify(reader, want) != nil {
		t.Fatal("lost reader protection")
	}
	if err := reader.Close(); err != nil {
		t.Fatal(err)
	}
	if err := prune(); err != nil {
		t.Fatal(err)
	}
	if f.Verified.Verify(reader, want) == nil {
		t.Fatal("reused a closed reader")
	}
}
