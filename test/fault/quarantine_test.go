//go:build faultinject

package fault_test

import (
	"context"
	"errors"
	"io"
	"io/fs"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type interruptedStage struct {
	run.Volume
	mode string
}

func (v interruptedStage) Write(name string, data io.Reader, replace bool) error {
	if strings.HasSuffix(name, "/parts/0.bin") {
		switch v.mode {
		case "short":
			// A writer returning success without consuming the full stream.
			_, err := io.CopyN(io.Discard, data, 1)
			return err
		case "short-error":
			return io.ErrShortWrite
		case "transient", "repeated-stop":
			return io.ErrClosedPipe
		}
	}
	return v.Volume.Write(name, data, replace)
}

func (v interruptedStage) Rename(from, to string) error {
	if v.mode == "sealed" && strings.HasSuffix(to, "/generations/g1") {
		return io.ErrClosedPipe
	}
	return v.Volume.Rename(from, to)
}

func stageUsage(t *testing.T, root string) (int, int64) {
	t.Helper()
	entries, err := os.ReadDir(root)
	must(t, err)
	var total int64
	must(t, filepath.WalkDir(root, func(_ string, d fs.DirEntry, e error) error {
		if e != nil || d.IsDir() {
			return e
		}
		st, err := d.Info()
		if err == nil {
			total += st.Size()
		}
		return err
	}))
	return len(entries), total
}

func TestC3PublicationQuarantine(t *testing.T) {
	for _, mode := range []string{"changed", "truncated", "missing", "short", "short-error", "transient", "repeated-stop", "sealed", "existing"} {
		t.Run(mode, func(t *testing.T) {
			ctx := t.Context()
			f := newFixture(t)
			f.planned(t)
			must(t, f.svc.Publish(ctx, f.disk, f.frozen(t, "g0")))
			const size = 1 << 20
			p := f.originals(t, 8, size)
			d := f.disk
			d.Results = beforeStage{d.Results}
			if err := f.svc.Publish(ctx, d, p); !errors.Is(err, io.ErrClosedPipe) {
				t.Fatal(err)
			}
			base := "runs/" + p.Run
			results := filepath.Join(f.root, string(safefs.Bundle), base)
			staging := filepath.Join(results, ".staging")
			part := filepath.Join("results", "parts", "0.bin")
			file := filepath.Join(f.root, string(safefs.Work), base, "frozen", p.Attempt, p.ID, part)
			f.worker.Disk.Results = interruptedStage{f.disk.Results, mode}
			switch mode {
			case "existing", "sealed":
				if mode == "existing" {
					f.worker.Disk.Results = failBeforeCurrent{f.disk.Results}
					file = filepath.Join(results, "generations", p.ID, part)
				} else {
					file = filepath.Join(staging, p.ID, part)
				}
				if err := f.worker.Poll(ctx); !errors.Is(err, io.ErrClosedPipe) {
					t.Fatal(err)
				}
				f.worker.Disk = f.disk
				fallthrough
			case "changed":
				h, err := os.OpenFile(file, os.O_WRONLY, 0)
				must(t, err)
				_, err = h.WriteAt([]byte{1}, size-1)
				must(t, err)
				must(t, h.Sync())
				must(t, h.Close())
			case "truncated":
				must(t, os.Truncate(file, size-1))
			case "missing":
				must(t, os.Rename(file, file+".saved"))
			case "transient", "repeated-stop":
				if err := f.worker.Poll(ctx); !errors.Is(err, io.ErrClosedPipe) || f.state(t).Attempt.Failure != "" {
					t.Fatal(err)
				}
				if mode == "transient" {
					f.reopenWorker(t)
					must(t, f.worker.Poll(ctx))
					if f.pointer(t) != p.ID || f.count(t, "SELECT count(*) FROM run_attempts") != 2 {
						t.Fatal(f.state(t))
					}
					must(t, verifyAt(f.disk.Results, base+"/generations/g1"))
					return
				}
				if err := f.worker.Poll(ctx); !errors.Is(err, io.ErrClosedPipe) {
					t.Fatal(err)
				}
			}
			check := func(err error) {
				t.Helper()
				var q *run.PublicationQuarantined
				if !errors.As(err, &q) || q.Run != p.Run || q.Generation != p.ID {
					t.Fatal(err)
				}
			}
			check(f.worker.Poll(ctx))
			st := f.state(t)
			if st.Phase != "publishing" || st.Active != p.Attempt || st.Attempt.Failure != "publish_integrity" || st.Cache != "held" {
				t.Fatal(st)
			}
			dirs, bytes := stageUsage(t, staging)
			if dirs > 2 || mode == "changed" && dirs != 1 {
				t.Fatal(dirs)
			}
			// Restart with no original or target access. Both the boot path
			// and scheduled polls must honor the marker in the control DB.
			for round := 0; round < 3; round++ {
				if round > 0 {
					f.reopenWorker(t)
				}
				f.worker.Disk = run.Disk{Control: f.disk.Control}
				for range 5 {
					must(t, f.worker.Poll(ctx))
				}
				check(f.svc.Recover(ctx, func(ctx context.Context, id string) error {
					intent, e := f.db.Pending(ctx, id)
					if e != nil {
						return e
					}
					return f.svc.Publish(ctx, f.worker.Disk, intent)
				}))
				if n, b := stageUsage(t, staging); n != dirs || b != bytes {
					t.Fatal("staging grew", dirs, bytes, n, b)
				}
				if f.pointer(t) != "g0" || f.state(t).Generation != "g0" || f.state(t).Revision != st.Revision ||
					f.count(t, "SELECT count(*) FROM run_attempts") != 2 ||
					f.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1'") != 0 ||
					f.count(t, "SELECT count(*) FROM security_audit_events WHERE detail_code='publication_quarantined'") != 1 {
					t.Fatal("quarantine changed", f.state(t))
				}
			}
			if err := f.svc.Cancel(ctx, f.user, p.Run, st.Revision, "stop"); !errors.Is(err, run.ErrPublish) {
				t.Fatal(err)
			}
			must(t, verifyAt(f.disk.Results, base+"/generations/g0"))
			t.Logf("staging_dirs=%d retained_bytes=%d, 15 polls and two restarts", dirs, bytes)
		})
	}
}
