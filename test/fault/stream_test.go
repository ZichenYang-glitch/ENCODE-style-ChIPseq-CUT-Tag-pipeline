//go:build faultinject

package fault_test

import (
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

// Use real controller receipts, the ordinary private engine directory and an
// isolated extract Hook. The original must be absent even when it is small.
func (f *fixture) originals(t *testing.T, n, size int) run.Publication {
	t.Helper()
	var roles strings.Builder
	for i := range n {
		fmt.Fprintf(&roles, "    - {role: part%d, glob: parts/%d.bin, scope: run, cardinality: one, format_profile: opaque}\n", i, i)
	}
	engine := fmt.Sprintf(`from pathlib import Path
import sys
sys.stdin.read()
base = Path("results/parts")
base.mkdir(parents=True)
for i in range(%d):
    with (base/(str(i)+".bin")).open("wb") as out:
        out.truncate(%d)
`, n, size)
	const reader = `{"version":"1.0","formats":{"opaque":{"media_type":"application/octet-stream","encoding":"identity","entity_level":"run","unit":"bytes","scaling":"none","reader":"bytes","visibility":"public","columns":[]}},"metrics":{}}`
	const script = `import sys,json
from pathlib import Path
request=json.load(sys.stdin)
p=request["payload"]
assert len(p["proofs"])==len(p["artifacts"])==len(p["plan"]["expected_members"])
items=[]
for a,r in zip(p["artifacts"], p["proofs"]):
    assert not Path(a["relative_path"]).exists()
    assert r["size_bytes"]==a["size"] and r["sha256"]==a["sha256"] and r["source_artifact_id"]==a["artifact_id"]
    assert r["attempt_id"] and r["run_id"] and r["validator_id"]=="helixweave-sha256"
    items.append(dict(output_type=a["output_type"],relative_path=a["relative_path"],mime_type="application/octet-stream"))
print(json.dumps(dict(schema_version=request["schema_version"],verb="extract",ok=True,issues=[],result=dict(artifacts=items))))
`
	read := func(name string) string {
		b, err := os.ReadFile("../../packs/sample-count/" + name)
		must(t, err)
		return string(b)
	}
	header, _, _ := strings.Cut(read("workflow.yaml"), "outputs:")
	want := strings.Replace(header, "driver: custom", "driver: custom\n  output_mode: files", 1) + "outputs:\n  required_anchors: []\n  artifacts:\n" + roles.String() + "qc: {dictionary: dictionary.json, sources: []}\nhooks:\n  extract: {interpreter: python, entry: hooks/oneshot.py}\n"
	prefix, _, _ := strings.Cut(read("workflow.yaml"), "hooks:\n")
	f.changePack(t, map[string][][2]string{
		"workflow.yaml":     {{prefix, want}},
		"dictionary.json":   {{read("dictionary.json"), reader}},
		"upstream/count.py": {{read("upstream/count.py"), engine}},
		"hooks/oneshot.py":  {{read("hooks/oneshot.py"), script}},
	})
	f.handler(t, nil)
	p, err := f.observe(t, "sample\tfragments\ns000001\t1\n", pack.EvidenceSource{})
	must(t, err)
	return p
}

type beforeStage struct{ run.Volume }

func (v beforeStage) Mkdir(name string) error {
	if strings.Contains(name, "/.staging/") {
		return io.ErrClosedPipe
	}
	return v.Volume.Mkdir(name)
}

// A duplicated descriptor shares the actual file position. The duplicate
// remains open only until we sample it, never while the controller freezes.
type measuredOriginal struct {
	run.Volume
	fds []*os.File
}

func (v *measuredOriginal) Read(name string) (*os.File, error) {
	f, err := v.Volume.Read(name)
	if err == nil && strings.HasSuffix(name, "/parts/0.bin") {
		fd, e := unix.Dup(int(f.Fd()))
		if e != nil {
			_ = f.Close()
			return nil, e
		}
		v.fds = append(v.fds, os.NewFile(uintptr(fd), name))
	}
	return f, err
}

func (v *measuredOriginal) bytes(t *testing.T) int64 {
	var n int64
	for _, fd := range v.fds {
		pos, err := fd.Seek(0, io.SeekCurrent)
		must(t, err)
		must(t, fd.Close())
		n += pos
	}
	return n
}

func procRead(t *testing.T) int64 {
	b, err := os.ReadFile("/proc/self/io")
	must(t, err)
	var n int64
	_, err = fmt.Sscanf(string(b), "rchar: %d", &n)
	must(t, err)
	return n
}

func TestC3StreamRetry(t *testing.T) {
	ctx := t.Context()
	f := newFixture(t)
	f.planned(t)
	g0 := f.frozen(t, "g0")
	must(t, f.svc.Publish(ctx, f.disk, g0))
	const size = 20 << 20
	p := f.originals(t, 1, size)
	d := f.disk
	d.Results = beforeStage{d.Results}
	if err := f.svc.Publish(ctx, d, p); !errors.Is(err, io.ErrClosedPipe) || f.pointer(t) != "g0" || f.state(t).Phase != "publishing" {
		t.Fatal(err, f.state(t))
	}
	attempts := f.count(t, "SELECT count(*) FROM run_attempts")
	must(t, f.sql.Close())
	must(t, f.db.Close())
	f.db = nil
	// Start both retries at the exact same committed intent, after reopening
	// control state. Only the frozen set is needed for recovery.
	for _, mode := range []string{"same", "changed", "existing"} {
		t.Run(mode, func(t *testing.T) {
			root := t.TempDir()
			must(t, os.CopyFS(root, os.DirFS(f.root)))
			// CopyFS does not preserve the control volume's owner-only mode.
			controls, err := filepath.Glob(filepath.Join(root, string(safefs.Database), "control.*"))
			must(t, err)
			for _, file := range controls {
				must(t, os.Chmod(file, 0600))
			}
			g := openFixture(t, root)
			g.start = f.start
			pending, err := g.db.Pending(ctx, p.Run)
			must(t, err)
			if pending.Digest != p.Digest {
				t.Fatal("intent changed")
			}
			base := "runs/" + p.Run
			name := "/results/parts/0.bin"
			mutate := func(role safefs.Role, path string) {
				file, e := os.OpenFile(filepath.Join(root, string(role), path), os.O_WRONLY, 0)
				must(t, e)
				_, e = file.WriteAt([]byte{1}, size-1)
				must(t, e)
				must(t, file.Sync())
				must(t, file.Close())
			}
			switch mode {
			case "changed":
				mutate(safefs.Work, base+"/frozen/"+p.Attempt+"/"+p.ID+name)
			case "existing":
				d := g.disk
				d.Results = failBeforeCurrent{d.Results}
				if e := g.svc.Publish(ctx, d, pending); !errors.Is(e, io.ErrClosedPipe) {
					t.Fatal(e)
				}
				mutate(safefs.Bundle, base+"/generations/"+p.ID+name)
			}
			src, dst := &measuredOriginal{Volume: g.disk.Work}, &measuredOriginal{Volume: g.disk.Results}
			d := g.disk
			d.Work, d.Results = src, dst
			verifications := 0
			d.Verify = func(v run.Volume, name string) error { verifications++; return verifyAt(v, name) }
			before, start := procRead(t), time.Now()
			err = g.svc.Publish(ctx, d, pending)
			elapsed, reads := time.Since(start), procRead(t)-before
			raw, target := src.bytes(t), dst.bytes(t)
			t.Logf("mode=%s source=%d direct_target=%d full_verifications=%d process_rchar=%d elapsed=%s", mode, raw, target, verifications, reads, elapsed)
			if mode != "existing" && (raw != size || target != 0 || verifications != 0 || reads >= size+(2<<20)) {
				t.Fatal("unexpected reread")
			}
			if mode == "existing" && (raw != 0 || verifications != 1 || reads < size) {
				t.Fatal("reused without checking bytes")
			}
			if mode == "same" {
				must(t, err)
				if g.pointer(t) != "g1" || g.state(t).Generation != "g1" {
					t.Fatal("publication incomplete")
				}
				must(t, verifyAt(g.disk.Results, base+"/generations/g1"))
			} else if err == nil || g.pointer(t) != "g0" || g.state(t).Generation != "g0" || g.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1'") != 0 {
				t.Fatal("corrupt generation became visible", err)
			}
			if mode == "changed" {
				if _, e := os.Stat(filepath.Join(root, string(safefs.Bundle), base, ".staging/g1", name)); !os.IsNotExist(e) {
					t.Fatal("bad bytes renamed")
				}
			}
			if g.count(t, "SELECT count(*) FROM run_attempts") != attempts {
				t.Fatal("engine reran")
			}
			must(t, verifyAt(g.disk.Results, base+"/generations/g0"))
		})
	}
}

type failBeforeCurrent struct{ run.Volume }

func (v failBeforeCurrent) Write(name string, src io.Reader, replace bool) error {
	if strings.HasSuffix(name, "/CURRENT") {
		return io.ErrClosedPipe
	}
	return v.Volume.Write(name, src, replace)
}

func TestC3ProofPin(t *testing.T) {
	f := newFixture(t)
	f.planned(t)
	p := f.originals(t, 1, 512)
	samples, err := f.ast.SampleDocument(object{"samples": []any{object{"sample": "A"}}})
	must(t, err)
	v := run.VerificationInput{Pack: f.ast, Hooks: f.worker.Hooks, Tier: f.ast.Tier(), Samples: samples}
	again, err := f.svc.VerifyAndFreeze(t.Context(), f.disk, f.local, p, v)
	must(t, err)
	if p != again {
		t.Fatal("re-verification changed the manifest")
	}
	// A different receipt/checker set cannot overwrite the first pin.
	name := "locks/" + p.Run + "/evidence-" + p.Attempt
	must(t, f.disk.Control.Write(name, strings.NewReader(strings.Repeat("0", 64)), true))
	_, err = f.svc.VerifyAndFreeze(t.Context(), f.disk, f.local, p, v)
	if !errors.Is(err, run.ErrConflict) || f.state(t).Phase != "verification_failed" || f.pointer(t) != "" {
		t.Fatal(err, f.state(t))
	}
}

func TestC3OriginalLimit(t *testing.T) {
	for _, size := range []int{16 << 20, 16<<20 + 1} {
		t.Run(fmt.Sprint(size), func(t *testing.T) {
			f := newFixture(t)
			f.planned(t)
			p := f.originals(t, 1, size)
			must(t, f.svc.Publish(t.Context(), f.disk, p))
			must(t, verifyAt(f.disk.Results, "runs/"+p.Run+"/generations/g1"))
			if f.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1' AND size_bytes=?", size) != 1 {
				t.Fatal("size projection")
			}
		})
	}
}

func TestC3WideFreeze(t *testing.T) {
	if os.Getenv("HW_TEST_LOW_FD") == "" {
		cmd := exec.CommandContext(t.Context(), os.Args[0], "-test.run=^TestC3WideFreeze$", "-test.v")
		cmd.Env = append(os.Environ(), "HW_TEST_LOW_FD=1")
		b, e := cmd.CombinedOutput()
		t.Log(string(b))
		must(t, e)
		return
	}
	var lim unix.Rlimit
	must(t, unix.Getrlimit(unix.RLIMIT_NOFILE, &lim))
	lim.Cur = min(lim.Cur, 48)
	lim.Max = lim.Cur
	must(t, unix.Setrlimit(unix.RLIMIT_NOFILE, &lim))
	start := time.Now()
	f := newFixture(t)
	f.planned(t)
	const n = 192
	p := f.originals(t, n, 8192)
	must(t, f.svc.Publish(t.Context(), f.disk, p))
	must(t, verifyAt(f.disk.Results, "runs/"+p.Run+"/generations/g1"))
	if f.count(t, "SELECT count(*) FROM run_artifacts WHERE generation='g1'") != n {
		t.Fatal("incomplete set")
	}
	must(t, unix.Getrlimit(unix.RLIMIT_NOFILE, &lim))
	if lim.Cur > 48 || lim.Max > 48 {
		t.Fatal("limit was raised")
	}
	t.Logf("RLIMIT_NOFILE=%d/%d %d x 8192 bytes elapsed=%s", lim.Cur, lim.Max, n, time.Since(start))
}
