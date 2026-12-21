package runner

import (
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestSnakemakeRequiresFreshLaunch(t *testing.T) {
	d, i, _ := setup(t, "snakemake", "local")
	d.FileOutputs = true
	traceOK(t, d.Materialize(i, map[string][]byte{"params.json": []byte("{}"), "samples.tsv": []byte("sample\nA\n")}))
	// Even a matching file and completion record cannot seed a new launch.
	const base = "runs/run/cache/launch/a1/"
	putTrace(t, d.Work, base+"results/counts.tsv", "stale")
	putTrace(t, d.Work, base+".snakemake/metadata/old",
		`{"record_format_version":6,"rule":"count","job_hash":7,"incomplete":false}`)
	if _, _, err := d.command(i); !errors.Is(err, os.ErrExist) {
		t.Fatal("reused old launch directory", err)
	}
}

func TestSnakemakeProfileRecovery(t *testing.T) {
	for _, named := range []bool{true, false} {
		d, i, _ := setup(t, "snakemake", "local")
		d.FileOutputs = named
		traceOK(t, d.Materialize(i, map[string][]byte{"params.json": []byte("{}"), "samples.tsv": []byte("sample\nA\n")}))
		h := handle(i)
		code := 1
		putTrace(t, d.DB, area(h)+"/permit", h)
		putTrace(t, d.DB, area(h)+"/exit", Reconciliation{Scope: i.CleanupScope, Drained: true, InventoryComplete: true,
			Observation: Observation{Status: "exited", Exit: &code}})
		// doctor --recover-profile has the site but no installed Pack.
		profile := Local{DB: d.DB, Work: d.Work, Site: d.Site}
		r, err := profile.Reconcile(t.Context(), i, &h)
		traceOK(t, err)
		if !r.Drained || r.SnakemakeResume == named {
			t.Fatalf("named=%t, resume=%t", named, r.SnakemakeResume)
		}
	}
}

func TestSnakemakeAttemptFiles(t *testing.T) {
	d, i, work := setup(t, "snakemake", "local")
	d.FileOutputs = true
	const leaf = "counts.tsv"
	name := strings.Repeat("long-sample/", 21) + leaf
	base := "runs/run/" + d.launchDir(i) + "/results/"
	traceOK(t, d.Work.EnsureDir(base+filepath.Dir(name)))
	files, e := d.snakeFiles(i)
	if e != nil || len(files) != 0 {
		t.Fatal("empty launch", e)
	}
	putTrace(t, d.Work, base+name, "17")
	putTrace(t, d.Work, base+leaf, "18")
	files, e = d.snakeFiles(i)
	if e != nil || len(files) != 2 || files[name] == "" || files[leaf] == "" || files[name] == files[leaf] {
		t.Fatal("expected two independent outputs", e, files)
	}
	other := i
	other.Attempt = "a2"
	if _, err := d.snakeFiles(other); err == nil {
		t.Fatal("borrowed another attempt's tree")
	}
	// A new file at the same path, even with identical bytes and mtime,
	// cannot replace the file captured when this invocation drained.
	old := filepath.Join(work, base, name)
	info, err := os.Stat(old)
	traceOK(t, err)
	putTrace(t, d.Work, base+name, "17")
	traceOK(t, os.Chtimes(old, info.ModTime(), info.ModTime()))
	if err := d.snapshot(base+name, base+"changed", new(pack.EvidenceSource), files[name]); err == nil {
		t.Fatal("accepted different inode")
	}
	traceOK(t, d.snapshot(base+leaf, base+"copy", new(pack.EvidenceSource), files[leaf]))
	if err := os.Link(old, filepath.Join(work, "alias")); err != nil {
		t.Fatal(err)
	}
	if _, e = d.snakeFiles(i); e == nil {
		t.Fatal("accepted link to stale data")
	}
	traceOK(t, os.Remove(filepath.Join(work, "alias")))
	traceOK(t, os.Symlink(old, filepath.Join(work, base, "link")))
	if _, e = d.snakeFiles(i); e == nil {
		t.Fatal("followed output symlink")
	}
}

// The engine owns the bytes up to drain. Changes afterwards must be caught
// even if they preserve file size and restore the original modification time.
func TestSnakemakePostDrainOverwrite(t *testing.T) {
	for _, name := range []string{"overwrite", "retime", "swap"} {
		t.Run(name, func(t *testing.T) {
			d, i, work := setup(t, "snakemake", "local")
			d.FileOutputs = true
			base := "runs/run/" + d.launchDir(i) + "/results/"
			putTrace(t, d.Work, base+"out", "17")
			stamps, err := d.snakeFiles(i)
			traceOK(t, err)
			file := filepath.Join(work, base, "out")
			st, err := os.Stat(file)
			traceOK(t, err)
			if name == "swap" {
				putTrace(t, d.Work, base+"out", "99")
			} else {
				// Ensure different ctime even on coarse CI filesystems.
				time.Sleep(20 * time.Millisecond)
				traceOK(t, os.WriteFile(file, []byte("99"), 0600))
			}
			if name != "overwrite" {
				traceOK(t, os.Chtimes(file, st.ModTime(), st.ModTime()))
			}
			if err := d.snapshot(base+"out", base+"copy", new(pack.EvidenceSource), stamps["out"]); err == nil {
				t.Fatal("accepted post-drain change")
			}
		})
	}
}

func TestSnakemakeReceipt(t *testing.T) {
	d, i, _ := setup(t, "snakemake", "local")
	d.FileOutputs = true
	h := handle(i)
	putTrace(t, d.DB, area(h)+"/permit", h)
	code := 0
	r := Reconciliation{Scope: i.CleanupScope, Drained: true, InventoryComplete: true, ObservedAt: time.Now(), Observation: Observation{Status: "exited", Exit: &code}}
	check := func(want bool) {
		t.Helper()
		putTrace(t, d.DB, area(h)+"/exit", r)
		names, err := d.OutputNames(i)
		if want != (err == nil) || want && (len(names) != 1 || names[0] != "counts.tsv") {
			t.Fatal("unexpected receipt", names, err)
		}
	}
	check(false)
	r.FileStamps = map[string]string{"counts.tsv": "stamp"}
	check(true)
	r.InventoryComplete = false
	check(false)
	r.InventoryComplete = true
	r.Drained = false
	check(false)
	r.Drained = true
	code = 1
	check(false)
	code = 0
	r.SnakemakeStartedAt = r.ObservedAt.Add(-time.Second)
	done := snakeOutput{"stamp", pack.Digest([]byte("metadata")), snakeEvents{1, 2, 3, 4}}
	r.Snakemake = map[string]snakeOutput{"counts.tsv": done}
	check(false) // no mixing versions
	r.FileStamps = nil
	check(true)
	done.Events.Written = 0
	r.Snakemake["counts.tsv"] = done
	check(false)
	done.Events.Written = 3
	r.Snakemake["counts.tsv"] = done
	check(false)
	done.Events.Written = 2
	r.Snakemake["counts.tsv"] = done
	r.SnakemakeStartedAt = time.Time{}
	check(false)
}
