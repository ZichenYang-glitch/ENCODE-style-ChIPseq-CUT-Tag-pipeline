package runner

import (
	"encoding/base64"
	"errors"
	"os"
	"path/filepath"
	"strconv"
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
	putTrace(t, d.Work, base+".snakemake/metadata/"+snakeKey("results/counts.tsv"),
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

func TestSnakemakeAttemptEvents(t *testing.T) {
	d, i, work := setup(t, "snakemake", "local")
	d.FileOutputs = true
	start := func(i LaunchIntent) (*snakeWatch, string) {
		t.Helper()
		traceOK(t, d.Materialize(i, map[string][]byte{"params.json": []byte("{}"), "samples.tsv": []byte("sample\nA\n")}))
		_, _, err := d.command(i)
		traceOK(t, err)
		w := d.watchSnake(i)
		if w == nil {
			t.Fatal("missing native watches")
		}
		t.Cleanup(w.close)
		return w, "runs/" + i.Run + "/" + d.launchDir(i) + "/"
	}
	other := i
	other.Run, other.Attempt = "other", "a2"
	a, src := start(i)
	b, dst := start(other)
	// Same window, bytes, timestamps and completion records. Both execute
	// the first output, but only the source executes the second.
	now := time.Now().Truncate(time.Second)
	meta := map[string]any{"record_format_version": 5, "rule": "count", "job_hash": 7,
		"incomplete": false, "starttime": now.Unix(), "endtime": now.Unix()}
	for _, name := range []string{"results/a.tsv", "results/b.tsv"} {
		key := snakeKey(name)
		for _, base := range []string{src, dst} {
			marker := base + ".snakemake/incomplete/" + key
			own := base == src || name == "results/a.tsv"
			if own {
				putTrace(t, d.Work, marker, "{}")
			}
			putTrace(t, d.Work, base+name, "17")
			traceOK(t, os.Chtimes(filepath.Join(work, base+name), now, now))
			putTrace(t, d.Work, base+".snakemake/metadata/"+key, meta)
			if own {
				traceOK(t, d.Work.Remove(marker, false))
			}
		}
	}
	end := time.Now()
	if len(d.snakeOutputs(i, now, end, a.events())) != 2 {
		t.Fatal("lost a genuine output")
	}
	events := b.events()
	if !events[snakeKey("results/a.tsv")].complete() || d.snakeOutputs(other, now, end, events) != nil {
		t.Fatal("partial execution must reject the entire inventory")
	}
}

func TestSnakemakeWatchLoss(t *testing.T) {
	d, i, work := setup(t, "snakemake", "local")
	d.FileOutputs = true
	const base = "runs/run/cache/launch/a1/.snakemake"
	key := snakeKey("results/counts.tsv")
	marker, record := base+"/incomplete/"+key, base+"/metadata/"+key
	traceOK(t, d.Work.EnsureDir(filepath.Dir(marker)))
	traceOK(t, d.Work.EnsureDir(filepath.Dir(record)))
	for _, mode := range []string{"late", "rewritten", "moved"} {
		t.Run(mode, func(t *testing.T) {
			w := d.watchSnake(i)
			if w == nil {
				t.Fatal("missing native watches")
			}
			defer w.close()
			putTrace(t, d.Work, marker, "{}")
			if mode != "late" {
				putTrace(t, d.Work, record, "{}")
			}
			traceOK(t, d.Work.Remove(marker, false))
			if mode == "moved" {
				root := filepath.Join(work, base)
				traceOK(t, os.Rename(root, root+".old"))
				traceOK(t, os.Rename(root+".old", root))
			} else {
				putTrace(t, d.Work, record, "{}")
			}
			if events := w.events(); events[key].complete() || mode == "moved" && events != nil {
				t.Fatal("trusted lost or out-of-order events", events)
			}
		})
	}
}

func TestSnakemakeReceipt(t *testing.T) {
	d, i, work := setup(t, "snakemake", "local")
	d.FileOutputs = true
	const base = "runs/run/cache/launch/a1/"
	const file = base + "results/counts.tsv"
	const key = "cmVzdWx0cy9jb3VudHMudHN2"
	const meta = base + ".snakemake/metadata/" + key
	now := time.Now().Truncate(time.Second).Add(-time.Second)
	started, drained := now.Add(-time.Minute), now.Add(time.Minute)
	events := map[string]snakeEvents{key: {1, 2, 3}}
	capture := func() map[string]snakeOutput { return d.snakeOutputs(i, started, drained, events) }
	seconds := strconv.FormatInt(now.Unix(), 10)
	complete := `{"record_format_version":5,"rule":"count","job_hash":7,"incomplete":false,"starttime":` + seconds + `,"endtime":` + seconds + `}`
	putTrace(t, d.Work, file, "fresh")
	traceOK(t, os.Chtimes(filepath.Join(work, file), now, now))
	putTrace(t, d.Work, "runs/run/cache/launch/old/.snakemake/metadata/"+key, complete)
	putTrace(t, d.Work, base+".snakemake/metadata/"+snakeKey("results/other.tsv"), complete)
	if capture() != nil {
		t.Fatal("another attempt or rule output supplied a missing record")
	}
	for _, invalid := range []string{
		strings.Replace(complete, ":5", ":0", 1),
		strings.Replace(complete, "false", "true", 1),
		strings.Replace(complete, "false", "null", 1),
		strings.Replace(complete, `"job_hash":7,`, "", 1),
		strings.Replace(complete, "count", "", 1),
		strings.Replace(complete, "false", `true,"incomplete":false`, 1),
		strings.Replace(complete, `,"starttime":`+seconds, "", 1),
		strings.Replace(complete, `"endtime":`+seconds, `"endtime":null`, 1),
		strings.Replace(complete, seconds, "1", 1),
		strings.Replace(complete, seconds, seconds+"0", 1),
		strings.Replace(complete, seconds, seconds+".5", 1),
		strings.Replace(complete, `"endtime":`+seconds, `"endtime":`+seconds+".5", 1),
	} {
		putTrace(t, d.Work, meta, invalid)
		if capture() != nil {
			t.Fatal("accepted", invalid)
		}
	}
	// Snakemake 9 can set starttime at completion, after the last write.
	v6 := strings.Replace(complete, ":5,", ":6,", 1)
	putTrace(t, d.Work, meta, strings.Replace(v6, seconds, seconds+".5", 1))
	if capture() == nil {
		t.Fatal("rejected format 6 completion time")
	}
	// Even if mtime matches and the metadata was written during this run,
	// the output itself must have completed inside the window.
	if d.snakeOutputs(i, now.Add(time.Millisecond), drained, events) != nil {
		t.Fatal("accepted pre-launch output with preserved mtime")
	}
	alias := filepath.Join(work, base, "old")
	traceOK(t, os.Link(filepath.Join(work, file), alias))
	putTrace(t, d.Work, meta, complete)
	if capture() != nil {
		t.Fatal("accepted hard link")
	}
	traceOK(t, os.Remove(alias))
	putTrace(t, d.Work, meta, complete)
	code := 0
	r := Reconciliation{Scope: i.CleanupScope, Drained: true, InventoryComplete: true, Snakemake: capture(), ObservedAt: drained,
		Observation: Observation{Status: "exited", Exit: &code}}
	h := handle(i)
	putTrace(t, d.DB, area(h)+"/permit", h)
	putTrace(t, d.DB, area(h)+"/exit", r)
	if _, err := d.OutputNames(i); err == nil {
		t.Fatal("accepted an old receipt without a launch window")
	}
	r.SnakemakeStartedAt = started
	fileProof := r.Snakemake["counts.tsv"]
	r.Snakemake["counts.tsv"] = snakeOutput{Stamp: fileProof.Stamp, MetadataSHA: fileProof.MetadataSHA}
	putTrace(t, d.DB, area(h)+"/exit", r)
	if _, err := d.OutputNames(i); err == nil {
		t.Fatal("accepted a window-only receipt without execution events")
	}
	r.Snakemake["counts.tsv"] = fileProof
	putTrace(t, d.DB, area(h)+"/exit", r)
	names, err := d.OutputNames(i)
	traceOK(t, err)
	if len(names) != 1 || names[0] != "counts.tsv" || r.Snakemake[names[0]].MetadataSHA != pack.Digest([]byte(complete)) {
		t.Fatal("unbound record", names)
	}
	putTrace(t, d.Work, base+".snakemake/incomplete/"+key, "{}")
	if capture() != nil {
		t.Fatal("ignored native incomplete marker")
	}
	// A late replacement of the same length cannot pass the frozen receipt.
	putTrace(t, d.Work, file, "stale")
	if err := d.snapshot(file, base+"copy", new(pack.EvidenceSource), r.Snakemake["counts.tsv"].Stamp); err == nil {
		t.Fatal("accepted post-drain replacement")
	}
	r.InventoryComplete = false
	putTrace(t, d.DB, area(h)+"/exit", r)
	if _, err := d.OutputNames(i); err == nil {
		t.Fatal("accepted incomplete inventory")
	}
}

func TestSnakemakeLongRecordKey(t *testing.T) {
	name := "results/" + strings.Repeat("owner/", 36) + "counts.tsv"
	raw := base64.URLEncoding.EncodeToString([]byte(name))
	if got := snakeKey(name); got != "@"+raw[:254]+"/"+raw[254:] {
		t.Fatal(got)
	}
}
