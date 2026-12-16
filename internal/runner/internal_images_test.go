package runner

import (
	"encoding/hex"
	"encoding/json"
	"fmt"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// Use identical short hashes so that only the full work keys distinguish rows.
func observedRow(t *testing.T, work string, row TaskEvidence) ([]byte, []byte) {
	t.Helper()
	flag := "00"
	if row.Status == "CACHED" {
		flag = "01"
	}
	key, err := hex.DecodeString(row.Hash + flag)
	traceOK(t, err)
	dir := row.Hash[:2] + "/" + row.Hash[2:]
	line := []string{row.ID, dir[:9], "100", row.Process, row.Tag, "", row.Status, "0", "100", "110", "121", "21", "8", "12.5", "1000", "1000", "0", "0", "0", "0", row.imageRef, strconv.Itoa(row.Attempt), work + "/cache/work/" + dir}
	return []byte(strings.Join(line, "\t") + "\n"), key
}

func TestInternalTaskResumeAndHistory(t *testing.T) {
	d, i, root := setup(t, "nextflow", "apptainer")
	inputs := traceInputs(t, d)
	plan, err := d.taskPlan(i.Run, "")
	traceOK(t, err)
	plan.Processes = pack.ProcessInventory{"COUNT": "output"}
	plan.InternalImages = []string{"COUNT"}
	putTrace(t, d.DB, "locks/run/trace-plan.json", plan)
	d.OutputProcesses = map[string]bool{"COUNT": true}
	i = sealTraceSetup(t, d, i, inputs)

	step := func(id int, tag, status string) TaskEvidence {
		return TaskEvidence{Process: "SUB:NEW", Tag: tag, Hash: fmt.Sprintf("%032x", id), Attempt: 1, Status: status, imageRef: d.Site.TaskImages["COUNT"].Image}
	}
	record := func(code int, status string, extra ...TaskEvidence) Reconciliation {
		t.Helper()
		r := traceFixture(t, d, i, root, code, status, nil)
		trace, index, err := d.traceBytes(i, session)
		traceOK(t, err)
		for n, row := range extra {
			row.ID = strconv.Itoa(n + 2)
			line, key := observedRow(t, filepath.Join(root, "runs/run"), row)
			trace, index = append(trace, line...), append(index, key...)
			if row.Status != "CACHED" {
				putTrace(t, d.Work, row.dir(i.Run)+"/.exitcode", "0")
			}
		}
		r.TraceSHA, r.IndexSHA = pack.Digest(trace), pack.Digest(index)
		putTrace(t, d.Work, "runs/run/attempts/"+i.Attempt+"/trace.tsv", trace)
		putTrace(t, d.Work, "runs/run/cache/nfmeta/cache/"+session+"/index."+runName(i), index)
		putTrace(t, d.DB, area(handle(i))+"/exit", r)
		return r
	}
	retry := func(id string) {
		t.Helper()
		traceOK(t, d.CheckResume(i, session))
		i.Parent, i.Attempt, i.Session = i.Attempt, id, session
		i.Number++
		i.Epoch++
		traceOK(t, d.Materialize(i, inputs))
	}
	a, b, c := step(1, "/private/same", "COMPLETED"), step(2, "/private/same", "COMPLETED"), step(3, "", "COMPLETED")
	checkTraceSession(t, d, i, record(42, "COMPLETED", a, b, c))
	retry("a2")
	hit := step(2, "", "CACHED")
	if _, err := d.checkpoint(i, record(42, "COMPLETED", hit)); err == nil {
		t.Fatal("allowed a successful delivery producer to be recomputed")
	}
	for _, mode := range []string{"unknown", "process", "attempt", "duplicate", "unapproved"} {
		bad := hit
		switch mode {
		case "unknown":
			bad.Hash = fmt.Sprintf("%032x", 5)
		case "process":
			bad.Process = "RENAMED"
		case "attempt":
			bad.Attempt++
		case "unapproved":
			bad.imageRef += ".other"
		}
		rows := []TaskEvidence{bad}
		if mode == "duplicate" {
			rows = append(rows, hit)
		}
		if _, err := d.checkpoint(i, record(42, "CACHED", rows...)); err == nil {
			t.Fatal("accepted inconsistent internal cache hit", mode)
		}
	}
	// Reuse b, recompute a, omit c, and introduce a task on the second attempt.
	checkTraceSession(t, d, i, record(42, "CACHED", hit, a, step(4, "-", "COMPLETED")))
	retry("a3")
	hit.Tag = "different"
	if _, err := d.checkpoint(i, record(0, "CACHED", step(3, "", "CACHED"))); err == nil {
		t.Fatal("accepted a hit from a grandparent missing in the direct parent")
	}
	checkTraceSession(t, d, i, record(0, "CACHED", step(1, "", "CACHED"), hit))
	v, err := d.Trace(i)
	traceOK(t, err)
	if len(v.Sources()) != 1 || len(v.Reused) != 3 || v.Tasks[1].Origin != "a2" || v.Tasks[2].Origin != "a1" {
		t.Fatal("incorrect delivery or cache origin", v)
	}
	traceOK(t, d.Work.Rename("runs/run/cache", "runs/run/retired"))
	reopened := &Local{Site: d.Site, DB: d.DB, Work: d.Work}
	rows, err := reopened.Tasks(i)
	traceOK(t, err)
	if len(rows) != 3 || rows[0].Sample != "S" || rows[1].Origin != "a2" || rows[2].Origin != "a1" {
		t.Fatal(rows)
	}
	for _, row := range rows[1:] {
		if row.Tag != "-" || row.Sample != "" || len(row.Files) != 0 {
			t.Fatal("internal attribution leaked", row)
		}
	}
	for _, change := range []string{"file", "sample", "missing"} {
		bad := v
		bad.Tasks = append([]TaskEvidence(nil), v.Tasks...)
		switch change {
		case "file":
			bad.Tasks[1].Files = rows[0].Files
		case "sample":
			bad.Tasks[1].Sample = "S"
		case "missing":
			bad.Tasks = bad.Tasks[:2]
		}
		bad.Seal = bad.digest()
		putTrace(t, d.DB, area(handle(i))+"/tasks.json", bad)
		if got, err := reopened.Tasks(i); err == nil || len(got) != 0 {
			t.Fatal("returned a conflicting retained task", change)
		}
	}
	putTrace(t, d.DB, area(handle(i))+"/tasks.json", v)
	putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", "truncated")
	if _, err := reopened.Tasks(i); err == nil {
		t.Fatal("lost ancestor trace treated as complete")
	}
}

func TestInternalDockerAndPublication(t *testing.T) {
	d, i, root := traceSetup(t)
	sha := strings.Repeat("1", 64)
	ref := TaskImage{"local/one@sha256:" + sha, sha}
	other := TaskImage{"local/two@sha256:" + sha, sha}
	d.Site.Runtime = "docker"
	d.Site.TaskImages = map[string]TaskImage{"COUNT": ref, "AUX": other}
	plan := TracePlan{InternalImages: []string{"COUNT", "AUX"}, Processes: pack.ProcessInventory{"COUNT": "output", "AUX": "internal"}}
	d.OutputProcesses = map[string]bool{"COUNT": true}
	config := string(d.Site.nextflowConfig(d.OutputProcesses))
	if strings.Contains(config, "withName: '.*'") || strings.Count(config, "publishDir") != 1 ||
		!strings.Contains(config, "withName: 'COUNT' { container = '"+ref.Image+"'\n    publishDir") ||
		!strings.Contains(config, "withName: 'AUX' { container = '"+other.Image+"' }") {
		t.Fatal(config)
	}
	f := containerFact{Workdir: filepath.Join(root, "runs/run/cache/work/aa", strings.Repeat("3", 30)), Image: ref.Image, ImageID: sha, ExpectedID: sha}
	for _, test := range []struct {
		process, image, actual string
		ok                     bool
	}{
		{"NEW", ref.Image, ref.Image, true},
		{"NEW", ref.Image, other.Image, false},
		{"NEW", "local/alias@sha256:" + sha, "local/alias@sha256:" + sha, false},
		{"AUX", ref.Image, ref.Image, false},
		{"AUX", other.Image, other.Image, true},
		{"COUNT", other.Image, other.Image, false},
		{"file:NEW", ref.Image, ref.Image, false},
		{"../NEW", ref.Image, ref.Image, false},
	} {
		r := traceFixture(t, d, i, root, 0, "COMPLETED", func(row []string) { row[3], row[20] = test.process, test.image })
		f.Image = test.actual
		r.Containers = []containerFact{f}
		if _, err := d.taskRows(i, r, plan); (err == nil) != test.ok {
			t.Fatal(test, err)
		}
	}
	// Both references are admitted and have the same digest. A cache hit
	// must still refer to the exact image observed in the direct parent.
	row := TaskEvidence{Process: "NEW", Image: sha, imageRef: ref.Image, Hash: strings.Repeat("a", 32), Status: "COMPLETED", Attempt: 1}
	parent := TraceReport{Intent: i, Tasks: []TaskEvidence{row}}
	_, err := plan.assign(parent.Tasks, false)
	traceOK(t, err)
	traceOK(t, parent.bindProducers(TraceReport{}))
	row.Status, row.imageRef = "CACHED", other.Image
	next := TraceReport{Tasks: []TaskEvidence{row}}
	_, err = plan.assign(next.Tasks, false)
	traceOK(t, err)
	if next.bindProducers(parent) == nil {
		t.Fatal("cache hit changed image reference")
	}
	next.Tasks[0].imageRef = ref.Image
	traceOK(t, next.bindProducers(parent))
}

func TestInternalRecordingAndOutputBoundary(t *testing.T) {
	d, _, _ := setup(t, "nextflow", "docker")
	sha := strings.Repeat("7", 64)
	count, join := "local/count@sha256:"+sha, "local/join@sha256:"+sha
	plan := TracePlan{
		Source:         pack.GitSource{Commit: strings.Repeat("a", 40), EntrySHA256: sha, Path: "main.nf"},
		Processes:      pack.ProcessInventory{"COUNT": "output", "JOIN": "output", "UNUSED": "output"},
		InternalImages: []string{"COUNT"},
		Rules: []TraceRule{
			{Process: "COUNT", Tag: "A", Kind: "sample", Owner: "A", Role: "item", Pattern: "A.txt", Cardinality: "one"},
			{Process: "COUNT", Tag: "B", Kind: "sample", Owner: "B", Role: "item", Pattern: "B.txt", Cardinality: "one"},
			{Process: "JOIN", Tag: "-", Kind: "run", Role: "total", Pattern: "total.txt", Cardinality: "one"},
		},
	}
	source, err := json.Marshal(map[string]string{"commit": plan.Source.Commit, "entry_sha256": sha})
	traceOK(t, err)
	c := capture{Version: 2, Source: source, Session: sha, Attempt: "a1", Inputs: sha, Images: map[string]string{"COUNT": count, "JOIN": join, "UNUSED": join}, Tasks: map[string]capturedTask{}}
	const base = "recording/a1/"
	trace := []byte(strings.ReplaceAll(traceFields, ",", "\t") + "\n")
	var index []byte
	add := func(process, tag, ref, file, value string) string {
		id := len(c.Tasks) + 1
		hash := fmt.Sprintf("%032x", id)
		row := TaskEvidence{ID: strconv.Itoa(id), Process: process, Tag: tag, Hash: hash, Attempt: 1, Status: "COMPLETED", imageRef: ref}
		line, key := observedRow(t, c.Attempt+"/"+c.Session, row)
		trace, index = append(trace, line...), append(index, key...)
		obs := capturedTask{ID: row.ID, Process: process, Tag: tag, Image: ref, Exit: new(int), Files: map[string]capturedFile{}}
		if file != "" {
			putTrace(t, d.Work, base+"files/"+hash+"/"+file, value)
			n := int64(len(value))
			obs.Files[file] = capturedFile{Size: &n, SHA: pack.Digest([]byte(value))}
		}
		c.Tasks[hash] = obs
		return hash
	}
	internal := add("DYNAMIC", "/path/private", count, "", "")
	add("DYNAMIC", "/path/private", count, "", "")
	add("DYNAMIC", "", count, "", "")
	a := add("COUNT", "A", count, "A.txt", "8")
	add("COUNT", "B", count, "B.txt", "9")
	add("JOIN", "-", join, "total.txt", "17")
	putTrace(t, d.Work, base+"trace.tsv", trace)
	putTrace(t, d.Work, base+"index.bin", index)
	c.Trace, c.Index = pack.Digest(trace), pack.Digest(index)
	replay := func(p TracePlan, ok bool) {
		t.Helper()
		raw, err := json.Marshal(c)
		traceOK(t, err)
		putTrace(t, d.Work, base+"receipt.json", raw)
		f := FixtureRecording{Attempt: c.Attempt, Receipt: pack.Digest(raw)}
		files, err := f.Replay(d.Work, sha, p.Processes.Names(), p)
		if (err == nil) != ok || ok && (len(files) != 3 || string(files["results/A.txt"]) != "8" || string(files["results/B.txt"]) != "9" || string(files["results/total.txt"]) != "17") {
			t.Fatal("unexpected replay", files, err)
		}
	}
	replay(plan, true)
	for _, list := range [][]string{nil, {"JOIN"}} {
		other := plan
		other.InternalImages = list
		replay(other, false)
	}
	saved := c.Tasks[internal]
	for _, change := range []string{"image", "tag", "file"} {
		bad := saved
		switch change {
		case "image":
			bad.Image = join
		case "tag":
			bad.Tag = "-"
		case "file":
			bad.Files = c.Tasks[a].Files
		}
		c.Tasks[internal] = bad
		replay(plan, false)
	}
	x := TaskEvidence{Process: "COUNT", Tag: "A"}
	y := TaskEvidence{Process: "COUNT", Tag: "B"}
	z := TaskEvidence{Process: "JOIN", Tag: "-"}
	for _, rows := range [][]TaskEvidence{
		{x, z}, {x, y, z, x}, {x, y, z, {Process: "COUNT", Tag: "C"}}, {x, y, z, {Process: "UNUSED", Tag: "-"}},
	} {
		if _, err := plan.assign(rows, true); err == nil {
			t.Fatal("internal scope changed delivery rules", rows)
		}
	}
}
