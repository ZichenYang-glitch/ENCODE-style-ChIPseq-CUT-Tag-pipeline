package runner

import (
	"bytes"
	"context"
	"encoding/hex"
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const session = "10b1aeb9-1a4a-4dec-b9e6-ce1a87d40006"

func traceOK(t *testing.T, e error) {
	t.Helper()
	if e != nil {
		t.Fatal(e)
	}
}

func checkTraceSession(t *testing.T, d *Local, i LaunchIntent, r Reconciliation) {
	t.Helper()
	got, err := d.checkpoint(i, r)
	traceOK(t, err)
	if got != session {
		t.Fatal("lost verified session")
	}
}

func putTrace(t *testing.T, root *safefs.Root, name string, bytesOrValue any) {
	t.Helper()
	var data []byte
	switch v := bytesOrValue.(type) {
	case string:
		data = []byte(v)
	case []byte:
		data = v
	default:
		var e error
		data, e = json.Marshal(v)
		traceOK(t, e)
	}
	traceOK(t, root.EnsureDir(filepath.Dir(name)))
	traceOK(t, root.Write(name, bytes.NewReader(data), true))
}

func traceInputs(t *testing.T, d *Local) map[string][]byte {
	t.Helper()
	dir := t.TempDir()
	d.Site.Entry = filepath.Join(dir, "main.nf")
	traceOK(t, os.WriteFile(d.Site.Entry, []byte("engine"), 0600))
	d.Site.Program = d.Site.Entry
	ref := TaskImage{Image: filepath.Join(dir, "approved.sif"), SHA256: pack.Digest([]byte("fixture"))}
	if d.Site.Runtime == "docker" {
		ref.Image = "local/count@sha256:" + ref.SHA256
	} else {
		d.Site.Runtime = "apptainer"
		traceOK(t, os.WriteFile(ref.Image, []byte("fixture"), 0600))
	}
	d.Site.TaskImages = map[string]TaskImage{"COUNT": ref}
	site, e := json.Marshal(d.Site)
	traceOK(t, e)
	p := TracePlan{Launcher: pack.Digest([]byte("engine")), Entry: pack.Digest([]byte("engine")), Site: pack.Digest(site), Rules: []TraceRule{{Process: "COUNT", Tag: "s000001", Role: "item", Pattern: "s000001.txt", Kind: "sample", Owner: "S", Cardinality: "one"}}}
	putTrace(t, d.DB, "locks/run/trace-plan.json", p)
	return map[string][]byte{"params.json": []byte("{}"), "samples.tsv": []byte("sample\ns000001\n")}
}

func traceFixture(t *testing.T, d *Local, i LaunchIntent, root string, code int, status string, edit func([]string)) Reconciliation {
	t.Helper()
	hash := "aa" + strings.Repeat("3", 30)
	base := "runs/run/cache/work/aa/" + hash[2:]
	if i.Parent == "" {
		putTrace(t, d.Work, base+"/s000001.txt", "task result")
		putTrace(t, d.Work, base+"/.exitcode", "0")
		putTrace(t, d.Work, "runs/run/cache/out/s000001.txt", "stale")
	}
	markers := filepath.Join(root, "runs/run/attempts", i.Attempt, "outputs/COUNT/73303030303031")
	traceOK(t, os.MkdirAll(markers, 0700))
	link := filepath.Join(markers, "s000001.txt")
	if _, err := os.Lstat(link); os.IsNotExist(err) {
		traceOK(t, os.Symlink(filepath.Join(root, base, "s000001.txt"), link))
	}
	meta := "runs/run/cache/nfmeta/"
	history := ""
	for n := int64(1); n <= i.Number; n++ {
		prior := i
		prior.Number = n
		history += "date\t1s\t" + runName(prior) + "\tERR\t-\t" + session + "\tcmd\n"
	}
	putTrace(t, d.Work, meta+"history", history)
	if i.Parent == "" {
		db := meta + "cache/" + session + "/db/"
		putTrace(t, d.Work, db+"CURRENT", "MANIFEST-000002\n")
		putTrace(t, d.Work, db+"MANIFEST-000002", "manifest")
		putTrace(t, d.Work, db+"000003.log", "records")
		putTrace(t, d.Work, db+"LOCK", "")
	}
	index, _ := hex.DecodeString(hash + "00")
	if status == "CACHED" {
		index[16] = 1
	}
	putTrace(t, d.Work, meta+"cache/"+session+"/index."+runName(i), index)
	row := []string{"1", "aa/333333", "100", "COUNT", "s000001", "COUNT (s000001)", status, "0", "100", "110", "121", "21", "8", "12.5", "1000", "1000", "0", "0", "0", "0", d.Site.TaskImages["COUNT"].Image, "1", filepath.Join(root, base)}
	if edit != nil {
		edit(row)
	}
	b := strings.ReplaceAll(traceFields, ",", "\t") + "\n" + strings.Join(row, "\t") + "\n"
	putTrace(t, d.Work, "runs/run/attempts/"+i.Attempt+"/trace.tsv", b)
	h := handle(i)
	r := Reconciliation{Observation: Observation{Exit: &code, Status: "exited", Session: session}, Scope: i.CleanupScope, Drained: true, InventoryComplete: true, TraceSHA: pack.Digest([]byte(b)), IndexSHA: pack.Digest(index)}
	putTrace(t, d.DB, area(h)+"/permit", h)
	putTrace(t, d.DB, area(h)+"/exit", r)
	return r
}

func traceSetup(t *testing.T) (*Local, LaunchIntent, string) {
	t.Helper()
	d, i, root := setup(t, "nextflow", "apptainer")
	inputs := traceInputs(t, d)
	return d, sealTraceSetup(t, d, i, inputs), root
}

func sealTraceSetup(t *testing.T, d *Local, i LaunchIntent, inputs map[string][]byte) LaunchIntent {
	t.Helper()
	trace, err := pack.Read(d.DB, "locks/run/trace-plan.json", 16<<20)
	traceOK(t, err)
	// Build the original digest-only envelope independently. The reference
	// bytes differ from their HTML-escaped representation in plan.json.
	p := Plan{PackLock: pack.Digest([]byte("lock")), Digest: pack.Digest([]byte("snapshot")), TraceSHA: pack.Digest(trace), Inputs: inputs,
		References: json.RawMessage(`[{"name":"a&b","size":9007199254740993}]`)}
	raw, err := json.Marshal(p)
	traceOK(t, err)
	putTrace(t, d.DB, "locks/run/plan.json", raw)
	putTrace(t, d.DB, "locks/run/plan.sha256", pack.Digest(raw))
	i.Envelope, err = (Envelope{Version: 1, Pack: p.PackLock, Upstream: pack.Digest([]byte("engine")), Inputs: p.Digest,
		Engine: i.Engine + "/" + i.Version, Site: i.Profile, References: pack.Digest(p.References), Configuration: pack.Digest(raw)}).Digest()
	traceOK(t, err)
	traceOK(t, d.Materialize(i, inputs))
	traceOK(t, d.stagePlan(i))
	return i
}

func TestTraceIdentifiesThisAttemptsTaskBytes(t *testing.T) {
	d, i, root := traceSetup(t)
	r := traceFixture(t, d, i, root, 0, "COMPLETED", nil)
	checkTraceSession(t, d, i, r)
	v, e := d.Trace(i)
	traceOK(t, e)
	out := v.Sources()["s000001.txt"]
	if len(v.Tasks) != 1 || out.Tag != "s000001" || out.Evidence.SHA != pack.Digest([]byte("task result")) || v.Tasks[0].Sample != "S" || v.Tasks[0].Origin != i.Attempt {
		t.Fatal(v)
	}
	traceFixture(t, d, i, root, 0, "COMPLETED", func(row []string) { row[4] = "X" })
	if _, e = d.Trace(i); e == nil {
		t.Fatal("wrong sample accepted")
	}
	i.Mode = "scheduler-native"
	if _, e = d.Launch(t.Context(), i); e == nil {
		t.Fatal("remote launch accepted")
	}
}

func TestTraceRunOutputPaths(t *testing.T) {
	d, i, root := setup(t, "nextflow", "apptainer")
	plan := TracePlan{Processes: pack.ProcessInventory{"A:STEP": "output", "B:STEP": "output"}}
	var rows []TaskEvidence
	for n, id := range []string{"A", "B"} {
		rule := TraceRule{Process: id + ":STEP", Tag: "shared", Kind: "run", Role: id, Pattern: id + "/counts.tsv", TaskPath: "counts.tsv", Cardinality: "one"}
		plan.Rules = append(plan.Rules, rule)
		row := TaskEvidence{ID: []string{"1", "2"}[n], Process: rule.Process, Tag: rule.Tag, Status: "COMPLETED", Hash: pack.Digest([]byte(id))[:32], Files: map[string]Member{}}
		row.workdir = filepath.Join(root, row.dir(i.Run))
		putTrace(t, d.Work, row.dir(i.Run)+"/counts.tsv", id)
		dir := filepath.Join(root, "runs/run/attempts/a1/outputs", row.Process, hex.EncodeToString([]byte(row.Tag)))
		traceOK(t, os.MkdirAll(dir, 0700))
		traceOK(t, os.Symlink(row.workdir+"/counts.tsv", dir+"/counts.tsv"))
		rows = append(rows, row)
	}
	a, b := rows[0], rows[1]
	v := TraceReport{Intent: i, Tasks: []TaskEvidence{b, a}}
	traceOK(t, d.bindOutputs(&v, plan, nil))
	traceOK(t, v.bindProducers(TraceReport{}))
	outputs := v.Sources()
	if len(outputs) != 2 {
		t.Fatal(outputs)
	}
	for n, r := range plan.Rules {
		row, out := rows[n], outputs[r.Pattern]
		if out.TaskID != row.ID || out.Process != r.Process || out.Tag != r.Tag || out.Member != row.dir(i.Run)+"/counts.tsv" ||
			out.Evidence.Path != r.Pattern || out.Evidence.SHA != pack.Digest([]byte(r.Role)) || !row.matchesFiles([]TraceRule{r}, map[string]bool{}) ||
			taskDestination([]TraceRule{r}, r.TaskPath) != r.Pattern || taskDestination([]TraceRule{r}, r.Pattern) != "" {
			t.Fatal(r, out)
		}
	}
	a.Status, b.Status = "CACHED", "CACHED"
	child := TraceReport{Intent: LaunchIntent{CleanupScope: CleanupScope{Attempt: "a2"}}, Tasks: []TaskEvidence{a, b}}
	traceOK(t, child.bindProducers(v))
	if len(child.Reused) != 2 || child.Tasks[0].Origin != i.Attempt {
		t.Fatal(child.Reused)
	}
	child.Tasks[0].Hash, child.Tasks[1].Hash = b.Hash, a.Hash
	if child.bindProducers(v) == nil {
		t.Fatal("swapped cache sources")
	}
	a.Tag = "-"
	if _, err := plan.assign([]TaskEvidence{a, b}, true); err == nil {
		t.Fatal("accepted forged tag")
	}
	a.Tag = b.Tag
	m := a.Files["A/counts.tsv"]
	m.TaskPath = "other.tsv"
	a.Files["A/counts.tsv"] = m
	if a.matchesFiles(plan.Rules[:1], map[string]bool{}) || d.bindOutputs(&v, plan, v.Tasks) == nil {
		t.Fatal("accepted substituted source in saved evidence")
	}
	link := filepath.Join(root, "runs/run/attempts/a1/outputs", a.Process, hex.EncodeToString([]byte(a.Tag)), "counts.tsv")
	traceOK(t, os.Remove(link))
	if d.bindOutputs(&v, plan, nil) == nil {
		t.Fatal("accepted missing witness")
	}
	for _, target := range []string{b.workdir + "/counts.tsv", a.workdir} {
		traceOK(t, os.Symlink(target, link))
		if d.bindOutputs(&v, plan, nil) == nil {
			t.Fatal("accepted wrong link", target)
		}
		traceOK(t, os.Remove(link))
	}
	traceOK(t, os.Symlink(a.workdir+"/counts.tsv", link))
	traceOK(t, os.Remove(a.workdir+"/counts.tsv"))
	if d.bindOutputs(&v, plan, nil) == nil {
		t.Fatal("accepted missing file")
	}
}

func TestTraceDisplayNameIsNotTaskIdentity(t *testing.T) {
	for label, name := range map[string]string{"original": "COUNT (s000001)", "renamed": "another label", "empty": ""} {
		t.Run(label, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 0, "COMPLETED", func(row []string) { row[5] = name })
			checkTraceSession(t, d, i, r)
			v, err := d.Trace(i)
			traceOK(t, err)
			rows, err := d.Tasks(i)
			traceOK(t, err)
			out := v.Sources()["s000001.txt"]
			if v.SHA != r.TraceSHA || len(rows) != 1 || rows[0].Sample != "S" || rows[0].Origin != i.Attempt ||
				out.TaskID != "1" || out.Process != "COUNT" || out.Tag != "s000001" || out.Member != rows[0].dir(i.Run)+"/s000001.txt" ||
				out.Evidence.SHA != pack.Digest([]byte("task result")) {
				t.Fatal("display name changed task ownership or output", rows, out)
			}
			raw, err := d.attemptTrace(i)
			traceOK(t, err)
			changed := strings.Replace(string(raw), "\ts000001\t"+name+"\t", "\ts000001\tedited\t", 1)
			putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", changed)
			if _, err := d.Tasks(i); err == nil {
				t.Fatal("post-drain display edit escaped the raw digest")
			}
		})
	}
}

func TestTraceRejectsInvalidTaskEvidence(t *testing.T) {
	for name, field := range map[string]int{"empty-id": 0, "short-hash": 1, "missing-native": 2, "wrong-process": 3, "wrong-owner": 4, "bad-status": 6, "nonzero": 7, "bad-start": 9, "bad-duration": 11, "bad-cpu": 13, "bad-memory": 14, "missing-resource": 19, "image-drift": 20, "bad-attempt": 21, "wrong-dir": 22} {
		t.Run(name, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 0, "COMPLETED", func(row []string) {
				row[field] = ""
				switch field {
				case 1:
					row[field] = "aa/33333"
				case 3:
					row[field] = "OTHER"
				case 4:
					row[field] = "s000002"
				case 7:
					row[field] = "42"
				case 9, 11:
					row[field] = "122"
				case 13:
					row[field] = "NaN"
				case 14:
					row[field] = "-1"
				case 20:
					row[field] = "/other.sif"
				case 22:
					row[field] = filepath.Join(root, "aa", strings.Repeat("3", 30))
				}
			})
			if _, err := d.checkpoint(i, r); err == nil {
				t.Fatal("invalid evidence accepted")
			}
		})
	}
	for _, mode := range []string{"cold-hit", "no-workdir", "missing-column", "missing-name", "duplicate-column", "duplicate", "missing-line", "index-suffix", "cache-flag", "no-output", "raw-drift", "history", "plan", "foreign-task", "link", "truncated", "no-exit", "sif-drift", "entry-drift"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			status := "COMPLETED"
			if mode == "cold-hit" {
				status = "CACHED"
			}
			r := traceFixture(t, d, i, root, 0, status, nil)
			raw, index, err := d.traceBytes(i, r.Session)
			traceOK(t, err)
			s := string(raw)
			src := filepath.Join(root, "runs/run/cache/work/aa", strings.Repeat("3", 30), "s000001.txt")
			switch mode {
			case "no-workdir":
				s = strings.Replace(s, "workdir", "w", 1)
			case "missing-column":
				s = strings.Replace(s, "peak_rss", "rss", 1)
			case "duplicate-column":
				s = strings.Replace(s, "peak_rss", "tag", 1)
			case "missing-name":
				s = strings.NewReplacer("\tname\t", "\t", "\tCOUNT (s000001)\t", "\t").Replace(s)
			case "duplicate":
				s += s[strings.Index(s, "\n")+1:]
			case "missing-line":
				s = s[:strings.Index(s, "\n")+1]
			case "index-suffix":
				index[15]++
			case "cache-flag":
				index[16] = 1
			case "no-output":
				traceOK(t, os.Remove(src))
			case "link":
				traceOK(t, os.Remove(src))
				traceOK(t, os.Symlink(filepath.Join(root, "runs/run/cache/out/s000001.txt"), src))
			case "history":
				putTrace(t, d.Work, "runs/run/cache/nfmeta/history", "")
			case "plan":
				putTrace(t, d.Work, "runs/run/cache/launch/plan/params.json", "{}")
			case "foreign-task":
				s = strings.Replace(s, "\ts000001\t", "\ts000002\t", 1)
			case "truncated":
				s = strings.TrimSuffix(s, "\n")
			case "sif-drift":
				traceOK(t, os.WriteFile(d.Site.TaskImages["COUNT"].Image, []byte("substitute"), 0600))
			case "entry-drift":
				traceOK(t, os.WriteFile(d.Site.Entry, []byte("substitute"), 0600))
			case "no-exit":
				traceOK(t, os.Remove(filepath.Join(filepath.Dir(src), ".exitcode")))
			}
			r.TraceSHA, r.IndexSHA = pack.Digest([]byte(s)), pack.Digest(index)
			if mode == "raw-drift" {
				s = strings.Replace(s, "12.5", "12.6", 1)
			}
			putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", s)
			putTrace(t, d.Work, "runs/run/cache/nfmeta/cache/"+session+"/index."+runName(i), index)
			if _, err := d.checkpoint(i, r); err == nil {
				t.Fatal("corrupt evidence accepted")
			}
		})
	}
}

func TestTraceResumeRequiresExactPriorSuccess(t *testing.T) {
	for _, mode := range []string{"matched", "empty-name", "different-task-id", "recomputed", "other-session", "stale-trace", "substitution", "input-drift", "foreign-cache", "lost-prior", "image-drift"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			p := traceFixture(t, d, i, root, 42, "COMPLETED", nil)
			checkTraceSession(t, d, i, p)
			i.Parent, i.Attempt, i.Session, i.Number, i.Epoch = i.Attempt, "a2", session, 2, 2
			status := "CACHED"
			if mode == "recomputed" {
				status = "COMPLETED"
			}
			r := traceFixture(t, d, i, root, 0, status, func(row []string) {
				switch mode {
				case "empty-name":
					row[5] = ""
				case "different-task-id":
					row[0] = "5"
				}
			})
			switch mode {
			case "other-session":
				i.Session = "12345678-1234-4321-abcd-123456789abc"
			case "stale-trace":
				putTrace(t, d.Work, "runs/run/attempts/a2/trace.tsv", "stale")
			case "substitution":
				putTrace(t, d.Work, "runs/run/cache/work/aa/"+strings.Repeat("3", 30)+"/s000001.txt", "fake result")
				if _, err := d.resumeParent(i, true); err == nil {
					t.Fatal("changed source admitted before resume")
				}
			case "input-drift":
				putTrace(t, d.Work, "runs/run/cache/config/samples.tsv", "different")
			case "foreign-cache":
				i.Envelope = strings.Repeat("c", 64)
			case "lost-prior":
				putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", "")
			case "image-drift":
				delete(d.Site.TaskImages, "COUNT")
			}
			_, err := d.checkpoint(i, r)
			if mode == "matched" || mode == "empty-name" || mode == "different-task-id" {
				traceOK(t, err)
				v, e := d.Trace(i)
				traceOK(t, e)
				if v.Tasks[0].Origin != "a1" || len(v.Reused) != 1 || v.ParentSHA != p.TraceSHA {
					t.Fatal(v)
				}
			} else if err == nil {
				t.Fatal("false cache hit accepted")
			}
		})
	}
}

func TestReconcileDockerTaskImage(t *testing.T) {
	config := "sha256:" + strings.Repeat("2", 64)
	for _, tc := range []struct {
		name, firstID string
		err           error
	}{
		{"timeout", config, context.DeadlineExceeded}, // Even plausible partial output is unusable.
		{"empty", "", nil},
		{"mismatch", "sha256:" + strings.Repeat("9", 64), nil},
		{"success", config, nil},
	} {
		t.Run(tc.name, func(t *testing.T) {
			d, i, root := setup(t, "nextflow", "docker")
			i = sealTraceSetup(t, d, i, traceInputs(t, d))
			h := handle(i)
			local := traceFixture(t, d, i, root, 0, "COMPLETED", nil)
			local.Drained, local.InventoryComplete = false, false
			local.TraceOnly, local.IndexSHA = true, ""
			putTrace(t, d.DB, area(h)+"/submission", h)
			putTrace(t, d.DB, area(h)+"/docker-local-exit", local)
			putTrace(t, d.DB, area(h)+"/exit", Reconciliation{Scope: h.Scope, Observation: Observation{Status: "unknown"}})

			id := strings.Repeat("3", 64)
			dir := filepath.Join(root, "runs/run/cache/work/aa", id[:30])
			ref := d.Site.TaskImages["COUNT"].Image
			lookups, removed := 0, false
			d.dockerCommand = func(_ context.Context, args ...string) (string, error) {
				if removed {
					t.Fatalf("Docker call after cleanup: %v", args)
				}
				switch args[0] {
				case "ps":
					return id, nil
				case "inspect":
					return strings.Join([]string{h.containerName(), "exited", "0", ref, dir, config}, "\t"), nil
				case "image":
					lookups++
					if args[1] != "inspect" || args[len(args)-1] != ref {
						t.Fatalf("wrong image query %v", args)
					}
					if lookups == 1 {
						return tc.firstID, tc.err
					}
					return config, nil
				case "rm":
					r, err := d.proof(h)
					traceOK(t, err)
					if args[1] != id || !r.Drained || !r.InventoryComplete || len(r.Containers) != 1 || r.Containers[0].ExpectedID == "" {
						t.Fatal("cleanup before durable inventory", r)
					}
					removed = true
					return "", nil
				}
				t.Fatalf("unexpected Docker command %v", args)
				return "", nil
			}
			if tc.err != nil || tc.firstID == "" {
				r, err := d.Reconcile(t.Context(), i, &h)
				if !errors.Is(err, ErrUnknown) || r.Drained || r.InventoryComplete || removed || lookups != 1 {
					t.Fatal("lost retry after lookup failure", r, err)
				}
				prior, err := d.proof(h)
				traceOK(t, err)
				if prior.Status != "unknown" || prior.Drained || prior.InventoryComplete {
					t.Fatal("overwrote pending receipt", prior)
				}
			}
			r, err := d.Reconcile(t.Context(), i, &h)
			traceOK(t, err)
			if !r.Drained || !r.InventoryComplete || !removed {
				t.Fatal("incomplete cleanup", r, removed)
			}
			_, err = d.Trace(i)
			if tc.name == "mismatch" {
				if err == nil || r.Session != "" || r.TraceSHA != "" {
					t.Fatal("accepted mismatched image", r)
				}
			} else {
				traceOK(t, err)
				if r.Session != session || r.TraceSHA != local.TraceSHA {
					t.Fatal("lost trace evidence", r)
				}
			}
			again, err := d.Reconcile(t.Context(), i, &h)
			traceOK(t, err)
			if again.Session != r.Session || again.TraceSHA != r.TraceSHA || again.ObservedAt != r.ObservedAt {
				t.Fatal("changed completed receipt", again)
			}
		})
	}
}

func TestTraceDockerInventory(t *testing.T) {
	d, i, root := traceSetup(t)
	ref := TaskImage{SHA256: strings.Repeat("1", 64)}
	ref.Image = "local/count@sha256:" + ref.SHA256
	d.Site.Runtime, d.Site.TaskImages["COUNT"] = "docker", ref
	r := traceFixture(t, d, i, root, 0, "COMPLETED", nil)
	config := "sha256:" + strings.Repeat("2", 64)
	f := containerFact{Workdir: filepath.Join(root, "runs/run/cache/work/aa", strings.Repeat("3", 30)), Image: ref.Image, ID: strings.Repeat("3", 64), ImageID: config, ExpectedID: config}
	r.Containers = []containerFact{f}
	_, e := d.taskRows(i, r, TracePlan{})
	traceOK(t, e)
	for _, mode := range []string{"missing", "extra", "workdir", "digest", "config", "exit"} {
		t.Run(mode, func(t *testing.T) {
			bad := f
			switch mode {
			case "workdir":
				bad.Workdir += "/elsewhere"
			case "digest":
				bad.Image = "other@sha256:" + ref.SHA256
			case "config":
				bad.ImageID = "sha256:" + strings.Repeat("9", 64)
			case "exit":
				bad.Exit = 42
			}
			r.Containers = []containerFact{bad}
			if mode == "missing" {
				r.Containers = nil
			}
			if mode == "extra" {
				r.Containers = append(r.Containers, f)
			}
			if _, e := d.taskRows(i, r, TracePlan{}); e == nil {
				t.Fatal("accepted wrong container inventory")
			}
		})
	}
}

func TestTraceDockerAbortWithoutExit(t *testing.T) {
	d, i, root := traceSetup(t)
	ref := TaskImage{SHA256: strings.Repeat("1", 64)}
	ref.Image = "local/count@sha256:" + ref.SHA256
	d.Site.Runtime, d.Site.TaskImages["COUNT"] = "docker", ref
	dir := filepath.Join(root, "runs/run/cache/work/aa", strings.Repeat("3", 30))
	config := "sha256:" + strings.Repeat("2", 64)
	f := containerFact{Workdir: dir, Image: ref.Image, ID: strings.Repeat("3", 64), ImageID: config, ExpectedID: config, Exit: 143}
	for _, tc := range []struct {
		status, exit string
		want         bool
	}{
		{"ABORTED", "-", true}, {"ABORTED", "143", false}, {"ABORTED", "", false},
		{"FAILED", "-", false}, {"COMPLETED", "-", false}, {"CACHED", "-", false},
	} {
		r := traceFixture(t, d, i, root, 143, tc.status, func(row []string) {
			row[7], row[10], row[11] = tc.exit, "-", "-"
		})
		r.Containers = []containerFact{f}
		traceOK(t, os.Remove(filepath.Join(dir, ".exitcode")))
		rows, err := d.taskRows(i, r, TracePlan{})
		if (err == nil) != tc.want {
			t.Fatalf("%s exit %q: %v", tc.status, tc.exit, err)
		}
		if !tc.want {
			continue
		}
		if rows[0].Exit != f.Exit || rows[0].Status != "ABORTED" {
			t.Fatal("lost container exit or abort status")
		}
		reject := func(reason string) {
			t.Helper()
			if _, e := d.taskRows(i, r, TracePlan{}); e == nil {
				t.Fatal(reason)
			}
		}
		*r.Exit = 0
		reject("successful engine")
		*r.Exit = 143
		r.Containers[0].Exit = 0
		reject("successful container")
		r.Containers = nil
		reject("missing container")
		d.Site.Runtime = "apptainer"
		reject("no independent exit")
		d.Site.Runtime, r.Containers = "docker", []containerFact{f}
		traceOK(t, os.WriteFile(filepath.Join(dir, ".exitcode"), []byte("1"), 0600))
		reject("conflicting task exit")
	}
}

func TestTraceSiteClosure(t *testing.T) {
	d, i, _ := traceSetup(t)
	want := map[string]bool{"COUNT": true}
	traceOK(t, d.Site.CheckImages(t.Context(), want))
	if d.Site.CheckImages(t.Context(), map[string]bool{"OTHER": true}) == nil || d.Site.CheckImages(t.Context(), map[string]bool{"COUNT": true, "OTHER": true}) == nil {
		t.Fatal("accepted incomplete deployment")
	}
	raw, e := pack.Read(d.DB, "locks/run/trace-plan.json", 1<<20)
	traceOK(t, e)
	traceOK(t, d.CheckLaunch(i.Run, pack.Digest(raw)))
	other := d.Site.TaskImages["COUNT"]
	other.SHA256 = strings.Repeat("3", 64)
	d.Site.TaskImages["COUNT"] = other
	if d.Site.CheckImages(t.Context(), want) == nil || d.CheckLaunch(i.Run, pack.Digest(raw)) == nil {
		t.Fatal("accepted drifted site")
	}
}

func TestTraceRequiresNativePublication(t *testing.T) {
	for _, mode := range []string{"missing", "ordinary", "wrong-directory", "wrong-file", "trailing-slash", "hidden-path"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 0, "COMPLETED", nil)
			marker := filepath.Join(root, "runs/run/attempts/a1/outputs/COUNT/73303030303031/s000001.txt")
			src, e := os.Readlink(marker)
			traceOK(t, e)
			traceOK(t, os.Remove(marker))
			switch mode {
			case "ordinary":
				traceOK(t, os.WriteFile(marker, []byte("task result"), 0600))
			case "wrong-directory":
				traceOK(t, os.Symlink(filepath.Join(root, "runs/run/cache/out/s000001.txt"), marker))
			case "wrong-file":
				traceOK(t, os.Symlink(filepath.Join(filepath.Dir(src), ".command.sh"), marker))
			case "trailing-slash":
				traceOK(t, os.Symlink(src+"/", marker))
			case "hidden-path":
				budget := 100
				for _, p := range []string{".command.sh", ".command.*", "dir/.private/file", ".exitcode"} {
					if _, err := d.members("runs/run", p, &budget); err == nil {
						t.Fatal("admitted private path", p)
					}
				}
			}
			if _, err := d.checkpoint(i, r); err == nil {
				t.Fatal("accepted unsupported publication")
			}
		})
	}
}

func TestFailedRetryWithoutDatabaseRetainsOnlyVerifiedHistory(t *testing.T) {
	for _, mode := range []string{"matched", "wrong-owner", "missing-parent", "wrong-producer"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			checkTraceSession(t, d, i, traceFixture(t, d, i, root, 42, "COMPLETED", nil))
			i.Parent, i.Attempt, i.Session, i.Number, i.Epoch = i.Attempt, "a2", session, 2, 2
			status := "CACHED"
			if mode == "wrong-producer" {
				status = "COMPLETED"
			}
			r := traceFixture(t, d, i, root, 42, status, func(row []string) {
				row[5] = ""
				if mode == "wrong-owner" {
					row[4] = "s000002"
				}
			})
			if mode == "missing-parent" {
				traceOK(t, d.DB.Remove("locks/run/executions/a1/tasks.json", false))
			}
			db := "runs/run/cache/nfmeta/cache/" + session + "/db"
			traceOK(t, d.Work.Rename(db, db+".saved"))
			for _, restored := range []bool{false, true} {
				if restored {
					traceOK(t, d.Work.Rename(db+".saved", db))
				}
				got, err := d.Reconcile(t.Context(), i, nil)
				traceOK(t, err)
				if !got.Drained || got.Exit == nil || *got.Exit != 42 || got.Session != "" || d.CheckResume(i, session) == nil {
					t.Fatal("lost failed exit or advertised retry")
				}
				rows, err := d.Tasks(i)
				if mode != "matched" {
					if err == nil || len(rows) != 0 || got.TraceSHA != "" {
						t.Fatal("invalid task or producer reported as verified")
					}
					return
				}
				traceOK(t, err)
				if got.TraceSHA != r.TraceSHA || got.IndexSHA != r.IndexSHA || len(rows) != 1 || rows[0].Origin != "a1" || rows[0].Status != "CACHED" {
					t.Fatal("lost verified cache hit")
				}
				if _, err := d.Trace(i); err == nil {
					t.Fatal("published a failed attempt")
				}
			}
			i.Parent, i.Attempt, i.Number, i.Epoch = i.Attempt, "a3", 3, 3
			if _, err := d.parent(i); err == nil {
				t.Fatal("a restored database made a history-only attempt a parent")
			}
		})
	}
}

func TestResumeRequiresDrainedDatabase(t *testing.T) {
	for _, mode := range []string{"missing-manifest", "empty-table", "changed-current", "same-size-data", "unrelated-db", "linked-member"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 42, "COMPLETED", nil)
			checkTraceSession(t, d, i, r)
			traceOK(t, d.CheckResume(i, session))
			base := filepath.Join(root, "runs/run/cache/nfmeta/cache", session, "db")
			log := filepath.Join(base, "000003.log")
			switch mode {
			case "missing-manifest":
				traceOK(t, os.Remove(filepath.Join(base, "MANIFEST-000002")))
			case "empty-table":
				traceOK(t, os.Truncate(log, 0))
			case "changed-current":
				traceOK(t, os.WriteFile(filepath.Join(base, "CURRENT"), []byte("MANIFEST-000004\n"), 0600))
			case "same-size-data":
				traceOK(t, os.WriteFile(log, []byte("changed"), 0600))
			case "unrelated-db":
				traceOK(t, os.Rename(base, base+".other"))
				traceOK(t, os.CopyFS(base, os.DirFS(base+".other")))
			case "linked-member":
				traceOK(t, os.Rename(log, log+".other"))
				traceOK(t, os.Symlink(log+".other", log))
			}
			if d.CheckResume(i, session) == nil {
				t.Fatal("accepted replaced database")
			}
			if _, err := d.checkpoint(i, r); err == nil {
				t.Fatal("downgraded a conflicting database receipt to missing evidence")
			}
			i.Parent, i.Attempt, i.Session, i.Number, i.Epoch = i.Attempt, "a2", session, 2, 2
			if _, _, e := d.command(i); e == nil {
				t.Fatal("launch skipped database check")
			}
		})
	}
}

func TestResumeFollowsProducerChain(t *testing.T) {
	d, i, root := traceSetup(t)
	for n, id := range []string{"a1", "a2", "a3"} {
		status := "COMPLETED"
		if n != 0 {
			i.Parent, i.Attempt, i.Session = i.Attempt, id, session
			i.Number++
			i.Epoch++
			status = "CACHED"
		}
		r := traceFixture(t, d, i, root, 42, status, func(row []string) { row[0] = id[1:] })
		checkTraceSession(t, d, i, r)
	}
	traceOK(t, d.CheckResume(i, session))
	next := i
	next.Parent, next.Attempt, next.Number, next.Epoch = "a3", "a4", 4, 4
	_, err := d.resumeParent(next, true)
	traceOK(t, err)

	// Exercise drift beyond the immediate parent. The oldest report, the
	// intermediate hit and its embedded copy must agree independently.
	for _, mode := range []string{"producer", "copied-claim", "cycle", "session", "inputs", "task", "hash", "image", "file", "missing-row", "all-claims"} {
		t.Run(mode, func(t *testing.T) {
			alter := func(id string, edit func(*TraceReport)) {
				name := "locks/run/executions/" + id + "/tasks.json"
				raw, e := pack.Read(d.DB, name, 32<<20)
				traceOK(t, e)
				t.Cleanup(func() { putTrace(t, d.DB, name, raw) })
				var v TraceReport
				traceOK(t, json.Unmarshal(raw, &v))
				edit(&v)
				v.Seal = v.digest()
				putTrace(t, d.DB, name, v)
			}
			switch mode {
			case "producer":
				alter("a1", func(v *TraceReport) { v.Tasks[0].Origin = "elsewhere" })
			case "copied-claim":
				alter("a2", func(v *TraceReport) { v.Reused[0].Origin = "a2" })
			case "cycle":
				alter("a2", func(v *TraceReport) { v.Intent.Parent = "a3" })
			case "session":
				alter("a2", func(v *TraceReport) { v.Intent.Session = "12345678-1234-4321-abcd-123456789abc" })
			case "inputs":
				alter("a1", func(v *TraceReport) { v.Intent.Envelope = strings.Repeat("e", 64) })
			case "task":
				alter("a1", func(v *TraceReport) { v.Tasks[0].Tag = "s000002" })
			case "hash":
				alter("a1", func(v *TraceReport) { v.Tasks[0].Hash = strings.Repeat("a", 32) })
			case "image":
				alter("a1", func(v *TraceReport) { v.Tasks[0].Image = strings.Repeat("f", 64) })
			case "file":
				alter("a1", func(v *TraceReport) { delete(v.Tasks[0].Files, "s000001.txt") })
			case "missing-row":
				alter("a2", func(v *TraceReport) { v.Tasks = nil })
			case "all-claims":
				for _, id := range []string{"a1", "a2", "a3"} {
					alter(id, func(v *TraceReport) {
						v.Tasks[0].Origin = "foreign"
						for k := range v.Reused {
							v.Reused[k].Origin = "foreign"
						}
					})
				}
			}
			if d.CheckResume(i, session) == nil {
				t.Fatal("inconsistent ancestor admitted")
			}
			if _, err := d.resumeParent(next, true); err == nil {
				t.Fatal("inconsistent ancestor reached launch")
			}
			if _, err := d.Tasks(i); err == nil {
				t.Fatal("contradictory producer visible")
			}
		})
	}
	traceOK(t, d.CheckResume(i, session))
	rows, err := d.Tasks(i)
	traceOK(t, err)
	if len(rows) != 1 || rows[0].Origin != "a1" {
		t.Fatal("lost original producer")
	}
}

func TestProducerCanFirstCompleteOnRetry(t *testing.T) {
	var parent TraceReport
	for n, status := range []string{"FAILED", "COMPLETED", "CACHED", "CACHED"} {
		row := TaskEvidence{Process: "COUNT", Tag: "s000001", Status: status}
		if n == 0 {
			row.Exit = 42
		}
		v := TraceReport{Tasks: []TaskEvidence{row}}
		v.Intent.Attempt = []string{"a1", "a2", "a3", "a4"}[n]
		traceOK(t, v.bindProducers(parent))
		if n != 0 && v.Tasks[0].Origin != "a2" {
			t.Fatal("producer must be the Attempt that completed the task")
		}
		parent = v
	}
}

// Resealing a report, even together with an altered trace or owner rule,
// must not replace the independent record of what was run.
func TestTaskProjectionUsesDrainEvidence(t *testing.T) {
	for _, mode := range []string{"raw-and-report", "plan-and-report", "no-plan-receipt", "missing-plan", "missing-seal", "bad-seal", "resealed-plan", "changed-hash", "changed-attempt", "extra-row"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 0, "COMPLETED", nil)
			checkTraceSession(t, d, i, r)
			v, e := d.Trace(i)
			traceOK(t, e)
			traceOK(t, d.Work.Rename("runs/run/cache", "runs/run/retired"))
			if rows, e := d.Tasks(i); e != nil || len(rows) != 1 || rows[0].Sample != "S" {
				t.Fatal("lost retained task", e)
			}
			switch mode {
			case "raw-and-report":
				raw, err := pack.Read(d.Work, "runs/run/attempts/a1/trace.tsv", 64<<20)
				traceOK(t, err)
				v.Tasks[0].ID = "2"
				putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", strings.Replace(string(raw), "\n1\t", "\n2\t", 1))
			case "plan-and-report":
				plan, err := d.taskPlan(i.Run, "")
				traceOK(t, err)
				plan.Rules[0].Owner = "another"
				v.Tasks[0].Sample = "another"
				putTrace(t, d.DB, "locks/run/trace-plan.json", plan)
			case "no-plan-receipt":
				traceOK(t, d.DB.Remove("locks/run/cache.json", false))
			case "missing-plan":
				traceOK(t, d.DB.Remove("locks/run/plan.json", false))
			case "missing-seal":
				traceOK(t, d.DB.Remove("locks/run/plan.sha256", false))
			case "bad-seal":
				putTrace(t, d.DB, "locks/run/plan.sha256", strings.Repeat("e", 64))
			case "resealed-plan":
				raw, err := pack.Read(d.DB, "locks/run/plan.json", 16<<20)
				traceOK(t, err)
				changed := bytes.Replace(raw, []byte("9007199254740993"), []byte("9007199254740992"), 1)
				putTrace(t, d.DB, "locks/run/plan.json", changed)
				putTrace(t, d.DB, "locks/run/plan.sha256", pack.Digest(changed))
			case "changed-hash":
				v.Tasks[0].Hash = strings.Repeat("b", 32)
			case "changed-attempt":
				v.Tasks[0].Attempt++
			case "extra-row":
				v.Tasks = append(v.Tasks, v.Tasks[0])
			}
			v.Seal = v.digest()
			putTrace(t, d.DB, area(handle(i))+"/tasks.json", v)
			if rows, err := d.Tasks(i); err == nil || len(rows) != 0 {
				t.Fatal("unverified task projection")
			}
		})
	}
}

func TestTaggedAuxiliaryAssignment(t *testing.T) {
	plan := TracePlan{
		Processes:       pack.ProcessInventory{"JOIN": "output", "PREP": "tagged_auxiliary", "A:STEP": "tagged_auxiliary", "B:STEP": "tagged_auxiliary", "CHECK": "image_only"},
		AuxiliaryTags:   map[string]string{"PREP": "s000001", "A:STEP": "{sample}"},
		AuxiliaryOwners: map[string]map[string]string{"s000001": {"s000001": ""}, "{sample}": {"s000001": "A", "s000002": "B"}},
		Rules:           []TraceRule{{Process: "JOIN", Tag: "-"}},
	}
	out := TaskEvidence{Process: "JOIN", Tag: "-"}
	_, err := plan.assign([]TaskEvidence{out}, true)
	traceOK(t, err) // Every auxiliary may be skipped.
	fixed := TaskEvidence{Process: "PREP", Tag: "s000001"}
	a := TaskEvidence{Process: "A:STEP", Tag: "s000001", Status: "COMPLETED", Hash: "first", Attempt: 1}
	b := TaskEvidence{Process: "A:STEP", Tag: "s000002", Status: "COMPLETED", Hash: "second", Attempt: 1}
	rows := []TaskEvidence{fixed, b, a, out}
	matched, err := plan.assign(rows, true)
	traceOK(t, err)
	if rows[0].Sample != "" || rows[1].Sample != "B" || rows[2].Sample != "A" || len(matched[0])+len(matched[1])+len(matched[2]) != 0 {
		t.Fatal("auxiliary claimed a file rule or the wrong owner")
	}
	// The same exact tag is run-scoped on PREP and sample-scoped on A:STEP.
	reversed := []TaskEvidence{a, fixed, out}
	_, err = plan.assign(reversed, true)
	traceOK(t, err)
	if reversed[0].Sample != "A" || reversed[1].Sample != "" {
		t.Fatal("attribution depended on order")
	}
	for _, bad := range [][]TaskEvidence{
		{a, a}, {fixed, fixed}, {{Process: "PREP", Tag: "S000001"}}, {{Process: "PREP", Tag: "-"}},
		{{Process: "B:STEP", Tag: a.Tag}}, {{Process: "CHECK", Tag: a.Tag}},
		{{Process: a.Process, Tag: "A"}}, {{Process: a.Process, Tag: "s000003"}},
	} {
		if _, err := plan.assign(bad, false); err == nil {
			t.Fatal("accepted wrong or repeated auxiliary on interruption", bad)
		}
	}
	if _, err := plan.assign([]TaskEvidence{fixed, a, b}, true); err == nil {
		t.Fatal("auxiliaries replaced required output")
	}
	parent := TraceReport{Intent: LaunchIntent{Attempt: "parent"}, Tasks: rows[1:3]}
	traceOK(t, parent.bindProducers(TraceReport{}))
	a.Status, b.Status = "CACHED", "CACHED"
	next := TraceReport{Intent: LaunchIntent{Attempt: "child"}, Tasks: []TaskEvidence{a, b}}
	_, err = plan.assign(next.Tasks, false)
	traceOK(t, err)
	traceOK(t, next.bindProducers(parent))
	if next.Tasks[0].Origin != "parent" || len(next.Reused) != 2 {
		t.Fatal("lost auxiliary cache origin")
	}
	next.Tasks[0].Attempt++
	if next.bindProducers(parent) == nil {
		t.Fatal("reused work from a different task attempt")
	}
	next.Tasks[0].Attempt--
	next.Tasks[0].Hash, next.Tasks[1].Hash = b.Hash, a.Hash
	if next.bindProducers(parent) == nil {
		t.Fatal("reused the other sample's work")
	}
}

func TestTraceLaunchInventory(t *testing.T) {
	d, i, _ := traceSetup(t)
	const path = "locks/run/trace-plan.json"
	raw, err := pack.Read(d.DB, path, 16<<20)
	traceOK(t, err)
	var p TracePlan
	traceOK(t, json.Unmarshal(raw, &p))
	// Supply a valid digest for each candidate. Local launch must compare
	// the approved names with the pinned site, including unused processes.
	for _, tc := range []struct {
		names map[string]string
		ok    bool
	}{
		{map[string]string{"COUNT": "output"}, true},
		{map[string]string{"OTHER": "output"}, false},
		{map[string]string{"COUNT": "output", "UNUSED": "auxiliary"}, false},
	} {
		p.Processes = tc.names
		b, e := json.Marshal(p)
		traceOK(t, e)
		putTrace(t, d.DB, path, b)
		if (d.CheckLaunch(i.Run, pack.Digest(b)) == nil) != tc.ok {
			t.Errorf("launch inventory mismatch for %v", tc.names)
		}
	}
}

func TestTraceDeliveryFromPublicFields(t *testing.T) {
	for _, mode := range []string{"diagnostics", "minimal", "missing-name", "missing-submit", "duplicate-column", "no-index", "changed-index", "mixed", "duplicate-hash", "cold-hit"} {
		t.Run(mode, func(t *testing.T) {
			d, i, root := traceSetup(t)
			r := traceFixture(t, d, i, root, 0, "COMPLETED", func(row []string) {
				row[9], row[11], row[13], row[14], row[19] = "122", "122", "NaN", "-1", ""
			})
			raw, err := d.attemptTrace(i)
			traceOK(t, err)
			lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
			index := "runs/run/cache/nfmeta/cache/" + session + "/index." + runName(i)
			r.TraceOnly, r.IndexSHA = true, ""
			switch mode {
			case "duplicate-column":
				lines[0] = strings.Replace(lines[0], "peak_rss", "tag", 1)
			case "missing-name", "missing-submit":
				n := 5
				if mode == "missing-submit" {
					n = 8
				}
				for j, line := range lines {
					f := strings.Split(line, "\t")
					lines[j] = strings.Join(append(f[:n], f[n+1:]...), "\t")
				}
			case "minimal":
				for j, line := range lines {
					f := strings.Split(line, "\t")
					lines[j] = strings.Join([]string{f[22], f[0], f[1], f[2], f[4], f[3], f[6], f[7], f[20], f[21]}, "\t")
				}
			case "no-index":
				traceOK(t, d.Work.Remove(index, false))
			case "changed-index":
				putTrace(t, d.Work, index, "new engine index format")
			case "mixed":
				r.IndexSHA = pack.Digest([]byte("legacy"))
			case "duplicate-hash":
				lines = append(lines, "2"+lines[1][1:])
			case "cold-hit":
				lines[1] = strings.Replace(lines[1], "COMPLETED", "CACHED", 1)
			}
			changed := strings.Join(lines, "\n") + "\n"
			r.TraceSHA = pack.Digest([]byte(changed))
			putTrace(t, d.Work, "runs/run/attempts/a1/trace.tsv", changed)
			putTrace(t, d.DB, area(handle(i))+"/exit", r)
			if mode == "mixed" || mode == "duplicate-column" || mode == "duplicate-hash" || mode == "cold-hit" {
				if _, err := d.checkpoint(i, r); err == nil {
					t.Fatal("accepted inconsistent task identity")
				}
				return
			}
			checkTraceSession(t, d, i, r)
			v, err := d.Trace(i)
			traceOK(t, err)
			if v.Index != "" || v.SHA != r.TraceSHA || len(v.Tasks) != 1 || v.Tasks[0].Sample != "S" || v.Sources()["s000001.txt"].Evidence.SHA != pack.Digest([]byte("task result")) {
				t.Fatal("lost provenance", v)
			}
		})
	}
}
