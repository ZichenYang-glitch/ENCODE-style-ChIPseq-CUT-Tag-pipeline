package runner

import (
	"bytes"
	"cmp"
	"crypto/sha256"
	"encoding/json"
	jsonv2 "encoding/json/v2"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"maps"
	"math"
	"os"
	"path"
	"regexp"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"golang.org/x/sys/unix"
)

const traceFields = "task_id,hash,native_id,process,tag,name,status,exit,submit,start,complete,duration,realtime,%cpu,peak_rss,peak_vmem,rchar,wchar,read_bytes,write_bytes,container,attempt,workdir"

const maxTaskRows = 4096

var taskDir = regexp.MustCompile(`^[0-9a-f]{2}/[0-9a-f]{30}$`)
var positive = regexp.MustCompile(`^[1-9][0-9]{0,17}$`)

type TraceOutput struct {
	TaskID, Process, Tag, Member string
	Evidence                     pack.EvidenceSource
}

// TraceRule is expanded from the locked plan before any command runs.
type TraceRule struct {
	Process, Tag, Role, Pattern, Kind, Owner, Cardinality string
	PublishedDirectory                                    string `json:",omitempty"`
	TaskPath                                              string `json:",omitempty"`
}

func (r TraceRule) sourcePattern() string { return cmp.Or(r.TaskPath, r.Pattern) }

// Only a literal source can be renamed. A glob preserves each matched path.
func (r TraceRule) destination(source string) string {
	if r.TaskPath != "" {
		return r.Pattern
	}
	return source
}

func (r TraceRule) accepts(count int) bool {
	return r.Cardinality == "many" || r.Cardinality == "optional" && count <= 1 || r.Cardinality == "one" && count == 1
}

type TracePlan struct {
	Processes             pack.ProcessInventory        `json:",omitempty"`
	InternalImages        []string                     `json:",omitempty"`
	AuxiliaryTags         map[string]string            `json:",omitempty"`
	AuxiliaryOwners       map[string]map[string]string `json:",omitempty"`
	Source                pack.GitSource               `json:",omitzero"`
	Entry, Site, Launcher string
	Rules                 []TraceRule
}

type Member struct {
	Role, SHA, Stamp string
	Size             int64
	TaskPath         string `json:",omitempty"` // Files is keyed by destination
}

type TaskEvidence struct {
	workdir, imageRef                                     string // private observations rebuilt from the drained trace
	internal                                              bool   // derived only from the frozen plan
	exitFromContainer                                     bool   // ABORTED with no exit in the raw trace
	ID, Hash, Process, Status, Tag, Image, Origin, Sample string
	Attempt, Exit                                         int
	Files                                                 map[string]Member
}

type TraceReport struct {
	Source                                  pack.GitSource `json:",omitzero"`
	exit                                    int            // from the separate drain receipt
	Database                                string         `json:",omitempty"`
	Seal                                    string
	Intent                                  LaunchIntent
	Session, SHA, Index, ParentSHA, Receipt string
	Tasks                                   []TaskEvidence
	Reused                                  []TaskEvidence
}

func (t TaskEvidence) key() [2]string {
	if t.internal {
		return [2]string{t.Process, t.Hash}
	}
	return [2]string{t.Process, t.Tag}
}
func (t TaskEvidence) dir(run string) string {
	return "runs/" + run + "/cache/work/" + t.Hash[:2] + "/" + t.Hash[2:]
}

func (d *Local) attemptTrace(i LaunchIntent) ([]byte, error) {
	return pack.Read(d.Work, "runs/"+i.Run+"/attempts/"+i.Attempt+"/trace.tsv", 64<<20)
}

func (d *Local) traceBytes(i LaunchIntent, session string) ([]byte, []byte, error) {
	if !sessionID.MatchString(session) {
		return nil, nil, fs.ErrInvalid
	}
	base := "runs/" + i.Run
	trace, e := d.attemptTrace(i)
	if e != nil {
		return nil, nil, e
	}
	index, e := pack.Read(d.Work, base+"/cache/nfmeta/cache/"+session+"/index."+runName(i), maxTaskRows*17)
	return trace, index, e
}

// Each Nextflow local index record is the full 16-byte work key and a
// one-byte cache flag. The trace renders just eight hex digits. Require a
// bijection, independent of the order in which tasks finished.
func checkIndex(index []byte, tasks []TaskEvidence) error {
	if len(index) == 0 || len(index) != 17*len(tasks) {
		return fs.ErrInvalid
	}
	keys := map[string]bool{}
	for len(index) > 0 {
		key := fmt.Sprintf("%x", index[:16])
		if _, dup := keys[key]; dup || index[16] > 1 {
			return fs.ErrInvalid
		}
		keys[key] = index[16] == 1
		index = index[17:]
	}
	for _, t := range tasks {
		if hit, ok := keys[t.Hash]; !ok || hit != (t.Status == "CACHED") {
			return fs.ErrInvalid
		}
		delete(keys, t.Hash)
	}
	return nil
}

func (d *Local) taskRows(i LaunchIntent, r Reconciliation, plan TracePlan) ([]TaskEvidence, error) {
	if !sessionID.MatchString(r.Session) || r.Exit == nil || i.Parent != "" && i.Session != r.Session {
		return nil, fs.ErrInvalid
	}
	var trace, index []byte
	var e error
	if r.TraceOnly {
		if r.IndexSHA != "" {
			return nil, fs.ErrInvalid
		}
		trace, e = d.attemptTrace(i)
	} else {
		// Receipts sealed by earlier supervisors still require their original witness.
		trace, index, e = d.traceBytes(i, r.Session)
		if pack.Digest(index) != r.IndexSHA {
			return nil, fs.ErrInvalid
		}
	}
	if e != nil {
		return nil, e
	}
	tasks, e := d.parseRows(i, trace, r, plan)
	if e != nil {
		return nil, e
	}
	if !r.TraceOnly && checkIndex(index, tasks) != nil {
		return nil, fs.ErrInvalid
	}
	for _, t := range tasks {
		exit, e := pack.Read(d.Work, t.dir(i.Run)+"/.exitcode", 32)
		if t.exitFromContainer && errors.Is(e, fs.ErrNotExist) {
			continue
		}
		if e != nil || strings.TrimSpace(string(exit)) != strconv.Itoa(t.Exit) {
			return nil, fs.ErrInvalid
		}
	}
	return tasks, nil
}

// The trace and Run directory survive cache retirement. Reconstruct the
// row identities from the drained trace without opening any task files.
func (d *Local) parseRows(i LaunchIntent, trace []byte, r Reconciliation, plan TracePlan) ([]TaskEvidence, error) {
	dir, e := d.Work.Directory("runs/" + i.Run)
	if e != nil {
		return nil, e
	}
	work, e := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	_ = dir.Close()
	if e != nil {
		return nil, e
	}
	tasks, e := parseTrace(work, d.Site.TaskImages, trace, r.TraceSHA, *r.Exit == 0, r.TraceOnly, plan.InternalImages...)
	if e != nil {
		return nil, e
	}
	actual := map[string]containerFact{}
	for _, f := range r.Containers {
		if _, dup := actual[f.Workdir]; dup {
			return nil, fs.ErrInvalid
		}
		actual[f.Workdir] = f
	}
	for n := range tasks {
		t := &tasks[n]
		// Nextflow can be interrupted before its wrapper writes .exitcode.
		// Only the drained Docker inventory can supply that nonzero exit.
		if t.exitFromContainer {
			if d.Site.Runtime != "docker" || actual[t.workdir].Exit <= 0 {
				return nil, fs.ErrInvalid
			}
			t.Exit = actual[t.workdir].Exit
		}
		if t.Status != "CACHED" && d.Site.Runtime == "docker" {
			f, ok := actual[t.workdir]
			if !ok || f.Image != t.imageRef || f.Exit != t.Exit || f.ImageID != f.ExpectedID || !SHA.MatchString(strings.TrimPrefix(f.ImageID, "sha256:")) {
				return nil, fs.ErrInvalid
			}
			delete(actual, t.workdir)
		}
	}
	if len(actual) != 0 {
		return nil, fs.ErrInvalid
	}
	return tasks, nil
}

func parseTrace(work string, images map[string]TaskImage, trace []byte, digest string, success, traceOnly bool, internalImages ...string) ([]TaskEvidence, error) {
	if pack.Digest(trace) != digest || !bytes.HasSuffix(trace, []byte("\n")) || bytes.ContainsAny(trace, "\r\x00") {
		return nil, fs.ErrInvalid
	}
	header, body, _ := bytes.Cut(trace, []byte("\n"))
	// Historic recordings and sealed native receipts keep their fixed
	// layout. New executions seal diagnostics without interpreting them.
	if !traceOnly && string(header) != strings.ReplaceAll(traceFields, ",", "\t") {
		return nil, fs.ErrInvalid
	}
	if bytes.Count(header, []byte{'\t'}) >= 256 {
		return nil, fs.ErrInvalid
	}
	columns := map[string]int{}
	for i, k := range strings.Split(string(header), "\t") {
		if _, exists := columns[k]; exists || k == "" {
			return nil, fs.ErrInvalid
		}
		columns[k] = i
	}
	for _, k := range []string{"task_id", "hash", "native_id", "process", "tag", "status", "exit", "container", "attempt", "workdir"} {
		if _, ok := columns[k]; !ok {
			return nil, fs.ErrInvalid
		}
	}
	// A named binding always wins. Only previously unnamed processes may
	// resolve through the selected set of exact, admitted image references.
	internal := map[string]TaskImage{}
	for _, key := range internalImages {
		ref, ok := images[key]
		if !ok {
			return nil, fs.ErrInvalid
		}
		internal[ref.Image] = ref
	}
	ids, hashes := map[string]bool{}, map[string]bool{}
	var tasks []TaskEvidence
	for line := range strings.Lines(string(body)) {
		fields := strings.SplitN(strings.TrimSuffix(line, "\n"), "\t", len(columns)+1)
		if len(fields) != len(columns) || len(tasks) >= maxTaskRows {
			return nil, fs.ErrInvalid
		}
		col := func(key string) string { return fields[columns[key]] }
		t := TaskEvidence{ID: col("task_id"), Process: col("process"), Tag: col("tag"), Status: col("status"), Files: map[string]Member{}}
		ref, ok := images[t.Process]
		if !ok && len(internal) > 0 {
			if len(t.Process) > 192 || !selector.MatchString(t.Process) || strings.HasPrefix(strings.ToLower(t.Process), "file:") {
				return nil, fs.ErrInvalid
			}
			ref, ok = internal[col("container")]
		}

		if !ok || ref.Image != col("container") || !positive.MatchString(t.ID) || ids[t.ID] || !positive.MatchString(col("native_id")) || !positive.MatchString(col("attempt")) {
			return nil, fs.ErrInvalid
		}
		t.Image, t.imageRef, ids[t.ID] = ref.SHA256, ref.Image, true
		t.Attempt, _ = strconv.Atoi(col("attempt"))
		t.exitFromContainer = t.Status == "ABORTED" && col("exit") == "-"
		cached := t.Status == "CACHED"
		failed := t.Status == "FAILED" || t.Status == "ABORTED"
		if !t.exitFromContainer {
			var e error
			t.Exit, e = strconv.Atoi(col("exit"))
			if e != nil || t.Exit < 0 || failed != (t.Exit != 0) {
				return nil, fs.ErrInvalid
			}
		}
		if !failed && !cached && t.Status != "COMPLETED" || failed && success || !traceOnly && !validResources(fields[8:20], failed) {
			return nil, fs.ErrInvalid
		}
		rel, ok := strings.CutPrefix(col("workdir"), work+"/cache/work/")
		if !ok || !taskDir.MatchString(rel) || rel[:9] != col("hash") {
			return nil, fs.ErrInvalid
		}
		t.Hash = rel[:2] + rel[3:]
		if hashes[t.Hash] {
			return nil, fs.ErrInvalid
		}
		hashes[t.Hash] = true
		t.workdir = col("workdir")
		tasks = append(tasks, t)
	}
	if len(tasks) == 0 {
		return nil, fs.ErrInvalid
	}
	return tasks, nil
}

func validResources(values []string, failed bool) bool {
	var times [4]int64
	for n, s := range values {
		if s == "-" && (n >= 4 || failed) {
			continue
		}
		if n == 5 {
			x, err := strconv.ParseFloat(s, 64)
			if err != nil || math.IsNaN(x) || math.IsInf(x, 0) || x < 0 {
				return false
			}
			continue
		}
		v, err := strconv.ParseInt(s, 10, 64)
		if err != nil || v < 0 {
			return false
		}
		if n < 4 {
			times[n] = v
		}
	}
	return failed || times[0] > 0 && times[0] <= times[1] && times[1] <= times[2] && times[2]-times[0] == times[3]
}

// Only the engine's per-Attempt publication list witnesses an output. Never
// traverse its links. Compare the literal target and independently open the
// verified task file beneath the work root.
func (d *Local) witness(prefix, name, workdir string) error {
	dir, e := d.Work.Directory(path.Join(prefix, path.Dir(name)))
	if e != nil {
		return e
	}
	defer func() { _ = dir.Close() }()
	want := workdir + "/" + name
	b := make([]byte, len(want)+1)
	n, e := unix.Readlinkat(int(dir.Fd()), path.Base(name), b)
	if e != nil {
		return e
	}
	if string(b[:n]) != want {
		return fs.ErrInvalid
	}
	return nil
}

// Descend only through the literal or wildcard components of a selected rule.
func (d *Local) members(base, pattern string, budget *int) ([]string, error) {
	if !pack.ReferencePath(pattern) || strings.Contains("/"+pattern, "/.") || strings.Count(pattern, "/") >= 32 {
		return nil, fs.ErrInvalid
	}
	paths := []string{""}
	for part := range strings.SplitSeq(pattern, "/") {
		var next []string
		for _, prefix := range paths {
			if !strings.Contains(part, "*") {
				next = append(next, path.Join(prefix, part))
				continue
			}
			dir, e := d.Work.Directory(path.Join(base, prefix))
			if errors.Is(e, fs.ErrNotExist) {
				continue
			}
			if e != nil {
				return nil, e
			}
			files, e := dir.ReadDir(4097)
			_ = dir.Close()
			*budget -= len(files)
			if e != nil && !errors.Is(e, io.EOF) || len(files) > 4096 || *budget < 0 {
				return nil, fs.ErrInvalid
			}
			for _, f := range files {
				if match, _ := path.Match(part, f.Name()); match && !strings.HasPrefix(f.Name(), ".") {
					next = append(next, path.Join(prefix, f.Name()))
				}
			}
		}
		paths = next
	}
	return paths, nil
}

func (d *Local) measureOutput(name, role, taskPath string) (Member, error) {
	f, e := d.Work.Read(name)
	if e != nil {
		return Member{}, e
	}
	defer func() { _ = f.Close() }()
	before, e := f.Stat()
	if e != nil {
		return Member{}, e
	}
	h := sha256.New()
	n, e := io.Copy(h, io.LimitReader(f, before.Size()+1))
	after, err := f.Stat()
	if e != nil || err != nil || n != before.Size() || pack.FileStamp(before) != pack.FileStamp(after) {
		return Member{}, fs.ErrInvalid
	}
	return Member{role, fmt.Sprintf("%x", h.Sum(nil)), pack.FileStamp(before), n, taskPath}, nil
}

func (d *Local) taskPlan(run, digest string) (TracePlan, error) {
	p, err := d.readTaskPlan(run, digest)
	if d.Source != (pack.GitSource{}) && d.Source != p.Source {
		return p, fs.ErrInvalid
	}
	return p, err
}

func (d *Local) readTaskPlan(run, digest string) (TracePlan, error) {
	var p TracePlan
	raw, e := pack.Read(d.DB, "locks/"+run+"/trace-plan.json", 16<<20)
	site, err := json.Marshal(d.Site)
	if e != nil || err != nil || digest != "" && pack.Digest(raw) != digest ||
		jsonv2.Unmarshal(raw, &p, jsonv2.RejectUnknownMembers(true)) != nil || p.Site != pack.Digest(site) || len(p.Rules) == 0 {
		return p, fs.ErrInvalid
	}
	if p.Source != (pack.GitSource{}) && p.Source.EntrySHA256 != p.Entry {
		return p, fs.ErrInvalid
	}
	return p, nil
}

// Return the session for verification on success or for an eligible retry.
// An empty session with no error means the failed Attempt has history only.
func (d *Local) checkpoint(i LaunchIntent, r Reconciliation) (string, error) {
	if !r.Drained || !r.InventoryComplete || r.Scope != i.CleanupScope || r.Exit == nil || d.checkPlan(i, false) != nil || r.Session != d.nextflowSession(i) {
		return "", ErrUnknown
	}
	plan, e := d.taskPlan(i.Run, "")
	if e != nil {
		return "", e
	}
	if plan.Source != r.Source || d.checkPrograms(plan) != nil || d.Site.Runtime == "apptainer" && d.checkImages(plan.Processes) != nil {
		return "", fs.ErrInvalid
	}
	rows, e := d.taskRows(i, r, plan)
	if e != nil {
		return "", e
	}
	raw, _ := json.Marshal(r)
	report := TraceReport{Source: r.Source, exit: *r.Exit, Intent: i, Session: r.Session, SHA: r.TraceSHA, Index: r.IndexSHA, Receipt: pack.Digest(raw), Tasks: rows}
	var parent TraceReport
	if i.Parent != "" {
		parent, e = d.parent(i)
		if e != nil || parent.SHA == r.TraceSHA {
			return "", fs.ErrInvalid
		}
	}
	if e = d.bindOutputs(&report, plan, nil); e != nil {
		return "", e
	}
	if e = report.bindProducers(parent); e != nil {
		return "", e
	}
	if report.exit != 0 {
		// Only a future launch needs this database. All consumed cache
		// hits have already been checked against their actual producers.
		if db, err := d.sessionDB(i.Run, r.Session); err == nil {
			report.Database = db
		}
	}
	raw, e = report.sealedBytes()
	if e != nil || len(raw) > 32<<20 {
		return "", fs.ErrInvalid
	}
	name := area(handle(i)) + "/tasks.json"
	if e = d.DB.Write(name, bytes.NewReader(raw), false); errors.Is(e, fs.ErrExist) {
		old, err := pack.Read(d.DB, name, int64(len(raw)))
		// A database restored between the first seal and the SQL commit
		// cannot upgrade the original report. Require exact bytes either way.
		if err == nil && report.Database != "" && len(old) < len(raw) {
			report.Database = ""
			raw, err = report.sealedBytes()
		}
		if err != nil || !bytes.Equal(old, raw) {
			return "", fs.ErrInvalid
		}
		e = d.DB.SyncDirectory(path.Dir(name))
	}
	if e != nil || report.exit != 0 && report.Database == "" {
		return "", e
	}
	return r.Session, nil
}

func (v TraceReport) sealedBytes() ([]byte, error) {
	v.Seal = v.digest()
	return json.Marshal(v)
}

// A failed Attempt may have reached only part of the plan. Its observed
// rows must still match the frozen rules exactly, including sample owners.
func (plan TracePlan) assign(rows []TaskEvidence, complete bool) ([][]TraceRule, error) {
	allowInternal := len(plan.InternalImages) > 0
	expected := map[[2]string][]TraceRule{}
	for _, rule := range plan.Rules {
		if (plan.Processes != nil || allowInternal) && plan.Processes[rule.Process] != "output" {
			return nil, fs.ErrInvalid
		}
		key := [2]string{rule.Process, rule.Tag}
		expected[key] = append(expected[key], rule)
	}
	seenAux := map[[2]string]bool{}
	matched := make([][]TraceRule, len(rows))
	for n := range rows {
		t := &rows[n]
		mode := plan.Processes[t.Process]
		if allowInternal && (mode == "" || mode == "internal") {
			// Keep dynamic tags in the private raw trace only. An inactive
			// output or a second task for the same output cannot enter here.
			t.internal, t.Tag = true, "-"
			continue
		}
		rules := expected[t.key()]
		if len(rules) == 0 {
			owner, tagged := plan.AuxiliaryOwners[plan.AuxiliaryTags[t.Process]][t.Tag]
			allowed := mode == "tagged_auxiliary" && tagged || mode == "auxiliary" && t.Tag == "-"
			if allowInternal || !allowed || seenAux[t.key()] {
				return nil, fs.ErrInvalid
			}
			t.Sample = owner
			seenAux[t.key()] = true
			continue
		}
		delete(expected, t.key())
		for _, rule := range rules[1:] {
			if rule.Kind != rules[0].Kind || rule.Owner != rules[0].Owner {
				return nil, fs.ErrInvalid
			}
		}
		if rules[0].Kind == "sample" {
			t.Sample = rules[0].Owner
		}
		matched[n] = rules
	}
	if complete && len(expected) != 0 {
		return nil, fs.ErrInvalid
	}
	return matched, nil
}

// Rebuild the same inventory from the raw rows when replaying a receipt.
// Reuse recorded byte digests here. The locked launch rehashes each live
// output once, regardless of the number of intervening cache hits.
func (d *Local) bindOutputs(v *TraceReport, plan TracePlan, saved []TaskEvidence) error {
	i := v.Intent
	matched, err := plan.assign(v.Tasks, v.exit == 0)
	if err != nil {
		return err
	}
	seen := map[string]bool{}
	budget := 4096 * 32
	for n, rules := range matched {
		t := &v.Tasks[n]
		if t.Exit != 0 {
			continue
		}
		if saved != nil {
			// A child can refer to this claim only if bindProducers
			// reconstructs the same value at this hop as well.
			t.Origin = saved[n].Origin
		}
		if len(rules) == 0 {
			continue
		}
		base := t.dir(i.Run)
		prefix := fmt.Sprintf("runs/%s/attempts/%s/outputs/%s/%x", i.Run, i.Attempt, t.Process, t.Tag)
		for _, rule := range rules {
			pattern := rule.sourcePattern()
			names, err := d.members(prefix, pattern, &budget)
			if err != nil {
				return err
			}
			hits := 0
			for _, source := range names {
				name := rule.destination(source)
				if !pack.ReferencePath(source) || !pack.ReferencePath(name) || seen[name] || len(seen) >= 4096 {
					return fs.ErrInvalid
				}
				// A declared directory link witnesses only its exact task directory.
				// Never traverse it. measureOutput opens the fixed member separately.
				witness := source
				if dir := rule.PublishedDirectory; dir != "" {
					if rule.Kind != "sample" || dir != t.Tag || path.Dir(source) != dir || rule.Cardinality != "one" || rule.TaskPath != "" || strings.Contains(pattern, "*") {
						return fs.ErrInvalid
					}
					witness = dir
				}
				if err := d.witness(prefix, witness, t.workdir); err != nil {
					if errors.Is(err, fs.ErrNotExist) && !strings.Contains(pattern, "*") {
						continue
					}
					return err
				}
				var m Member
				if saved == nil {
					m, err = d.measureOutput(base+"/"+source, rule.Role, rule.TaskPath)
					if err != nil {
						return err
					}
				} else {
					m = saved[n].Files[name]
					if m.Role != rule.Role || m.TaskPath != rule.TaskPath || !SHA.MatchString(m.SHA) || m.Size < 0 {
						return fs.ErrInvalid
					}
				}
				t.Files[name], seen[name] = m, true
				hits++
			}
			if !rule.accepts(hits) {
				return fs.ErrInvalid
			}
		}
	}
	return nil
}

// Derive origins from the direct parent's successes. Replaying this at
// every edge forces a hit to end at a COMPLETED row in the same chain.
func (v *TraceReport) bindProducers(parent TraceReport) error {
	prior := map[[2]string]TaskEvidence{}
	for _, t := range parent.Tasks {
		if t.Exit == 0 {
			prior[t.key()] = t
		}
	}
	v.ParentSHA, v.Reused = parent.SHA, nil
	for n := range v.Tasks {
		t := &v.Tasks[n]
		t.Origin = ""
		if t.Exit != 0 {
			continue
		}
		t.Origin = v.Intent.Attempt
		if t.internal && t.Status == "COMPLETED" {
			continue // recomputed here, even if the parent had the same hash
		}
		old, hit := prior[t.key()]
		if hit && t.Status != "CACHED" || !hit && t.Status != "COMPLETED" {
			return fs.ErrInvalid
		}
		if hit {
			if old.Sample != t.Sample || old.Hash != t.Hash || old.Attempt != t.Attempt || old.Image != t.Image ||
				t.internal && old.imageRef != t.imageRef || !maps.Equal(old.Files, t.Files) {
				return fs.ErrInvalid
			}
			t.Origin = old.Origin
			v.Reused = append(v.Reused, old)
			delete(prior, t.key())
		}
	}
	for _, t := range prior {
		if !t.internal {
			return fs.ErrInvalid
		}
	}
	return nil
}

func (v TraceReport) digest() string {
	v.Seal = ""
	raw, _ := json.Marshal(v)
	return pack.Digest(raw)
}

func (d *Local) readReport(run, attempt string, plan *TracePlan, sessions map[string]string) (TraceReport, error) {
	var v TraceReport
	if !ID.MatchString(run) || !ID.MatchString(attempt) {
		return v, fs.ErrInvalid
	}
	raw, e := pack.Read(d.DB, "locks/"+run+"/executions/"+attempt+"/tasks.json", 32<<20)
	if e != nil || jsonv2.Unmarshal(raw, &v, jsonv2.RejectUnknownMembers(true)) != nil || v.Seal != v.digest() || v.Intent.Run != run || v.Intent.Attempt != attempt || !d.admissible(v.Intent) {
		return v, ErrUnknown
	}
	for _, t := range v.Tasks {
		if len(t.Hash) != 32 || strings.Trim(t.Hash, "0123456789abcdef") != "" {
			return v, ErrUnknown
		}
	}
	r, e := d.proof(handle(v.Intent))
	rec, _ := json.Marshal(r)
	if e != nil || r.Exit == nil || !r.Drained || !r.InventoryComplete || v.Source != r.Source || v.Receipt != pack.Digest(rec) || r.Session != v.Session || r.TraceSHA != v.SHA || r.IndexSHA != v.Index {
		return v, ErrUnknown
	}
	v.exit = *r.Exit
	if plan == nil {
		return v, nil // legacy history only replays the requested trace
	}
	if v.Source != plan.Source {
		return v, ErrUnknown
	}
	if sessions != nil {
		rows, err := d.taskRows(v.Intent, r, *plan)
		if err != nil || sessions[runName(v.Intent)] != v.Session || len(rows) != len(v.Tasks) {
			return v, ErrUnknown
		}
		saved := v.Tasks
		v.Tasks = rows
		if d.bindOutputs(&v, *plan, saved) != nil {
			return v, ErrUnknown
		}
	} else if d.replayRetained(&v, r, *plan) != nil {
		return v, ErrUnknown
	}
	return v, nil
}

// Live admission and publication also require the engine's history,
// work directories and output links. Older receipts also bind indexes.
func (d *Local) liveReport(run, attempt string) (TraceReport, error) {
	plan, err := d.taskPlan(run, "")
	if err != nil || plan.Source != (pack.GitSource{}) && d.checkPrograms(plan) != nil {
		return TraceReport{}, ErrUnknown
	}
	sessions := d.sessions(run)
	if sessions == nil {
		return TraceReport{}, ErrUnknown
	}
	return d.report(run, attempt, &plan, sessions)
}

// Validate the full chain iteratively. Attempt numbers strictly decrease.
func (d *Local) report(run, attempt string, plan *TracePlan, sessions map[string]string) (TraceReport, error) {
	head, e := d.readReport(run, attempt, plan, sessions)
	if e != nil {
		return TraceReport{}, e
	}
	// Only S2i needs the retained raw references and roles at every hop.
	if sessions == nil && len(plan.InternalImages) == 0 {
		plan = nil
	}
	for v := head; ; {
		i := v.Intent
		var parent TraceReport
		if i.Parent == "" {
			if i.Number != 1 || i.Session != "" {
				return TraceReport{}, ErrUnknown
			}
		} else {
			parent, e = d.readReport(run, i.Parent, plan, sessions)
			if e != nil || parent.exit == 0 || parent.Intent.Number+1 != i.Number || parent.Intent.Envelope != i.Envelope || parent.Source != v.Source ||
				i.Session != v.Session || parent.Session != v.Session || parent.SHA == v.SHA {
				return TraceReport{}, ErrUnknown
			}
		}
		if v.bindProducers(parent) != nil || v.Seal != v.digest() {
			return TraceReport{}, ErrUnknown
		}
		if i.Parent == "" {
			return head, nil
		}
		v = parent
	}
}

// Reject stale cache requests before reserving a new Attempt. This check
// reads metadata only for outputs. Rehash under work.lock just before launch.
func (d *Local) CheckResume(i LaunchIntent, session string) error {
	if !d.admissible(i) || !sessionID.MatchString(session) || d.checkPlan(i, false) != nil {
		return fs.ErrInvalid
	}
	if _, view, e := d.readSeal(i); e != nil || view != nil && (d.selected == nil || d.checkSources() != nil) {
		return fs.ErrInvalid
	}
	next := i
	next.Parent, next.Number, next.Session = i.Attempt, i.Number+1, session
	v, e := d.resumeParent(next, false)
	if e != nil || v.Intent != i {
		return fs.ErrInvalid
	}
	return nil
}

// Compare the saved database only before invoking the engine. By the time
// the next trace is available Nextflow may have compacted that same store.
func (d *Local) resumeParent(i LaunchIntent, rehash bool) (TraceReport, error) {
	v, e := d.parent(i)
	if e != nil {
		return v, e
	}
	db, e := d.sessionDB(i.Run, i.Session)
	if e != nil || db != v.Database {
		return v, fs.ErrInvalid
	}
	for _, t := range v.Tasks {
		for file, want := range t.Files {
			source := t.dir(i.Run) + "/" + cmp.Or(want.TaskPath, file)
			if rehash {
				got, e := d.measureOutput(source, want.Role, want.TaskPath)
				if e != nil || got != want {
					return v, fs.ErrInvalid
				}
				continue
			}
			f, e := d.Work.Read(source)
			if e != nil {
				return v, e
			}
			st, err := f.Stat()
			_ = f.Close()
			if err != nil || pack.FileStamp(st) != want.Stamp || st.Size() != want.Size {
				return v, fs.ErrInvalid
			}
		}
	}
	return v, nil
}

func (d *Local) parent(i LaunchIntent) (TraceReport, error) {
	v, e := d.liveReport(i.Run, i.Parent)
	if e != nil || v.exit == 0 || !SHA.MatchString(v.Database) || v.Intent.Number+1 != i.Number || v.Intent.Envelope != i.Envelope || v.Session != i.Session {
		return v, fs.ErrInvalid
	}
	return v, nil
}

// A Pack upgrade may replace the active Source. Local seals alone cannot
// identify the original checkout: replay the retained preflight against
// the envelope from the database, without opening the retired work cache.
func (d *Local) historicalPlan(i LaunchIntent) (TracePlan, error) {
	base := "locks/" + i.Run + "/"
	raw, err := pack.Read(d.DB, base+"cache.json", 4<<20)
	var seal cacheSeal
	if err != nil || jsonv2.Unmarshal(raw, &seal, jsonv2.RejectUnknownMembers(true)) != nil || seal.Version != 1 ||
		seal.Run != i.Run || seal.Envelope != i.Envelope || seal.Site != i.Profile || seal.Engine != i.Engine || seal.EngineVersion != i.Version || !SHA.MatchString(seal.TraceSHA) {
		return TracePlan{}, ErrUnknown
	}
	raw, err = pack.Read(d.DB, base+"plan.json", 16<<20)
	if err != nil {
		return TracePlan{}, ErrUnknown
	}
	sum, err := pack.Read(d.DB, base+"plan.sha256", 64)
	if err != nil || string(sum) != pack.Digest(raw) {
		return TracePlan{}, ErrUnknown
	}
	frozen, err := DecodePlan(raw)
	if err != nil || frozen.TraceSHA != seal.TraceSHA {
		return TracePlan{}, ErrUnknown
	}
	plan, err := d.readTaskPlan(i.Run, frozen.TraceSHA)
	if err != nil {
		return TracePlan{}, ErrUnknown
	}
	// Nextflow always uses named file outputs and seals the full plan.
	digest, err := frozen.Envelope(i.Engine+"/"+i.Version, i.Profile, plan.Entry, plan.Source, true)
	if err != nil || digest != i.Envelope {
		return TracePlan{}, ErrUnknown
	}
	return plan, nil
}

// Recheck ownership after cache retirement without opening any retired files.
// A task's locally resealed file map is not independent evidence of its role.
func (t TaskEvidence) matchesFiles(rules []TraceRule, seen map[string]bool) bool {
	if t.Files == nil {
		return false
	}
	if t.Exit != 0 || len(rules) == 0 {
		return len(t.Files) == 0
	}
	byRole := map[string]TraceRule{}
	hits := map[string]int{}
	for _, r := range rules {
		byRole[r.Role] = r
	}
	for name, m := range t.Files {
		r, ok := byRole[m.Role]
		match, _ := path.Match(r.Pattern, name)
		if !ok || !match || m.TaskPath != r.TaskPath || !pack.ReferencePath(name) || strings.Contains("/"+name, "/.") || seen[name] || len(seen) >= 4096 || m.Size < 0 || !SHA.MatchString(m.SHA) {
			return false
		}
		seen[name] = true
		hits[m.Role]++
	}
	for _, r := range rules {
		if !r.accepts(hits[r.Role]) {
			return false
		}
	}
	return true
}

// Rebuild task identities and roles from retained evidence. The chain
// check compares the reconstructed report to its seal after binding origins.
func (d *Local) replayRetained(v *TraceReport, r Reconciliation, plan TracePlan) error {
	trace, err := d.attemptTrace(v.Intent)
	if err != nil {
		return err
	}
	rows, err := d.parseRows(v.Intent, trace, r, plan)
	if err != nil || len(rows) != len(v.Tasks) {
		return ErrUnknown
	}
	matched, err := plan.assign(rows, v.exit == 0)
	if err != nil {
		return err
	}
	seen := map[string]bool{}
	for n := range rows {
		got := v.Tasks[n]
		if !got.matchesFiles(matched[n], seen) {
			return ErrUnknown
		}
		rows[n].Files, rows[n].Origin = got.Files, got.Origin
	}
	v.Tasks = rows
	return nil
}

func (d *Local) retainedReport(i LaunchIntent) (TraceReport, error) {
	if !d.admissible(i) || i.Engine != "nextflow" {
		return TraceReport{}, ErrUnknown
	}
	plan, err := d.historicalPlan(i)
	if err != nil {
		return TraceReport{}, ErrUnknown
	}
	v, err := d.report(i.Run, i.Attempt, &plan, nil)
	if err != nil || v.Intent != i {
		return TraceReport{}, ErrUnknown
	}
	return v, nil
}

func (d *Local) Tasks(i LaunchIntent) ([]TaskEvidence, error) {
	// Verify all task evidence before the caller filters or paginates.
	v, err := d.retainedReport(i)
	return v.Tasks, err
}

// Re-read this Attempt's raw evidence, never a previous publish directory.
// Reuse checkpoint digests here. snapshot compares every byte during copying.
func (d *Local) Trace(i LaunchIntent) (TraceReport, error) {
	v, e := d.liveReport(i.Run, i.Attempt)
	if e != nil || v.Intent != i || v.exit != 0 || i.Engine != "nextflow" || d.checkPlan(i, false) != nil {
		return v, ErrUnknown
	}
	return v, nil
}

func (v TraceReport) Sources() map[string]TraceOutput {
	out := map[string]TraceOutput{}
	for _, t := range v.Tasks {
		for name, m := range t.Files {
			out[name] = TraceOutput{t.ID, t.Process, t.Tag, t.dir(v.Intent.Run) + "/" + cmp.Or(m.TaskPath, name), pack.EvidenceSource{Path: name, Role: m.Role, SHA: m.SHA, Size: m.Size}}
		}
	}
	return out
}
