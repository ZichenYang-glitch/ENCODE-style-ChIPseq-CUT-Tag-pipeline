package runner

import (
	"crypto/sha256"
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"os"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

var taskDir = regexp.MustCompile(`^[0-9a-f]{2}/[0-9a-f]{30}$`)

// TraceOutput binds a declared output to one task and sample from this attempt.
type TraceOutput struct {
	TaskID, Process, Tag, Member string
	Evidence                     pack.EvidenceSource
}

func (d *Local) Trace(i LaunchIntent, requested []TraceOutput) ([]pack.EvidenceSource, error) {
	if !d.admissible(i) || i.Engine != "nextflow" || len(requested) == 0 {
		return nil, fs.ErrInvalid
	}
	r, e := d.proof(handle(i))
	if e != nil || !r.Drained || r.Exit == nil || *r.Exit != 0 || r.Session == "" {
		return nil, ErrUnknown
	}
	base := "runs/" + i.Run + "/cache/work"
	dir, e := d.Work.Directory(base)
	if e != nil {
		return nil, e
	}
	defer func() { _ = dir.Close() }()
	work, e := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	if e != nil {
		return nil, e
	}
	table, col, e := d.taskRows(i)
	if e != nil {
		return nil, e
	}
	seen := map[string][]string{}
	for {
		row, err := table.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			return nil, err
		}
		if row[col["status"]] != "COMPLETED" && row[col["status"]] != "CACHED" {
			continue
		}
		key := row[col["task_id"]]
		n, err := strconv.Atoi(row[col["attempt"]])
		if key == "" || seen[key] != nil || row[col["exit"]] != "0" || row[col["hash"]] == "" || row[col["name"]] == "" || err != nil || n < 1 {
			return nil, fs.ErrInvalid
		}
		seen[key] = row
	}
	outputs := make([]pack.EvidenceSource, 0, len(requested))
	paths := map[string]bool{}
	for _, item := range requested {
		row := seen[item.TaskID]
		if row == nil || row[col["process"]] != item.Process || !pack.ReferencePath(item.Member) {
			return nil, fs.ErrInvalid
		}
		idx, hasTag := col["tag"]
		if item.Evidence.Sample != "" && item.Tag != item.Evidence.Sample {
			return nil, fs.ErrInvalid
		}
		if item.Tag != "" && (!hasTag || row[idx] != item.Tag) {
			return nil, fs.ErrInvalid
		}
		rel, ok := strings.CutPrefix(row[col["workdir"]], work+"/")
		if !ok || !taskDir.MatchString(rel) || !strings.HasPrefix(rel, row[col["hash"]]) || len(row[col["hash"]]) < 8 {
			return nil, fs.ErrInvalid
		}
		source := base + "/" + rel + "/" + item.Member
		if paths[source] {
			return nil, errors.New("ambiguous trace source")
		}
		paths[source] = true
		f, err := d.Work.Read(source)
		if err != nil {
			return nil, err
		}
		hash := sha256.New()
		size, err := io.Copy(hash, f)
		_ = f.Close()
		if err != nil {
			return nil, err
		}
		proof := item.Evidence
		proof.Path = filepath.Join(rel, item.Member)
		proof.SHA = fmt.Sprintf("%x", hash.Sum(nil))
		proof.Size = size
		outputs = append(outputs, proof)
	}
	return outputs, nil
}

func (d *Local) taskRows(i LaunchIntent) (*csv.Reader, map[string]int, error) {
	b, e := pack.Read(d.Work, "runs/"+i.Run+"/attempts/"+i.Attempt+"/trace.tsv", 64<<20)
	if e != nil {
		return nil, nil, e
	}
	table := csv.NewReader(strings.NewReader(string(b)))
	table.Comma = '\t'
	header, e := table.Read()
	if e != nil {
		return nil, nil, e
	}
	col := map[string]int{}
	for n, h := range header {
		if _, dup := col[h]; dup {
			return nil, nil, fs.ErrInvalid
		}
		col[h] = n
	}
	for _, h := range strings.Fields("task_id hash process name attempt status exit workdir") {
		if _, ok := col[h]; !ok {
			return nil, nil, fs.ErrInvalid
		}
	}
	return table, col, nil
}

// TaskEvidence projects only task-local facts. The workdir stays private.
type TaskEvidence struct {
	ID, Hash, Process, Name, Status, Tag string
	Attempt                              int
	Exit                                 *int
}

func (d *Local) Tasks(i LaunchIntent) ([]TaskEvidence, error) {
	if !d.admissible(i) || i.Engine != "nextflow" {
		return nil, fs.ErrInvalid
	}
	if _, e := d.proof(handle(i)); e != nil {
		return nil, e
	}
	rows, col, e := d.taskRows(i)
	if e != nil {
		return nil, e
	}
	var out []TaskEvidence
	for {
		row, e := rows.Read()
		if errors.Is(e, io.EOF) {
			return out, nil
		}
		if e != nil {
			return nil, e
		}
		n, e := strconv.Atoi(row[col["attempt"]])
		if e != nil || n < 1 {
			return nil, fs.ErrInvalid
		}
		t := TaskEvidence{ID: row[col["task_id"]], Hash: row[col["hash"]], Process: row[col["process"]], Name: row[col["name"]], Status: row[col["status"]], Attempt: n}
		if tag, ok := col["tag"]; ok {
			t.Tag = row[tag]
		}
		if exit, e := strconv.Atoi(row[col["exit"]]); e == nil {
			t.Exit = &exit
		}
		out = append(out, t)
	}
}
