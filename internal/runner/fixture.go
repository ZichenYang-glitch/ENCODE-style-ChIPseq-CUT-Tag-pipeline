package runner

import (
	"encoding/json/jsontext"
	json "encoding/json/v2"
	"errors"
	"io"
	"path"
	"strings"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// FixtureRecording selects a pinned, cold fixture capture. It cannot launch
// an engine or supply a live LaunchIntent, site or reconciliation receipt.
type FixtureRecording struct {
	Attempt string `json:"attempt_id"`
	Receipt string `json:"receipt_sha256"`
}

type capture struct {
	Source  jsontext.Value          `json:"source"`
	Version int                     `json:"schema_version"`
	Attempt string                  `json:"attempt_id"`
	Session string                  `json:"session_sha256"`
	Inputs  string                  `json:"inputs_sha256"`
	Trace   string                  `json:"trace_sha256"`
	Index   string                  `json:"index_sha256"`
	Images  map[string]string       `json:"images"`
	Tasks   map[string]capturedTask `json:"tasks"` // full work hash -> independent observations
}

type capturedTask struct {
	ID      string                  `json:"task_id"`
	Process string                  `json:"process"`
	Tag     string                  `json:"tag"`
	Image   string                  `json:"image"`
	Exit    *int                    `json:"exit"`
	Files   map[string]capturedFile `json:"files"`
}

type capturedFile struct {
	Size *int64 `json:"size_bytes"`
	SHA  string `json:"sha256"`
}

// Replay returns only measured, task-bound bytes. The caller subsequently
// applies the full output plan (including cardinalities) and checks goldens.
func (f FixtureRecording) Replay(root *safefs.Root, inputs string, processes map[string]bool, plan TracePlan) (map[string][]byte, error) {
	if !ID.MatchString(f.Attempt) || !SHA.MatchString(f.Receipt) || len(plan.Rules) == 0 {
		return nil, errors.New("missing Nextflow recording identity")
	}
	base := "recording/" + f.Attempt + "/"
	raw, err := pack.Read(root, base+"receipt.json", 2<<20)
	var c capture
	if err != nil || pack.Digest(raw) != f.Receipt || json.Unmarshal(raw, &c, json.RejectUnknownMembers(true)) != nil ||
		!c.matchesSource(plan.Source) || c.Attempt != f.Attempt || !SHA.MatchString(c.Session) {
		return nil, errors.New("recorded Nextflow receipt differs")
	}
	if c.Inputs != inputs || !SHA.MatchString(inputs) {
		return nil, errors.New("recorded Nextflow inputs differ")
	}
	rows, err := c.rows(root, base, processes, plan)
	if err != nil {
		return nil, err
	}
	// Compare raw tags before assignment redacts them. Report a plan
	// mismatch first so the caller can distinguish it from a bad witness.
	witnessed := c.matchesTasks(rows)
	matched, err := plan.assign(rows, true)
	if err != nil {
		return nil, errors.New("recorded Nextflow tasks differ from plan")
	}
	if !witnessed {
		return nil, errors.New("recorded Nextflow task witness differs")
	}
	return c.outputs(root, base+"files/", rows, matched)
}

func (c capture) matchesSource(want pack.GitSource) bool {
	if want == (pack.GitSource{}) {
		return c.Version == 1 && c.Source == nil
	}
	var got struct {
		Commit string `json:"commit"`
		Entry  string `json:"entry_sha256"`
	}
	return c.Version == 2 && json.Unmarshal(c.Source, &got, json.RejectUnknownMembers(true)) == nil &&
		got.Commit == want.Commit && got.Entry == want.EntrySHA256
}

func (c capture) rows(root *safefs.Root, base string, processes map[string]bool, plan TracePlan) ([]TaskEvidence, error) {
	images := map[string]TaskImage{}
	for process, ref := range c.Images {
		if !processes[process] || !imageID.MatchString(ref) {
			return nil, errors.New("invalid recorded task image")
		}
		_, sha, _ := strings.Cut(ref, "@sha256:")
		images[process] = TaskImage{ref, sha}
	}
	if len(images) != len(processes) {
		return nil, errors.New("incomplete recorded task images")
	}
	trace, err := pack.Read(root, base+"trace.tsv", 2<<20)
	if err != nil {
		return nil, errors.New("missing Nextflow trace")
	}
	// The capture replaces the private work prefix with the attempt
	// and session identity. Never resolve a path from the trace on this host.
	rows, err := parseTrace(c.Attempt+"/"+c.Session, images, trace, c.Trace, true, false, plan.InternalImages...)
	if err != nil || len(rows) != len(c.Tasks) {
		return nil, errors.New("invalid Nextflow trace")
	}
	index, err := pack.Read(root, base+"index.bin", maxTaskRows*17)
	if err != nil || pack.Digest(index) != c.Index || checkIndex(index, rows) != nil {
		return nil, errors.New("invalid Nextflow task index")
	}
	return rows, nil
}

func (c capture) matchesTasks(rows []TaskEvidence) bool {
	for _, row := range rows {
		t := c.Tasks[row.Hash]
		if row.Status != "COMPLETED" || row.Attempt != 1 || t.ID != row.ID || t.Process != row.Process || t.Tag != row.Tag ||
			t.Exit == nil || *t.Exit != row.Exit || t.Image != row.imageRef || t.Files == nil {
			return false
		}
	}
	return true
}

func (c capture) outputs(root *safefs.Root, base string, rows []TaskEvidence, matched [][]TraceRule) (map[string][]byte, error) {
	names, err := outputNames(root, base)
	if err != nil || len(names) == 0 || len(names) > 256 {
		return nil, errors.New("invalid recorded output inventory")
	}
	remaining := map[string]bool{}
	for _, name := range names {
		remaining[name] = true
	}
	files := map[string][]byte{}
	budget := int64(16 << 20)
	for i, row := range rows {
		for name, want := range c.Tasks[row.Hash].Files {
			dest := taskDestination(matched[i], name)
			key, member := "results/"+dest, row.Hash+"/"+name
			if !remaining[member] || dest == "" || files[key] != nil {
				return nil, errors.New("output does not belong to recorded task")
			}
			delete(remaining, member)
			raw, err := readCaptured(root, base+member, want, budget)
			if err != nil {
				return nil, err
			}
			budget -= int64(len(raw))
			files[key] = raw
		}
	}
	if len(remaining) > 0 {
		return nil, errors.New("unclaimed recorded outputs")
	}
	return files, nil
}

func taskDestination(rules []TraceRule, name string) string {
	var dest string
	for _, rule := range rules {
		if ok, _ := path.Match(rule.sourcePattern(), name); ok {
			if dest != "" {
				return ""
			}
			dest = rule.destination(name)
		}
	}
	return dest
}

func readCaptured(root *safefs.Root, name string, want capturedFile, budget int64) ([]byte, error) {
	invalid := errors.New("recorded output missing or changed")
	if want.Size == nil || *want.Size < 0 || *want.Size > budget {
		return nil, invalid
	}
	fd, err := root.Read(name)
	if err != nil {
		return nil, invalid
	}
	defer func() { _ = fd.Close() }()
	info, err := fd.Stat()
	if err != nil || info.Size() != *want.Size || info.Sys().(*syscall.Stat_t).Nlink != 1 {
		return nil, invalid
	}
	raw, err := io.ReadAll(io.LimitReader(fd, *want.Size+1))
	if err != nil || int64(len(raw)) != *want.Size || pack.Digest(raw) != want.SHA {
		return nil, invalid
	}
	return raw, nil
}
