package bundle

import (
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"maps"
	"regexp"
	"slices"
)

// TraceLock is the complete 1.4 execution document. Keep older lock readers
// independent and reject private or unrecognized fields in this one.
type TraceLock struct {
	Version    int      `json:"schema_version"`
	Run        string   `json:"run_id"`
	Attempt    string   `json:"attempt_id"`
	Generation string   `json:"generation"`
	Dictionary string   `json:"result_contract_sha256"`
	Pack       string   `json:"pack_lock_sha256"`
	Evidence   Evidence `json:"evidence"`
	Execution  struct {
		Engine    string   `json:"engine_kind"`
		Version   string   `json:"engine_version"`
		Session   string   `json:"engine_session_sha256"`
		Mode      string   `json:"executor_mode"`
		Executor  string   `json:"engine_executor"`
		Site      string   `json:"site_id"`
		Profile   string   `json:"site_profile_sha256"`
		Isolation string   `json:"isolation_level"`
		Scope     string   `json:"cleanup_scope"`
		Cleanup   string   `json:"cleanup_state"`
		Complete  bool     `json:"jobs_inventory_complete"`
		Jobs      []string `json:"external_jobs"`
		Cache     struct {
			Envelope string   `json:"envelope_sha256"`
			Parent   string   `json:"resumed_from_attempt_id"`
			Trace    string   `json:"parent_trace_sha256,omitempty"`
			Keys     []string `json:"reused_task_sha256"`
		} `json:"cache"`
	} `json:"execution"`
	Trace struct {
		Drain   string         `json:"drain_receipt_sha256"`
		SHA     string         `json:"trace_sha256"`
		Index   string         `json:"index_sha256"`
		Runtime string         `json:"runtime"`
		Images  []ProcessImage `json:"images"`
		Tasks   []Task         `json:"tasks"`
	} `json:"trace"`
}

type ProcessImage struct {
	Process string `json:"process"`
	Image   string `json:"image_sha256"`
}

type Task struct {
	ProcessImage
	ID      string   `json:"task_id"`
	Tag     string   `json:"tag"`
	Hash    string   `json:"hash"`
	Status  string   `json:"status"`
	Attempt int      `json:"attempt"`
	Exit    *int     `json:"exit"`
	Origin  string   `json:"produced_by_attempt_id"`
	Sources []string `json:"source_artifact_ids"`
}

// Exclude this invocation's task number and cache flag. The parent and
// child independently supply the bytes, complete task hash and producer.
func (l TraceLock) ReuseKey(t Task, files map[string]File) string {
	return traceDigest([]any{l.Run, l.Execution.Session, l.Execution.Cache.Envelope, l.Execution.Cache.Parent, l.Execution.Cache.Trace, t.ProcessImage, t.Tag, t.Hash, t.Origin, t.Attempt, files})
}

func traceDigest(v any) string {
	b, err := json.Marshal(v)
	if err != nil {
		return ""
	}
	return fmt.Sprintf("%x", sha256.Sum256(b))
}

// Receipt is pinned by every artifact proof before extraction and QC.
func (l TraceLock) Receipt() string {
	return traceDigest([]any{l.Version, l.Run, l.Attempt, l.Generation, l.Pack, l.Dictionary, l.Execution, l.Trace})
}

var taskHash = regexp.MustCompile(`^[0-9a-f]{32}$`)
var taskID = regexp.MustCompile(`^[1-9][0-9]{0,17}$`)

func (d dictionary) verifyTrace(data []byte, h header, p OutputPlan, artifacts []Artifact) bool {
	var l TraceLock
	if !decodeDocument(data, &l) || l.Version != 2 || l.Pack != h.Pack.Lock || !sha256Hex.MatchString(l.Pack) || l.Evidence.Receipt == "" || l.Evidence.Receipt != l.Receipt() {
		return false
	}
	e, tr := l.Execution, l.Trace
	c := e.Cache
	if e.Engine != "nextflow" || !identifier.MatchString(e.Version) || !identifier.MatchString(e.Site) ||
		e.Mode != "local" || e.Executor != "local" || e.Scope != "local_controller" || e.Cleanup != "drained" || !e.Complete ||
		e.Jobs == nil || len(e.Jobs) != 0 || e.Isolation != "subreaper_pgid" && e.Isolation != "cgroup_v2" ||
		tr.Runtime != "docker" && tr.Runtime != "apptainer" || c.Keys == nil {
		return false
	}
	for _, sum := range []string{e.Session, e.Profile, c.Envelope, tr.Drain, tr.SHA, tr.Index} {
		if !sha256Hex.MatchString(sum) {
			return false
		}
	}
	if c.Parent == "" {
		if c.Trace != "" || len(c.Keys) != 0 {
			return false
		}
	} else if !identifier.MatchString(c.Parent) || c.Parent == l.Attempt || !sha256Hex.MatchString(c.Trace) || c.Trace == tr.SHA {
		return false
	}

	images := map[string]string{}
	for _, ref := range tr.Images {
		if !sha256Hex.MatchString(ref.Image) || images[ref.Process] != "" {
			return false
		}
		images[ref.Process] = ref.Image
	}
	declared := map[string]bool{}
	for _, role := range d.Roles {
		if images[role.Process.value] == "" {
			return false
		}
		declared[role.Process.value] = true
	}
	if len(declared) != len(images) {
		return false
	}

	// Derive every task, including tasks with zero optional files. The
	// ordinary inventory check independently resolves IDs, roles and paths.
	type key = [2]string
	type ownerKey struct {
		Role  string
		Scope Scope
	}
	expected := map[key]map[string]File{}
	owners := map[ownerKey]key{}
	scopes := map[key]Scope{}
	for _, rule := range p.Tasks {
		k := key{rule.Process, rule.Tag}
		if prior, ok := scopes[k]; ok && prior != rule.Scope {
			return false
		}
		scopes[k] = rule.Scope
		expected[k] = map[string]File{}
		owners[ownerKey{rule.Role, rule.Scope}] = k
	}
	for _, a := range artifacts {
		k, ok := owners[ownerKey{a.Role, a.Scope}]
		if !ok {
			return false
		}
		expected[k][a.ID] = a.File
	}
	seen, hashes := map[string]bool{}, map[string]bool{}
	reused := []string{}
	for _, t := range tr.Tasks {
		k := key{t.Process, t.Tag}
		files := expected[k]
		if files == nil || t.Image != images[t.Process] || !taskID.MatchString(t.ID) || seen[t.ID] || !taskHash.MatchString(t.Hash) || hashes[t.Hash] || t.Exit == nil || *t.Exit != 0 || t.Attempt < 1 ||
			t.Sources == nil || !slices.Equal(t.Sources, slices.Sorted(maps.Keys(files))) {
			return false
		}
		switch t.Status {
		case "CACHED":
			if c.Parent == "" || t.Origin == l.Attempt || !identifier.MatchString(t.Origin) {
				return false
			}
			reused = append(reused, l.ReuseKey(t, files))
		case "COMPLETED":
			if t.Origin != l.Attempt {
				return false
			}
		default:
			return false
		}
		seen[t.ID], hashes[t.Hash] = true, true
		delete(expected, k)
	}
	return len(expected) == 0 && len(tr.Tasks) > 0 && slices.Equal(reused, c.Keys)
}
