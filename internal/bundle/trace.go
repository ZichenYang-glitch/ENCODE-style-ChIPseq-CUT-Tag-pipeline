package bundle

import (
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"maps"
	"regexp"
	"slices"
)

// TraceLock is the complete 1.4–1.10 execution document. Keep older lock readers
// independent and reject private or unrecognized fields in this one.
type TraceLock struct {
	Delivery   json.RawMessage `json:"delivery_sha256,omitempty"`
	Version    int             `json:"schema_version"`
	Validator  json.RawMessage `json:"table_validator_sha256,omitempty"`
	QCResult   json.RawMessage `json:"qc_hook_result_sha256,omitempty"`
	Run        string          `json:"run_id"`
	Attempt    string          `json:"attempt_id"`
	Generation string          `json:"generation"`
	Dictionary string          `json:"result_contract_sha256"`
	Pack       string          `json:"pack_lock_sha256"`
	Evidence   Evidence        `json:"evidence"`
	Execution  struct {
		Source    *SourceIdentity `json:"source,omitempty"`
		Engine    string          `json:"engine_kind"`
		Version   string          `json:"engine_version"`
		Session   string          `json:"engine_session_sha256"`
		Mode      string          `json:"executor_mode"`
		Executor  string          `json:"engine_executor"`
		Site      string          `json:"site_id"`
		Profile   string          `json:"site_profile_sha256"`
		Isolation string          `json:"isolation_level"`
		Scope     string          `json:"cleanup_scope"`
		Cleanup   string          `json:"cleanup_state"`
		Complete  bool            `json:"jobs_inventory_complete"`
		Jobs      []string        `json:"external_jobs"`
		Cache     struct {
			Envelope string   `json:"envelope_sha256"`
			Parent   string   `json:"resumed_from_attempt_id"`
			Trace    string   `json:"parent_trace_sha256,omitempty"`
			Keys     []string `json:"reused_task_sha256"`
		} `json:"cache"`
	} `json:"execution"`
	Trace struct {
		Drain       string         `json:"drain_receipt_sha256"`
		SHA         string         `json:"trace_sha256"`
		Index       string         `json:"index_sha256"`
		IndexSource string         `json:"index_source,omitempty"`
		Runtime     string         `json:"runtime"`
		Images      []ProcessImage `json:"images"`
		Tasks       []Task         `json:"tasks"`
	} `json:"trace"`
}

type ProcessImage struct {
	Process string `json:"process"`
	Image   string `json:"image_sha256"`
}

type Task struct {
	Source json.RawMessage `json:"source_sha256,omitempty"`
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
	fields := []any{l.Run, l.Execution.Session, l.Execution.Cache.Envelope, l.Execution.Cache.Parent, l.Execution.Cache.Trace, t.ProcessImage, t.Tag, t.Hash, t.Origin, t.Attempt, files}
	if l.Execution.Source != nil {
		fields = append(fields, l.Execution.Source)
	}
	return traceDigest(fields)
}

// TaskSource binds the observed task to this launch, independently of the
// manifest and the aggregate receipt. Legacy rows must omit the field.
func (l *TraceLock) TaskSource(t Task) json.RawMessage {
	if l.Execution.Source == nil {
		return nil
	}
	t.Source = nil
	raw, _ := json.Marshal(traceDigest([]any{l.Execution.Source, l.Execution.Cache.Envelope, l.Run, l.Attempt, l.Trace.Drain, l.Trace.SHA, t}))
	return raw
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
	fields := []any{l.Version, l.Run, l.Attempt, l.Generation, l.Pack, l.Dictionary, l.Execution, l.Trace}
	if l.Validator != nil {
		fields = append(fields, l.Validator)
	}
	return traceDigest(fields)
}

// DeliveryDigest is fixed after result hooks and precomputation. The
// receipt itself was already committed to each original before extraction.
func (l TraceLock) DeliveryDigest(handoff string, tracks json.RawMessage) json.RawMessage {
	raw, _ := json.Marshal(traceDigest([]any{l.Receipt(), handoff, tracks}))
	return raw
}

// HookResult binds the final QC document after the Hook has returned.
// The original receipt and table proofs are inputs to the Hook, so neither
// may incorporate the Hook's output.
func (l TraceLock) HookResult(script, qc string) json.RawMessage {
	sum := traceDigest([]any{l.Evidence.Receipt, l.Evidence.Tables, script, qc})
	raw, _ := json.Marshal(sum)
	return raw
}

var taskHash = regexp.MustCompile(`^[0-9a-f]{32}$`)
var taskID = regexp.MustCompile(`^[1-9][0-9]{0,17}$`)

func (d dictionary) verifyTrace(data []byte, h header, p OutputPlan, artifacts []Artifact, manifest Manifest) bool {
	var l TraceLock
	version := 2
	if d.tables() {
		version = 3
	}
	if d.delivery() {
		version = 4
	}
	if d.Source.present {
		version = 5
	}
	if d.Processes.present {
		version = 6
	}
	if d.InternalImages.present {
		if h.Pack.Tier != "standard" {
			return false
		}
		version = 7
	}
	if !decodeDocument(data, &l) || d.delivery() != (l.Delivery != nil) || l.Version != version || l.Pack != h.Pack.Lock || !sha256Hex.MatchString(l.Pack) || l.Evidence.Receipt == "" || l.Evidence.Receipt != l.Receipt() {
		return false
	}
	if d.delivery() && string(l.Delivery) != string(l.DeliveryDigest(manifest.Files["bundle.json"].SHA256, manifest.Tracks)) {
		return false
	}
	e, tr := l.Execution, l.Trace
	if d.Source.present && (e.Source == nil || *e.Source != *d.Source.value) {
		return false
	}
	c := e.Cache
	if d.tables() != (l.Validator != nil) || d.tables() && (string(l.Validator) != `"`+l.Evidence.Validator+`"` || d.Validation.value.Driver != e.Engine) {
		return false
	}
	if d.tables() && d.Validation.value.QCHook.present {
		hook := d.Validation.value.QCHook.value
		if h.Pack.Tier != "qualified" || string(l.QCResult) != string(l.HookResult(hook, h.Documents["qc.json"].SHA256)) {
			return false
		}
	} else if l.QCResult != nil {
		return false
	}
	if !identifier.MatchString(e.Version) || !identifier.MatchString(e.Site) ||
		e.Mode != "local" || e.Executor != "local" || e.Scope != "local_controller" || e.Cleanup != "drained" || !e.Complete ||
		e.Jobs == nil || len(e.Jobs) != 0 || e.Isolation != "subreaper_pgid" && e.Isolation != "cgroup_v2" ||
		d.traced() && tr.Runtime != "docker" && tr.Runtime != "apptainer" || c.Keys == nil {
		return false
	}
	if !d.traced() {
		return e.Engine == "custom" && sha256Hex.MatchString(e.Profile) && sha256Hex.MatchString(c.Envelope) && sha256Hex.MatchString(tr.Drain) &&
			e.Session == "" && c.Parent == "" && c.Trace == "" && len(c.Keys) == 0 && tr.SHA == "" && tr.Index == "" && tr.IndexSource == "" && tr.Images == nil && tr.Tasks == nil &&
			slices.Contains([]string{"local", "docker", "apptainer"}, tr.Runtime)
	}
	if e.Engine != "nextflow" || len(tr.Tasks) > 4096 {
		return false
	}
	// Native and trace-based indexes are mutually exclusive. Old receipts
	// must keep the exact digest of their native index.
	legacyIndex := tr.IndexSource == "" && sha256Hex.MatchString(tr.Index)
	fromTrace := tr.IndexSource == "trace" && tr.Index == ""
	if !legacyIndex && !fromTrace {
		return false
	}
	for _, sum := range []string{e.Session, e.Profile, c.Envelope, tr.Drain, tr.SHA} {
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

	declared := p.Processes
	if declared == nil { // Legacy contracts admit exactly the role selectors.
		declared = map[string]string{}
		for _, role := range d.Roles {
			declared[role.Process.value] = "output"
		}
	}
	images := map[string]string{}
	for _, ref := range tr.Images {
		if declared[ref.Process] == "" || !sha256Hex.MatchString(ref.Image) || images[ref.Process] != "" {
			return false
		}
		images[ref.Process] = ref.Image
	}
	if len(declared) != len(images) {
		return false
	}
	internal := map[string]bool{}
	for _, name := range p.InternalImages {
		internal[images[name]] = true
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
	seen, hashes, seenAux := map[string]bool{}, map[string]bool{}, map[key]bool{}
	reused := []string{}
	for _, t := range tr.Tasks {
		k := key{t.Process, t.Tag}
		files := expected[k]
		_, tagged := p.AuxiliaryOwners[p.AuxiliaryTags[t.Process]][t.Tag]
		if d.InternalImages.present && declared[t.Process] != "output" {
			// Only unbound names can choose among the approved images. Task
			// IDs and hashes distinguish rows even when their public tags agree.
			if !validProcessName(t.Process) || t.Tag != "-" || !internal[t.Image] ||
				images[t.Process] != "" && images[t.Process] != t.Image {
				return false
			}
			files = map[string]File{}
		} else if t.Image != images[t.Process] {
			return false
		} else if !seenAux[k] && (declared[t.Process] == "tagged_auxiliary" && tagged || declared[t.Process] == "auxiliary" && t.Tag == "-") {
			files = map[string]File{}
			seenAux[k] = true
		}
		if string(t.Source) != string(l.TaskSource(t)) || files == nil || !taskID.MatchString(t.ID) || seen[t.ID] || !taskHash.MatchString(t.Hash) || hashes[t.Hash] || t.Exit == nil || *t.Exit != 0 || t.Attempt < 1 ||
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
