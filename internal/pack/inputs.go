package pack

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"regexp"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// ApprovedLock lets site tools identify an existing registration without
// compiling unrelated sources. Only Load admits the installed Pack.
func ApprovedLock(root *safefs.Root, approved string) ([]byte, error) {
	lock, err := Read(root, "pack.lock.json", MaxCompiledFile)
	if err != nil {
		return nil, err
	}
	if Digest(lock) != approved {
		return nil, errors.New("unapproved pack lock")
	}
	return lock, nil
}

// Load checks the deployment's approved lock identity and the installed
// generated contract before making a compiled snapshot available to callers.
func Load(root *safefs.Root, approved string) (*AST, error) {
	lock, e := ApprovedLock(root, approved)
	if e != nil {
		return nil, errors.New("unapproved pack lock")
	}
	return loadInstalled(root, lock)
}

// Candidate describes a locally consistent installation for comparison with
// an independent release record. Inspection never returns an executable AST.
type Candidate struct {
	ID         string `json:"pack_id"`
	Version    string `json:"version"`
	Lock       string `json:"lock_sha256"`
	Upstream   string `json:"upstream"`
	Revision   string `json:"revision"`
	Entrypoint string `json:"entrypoint"`
	ReviewOnly bool   `json:"review_only"`
}

// PreviewInstalled checks consistency for offline configuration only. Admission
// still requires Load with the independent site lock.
func PreviewInstalled(root *safefs.Root) (*AST, error) {
	lock, err := Read(root, "pack.lock.json", MaxCompiledFile)
	if err != nil {
		return nil, err
	}
	return loadInstalled(root, lock)
}

func InspectInstalled(root *safefs.Root) (*Candidate, error) {
	a, err := PreviewInstalled(root)
	if err != nil {
		return nil, err
	}
	// An input-only review copy can intentionally omit execution sources.
	if !a.ReviewOnly() {
		if err := a.CheckEntryDigest(root); err != nil {
			return nil, err
		}
	}
	return a.Candidate(), nil
}

func (a *AST) Candidate() *Candidate {
	return &Candidate{
		ID: a.ID(), Version: a.Version(), Lock: a.LockDigest(), Upstream: a.Upstream(),
		Revision: a.Revision(), Entrypoint: a.Entrypoint(), ReviewOnly: a.ReviewOnly(),
	}
}

// CheckEntryDigest verifies a directly pinned entry. Compile already measured
// the complete source tree for Git-backed Packs.
func (a *AST) CheckEntryDigest(root *safefs.Root) error {
	if a.git.Commit == "" && (a.Driver() == "custom" || a.FileOutputs()) {
		raw, err := Read(root, a.Entrypoint(), 32<<20)
		if err != nil || Digest(raw) != a.EntrySHA256() {
			return errors.New("engine entry digest mismatch")
		}
	}
	return nil
}

func loadInstalled(root *safefs.Root, lock []byte) (*AST, error) {
	a, e := compile(root, map[string]string{}, lock)
	if e != nil {
		return nil, e
	}
	projection, e := Read(root, "workbench.schema.json", MaxCompiledFile)
	if e != nil || !bytes.Equal(a.projection, projection) || !bytes.Equal(a.lock, lock) {
		return nil, errors.New("installed pack differs from lock")
	}
	return a, nil
}

func sampleOwner(row object) any {
	if id := row["sample_id"]; id != nil {
		return id
	}
	return row["sample"]
}

// SampleIDs preserves the row order of the admitted inputs, including lanes.
func SampleIDs(inputs any) []string {
	ids := []string{}
	for _, raw := range asArray(asObject(inputs)["samples"]) {
		if id, ok := sampleOwner(asObject(raw)).(string); ok {
			ids = append(ids, id)
		}
	}
	return ids
}

// The display label never becomes a disk component. A technical lane reuses
// the first token issued to the same confirmed sample.
var displayName = regexp.MustCompile(`^[A-Za-z0-9_. -]{1,255}$`)

func (a *AST) validSample(id string) bool {
	if !a.FileOutputs() {
		return ident.MatchString(id)
	}
	return displayName.MatchString(id) && strings.TrimSpace(id) != "" && id != "." && id != ".."
}

// Optional string cells use "" on the wire. Keep the editing row intact,
// but use the same missing value for validation, hooks, CSV and ownership.
func (a *AST) rowValues(raw any) object {
	row := asObject(raw)
	var values object
	for _, k := range a.optional {
		if row[k] == "" {
			if values == nil {
				values = maps.Clone(row)
			}
			delete(values, k)
		}
	}
	if values != nil {
		return values
	}
	return row
}

func (a *AST) inputValues(input object) object {
	rows := asArray(input["samples"])
	if len(rows) == 0 || len(a.optional) == 0 {
		return input
	}
	values := slices.Clone(rows)
	for i, row := range rows {
		values[i] = a.rowValues(row)
	}
	out := maps.Clone(input)
	out["samples"] = values
	return out
}

// SameInputs compares unresolved handles and all non-empty values exactly.
func (a *AST) SameInputs(left, right object) bool {
	return EqualJSON(a.inputValues(left), a.inputValues(right))
}

const (
	maxSampleRows = 2000
	sampleDigits  = 6
)

func sampleToken(n int) string { return fmt.Sprintf("s%0*d", sampleDigits, n) }

func (a *AST) tokens(rows []any) (map[string]string, []object) {
	tokens := map[string]string{}
	var owners []object
	if a.FileOutputs() {
		annotated := slices.ContainsFunc(a.decl.Outputs.Artifacts, func(r ArtifactRule) bool {
			f := a.Format(r.Profile)
			return f.Reader == "tx2gene" && len(f.Columns) == 3
		})
		for _, v := range rows {
			r := a.rowValues(v)
			id, _ := sampleOwner(r).(string)
			if tokens[id] == "" {
				tokens[id] = sampleToken(len(tokens) + 1)
				owner := object{"sample_id": id, "execution_token": tokens[id], "experiment_id": r["experiment_id"], "reference_id": r["reference_id"]}
				if annotated {
					owner["assay_protocol"] = nil
				}
				if a.tables {
					owner["paired"] = paired(r) || r["layout"] == "PE"
				}
				owners = append(owners, owner)
			}
		}
	}
	return tokens, owners
}

func (a *AST) SampleDocument(inputs any) ([]byte, error) {
	return a.PlanDocument(inputs, nil, nil)
}

// PlanDocument includes only the selectors needed by an offline verifier.
// Registration paths and unreferenced parameters stay on the control volume.
func (a *AST) PlanDocument(inputs any, references []byte, members any) ([]byte, error) {
	doc := object{"samples": SampleIDs(inputs)}
	_, owners := a.tokens(asArray(asObject(inputs)["samples"]))
	if owners != nil {
		doc["owners"] = owners
	}
	if !a.selection {
		if members != nil {
			return nil, errors.New("members require a named output plan")
		}
		return json.Marshal(doc)
	}
	config := object{}
	values := a.effective(inputs)
	for key := range a.resultIntegers {
		if values[key] == nil {
			return nil, errors.New("missing result parameter")
		}
		config[key] = values[key]
	}
	for _, rule := range a.decl.Outputs.Artifacts {
		for _, key := range rule.thresholds() {
			if values[key] == nil {
				return nil, errors.New("missing matrix threshold")
			}
			config[key] = values[key]
		}
	}
	for _, when := range a.conditions {
		for key := range when {
			if values[key] == nil {
				return nil, errors.New("missing output selector")
			}
			config[key] = values[key]
		}
	}
	closures := map[string]string{}
	labels := map[string]object{}
	if a.decl.Reference != nil {
		var refs []Reference
		if json.Unmarshal(references, &refs) != nil || len(refs) == 0 {
			return nil, errClosure
		}
		for _, ref := range refs {
			closures[ref.Version] = ref.ClosureSHA256
			labels[ref.Version] = object{"name": ref.Name, "assembly": ref.Assembly}
		}
		if a.cells["reference_id"] == nil {
			for _, o := range owners {
				o["reference_id"] = refs[0].Version
			}
		}
	}
	if members == nil {
		members = []any{}
	}
	config, err := canonicalObject(config)
	if err != nil {
		return nil, err
	}
	doc["selection"] = object{"config": config, "references": closures, "members": members}
	if a.delivery {
		doc["selection"].(object)["reference_labels"] = labels
	}
	return json.Marshal(doc)
}

func paired(row object) bool { return row["fastq_2"] != nil && row["fastq_2"] != "" }

func (a *AST) ValidateInputs(v any) error {
	if e := validate(a.workbench, v); e != nil {
		return e
	}
	reads := map[string]bool{}
	owners := map[string]object{}
	lanes := map[[3]string]bool{}
	for _, raw := range asArray(asObject(v)["samples"]) {
		row := a.rowValues(raw)
		if a.FileOutputs() || a.cells["sample"] != nil || a.cells["sample_id"] != nil {
			if sampleOwner(row) == nil || row["sample"] != nil && row["sample_id"] != nil {
				return errors.New("ambiguous sample column")
			}
		}
		for _, key := range []string{"experiment_id", "reference_id", "library_id", "lane_id", "assay", "role", "layout", "biological_replicate", "technical_replicate"} {
			if value, exists := row[key]; exists && !validIdentity(key, value) {
				return fmt.Errorf("invalid %s", key)
			}
		}
		if owner := sampleOwner(row); owner != nil {
			sample, ok := owner.(string)
			if !ok || !a.validSample(sample) {
				return errors.New("invalid sample identity")
			}
			lib, _ := row["library_id"].(string)
			lane, _ := row["lane_id"].(string)
			key := [3]string{sample, lib, lane}
			if lanes[key] {
				return fmt.Errorf("duplicate sample lane for %s", sample)
			}
			lanes[key] = true
			if old, ok := owners[sample]; ok {
				if paired(row) != paired(old) {
					return errors.New("inconsistent read layout")
				}
				if lib == "" || lane == "" || old["library_id"] == nil || old["lane_id"] == nil || old["library_id"] == "" || old["lane_id"] == "" {
					return errors.New("ambiguous sample identity")
				}
				for _, field := range []string{"assay", "experiment_id", "role", "control_sample_id", "biological_replicate", "layout", "strandedness", "condition", "group", "reference", "reference_id"} {
					if !EqualJSON(row[field], old[field]) {
						return errors.New("sample identity conflict")
					}
				}
			}
			owners[sample] = row
		}
		for _, col := range a.decl.Engine.Sheet.Paths {
			p, _ := row[col].(string)
			if p == "" {
				continue
			}
			if !ReferencePath(p) || reads[p] {
				return fmt.Errorf("invalid or reused read at %s", col)
			}
			reads[p] = true
		}
		if a.hasReadPaths() {
			r1, _ := row["fastq_1"].(string)
			r2, _ := row["fastq_2"].(string)
			if r1 == "" || row["layout"] != nil && (row["layout"] == "PE") != (r2 != "") {
				return errors.New("read layout mismatch")
			}
		} else if col, ok := a.genericPathColumn(); ok {
			if p, _ := row[col].(string); p == "" {
				return fmt.Errorf("missing file at %s", col)
			}
		}
	}
	if a.multiQC && !a.validReportOwners(asArray(asObject(v)["samples"])) {
		return errors.New("ambiguous MultiQC sample identity")
	}
	for sample, row := range owners {
		if id, ok := row["control_sample_id"].(string); ok && id != "" {
			other := owners[id]
			if sample == id || row["role"] != "treatment" || other["role"] != "control" || row["experiment_id"] == nil || other["experiment_id"] != row["experiment_id"] || other["reference_id"] != row["reference_id"] || other["layout"] != row["layout"] || paired(other) != paired(row) {
				return errors.New("invalid control relationship")
			}
		}
	}
	return nil
}
