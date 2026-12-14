package bundle

import (
	"bytes"
	"crypto/sha256"
	"encoding/json"
	"fmt"
	"maps"
	"reflect"
	"regexp"
	"slices"
)

// Evidence binds the checker's actual executable and the drained engine receipt
// to the records supplied to both hooks. No private paths enter the generation.
type Evidence struct {
	Receipt   string          `json:"receipt_sha256"`
	Validator string          `json:"validator_sha256"`
	Plan      string          `json:"plan_sha256"`
	Frozen    json.RawMessage `json:"frozen_plan,omitempty"`
	Tables    json.RawMessage `json:"tables_sha256,omitempty"`
	Proofs    []proof         `json:"proofs"`
}

type proof struct {
	Run     string `json:"run_id"`
	Attempt string `json:"attempt_id"`
	ID      string `json:"source_artifact_id"`
	Role    string `json:"role"`
	Path    string `json:"relative_path"`
	Scope   Scope  `json:"scope"`
	File
	ValidatorID string          `json:"validator_id"`
	Version     string          `json:"validator_version"`
	Validator   string          `json:"validator_sha256"`
	Receipt     string          `json:"receipt_sha256"`
	Result      json.RawMessage `json:"format_result,omitempty"`
}

var sha256Hex = regexp.MustCompile(`^[a-f0-9]{64}$`)

func BindEvidence(run, attempt, receipt, validator string, plan OutputPlan, artifacts []Artifact) (Evidence, error) {
	return (Analysis{}).Bind(run, attempt, receipt, validator, plan, artifacts)
}

// Bind commits the bounded findings to the exact plan, receipt and files.
// The offline reader derives them again before comparing the proof set.
func (a Analysis) Bind(run, attempt, receipt, validator string, plan OutputPlan, artifacts []Artifact) (Evidence, error) {
	var out Evidence
	if !identifier.MatchString(run) || !identifier.MatchString(attempt) || !sha256Hex.MatchString(receipt) || !sha256Hex.MatchString(validator) {
		return out, errEvidence
	}
	var snapshot any = plan
	if sel := plan.selection; sel != nil {
		raw, err := json.Marshal(sel)
		if err != nil {
			return out, err
		}
		refs := []map[string]string{}
		for _, id := range slices.Sorted(maps.Keys(sel.References)) {
			refs = append(refs, map[string]string{"reference_id": id, "closure_sha256": sel.References[id]})
		}
		snapshot = struct {
			OutputPlan
			Selection  string              `json:"selection_sha256"`
			References []map[string]string `json:"references"`
		}{plan, fmt.Sprintf("%x", sha256.Sum256(raw)), refs}
	}
	raw, err := json.Marshal(snapshot)
	if err != nil {
		return out, err
	}
	sum, err := digest(bytes.NewReader(raw))
	if err != nil {
		return out, err
	}
	out = Evidence{Receipt: receipt, Validator: validator, Plan: sum.SHA256}
	if plan.selection != nil {
		out.Frozen = raw
	}
	for _, item := range artifacts {
		pr := proof{run, attempt, item.ID, item.Role, item.Path, item.Scope, item.File, "helixweave-sha256", "1", validator, receipt, nil}
		if check, ok := a.checks[item.ID]; ok {
			pr.ValidatorID, pr.Version = TableValidator, TableVersion
			pr.Result, err = json.Marshal(check)
			if err != nil {
				return out, err
			}
		}
		out.Proofs = append(out.Proofs, pr)
	}
	if a.checks != nil {
		out.Tables, err = json.Marshal(traceDigest([]any{a.contract, out.Plan, out.Proofs, a.Membership, a.details, a.Metrics}))
		if err != nil {
			return out, err
		}
	}
	return out, nil
}

func verifyProofs(data []byte, h header, plan OutputPlan, artifacts []Artifact) bool {
	return (Analysis{}).verifyProofs(data, h, plan, artifacts)
}
func (a Analysis) verifyProofs(data []byte, h header, plan OutputPlan, artifacts []Artifact) bool {
	if sel := plan.selection; sel != nil {
		if len(sel.References) == 1 {
			var ref struct {
				Version string `json:"version"`
				Closure string `json:"closure_sha256"`
			}
			if json.Unmarshal(h.Reference, &ref) != nil || ref.Closure == "" || sel.References[ref.Version] != ref.Closure {
				return false
			}
		} else if string(h.Reference) != "null" {
			return false
		}
	}
	var sealed Evidence
	if len(data) > 16<<20 || !decodeDocument(data, &sealed) {
		return false
	}
	want, err := a.Bind(h.Run, h.Attempt, sealed.Receipt, sealed.Validator, plan, artifacts)
	return err == nil && reflect.DeepEqual(sealed, want)
}
