package bundle

import (
	"bytes"
	"encoding/json"
	"reflect"
	"regexp"
)

// Evidence binds the checker's actual executable and the drained engine receipt
// to the records supplied to both hooks. No private paths enter the generation.
type Evidence struct {
	Receipt   string  `json:"receipt_sha256"`
	Validator string  `json:"validator_sha256"`
	Plan      string  `json:"plan_sha256"`
	Proofs    []proof `json:"proofs"`
}

type proof struct {
	Run     string `json:"run_id"`
	Attempt string `json:"attempt_id"`
	ID      string `json:"source_artifact_id"`
	Role    string `json:"role"`
	Path    string `json:"relative_path"`
	Scope   Scope  `json:"scope"`
	File
	ValidatorID string `json:"validator_id"`
	Version     string `json:"validator_version"`
	Validator   string `json:"validator_sha256"`
	Receipt     string `json:"receipt_sha256"`
}

var sha256Hex = regexp.MustCompile(`^[a-f0-9]{64}$`)

func BindEvidence(run, attempt, receipt, validator string, plan OutputPlan, artifacts []Artifact) (Evidence, error) {
	var out Evidence
	if !identifier.MatchString(run) || !identifier.MatchString(attempt) || !sha256Hex.MatchString(receipt) || !sha256Hex.MatchString(validator) {
		return out, errEvidence
	}
	raw, err := json.Marshal(plan)
	if err != nil {
		return out, err
	}
	sum, err := digest(bytes.NewReader(raw))
	if err != nil {
		return out, err
	}
	out = Evidence{Receipt: receipt, Validator: validator, Plan: sum.SHA256}
	for _, a := range artifacts {
		out.Proofs = append(out.Proofs, proof{run, attempt, a.ID, a.Role, a.Path, a.Scope, a.File, "helixweave-sha256", "1", validator, receipt})
	}
	return out, nil
}

func verifyProofs(data []byte, h header, plan OutputPlan, artifacts []Artifact) bool {
	var sealed Evidence
	if !decodeDocument(data, &sealed) {
		return false
	}
	want, err := BindEvidence(h.Run, h.Attempt, sealed.Receipt, sealed.Validator, plan, artifacts)
	return err == nil && reflect.DeepEqual(sealed, want)
}
