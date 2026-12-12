package pack

import (
	"bytes"
	"errors"
	"fmt"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Load checks the deployment's approved lock identity and the installed
// generated contract before making a compiled snapshot available to callers.
func Load(root *safefs.Root, approved string) (*AST, error) {
	lock, e := Read(root, "pack.lock.json", 2<<20)
	if e != nil || Digest(lock) != approved {
		return nil, errors.New("unapproved pack lock")
	}
	a, e := Compile(root)
	if e != nil {
		return nil, e
	}
	projection, e := Read(root, "workbench.schema.json", 2<<20)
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

func (a *AST) ValidateInputs(v any) error {
	if e := validate(a.workbench, v); e != nil {
		return e
	}
	reads := map[string]bool{}
	owners := map[string]object{}
	lanes := map[[3]string]bool{}
	for _, raw := range asArray(asObject(v)["samples"]) {
		row := asObject(raw)
		if owner := sampleOwner(row); owner != nil {
			sample, ok := owner.(string)
			if !ok || !ident.MatchString(sample) {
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
				if lib == "" || lane == "" || old["library_id"] == nil || old["lane_id"] == nil || old["library_id"] == "" || old["lane_id"] == "" {
					return errors.New("ambiguous sample identity")
				}
				for _, field := range []string{"assay", "experiment_id", "role", "control_sample_id", "biological_replicate", "layout", "strandedness", "condition", "group", "reference"} {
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
		if layout := row["layout"]; layout == "PE" || layout == "SE" {
			r1, _ := row["fastq_1"].(string)
			r2, _ := row["fastq_2"].(string)
			if r1 == "" || (layout == "PE") != (r2 != "") {
				return errors.New("read layout mismatch")
			}
		}
	}
	for sample, row := range owners {
		if id, ok := row["control_sample_id"].(string); ok && id != "" {
			other := owners[id]
			if sample == id || row["role"] != "treatment" || other["role"] != "control" || row["experiment_id"] == nil || other["experiment_id"] != row["experiment_id"] {
				return errors.New("invalid control relationship")
			}
		}
	}
	return nil
}
