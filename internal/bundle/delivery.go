package bundle

import (
	"bytes"
	"encoding/json"
	"slices"
	"strings"
)

type profileRule struct {
	Profile  string   `json:"profile"`
	Required *bool    `json:"required"`
	Roles    []string `json:"include_roles"`
}

type Handoff struct {
	Profile string   `json:"profile"`
	Status  string   `json:"status"`
	Members []string `json:"member_artifact_ids,omitempty"`
	Reasons []string `json:"reason_codes,omitempty"`
}

func (s ResultSchema) fileDelivery() bool  { return s.Version == "1.11" }
func (s ResultSchema) tableDelivery() bool { return s.Version == "1.6" || s.Version == "1.9" }

func (d dictionary) delivery() bool {
	return d.fileDelivery() || d.tableDelivery() || d.nextflowContract() && d.Validation.value != nil && d.Validation.value.Reference.present
}

type referenceLabel struct {
	Name     string `json:"name"`
	Assembly string `json:"assembly"`
}

func (s selection) validReferences() bool {
	var labels map[string]referenceLabel
	if !decodeDocument(s.Labels, &labels) || labels == nil || len(labels) != len(s.References) {
		return false
	}
	for version := range s.References {
		v := labels[version]
		if !identifier.MatchString(v.Name) || v.Assembly == "" {
			return false
		}
	}
	return true
}

func (s selection) matchesReference(raw json.RawMessage) bool {
	if len(s.References) != 1 {
		return string(raw) == "null"
	}
	var labels map[string]referenceLabel
	if !decodeDocument(s.Labels, &labels) {
		return false
	}
	for version, closure := range s.References {
		v := labels[version]
		want, _ := json.Marshal(map[string]any{"name": v.Name, "version": version, "assembly": v.Assembly, "closure_sha256": closure, "source_artifact_id": nil})
		return bytes.Equal(raw, want)
	}
	return false
}

// The offline reader has no installed Pack. Check the sealed vocabulary
// before any of its names can select a file or authorize a prune.
func (d *dictionary) validDelivery() bool {
	v := d.Validation.value
	if v != nil && (d.delivery() != v.Reference.present || d.delivery() && v.Reference.value == nil) {
		return false
	}
	classes := strings.Fields("primary_result qc_report track intermediate_alignment evidence private_intermediate")
	upstream := map[string]bool{}
	used := false
	for role, r := range d.Roles {
		if !d.delivery() {
			if r.Inventory != nil || r.OutputType != nil || r.Class != nil && string(r.Class) != "null" {
				return false
			}
			continue
		}
		if d.fileDelivery() && (r.Inventory != nil || r.OutputType != nil || r.Witness.present) {
			return false
		}
		f := d.Formats[r.Profile]
		if !artifactID.MatchString(role) || slices.Contains(classes, role) || f.Visibility != "public" || r.Class == nil {
			return false
		}
		if string(r.Class) != "null" {
			var class string
			if !decodeDocument(r.Class, &class) || !slices.Contains(classes, class) || class == "private_intermediate" || class == "intermediate_alignment" && f.Reader != "bytes" {
				return false
			}
			used = true
		}
		for _, raw := range []json.RawMessage{r.Inventory, r.OutputType} {
			var id string
			if raw != nil && (r.Inventory == nil || !decodeDocument(raw, &id) || !identifier.MatchString(id)) {
				return false
			}
			upstream[id] = true
			used = used || raw != nil
		}
	}
	if !d.delivery() {
		return true
	}
	if !decodeDocument(d.Handoffs, &d.profiles) || d.profiles == nil || len(d.profiles) > 128 ||
		!decodeDocument(d.Tracks, &d.trackRules) || d.trackRules == nil || len(d.trackRules) > 4096 {
		return false
	}
	if d.fileDelivery() && (d.Metrics == nil || len(d.Metrics)+len(d.profiles)+len(d.trackRules) != 0) {
		return false
	}
	seen := map[string]bool{}
	for _, h := range d.profiles {
		if !identifier.MatchString(h.Profile) || seen[h.Profile] || h.Required == nil || len(h.Roles) == 0 {
			return false
		}
		seen[h.Profile] = true
		for i, role := range h.Roles {
			r, local := d.Roles[role]
			if m := r.Matrix.value; d.annotated && m != nil && (!slices.Contains(h.Roles, m.Quant) || !slices.Contains(h.Roles, d.Roles[m.Quant].Mapping.value)) {
				return false
			}
			if !artifactID.MatchString(role) || slices.Contains(classes, role) || i > 0 && role <= h.Roles[i-1] || !local && (*h.Required || upstream[role]) {
				return false
			}
		}
	}
	return (used || len(d.profiles)+len(d.trackRules) > 0) && d.validTracks()
}

// Long identifiers still need a reason inside BundleHandoff's 128-byte
// grammar. Hash the complete reason so recipients can match it exactly.
func reason(code, key string) string {
	if len(code)+1+len(key) > 128 {
		key = traceDigest(key)
	}
	return code + "." + key
}

func bySource(artifacts []Artifact) map[source][]Artifact {
	files := map[source][]Artifact{}
	for _, item := range artifacts {
		k := source{item.Role, item.Scope.ID}
		files[k] = append(files[k], item)
	}
	return files
}

func (a *Analysis) deliver(d dictionary, p OutputPlan, artifacts []Artifact) error {
	a.Handoffs = []Handoff{}
	if len(d.profiles)+len(d.trackRules) == 0 {
		return nil
	}
	files := bySource(artifacts)
	active := map[string]bool{}
	for _, r := range p.fixed {
		active[r.Role] = true
	}
	for _, r := range p.globs {
		active[r.Role] = true
	}
	// Quantification is required for the union of published matrix
	// columns. Retain every observed quantification, including extras.
	quant := map[string][]string{}
	for _, m := range a.Membership {
		if role := d.Roles[m.Role].Matrix.value.Quant; role != "" {
			quant[role] = append(quant[role], m.Published...)
		}
	}
	for _, rule := range d.profiles {
		h := Handoff{Profile: rule.Profile, Status: "ready"}
		for _, role := range rule.Roles {
			r, local := d.Roles[role]
			if !local {
				h.Reasons = append(h.Reasons, reason("MISSING_ROLE", role))
				continue
			}
			if !active[role] {
				continue
			}
			owners := p.byScope[r.Scope]
			for token, owner := range owners {
				items := files[source{role, owner}]
				if len(items) == 0 {
					if ids, linked := quant[role]; linked && !slices.Contains(ids, owner) {
						continue
					}
					code := reason("MISSING_ROLE", role)
					if token != "" {
						code = reason("MISSING_OWNER", role+"."+token)
					}
					h.Reasons = append(h.Reasons, code)
				}
				for _, item := range items {
					h.Members = append(h.Members, item.ID)
				}
			}
		}
		if len(h.Members)+len(h.Reasons) == 0 {
			h.Reasons = []string{"NO_APPLICABLE_MEMBERS"}
		}
		if len(h.Reasons) > 0 {
			if *rule.Required {
				return ErrInventory
			}
			h.Members, h.Status = nil, "blocked"
			slices.Sort(h.Reasons)
		}
		slices.Sort(h.Members)
		a.Handoffs = append(a.Handoffs, h)
	}
	return a.planTracks(d, artifacts, files)
}

// Eligibility comes from the generation's own dictionary. All tables,
// including the independent witnesses needed to recheck QC, are retained.
func (d dictionary) prunable(role string) bool {
	r := d.Roles[role]
	if d.delivery() {
		if string(r.Class) != `"intermediate_alignment"` || d.Formats[r.Profile].Reader != "bytes" {
			return false
		}
		for _, t := range d.trackRules {
			// A classification cannot turn a self-indexed original or
			// display source into an intermediate alignment.
			if t.Role == role && t.Format != "bam" {
				return false
			}
		}
		return true
	}
	if d.tables() {
		return d.Formats[r.Profile].Reader == "bytes"
	}
	for k, v := range d.Roles {
		if v.Witness.present && (k == role || v.Witness.value == role) {
			return false
		}
	}
	return true
}
