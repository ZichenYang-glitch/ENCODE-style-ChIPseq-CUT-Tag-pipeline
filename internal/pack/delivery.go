package pack

import (
	"errors"
	"slices"
	"strings"
)

func (a *AST) compileDelivery(contract object) error {
	d := a.decl
	mapped := len(d.Handoffs)+len(d.Tracks) > 0
	a.delivery = mapped || slices.ContainsFunc(d.Outputs.Artifacts, func(r ArtifactRule) bool {
		return r.Class != "" || r.Inventory != "" || r.OutputType != ""
	})
	if !a.delivery {
		return nil
	}
	if !a.FileOutputs() {
		return errors.New("delivery requires named outputs")
	}
	a.selection = true
	_, qcHook := a.scripts["qc"]
	a.tables = a.tables || mapped || a.Driver() == "nextflow" || qcHook
	classes := map[string][]string{}
	upstream := map[string]bool{}
	for _, rule := range d.Outputs.Artifacts {
		bytesOnly := a.Format(rule.Profile).Reader == "bytes"
		if slices.Contains(strings.Fields("primary_result qc_report track intermediate_alignment evidence private_intermediate"), rule.Role) ||
			rule.OutputType != "" && rule.Inventory == "" || rule.Class == "private_intermediate" ||
			rule.Class == "intermediate_alignment" && !bytesOnly {
			return errors.New("invalid public role mapping")
		}
		if rule.Inventory != "" || !bytesOnly {
			a.tables = true
		}
		upstream[rule.Inventory], upstream[rule.OutputType] = true, true
		classes[rule.Class] = append(classes[rule.Class], rule.Role)
	}
	profiles := []object{}
	seen := map[string]bool{}
	for _, h := range d.Handoffs {
		if seen[h.Profile] {
			return errors.New("duplicate handoff profile")
		}
		seen[h.Profile] = true
		roles := slices.Clone(h.Roles)
		for _, class := range h.Classes {
			if len(classes[class]) == 0 {
				return errors.New("handoff class has no public roles")
			}
			roles = append(roles, classes[class]...)
		}
		for _, role := range roles {
			if _, ok := a.Rule(role); !ok && (h.Required || upstream[role]) {
				return errors.New("handoff requires a declared concrete role")
			}
		}
		slices.Sort(roles)
		profiles = append(profiles, object{"profile": h.Profile, "required": h.Required, "include_roles": roles})
	}
	tracks := []object{}
	seen = map[string]bool{}
	for _, t := range d.Tracks {
		r, ok := a.Rule(t.Role)
		reader := a.Format(r.Profile).Reader
		supported := reader == "bytes" || reader == "bedpe" && t.Format == "bedpe"
		if !ok || seen[t.Role] || !supported {
			return errors.New("invalid or duplicate track source")
		}
		seen[t.Role] = true
		expected := "native"
		item := object{"source_role": t.Role, "content_format": t.Format, "converter_id": t.Converter}
		switch t.Format {
		case "bam":
			expected = "native-bai"
			if !strings.HasSuffix(r.Glob, ".bam") || r.Cardinality == "many" {
				return errors.New("expected one BAM per owner")
			}
			for _, idx := range d.Outputs.Artifacts {
				if idx.Scope != r.Scope || idx.Glob != r.Glob+".bai" && idx.Glob != strings.TrimSuffix(r.Glob, ".bam")+".bai" {
					continue
				}
				if seen[idx.Role] || item["index_role"] != nil || a.Format(idx.Profile).Reader != "bytes" || idx.Cardinality == "many" || !EqualJSON(idx.When, r.When) {
					return errors.New("ambiguous BAM index")
				}
				seen[idx.Role] = true
				item["index_role"] = idx.Role
			}
			if item["index_role"] == nil {
				return errors.New("missing BAM index rule")
			}
		case "bedpe":
			expected = "bedpe-longrange-v1"
		case "bed", "annotation":
			expected = "bed-bgzip-tabix-v1"
		}
		if t.Converter != expected {
			return errors.New("converter does not match track format")
		}
		tracks = append(tracks, item)
	}
	contract["handoffs"], contract["tracks"] = profiles, tracks
	return nil
}
