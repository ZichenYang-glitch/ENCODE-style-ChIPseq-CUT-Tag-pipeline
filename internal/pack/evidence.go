package pack

import (
	"cmp"
	"errors"
	"fmt"
	"math/big"
	"strings"
)

type EvidenceSource struct {
	ID         string `json:"artifact_id"`
	Role       string `json:"output_type"`
	Path       string `json:"relative_path"`
	Size       int64  `json:"size"`
	SHA        string `json:"sha256"`
	Sample     string `json:"-"`
	Experiment string `json:"-"`
	Token      string `json:"-"`
}

func (s EvidenceSource) PathOwner() string { return cmp.Or(s.Token, s.Sample, s.Experiment) }

// DefaultSource binds an engine anchor to its declared run role. A role
// outside the ArtifactID grammar needs an explicit site binding.
func (a *AST) DefaultSource(name string) (EvidenceSource, bool) {
	for _, r := range a.decl.Outputs.Artifacts {
		if r.Scope == "run" && a.Matches(r.Role, name, "") && a.Anchored(name) && ValidArtifactID(r.Role) {
			return EvidenceSource{ID: r.Role, Role: r.Role, Path: name}, true
		}
	}
	return EvidenceSource{}, false
}

// CheckEvidence binds schema-validated claims to declared artifact roles and metric domains.
func (a *AST) CheckEvidence(verb string, sources []EvidenceSource, o map[string]any) error {
	byPath, byID := map[string]EvidenceSource{}, map[string]EvidenceSource{}
	for _, s := range sources {
		byPath["results/"+s.Path] = s
		byID[s.ID] = s
	}
	if verb == "extract" {
		for _, raw := range asArray(o["artifacts"]) {
			r := asObject(raw)
			p := r["relative_path"].(string)
			s, ok := byPath[p]
			if !ok || r["output_type"] != s.Role || r["mime_type"] != a.MIME(s.Role) {
				return errors.New("unbound candidate artifact")
			}
			delete(byPath, p)
		}
		if len(byPath) != 0 {
			return errors.New("incomplete artifact inventory")
		}
		return nil
	}
	seen := map[[3]string]bool{}
	for _, raw := range asArray(o["metrics"]) {
		r := asObject(raw)
		s, ok := byID[r["source_artifact_id"].(string)]
		m, declared := a.dictionary.Metrics[r["name"].(string)]
		if !ok || !declared || m.Role != s.Role || m.Scope != r["scope"] || m.Unit != r["unit"] {
			return errors.New("unbound metric")
		}
		sample, _ := r["sample_id"].(string)
		exp, _ := r["experiment_id"].(string)
		role, _ := a.Rule(s.Role)
		if (m.Scope == "sample") != (sample != "") || (m.Scope == "experiment") != (exp != "") ||
			role.Witness == "" && m.Records == "" && (sample != s.Sample || exp != s.Experiment) {
			return errors.New("metric scope conflict")
		}
		key := [3]string{r["name"].(string), sample, exp}
		if seen[key] {
			return errors.New("duplicate metric")
		}
		seen[key] = true
		dec := r["value"].(string)
		v, ok := new(big.Rat).SetString(dec)
		if !ok || dec == "-0" || strings.Contains(dec, ".") && strings.HasSuffix(dec, "0") || m.Unit == "count" && (!v.IsInt() || v.Sign() < 0) || m.Unit == "fraction" && (v.Sign() < 0 || v.Cmp(big.NewRat(1, 1)) > 0) {
			return fmt.Errorf("noncanonical or out-of-domain %s", m.Unit)
		}
	}
	return nil
}

// Extract builds the default response from authenticated candidates. A second
// matching rule would make even an otherwise valid Hook claim ambiguous.
func (a *AST) Extract(sources []EvidenceSource) (object, error) {
	artifacts := make([]any, 0, len(sources))
	paths := map[string]bool{}
	for _, s := range sources {
		if !ValidArtifactID(s.ID) || paths[s.Path] || !a.Matches(s.Role, s.Path, s.PathOwner()) {
			return nil, errors.New("invalid output claim")
		}
		// Named outputs already have one exact path per plan member.
		if !a.FileOutputs() {
			for _, r := range a.decl.Outputs.Artifacts {
				if r.Role != s.Role && a.Matches(r.Role, s.Path, s.PathOwner()) {
					return nil, errors.New("ambiguous output")
				}
			}
		}
		paths[s.Path] = true
		artifacts = append(artifacts, object{"output_type": s.Role, "relative_path": "results/" + s.Path, "mime_type": a.MIME(s.Role)})
	}
	for _, name := range a.decl.Outputs.Anchors {
		if !paths[name] {
			return nil, errors.New("required anchor missing")
		}
	}
	return object{"artifacts": artifacts}, nil
}
