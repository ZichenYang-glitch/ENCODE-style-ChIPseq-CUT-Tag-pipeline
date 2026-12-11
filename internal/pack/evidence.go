package pack

import (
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
		return nil
	}
	seen := map[[3]string]bool{}
	for _, raw := range asArray(o["metrics"]) {
		r := asObject(raw)
		s, ok := byID[r["source_artifact_id"].(string)]
		m, declared := a.Metric(r["name"].(string))
		if !ok || !declared || m.Role != s.Role || m.Scope != r["scope"] || m.Unit != r["unit"] {
			return errors.New("unbound metric")
		}
		sample, _ := r["sample_id"].(string)
		exp, _ := r["experiment_id"].(string)
		if (m.Scope == "sample") != (sample != "") || (m.Scope == "experiment") != (exp != "") || sample != "" && sample != s.Sample || exp != "" && exp != s.Experiment {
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
