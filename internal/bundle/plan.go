package bundle

import (
	"encoding/json"
	"fmt"
	"maps"
	"path"
	"regexp"
	"slices"
	"strings"
)

type owner struct {
	ID         string  `json:"sample_id"`
	Token      string  `json:"execution_token"`
	Experiment *string `json:"experiment_id"`
	Reference  *string `json:"reference_id"`
}

type samples struct {
	Samples []string           `json:"samples"`
	Owners  planField[[]owner] `json:"owners,omitempty"`
}

type route struct {
	Kind  string `json:"scope"`
	Owner string `json:"owner"`
	Route string `json:"route_id"`
}

type Member struct {
	route
	Role  string `json:"role"`
	Path  string `json:"relative_path"`
	ID    string `json:"-"`
	Token string `json:"-"`
}

// OutputPlan is derived from the admitted owners and dictionary, never from
// the directory entries or the order of observations returned by the engine.
type OutputPlan struct {
	Owners  []owner                      `json:"owners"`
	Routes  []route                      `json:"routes"`
	Members []Member                     `json:"expected_members"`
	byScope map[string]map[string]string // token -> display ID
}

var label = regexp.MustCompile(`^[A-Za-z0-9_. -]{1,255}$`)

func Plan(raw, data []byte) (OutputPlan, error) {
	var d dictionary
	var s samples
	if !d.decode(raw) || !decodeDocument(data, &s) {
		return OutputPlan{}, ErrInventory
	}
	return d.plan(s)
}

func (d dictionary) plan(s samples) (OutputPlan, error) {
	tokens := map[string]string{}
	p := OutputPlan{Owners: s.Owners.value, byScope: map[string]map[string]string{"run": {"": ""}, "sample": tokens, "experiment": {}}}
	if d.Version != "1.2" {
		if s.Owners.present {
			return p, ErrInventory
		}
		for _, id := range s.Samples {
			if d.Version != "1.0" && !identifier.MatchString(id) {
				return p, ErrInventory
			}
			tokens[id] = id
		}
		return p, nil
	}
	seen := map[string]bool{}
	missingExperiment := false
	for _, id := range s.Samples {
		if seen[id] {
			continue
		}
		n := len(seen)
		if n >= len(p.Owners) || !label.MatchString(id) || strings.TrimSpace(id) == "" || id == "." || id == ".." {
			return p, ErrInventory
		}
		o := p.Owners[n]
		if o.ID != id || o.Token != fmt.Sprintf("s%06d", n+1) || o.Reference != nil && !identifier.MatchString(*o.Reference) {
			return p, ErrInventory
		}
		tokens[o.Token], seen[id] = id, true
		if o.Experiment != nil {
			if !identifier.MatchString(*o.Experiment) {
				return p, ErrInventory
			}
			p.byScope["experiment"][*o.Experiment] = *o.Experiment
		} else {
			missingExperiment = true
		}
	}
	if len(seen) == 0 || len(p.Owners) != len(seen) || d.Anchors.value == nil {
		return p, ErrInventory
	}
	paths, ids := map[string]bool{}, map[string]bool{}
	routes := map[route]bool{}
	for _, role := range slices.Sorted(maps.Keys(d.Roles)) {
		r := d.Roles[role]
		if r.Witness.present && !artifactID.MatchString(r.Witness.value) {
			return p, ErrInventory
		}
		owners, glob := p.byScope[r.Scope], r.Glob.value
		if r.Scope == "experiment" && missingExperiment || len(glob) > 4095 || len(owners) == 0 || len(owners)+len(p.Members) > 4096 || r.Cardinality != "one" || !artifactID.MatchString(role) ||
			strings.Contains(glob, "{sample}") != (r.Scope == "sample") || strings.Contains(glob, "{experiment}") != (r.Scope == "experiment") {
			return p, ErrInventory
		}
		for _, token := range slices.Sorted(maps.Keys(owners)) {
			rt := route{r.Scope, owners[token], "default"}
			if !routes[rt] {
				routes[rt] = true
				p.Routes = append(p.Routes, rt)
			}
			name, id := glob, role
			if token != "" {
				name = strings.ReplaceAll(name, "{"+r.Scope+"}", token)
				id += "." + token
			}
			if paths[name] || ids[id] || !artifactID.MatchString(id) || !validOriginal(name) ||
				strings.ContainsAny(name, "*[]{}$") || strings.Count(name, "/") >= 32 || len(name) > 4095 {
				return p, ErrInventory
			}
			paths[name], ids[id] = true, true
			p.Members = append(p.Members, Member{rt, role, name, id, token})
		}
	}
	for name := range paths {
		for parent := path.Dir(name); parent != "."; parent = path.Dir(parent) {
			if paths[parent] {
				return p, ErrInventory
			}
		}
	}
	for _, anchor := range d.Anchors.value {
		if !paths[anchor] {
			return p, ErrInventory
		}
		delete(paths, anchor)
	}
	if raw, err := json.Marshal(p); err != nil || len(raw) > 16<<20 || len(p.Members) == 0 {
		return p, ErrInventory
	}
	return p, nil
}

func validOriginal(name string) bool {
	prefix, _, nested := strings.Cut(name, "/")
	return validPath(name) && !strings.ContainsAny(name, ":?#\r\n\t") && (!nested || !slices.Contains([]string{"results", "data", "tracks", "sources"}, prefix))
}
