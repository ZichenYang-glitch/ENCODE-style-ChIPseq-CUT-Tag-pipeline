package pack

import (
	"maps"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	js "github.com/santhosh-tekuri/jsonschema/v6"
)

type SampleSheetHint struct {
	Source      string   `json:"source"`
	Columns     []string `json:"columns"`
	PathColumns []string `json:"path_columns"`
}

// HintSampleSheet is advisory. Resolve only local schemas, tied to the exact
// parameter bytes copied by scaffold. An unusable hint leaves the manual path.
func HintSampleSheet(root *safefs.Root, params, digest string) *SampleSheetHint {
	r := &resources{root: root, hashes: map[string]string{}}
	s := schemas{r: r, ids: map[string]string{}, docs: map[string]object{}, compiler: js.NewCompiler()}
	s.compiler.UseLoader(&s)
	input := s.hintProperties(params, false)["input"]
	source, _ := input["schema"].(string)
	file, err := fileConstraint(input)
	if r.hashes[params] != digest || !ReferencePath(source) || err != nil || file.kind == "directory-path" || file.mime == "text/plain" {
		return nil
	}

	h := &SampleSheetHint{Source: source, PathColumns: []string{}}
	rows := s.hintProperties(source, true)
	for _, key := range slices.Sorted(maps.Keys(rows)) {
		p := rows[key]
		f, err := fileConstraint(p)
		if err != nil || f.kind == "directory-path" || f.mime != "" || p["schema"] != nil ||
			checkKey(map[string]bool{}, key) != nil || strings.Contains(key, "-") {
			continue
		}
		h.Columns = append(h.Columns, key)
		if f.kind != "" {
			h.PathColumns = append(h.PathColumns, key)
		}
	}
	if len(h.Columns) == 0 {
		return nil
	}
	return h
}

// Keep inherited visibility until after counting collisions. The compiler's
// ordinary projection flattens groups and removes hidden annotations.
func (s *schemas) hintProperties(name string, sheet bool) map[string]object {
	_, raw, err := s.native(name)
	if err != nil || raw["hidden"] == true {
		return nil
	}
	if sheet && raw["type"] == "array" {
		// A second array constraint could redefine or hide fields in items.
		if raw["allOf"] != nil || raw["$ref"] != nil {
			return nil
		}
		raw = asObject(raw["items"])
	}
	props := map[string]object{}
	seen := map[string]string{}
	// An empty key denotes the group, a named key an individual field.
	var visit func(object, string, string, int, bool) bool
	visit = func(node object, loc, key string, depth int, hidden bool) bool {
		if s.budget(depth) != nil {
			return false
		}
		if node["$ref"] != nil {
			next, base, err := s.resolve(node, loc)
			return err == nil && visit(next, base, key, depth+1, hidden)
		}
		hidden = hidden || node["hidden"] == true
		if key != "" {
			if hidden || !slices.Contains([]any{"string", "integer", "number"}, node["type"]) {
				return true
			}
			if p, err := s.project(node, loc, depth, true); err == nil {
				props[key] = p
			}
			return true
		}
		if node == nil || node["type"] != nil && node["type"] != "object" {
			return false
		}
		for _, sub := range asArray(node["allOf"]) {
			if !visit(asObject(sub), loc, "", depth+1, hidden) {
				return false
			}
		}
		for k, v := range asObject(node["properties"]) {
			if s.budget(depth+1) != nil {
				return false
			}
			id := spelling(k)
			if k == "" || !sheet && id != "input" {
				continue
			}
			if prev, ok := seen[id]; ok {
				delete(props, prev)
				continue
			}
			seen[id] = k
			if !hidden && !visit(asObject(v), loc, k, depth+1, false) {
				return false
			}
		}
		return true
	}
	if !visit(raw, prefix+name, "", 0, false) {
		return nil
	}
	return props
}
