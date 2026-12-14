package pack

import (
	"bytes"
	"encoding/json"
	"maps"
	"regexp"
	"slices"
	"strings"
)

// ParameterCatalog describes upstream choices without changing the signed
// projection. Only the projection determines which fields a caller may submit.
func (a *AST) ParameterCatalog() json.RawMessage { return bytes.Clone(a.catalog) }

type parameterGroup struct {
	node object
	loc  string
}

// Permit one slash between letters, as in the upstream "Input/output options".
var privateGroup = regexp.MustCompile(`[\p{Cc}\\]|(?:^|[^\pL])/|/(?:[^\pL]|$)|/.*/`)

type parameter struct {
	Name    string   `json:"name"`
	Group   string   `json:"group"`
	Status  string   `json:"status"`
	Hidden  bool     `json:"hidden,omitempty"`
	Choices []string `json:"choices,omitempty"`
}

func (f fields) catalog(s *schemas, editable, locked object) []parameter {
	items := []parameter{}
	seen := map[string]bool{}
	for _, group := range f.groups {
		title, _ := group.node["title"].(string)
		title = strings.TrimSpace(title)
		if title == "" || privateGroup.MatchString(title) {
			title = "Parameters"
		}
		props := asObject(group.node["properties"])
		for _, name := range slices.Sorted(maps.Keys(props)) {
			if seen[name] || !parameterName.MatchString(name) {
				continue
			}
			seen[name] = true
			raw := asObject(props[name])
			_, fixed := locked[name]
			item := parameter{Name: name, Group: title, Status: "unmapped"}
			switch {
			case editable[name] != nil:
				item.Status = "editable"
			case fixed:
				item.Status = "fixed"
			case reserved(name):
				item.Status = "managed"
			case f.props[name] != nil:
				// The only other selected fields are reference slots and flags.
				item.Status = "reference"
			}
			// The writable projection intentionally drops upstream annotations.
			loc := group.loc
			for depth := 0; raw["$ref"] != nil && depth < schemaMaxDepth; depth++ {
				next, base, err := s.resolve(raw, loc)
				if err != nil {
					break
				}
				raw, loc = next, base
			}
			item.Hidden, _ = raw["hidden"].(bool)
			// Never copy defaults, file values or arbitrary strings from a
			// non-editable property. The editor uses its own typed schema.
			for _, v := range asArray(raw["enum"]) {
				option, _ := v.(string)
				if raw["format"] != nil || !parameterName.MatchString(option) {
					item.Choices = nil
					break
				}
				item.Choices = append(item.Choices, option)
			}
			items = append(items, item)
		}
	}
	return items
}
