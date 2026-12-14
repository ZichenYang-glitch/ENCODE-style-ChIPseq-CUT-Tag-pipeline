package pack

import (
	"bytes"
	"encoding/json"
	"maps"
	"slices"
	"strings"
	"unicode"
)

// ParameterCatalog describes upstream choices without changing the signed
// projection. Only the projection determines which fields a caller may submit.
func (a *AST) ParameterCatalog() json.RawMessage { return bytes.Clone(a.catalog) }

type parameter struct {
	Name    string   `json:"name"`
	Group   string   `json:"group"`
	Status  string   `json:"status"`
	Hidden  bool     `json:"hidden,omitempty"`
	Choices []string `json:"choices,omitempty"`
}

func (f fields) catalog(editable, locked object) []parameter {
	items := []parameter{}
	seen := map[string]bool{}
	for _, group := range f.groups {
		title, _ := group["title"].(string)
		title = strings.TrimSpace(title)
		// Keep upstream labels such as "Input/output options", never paths.
		if title == "" || strings.Contains(title, "\\") || strings.IndexFunc(title, unicode.IsControl) >= 0 ||
			strings.HasPrefix(title, "/") || strings.Contains(title, " /") || strings.Count(title, "/") > 1 {
			title = "Parameters"
		}
		props := asObject(group["properties"])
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
			if selected := asObject(f.props[name]); raw["$ref"] != nil && selected != nil {
				raw = selected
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
