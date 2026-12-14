package pack

import "testing"

func TestCatalogPublicAnnotations(t *testing.T) {
	for _, title := range []string{" /private", "Reference /private/ref", "Reference:/private", "../private", "local\\config", "group\nname"} {
		prop := object{"default": "/secret", "enum": []any{"standard", "/secret"}}
		f := fields{groups: []parameterGroup{{node: object{"title": title, "properties": object{"option": prop}}}}}
		got := f.catalog(nil, nil, nil)
		if len(got) != 1 || got[0].Group != "Parameters" || got[0].Choices != nil || got[0].Status != "unmapped" {
			t.Fatalf("published private annotation: %+v", got)
		}
	}
}

func TestCatalogReferenceAnnotations(t *testing.T) {
	const loc = prefix + "params.json"
	doc := object{
		"$defs":      object{"mode": object{"hidden": true, "type": "string", "enum": []any{"compact", "full"}}},
		"properties": object{"choice": object{"$ref": "#/$defs/mode"}, "other": object{"$ref": "#/$defs/mode"}},
	}
	s := &schemas{docs: map[string]object{loc: doc}}
	f, err := s.fields(doc, loc, 0, map[string]bool{"choice": true})
	if err != nil {
		t.Fatal(err)
	}
	items := f.catalog(s, f.props, nil)
	if len(items) != 2 || items[0].Status != "editable" || items[1].Status != "unmapped" {
		t.Fatal(items)
	}
	for _, item := range items {
		if !item.Hidden || len(item.Choices) != 2 {
			t.Fatal(item)
		}
	}
}
