package pack

import "testing"

func TestCatalogPublicAnnotations(t *testing.T) {
	for _, title := range []string{" /private", "Reference /private/ref", "local\\config", "group\nname"} {
		prop := object{"default": "/secret", "enum": []any{"standard", "/secret"}}
		f := fields{groups: []object{{"title": title, "properties": object{"option": prop}}}}
		got := f.catalog(nil, nil)
		if len(got) != 1 || got[0].Group != "Parameters" || got[0].Choices != nil || got[0].Status != "unmapped" {
			t.Fatalf("published private annotation: %+v", got)
		}
	}
}
