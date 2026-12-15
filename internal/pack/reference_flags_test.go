package pack

import (
	"bytes"
	"maps"
	"slices"
	"strings"
	"testing"
)

func TestReferenceFlags(t *testing.T) {
	dir, root := fixture(t)
	base := strings.Replace(fixtureText(t, dir, "workflow.yaml"), "reference: null", `reference:
  contract: ref
  bind_params: {data: resource, second: helper}
  bind_flags:
    origin: {slot: data, param: enabled, true_value: first, false_value: second}`, 1)
	schema := `{"$schema":"` + draft + `","properties":{"unit":{"type":"string"},"resource":{"type":"string","format":"file-path"},"helper":{"type":"string"},"enabled":{"type":"boolean"}}}`
	for name, change := range map[string][2]string{
		"untyped-file": {"slot: data", "slot: second"},
		"column":       {"origin:", "fragments:"},
		"alias":        {"origin:", "En_abled:"},
		"file-slot":    {"origin:", "data:"},
		"not-bool":     {`"type":"boolean"`, `"type":"string"`},
		"constant":     {`"type":"boolean"`, `"type":"boolean","const":true`},
		"directory":    {"file-path", "directory-path"},
		"unknown":      {"param: enabled", "param: unknown"},
		"both":         {"false_value: second", "false_value: first"},
		"missing":      {", false_value: second", ""},
		"duplicate":    {"false_value: second", "false_value: second, false_value: first"},
	} {
		t.Run(name, func(t *testing.T) {
			put(t, dir, "workflow.yaml", []byte(strings.Replace(base, change[0], change[1], 1)))
			put(t, dir, "upstream/params.json", []byte(strings.Replace(schema, change[0], change[1], 1)))
			if _, err := Compile(root); err == nil {
				t.Fatal("invalid flag declaration accepted")
			}
		})
	}
	put(t, dir, "workflow.yaml", []byte(base))
	put(t, dir, "upstream/params.json", []byte(schema))
	a, err := Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	ref := Reference{Name: "fixture", Version: "v1", Assembly: "test", Contract: "ref"}
	for _, slot := range []string{"data", "second"} {
		put(t, dir, slot, []byte(slot))
		ref.Members = append(ref.Members, ReferenceMember{Slot: slot, Path: slot, SHA: Digest([]byte(slot)), Size: int64(len(slot))})
	}
	seal := func(r *Reference) {
		raw, err := canonical(r.Members)
		if err != nil {
			t.Fatal(err)
		}
		r.ClosureSHA256 = Digest(raw)
	}
	ref.Members[0].Metadata = map[string]string{"origin": "first"}
	seal(&ref)
	prepared, err := a.PrepareReference(root, ref.Name, ref.Version, ref.Assembly,
		map[string]string{"second": "second", "data": "data"}, map[string]string{"origin": "first"})
	if err != nil || prepared.ClosureSHA256 != ref.ClosureSHA256 {
		t.Fatal("prepared members differ from the hand-written declaration", prepared, err)
	}
	for name, edit := range map[string]func([]ReferenceMember){
		"absent":       func(m []ReferenceMember) { m[0].Metadata = nil },
		"unsupported":  func(m []ReferenceMember) { m[0].Metadata["origin"] = "FIRST" },
		"empty":        func(m []ReferenceMember) { m[0].Metadata["origin"] = "" },
		"foreign":      func(m []ReferenceMember) { m[0].Metadata["enabled"] = "true" },
		"wrong-member": func(m []ReferenceMember) { m[1].Metadata, m[0].Metadata = m[0].Metadata, nil },
		"conflicting":  func(m []ReferenceMember) { m[1].Metadata = map[string]string{"origin": "second"} },
	} {
		t.Run(name, func(t *testing.T) {
			bad := ref
			bad.Members = slices.Clone(ref.Members)
			bad.Members[0].Metadata = maps.Clone(ref.Members[0].Metadata)
			edit(bad.Members)
			seal(&bad)
			if _, err := a.Register(root, &bad, nil); err == nil {
				t.Fatal("accepted invalid metadata even with matching manifest hash")
			}
		})
	}
	input := object{"samples": []any{object{"sample": "S", "fragments": 1}}, "config": object{}, "options": object{}}
	sources, err := a.Register(root, &ref, nil)
	if err != nil {
		t.Fatal(err)
	}
	c, err := a.Admit(sources, input, nil)
	if err != nil || !bytes.Contains(c.References, []byte(`"derived_params":{"enabled":true}`)) {
		t.Fatal("missing derived evidence", err)
	}
	for _, value := range []any{nil, false, "unknown"} {
		bad := maps.Clone(c.Slots)
		bad["origin"] = value
		if _, err := a.Parameters(input, bad, nil); err == nil {
			t.Fatalf("invalid flag source %v", value)
		}
	}
	if _, err := a.Parameters(input, c.Slots, object{"enabled": "false"}); err == nil {
		t.Fatal("unexpected engine override")
	}
	ref.Members[0].Metadata["origin"] = "second"
	if _, err := a.Register(root, &ref, nil); err == nil {
		t.Fatal("metadata change accepted with old digest")
	}
	seal(&ref)
	if _, err := a.Admit(sources, input, nil); err == nil {
		t.Fatal("mutated registered closure accepted")
	}
	fresh, err := a.Register(root, &ref, nil)
	if err != nil {
		t.Fatal(err)
	}
	changed, err := a.Admit(fresh, input, nil)
	if err != nil || changed.Digest == c.Digest || !bytes.Contains(changed.References, []byte(`"derived_params":{"enabled":false}`)) {
		t.Fatal("same file bytes masked changed metadata", err)
	}
}
