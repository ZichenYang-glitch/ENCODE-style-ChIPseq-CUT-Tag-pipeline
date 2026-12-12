package pack

import (
	"encoding/json"
	"errors"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// InputSources contains only deployment-owned roots and revisions. Drafts
// and snapshots select IDs and cannot provide their own registry.
type InputSources struct {
	Scanner    *Scanner
	root       *safefs.Root
	Reference  *Reference
	References map[string]*Reference
	stamps     map[string][]string
}

func (a *AST) Register(root *safefs.Root, single *Reference, refs []*Reference) (InputSources, error) {
	s := InputSources{root: root, References: map[string]*Reference{}, stamps: map[string][]string{}}
	if single != nil {
		if len(refs) > 0 {
			return s, errClosure
		}
		refs = []*Reference{single}
	}
	if (a.decl.Reference == nil) != (len(refs) == 0) {
		return s, errClosure
	}
	if a.cells["reference_id"] == nil && len(refs) > 0 {
		if len(refs) != 1 {
			return s, errClosure
		}
		s.Reference = refs[0]
	}
	for _, ref := range refs {
		if ref == nil || s.References[ref.Version] != nil {
			return s, errClosure
		}
		_, ids, e := a.bindReference(root, ref, nil)
		if e != nil {
			return s, e
		}
		s.References[ref.Version] = ref
		s.stamps[ref.Version] = ids
	}
	return s, nil
}

type Confirmation struct {
	Inputs     object
	Sheet      []byte
	Slots      map[string]string
	References json.RawMessage
	Digest     string
	Multiple   bool
}

// Admit resolves subject-scoped handles before applying any native
// filename constraints. No resolved path is copied back to the draft.
func (a *AST) Admit(s InputSources, wire any, bindings map[string]ScanBinding) (c Confirmation, err error) {
	inputs := asObject(wire)
	if a.Controlled() {
		// Resolve on a copy with the numbers that survive snapshot storage.
		// Legacy hook fixtures preserve their original decimal spellings.
		b, e := canonical(wire)
		if e != nil {
			return c, e
		}
		v, e := JSON(b)
		if e != nil || !EqualJSON(wire, v) {
			return c, errors.New("input cannot round-trip through canonical JSON")
		}
		inputs = a.inputValues(asObject(v))
	}
	rows := asArray(inputs["samples"])
	if len(rows) == 0 || len(rows) > 2000 {
		return c, errors.New("invalid samples")
	}

	selected := []*Reference{}
	used := map[string]bool{}
	files := map[identity]bool{}
	var root string
	for _, v := range rows {
		row := asObject(v)
		for _, col := range a.decl.Engine.Sheet.Paths {
			id, _ := row[col].(string)
			if id == "" {
				continue
			}
			b, ok := bindings[id]
			if !ok || b.Owner != sampleOwner(row) || b.Column != col || s.Scanner == nil || root != "" && b.Root != root {
				return c, errors.New("missing or ambiguous read binding")
			}
			root = b.Root
			f := AdmittedFile{s.Scanner.Roots[root], root, b.Path, b.SHA, b.Size}
			key, stamp, e := verifyFile(f, Checksum{Status: "unavailable"}, false, "")
			if e != nil || stamp != b.Stamp || files[key] {
				return c, errors.New("changed or aliased read binding")
			}
			files[key] = true
			row[col] = b.Path
		}
		if a.decl.Reference != nil {
			ref := s.Reference
			if a.cells["reference_id"] != nil {
				id, _ := row["reference_id"].(string)
				ref = s.References[id]
				if ref == nil || ref.Version != id {
					return c, errClosure
				}
			}
			if ref == nil {
				return c, errClosure
			}
			if !used[ref.Version] {
				selected = append(selected, ref)
				used[ref.Version] = true
			}
		}
	}
	if len(files) != len(bindings) {
		return c, errors.New("unused read binding")
	}
	c.Multiple = len(selected) > 1
	c.Inputs = inputs
	c.Sheet, err = a.SampleSheet(inputs)
	if err != nil {
		return c, err
	}
	var stamps []string
	if len(selected) == 0 {
		if _, err = a.parameters(inputs, nil, a.preview); err != nil {
			return c, err
		}
	}
	for _, ref := range selected {
		slots, ids, e := a.bindReference(s.root, ref, s.stamps[ref.Version])
		if e != nil {
			return c, e
		}
		if _, err = a.parameters(inputs, slots, a.preview); err != nil {
			return c, err
		}
		stamps = append(stamps, ids...)
		if len(selected) == 1 {
			c.Slots = slots
		}
	}
	c.References, err = canonical(selected)
	if err != nil {
		return c, err
	}
	if a.Controlled() {
		b, e := canonical(object{"pack": Digest(a.lock), "sheet": Digest(c.Sheet), "references": Digest(c.References), "members": stamps})
		if e != nil {
			return c, e
		}
		c.Digest = Digest(b)
	}
	return c, nil
}

func (a *AST) Controlled() bool {
	sheet := a.decl.Engine.Sheet
	return a.decl.Reference != nil || len(sheet.Paths)+len(sheet.ColumnMap)+len(sheet.Internal)+len(a.preview) > 0
}

// Only the local conformance command accepts paths in place of file handles.
// They are confined to the fixture root and go through the same admission.
func (a *AST) AdmitFixture(root *safefs.Root, single *Reference, refs []*Reference, inputs any) (Confirmation, error) {
	s, e := a.Register(root, single, refs)
	if e != nil {
		return Confirmation{}, e
	}
	s.Scanner = &Scanner{Roots: map[string]*safefs.Root{"fixture": root}}
	bindings := map[string]ScanBinding{}
	for _, v := range asArray(asObject(inputs)["samples"]) {
		for _, col := range a.decl.Engine.Sheet.Paths {
			name, _ := asObject(v)[col].(string)
			if name == "" {
				continue
			}
			if !ReferencePath(name) {
				return Confirmation{}, errors.New("invalid fixture path")
			}
			b, e := s.Scanner.stat("fixture", name)
			if e != nil {
				return Confirmation{}, e
			}
			b, e = s.Scanner.pin(b)
			if e != nil {
				return Confirmation{}, e
			}
			b.Owner, _ = sampleOwner(asObject(v)).(string)
			b.Column = col
			bindings[name] = b
		}
	}
	return a.Admit(s, inputs, bindings)
}
