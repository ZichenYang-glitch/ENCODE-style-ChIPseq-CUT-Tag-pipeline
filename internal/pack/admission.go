package pack

import (
	"encoding/json"
	"errors"
	"maps"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// InputSources contains only deployment-owned roots and revisions. Drafts
// and snapshots select IDs and cannot provide their own registry.
type InputSources struct {
	Scanner    *Scanner
	Engine     map[string]any
	root       *safefs.Root
	Reference  *Reference
	References map[string]*Reference
	registered map[string]registration
}

// ErrMixedReferenceFlags reports conflicting revisions for run-wide flags.
var ErrMixedReferenceFlags = errors.New("reference flags require a single revision")

type registration struct {
	ref     *Reference
	closure string
	stamps  []memberStamp
}

// ReferenceCandidate is a declaration match, not an admitted revision.
type ReferenceCandidate struct {
	Name     string `json:"name"`
	Revision string `json:"revision"`
}

// ReferenceRegistry shares verified member stamps during serial site startup.
// The deployment owns the root and must keep its reference declarations immutable.
type ReferenceRegistry struct {
	root     *safefs.Root
	versions []string
	refs     map[string]registration
	verified map[string]memberStamp // Root-relative path, only for this load.
}

// NewReferenceRegistry checks the site's revision IDs. Register verifies the
// selected files against each Pack's own contract.
func NewReferenceRegistry(root *safefs.Root, single *Reference, refs []*Reference) (*ReferenceRegistry, error) {
	if (single != nil || len(refs) > 0) && (root == nil || root.Role() != safefs.Reference) {
		return nil, errClosure
	}
	return indexReferences(root, single, refs)
}

// Indexing the declarations is also possible before a volume is mounted.
func indexReferences(root *safefs.Root, single *Reference, refs []*Reference) (*ReferenceRegistry, error) {
	if single != nil {
		if len(refs) > 0 {
			return nil, errClosure
		}
		refs = []*Reference{single}
	}
	r := &ReferenceRegistry{root: root, refs: make(map[string]registration, len(refs))}
	for _, ref := range refs {
		if ref == nil || !ident.MatchString(ref.Version) || r.refs[ref.Version].ref != nil {
			return nil, errClosure
		}
		r.versions = append(r.versions, ref.Version)
		r.refs[ref.Version] = registration{ref: ref, closure: ref.ClosureSHA256}
	}
	return r, nil
}

// ReferenceCandidates lists matching declarations and returns the requested
// match without opening files. Register still owns content verification.
func (a *AST) ReferenceCandidates(single *Reference, refs []*Reference, requested string) ([]ReferenceCandidate, *Reference, error) {
	r, err := indexReferences(nil, single, refs)
	if err != nil {
		return nil, nil, err
	}
	var selected *Reference
	matches := []ReferenceCandidate{}
	for _, id := range r.versions {
		ref := r.refs[id].ref
		if _, err := a.declaredSlots(ref); err == nil {
			matches = append(matches, ReferenceCandidate{Name: ref.Name, Revision: id})
			if id == requested {
				selected = ref
			}
		}
	}
	return matches, selected, nil
}

// Registered lists each selected revision once, in deployment order.
func (r *ReferenceRegistry) Registered() []*Reference {
	var refs []*Reference
	for _, id := range r.versions {
		if reg := r.refs[id]; len(reg.stamps) != 0 {
			refs = append(refs, reg.ref)
		}
	}
	return refs
}

func (a *AST) Register(root *safefs.Root, single *Reference, refs []*Reference) (InputSources, error) {
	r, err := NewReferenceRegistry(root, single, refs)
	if err != nil {
		return InputSources{}, err
	}
	return r.Register(a, nil)
}

// ReferenceReady requires a verified grant for a Pack declaring a reference.
func (a *AST) ReferenceReady(s InputSources) bool {
	return a.decl.Reference == nil || len(s.registered) > 0
}

// Register exposes only the requested revisions. Nil selects all revisions
// in deployment order. An explicit empty slice permits drafting without a grant.
func (r *ReferenceRegistry) Register(a *AST, versions []string) (InputSources, error) {
	if versions == nil {
		versions = r.versions
		if a != nil && a.decl.Reference != nil && len(versions) == 0 {
			return InputSources{}, errors.New("no reference revision selected. Set ReferenceRevisions to the required Version IDs from Reference or References")
		}
	}
	if a == nil || a.decl.Reference == nil && len(versions) > 0 {
		return InputSources{}, errClosure
	}
	single := a.cells["reference_id"] == nil
	if single && len(versions) > 1 {
		return InputSources{}, errClosure
	}
	s := InputSources{root: r.root, References: map[string]*Reference{}, registered: map[string]registration{}}
	for _, id := range versions {
		reg := r.refs[id]
		ref := reg.ref
		if ref == nil || ref.Version != id || ref.ClosureSHA256 != reg.closure || s.References[id] != nil {
			return InputSources{}, errClosure
		}
		_, stamps, e := a.bindReference(r.root, ref, nil, r.verified)
		if e != nil {
			return InputSources{}, e
		}
		// Share content checks only after this revision's entire closure passed.
		if r.verified == nil {
			r.verified = make(map[string]memberStamp, len(stamps))
		}
		for i, m := range ref.Members {
			r.verified[m.Path] = stamps[i]
		}
		if single {
			s.Reference = ref
		}
		reg.stamps = stamps
		s.References[id] = ref
		s.registered[id] = reg
	}
	maps.Copy(r.refs, s.registered)
	return s, nil
}

type Confirmation struct {
	Inputs     object
	Sheet      []byte
	Slots      map[string]any
	References json.RawMessage
	Digest     string
	Files      []LaunchFile `json:"-"`
}

// LaunchFile borrows the site's open root. Only the controller consumes it.
type LaunchFile struct {
	AdmittedFile
	Stamp string
	Slot  ReferenceSlot // preserve directory and prefix boundaries across roots
}

// Derived parameters are evidence, never an alternative registry input.
type confirmedReference struct {
	*Reference
	Derived object `json:"derived_params,omitempty"`
}

// Admit resolves subject-scoped handles before applying any native
// filename constraints. No resolved path is copied back to the draft.
func (a *AST) Admit(s InputSources, wire any, bindings map[string]ScanBinding) (Confirmation, error) {
	return a.admit(s, wire, bindings, false)
}

// ReopenReserved is only for an already admitted and reserved snapshot.
// The runner checks the pinned digest while streaming into the work cache.
func (a *AST) ReopenReserved(s InputSources, wire any, bindings map[string]ScanBinding) (Confirmation, error) {
	return a.admit(s, wire, bindings, true)
}

func (a *AST) admit(s InputSources, wire any, bindings map[string]ScanBinding, reserved bool) (c Confirmation, err error) {
	inputs := asObject(wire)
	if a.Controlled() {
		// Resolve on a copy with the numbers that survive snapshot storage.
		// Legacy hook fixtures preserve their original decimal spellings.
		v, e := canonicalObject(wire)
		if e != nil {
			return c, e
		}
		inputs = a.inputValues(v)
	}
	rows := asArray(inputs["samples"])
	if len(rows) == 0 || len(rows) > maxSampleRows {
		return c, errors.New("invalid samples")
	}

	selected := []confirmedReference{}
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
			var pinned string
			if reserved {
				pinned = b.Stamp + ":" + b.SHA
			}
			key, stamp, e := verifyFile(f, Checksum{Status: "unavailable"}, false, pinned)
			if e != nil || stamp != b.Stamp || files[key] {
				return c, errors.New("changed or aliased read binding")
			}
			files[key] = true
			c.Files = append(c.Files, LaunchFile{AdmittedFile: f, Stamp: stamp})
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
				if len(selected) != 0 && len(a.decl.Reference.Flags) != 0 {
					return c, ErrMixedReferenceFlags
				}
				selected = append(selected, confirmedReference{Reference: ref})
				used[ref.Version] = true
			}
		}
	}
	if len(files) != len(bindings) {
		return c, errors.New("unused read binding")
	}
	c.Inputs = inputs
	c.Sheet, err = a.SampleSheet(inputs)
	if err != nil {
		return c, err
	}
	var stamps []string
	byVersion := map[string]map[string]string{}
	for _, ref := range selected {
		prior, ok := s.registered[ref.Version]
		if !ok || prior.closure != ref.ClosureSHA256 {
			return c, errClosure
		}
		slots, members, e := a.bindReference(s.root, ref.Reference, prior.stamps, nil)
		if e != nil {
			return c, e
		}
		byVersion[ref.Version] = slots
		for n, member := range members {
			stamps = append(stamps, member.value)
			m := ref.Members[n]
			f := AdmittedFile{Root: s.root, Path: m.Path, SHA256: m.SHA, Size: m.Size}
			c.Files = append(c.Files, LaunchFile{AdmittedFile: f, Stamp: strings.TrimSuffix(member.value, ":"+m.SHA), Slot: ref.Slots[m.Slot]})
		}
	}
	// Keep row order (including lanes) rather than registry or map order.
	// Scalar slots validate each selected version during confirmation, but
	// there is no single executable value for a mixed table.
	c.Slots = object{}
	var scalar []string
	if ref := a.decl.Reference; ref != nil {
		for field := range ref.Flags {
			scalar = append(scalar, field)
		}
	}
	for slot, f := range a.formats {
		if !f.perRow {
			scalar = append(scalar, slot)
			continue
		}
		values := make([]string, len(rows))
		for i, row := range rows {
			version, _ := asObject(row)["reference_id"].(string)
			values[i] = byVersion[version][slot]
		}
		c.Slots[slot] = values
	}
	engine := s.Engine
	if engine == nil {
		// Input-only validation may lack a deployment. Never mix these
		// placeholders into an approved set of native engine arguments.
		engine = a.preview
	}
	for i := range max(1, len(selected)) {
		for _, slot := range scalar {
			c.Slots[slot] = byVersion[selected[i].Version][slot]
		}
		params, e := a.parameters(inputs, c.Slots, engine)
		if e != nil {
			return c, e
		}
		if ref := a.decl.Reference; ref != nil && len(ref.Flags) != 0 {
			selected[i].Derived = object{}
			for _, flag := range ref.Flags {
				selected[i].Derived[flag.Param] = params[flag.Param]
			}
		}
		if len(scalar) == 0 {
			break
		}
	}
	if len(selected) > 1 && len(scalar) > 0 {
		c.Slots = nil
	}
	c.References, err = canonical(selected)
	if err != nil {
		return c, err
	}
	if a.Controlled() {
		bound := object{"pack": a.LockDigest(), "sheet": Digest(c.Sheet), "references": Digest(c.References), "members": stamps}
		if len(s.Engine) > 0 {
			bound["engine"] = s.Engine
		}
		b, e := canonical(bound)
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

// FixtureInput keeps the hashes pinned by the same scan that admitted the
// rows. Unlike a live snapshot, a copy of a fixture has different inodes.
type FixtureInput struct {
	Confirmation
	reads map[string]string
}

func (f FixtureInput) RecordingDigest(a *AST, id string, files map[string][]byte, members any) (string, error) {
	plan := map[string]string{}
	for name, raw := range files {
		plan[name] = Digest(raw)
	}
	b, err := canonical(object{"case_id": id, "pack": a.LockDigest(), "inputs": f.Inputs,
		"references": f.References, "reads": f.reads, "plan": plan, "members": members})
	return Digest(b), err
}

// Only the local conformance command accepts paths in place of file handles.
// They are confined to the fixture root and go through the same admission.
func (a *AST) AdmitFixture(root *safefs.Root, single *Reference, refs []*Reference, inputs any, engine map[string]any) (FixtureInput, error) {
	s, e := a.Register(root, single, refs)
	if e != nil {
		return FixtureInput{}, e
	}
	s.Engine = engine
	s.Scanner = &Scanner{Roots: map[string]*safefs.Root{"fixture": root}}
	bindings := map[string]ScanBinding{}
	reads := map[string]string{}
	for _, v := range asArray(asObject(inputs)["samples"]) {
		for _, col := range a.decl.Engine.Sheet.Paths {
			name, _ := asObject(v)[col].(string)
			if name == "" {
				continue
			}
			if !ReferencePath(name) {
				return FixtureInput{}, errors.New("invalid fixture path")
			}
			b, e := s.Scanner.stat("fixture", name)
			if e != nil {
				return FixtureInput{}, e
			}
			b, e = s.Scanner.pin(b)
			if e != nil {
				return FixtureInput{}, e
			}
			b.Owner, _ = sampleOwner(asObject(v)).(string)
			b.Column = col
			bindings[name] = b
			reads[name] = b.SHA
		}
	}
	confirmed, err := a.Admit(s, inputs, bindings)
	return FixtureInput{confirmed, reads}, err
}
