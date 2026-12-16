package pack

import (
	"crypto/sha256"
	"errors"
	"fmt"
	"io"
	"maps"
	"path"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type ReferenceMember struct {
	Slot      string            `json:"slot"`
	Path      string            `json:"relative_path"`
	Size      int64             `json:"size_bytes"`
	SHA       string            `json:"sha256"`
	Metadata  map[string]string `json:"metadata,omitempty"`
	Companion bool              `json:"companion,omitempty"`
}

const maxReferenceBytes = 1<<53 - 1 // Largest safe integer in the canonical JSON manifest.

type referenceFlag struct {
	Slot, Param string
	True        string `json:"true_value"`
	False       string `json:"false_value"`
}

func (f referenceFlag) resolve(value any) (bool, error) {
	if value != f.True && value != f.False {
		return false, errors.New("unknown or missing reference metadata")
	}
	return value == f.True, nil
}

type ReferenceSlot struct {
	Kind string `json:"kind"`
	Path string `json:"relative_path"`
}
type Reference struct {
	Name, Version, Assembly, Contract string
	ClosureSHA256                     string `json:"closure_sha256"`
	Members                           []ReferenceMember
	Slots                             map[string]ReferenceSlot `json:"slots,omitempty"`
}

// ReferenceRequirements describes the Pack even before a site binding exists.
func (a *AST) ReferenceRequirements() (string, []string) {
	if a.decl.Reference == nil {
		return "", nil
	}
	return a.decl.Reference.Contract, slices.Sorted(maps.Keys(a.decl.Reference.Bind))
}

// PrepareReference builds a declaration from one regular file per slot.
// The Pack assigns each metadata field to a slot and defines its allowed values.
func (a *AST) PrepareReference(root *safefs.Root, name, version, assembly string, files, metadata map[string]string) (*Reference, error) {
	contract, slots := a.ReferenceRequirements()
	if len(slots) == 0 {
		return nil, errors.New("this Pack has no reference slots")
	}
	if root == nil || root.Role() != safefs.Reference {
		return nil, errDeclaration
	}
	if !ident.MatchString(name) {
		return nil, errors.New("provide a valid reference name")
	}
	if !ident.MatchString(version) {
		return nil, errors.New("provide a valid reference version")
	}
	if strings.TrimSpace(assembly) == "" || !utf8.ValidString(assembly) {
		return nil, errors.New("provide the reference assembly")
	}
	ref := &Reference{Name: name, Version: version, Assembly: assembly, Contract: contract}
	for _, slot := range slots {
		if !ReferencePath(files[slot]) {
			return nil, fmt.Errorf("provide a root-relative file for slot %q", slot)
		}
		ref.Members = append(ref.Members, ReferenceMember{Slot: slot, Path: files[slot]})
	}
	if len(files) != len(slots) {
		return nil, fmt.Errorf("expected only these file slots: %s", strings.Join(slots, ", "))
	}
	specs, err := a.declaredSlots(ref)
	if err != nil {
		return nil, errors.New("use an explicit Reference with slots for directory or prefix bindings")
	}
	flags := a.decl.Reference.Flags
	for _, field := range slices.Sorted(maps.Keys(flags)) {
		flag := flags[field]
		if _, err := flag.resolve(metadata[field]); err != nil {
			return nil, fmt.Errorf("provide metadata %q for slot %q, choose %q or %q", field, flag.Slot, flag.True, flag.False)
		}
		i, _ := slices.BinarySearch(slots, flag.Slot)
		m := &ref.Members[i]
		if m.Metadata == nil {
			m.Metadata = map[string]string{}
		}
		m.Metadata[field] = metadata[field]
	}
	if len(metadata) != len(flags) {
		return nil, errors.New("remove undeclared reference metadata")
	}
	// Reopen through the binder to catch changes across the set. Stamps are
	// local to this call so later registration still verifies every byte.
	seen := map[string]bool{}
	stamps := make([]memberStamp, len(slots))
	for i := range ref.Members {
		m := &ref.Members[i]
		stamps[i], err = m.measure(root, seen, a.formats[m.Slot].mime == "text/plain")
		if err != nil {
			return nil, fmt.Errorf("check the file for slot %q: %w", m.Slot, err)
		}
	}
	if _, _, err = a.bindMembers(root, ref, specs, stamps, nil); err != nil {
		return nil, err
	}
	ref.ClosureSHA256, err = ref.closureDigest()
	if err != nil {
		return nil, err
	}
	return ref, nil
}

func (m *ReferenceMember) measure(root *safefs.Root, seen map[string]bool, plain bool) (memberStamp, error) {
	fd, err := root.Read(m.Path)
	if err != nil {
		return memberStamp{}, errors.New("expected a readable regular file under the reference root")
	}
	defer func() { _ = fd.Close() }()
	info, err := fd.Stat()
	if err != nil || info.Size() < 0 || info.Size() > maxReferenceBytes {
		return memberStamp{}, errors.New("invalid reference file size")
	}
	stamp := FileStamp(info)
	if seen[stamp] {
		return memberStamp{}, errAliased
	}
	seen[stamp] = true
	m.Size = info.Size()
	h := sha256.New()
	// Include all raw bytes consumed by MIME detection, even gzip read-ahead.
	src := &io.LimitedReader{R: fd, N: m.Size + 1}
	if plain {
		if err := checkReferenceText(m.Path, io.TeeReader(src, h)); err != nil {
			return memberStamp{}, err
		}
	}
	if _, err := io.Copy(h, src); err != nil || src.N != 1 {
		return memberStamp{}, errors.New("could not read a stable reference file")
	}
	m.SHA = fmt.Sprintf("%x", h.Sum(nil))
	return memberStamp{value: stamp + ":" + m.SHA, plain: plain}, nil
}

func (ref *Reference) closureDigest() (string, error) {
	b, err := canonical(ref.Members)
	if err != nil || len(ref.Members) == 0 {
		return "", errClosure
	}
	return Digest(b), nil
}

var errClosure = errors.New("reference closure mismatch")
var errDeclaration = errors.New("reference declaration mismatch")
var errAliased = errors.New("aliased reference members")

type memberStamp struct {
	value string // File identity and digest, as used in confirmation.
	plain bool   // The bytes also passed the text/plain check.
}

func (a *AST) BindReference(root *safefs.Root, ref *Reference) (map[string]string, error) {
	slots, _, err := a.bindReference(root, ref, nil, nil)
	return slots, err
}

func (a *AST) declaredSlots(ref *Reference) (map[string]ReferenceSlot, error) {
	contract := a.decl.Reference
	if contract == nil || ref == nil || contract.Contract != ref.Contract || ref.Assembly == "" || !ident.MatchString(ref.Version) || !ident.MatchString(ref.Name) {
		return nil, errDeclaration
	}
	specs := ref.Slots
	if specs == nil {
		// Legacy registries bind one regular file per slot in registry order.
		specs = map[string]ReferenceSlot{}
		for _, m := range ref.Members {
			specs[m.Slot] = ReferenceSlot{"file", m.Path}
		}
		if len(specs) != len(ref.Members) {
			return nil, errClosure
		}
	}
	if len(specs) != len(contract.Bind) {
		return nil, errClosure
	}
	for name, spec := range specs {
		f := a.formats[name]
		if !ReferencePath(spec.Path) || contract.Bind[name] == "" ||
			(spec.Kind != "file" && spec.Kind != "directory" && spec.Kind != "prefix") ||
			spelling(contract.Bind[name]) == "bowtie2index" && spec.Kind != "prefix" ||
			f.kind == "file-path" && spec.Kind != "file" ||
			f.kind == "directory-path" && spec.Kind != "directory" {
			return nil, errClosure
		}
	}
	return specs, nil
}

func (a *AST) bindReference(root *safefs.Root, ref *Reference, registered []memberStamp, verified map[string]memberStamp) (map[string]string, []memberStamp, error) {
	if a.decl.Reference == nil && ref == nil {
		return nil, nil, nil
	}
	if root == nil || root.Role() != safefs.Reference {
		return nil, nil, errDeclaration
	}
	specs, err := a.declaredSlots(ref)
	if err != nil {
		return nil, nil, err
	}
	digest, err := ref.closureDigest()
	if err != nil || digest != ref.ClosureSHA256 {
		return nil, nil, errClosure
	}
	return a.bindMembers(root, ref, specs, registered, verified)
}

func (a *AST) bindMembers(root *safefs.Root, ref *Reference, specs map[string]ReferenceSlot, registered []memberStamp, verified map[string]memberStamp) (map[string]string, []memberStamp, error) {
	contract, members := a.decl.Reference, ref.Members
	if registered != nil && len(registered) != len(members) {
		return nil, nil, errClosure
	}
	slots := map[string]string{}
	paths := map[string][]string{}
	for i, m := range members {
		if i > 0 && ref.Slots != nil {
			prev := members[i-1]
			if prev.Slot > m.Slot || prev.Slot == m.Slot && prev.Path >= m.Path {
				return nil, nil, errClosure
			}
		}
		if !ReferencePath(m.Path) || contract.Bind[m.Slot] == "" || m.Size < 0 || m.Size > maxReferenceBytes {
			return nil, nil, errClosure
		}
		// A companion travels with this revision but never supplies the
		// slot's path, metadata or native format. Verify its bytes below.
		if m.Companion {
			if ref.Slots == nil || specs[m.Slot].Kind != "file" || m.Metadata != nil {
				return nil, nil, errClosure
			}
			continue
		}
		for field, value := range m.Metadata {
			flag, ok := contract.Flags[field]
			if !ok || flag.Slot != m.Slot || specs[m.Slot].Kind != "file" {
				return nil, nil, errors.New("unexpected reference metadata")
			}
			if _, e := flag.resolve(value); e != nil {
				return nil, nil, e
			}
			slots[field] = value
		}
		paths[m.Slot] = append(paths[m.Slot], m.Path)
	}
	if len(slots) != len(contract.Flags) {
		return nil, nil, errors.New("missing reference metadata")
	}
	for name, spec := range specs {
		if len(paths[name]) == 0 {
			return nil, nil, errClosure
		}
		if err := spec.check(root, paths[name]); err != nil {
			return nil, nil, err
		}
		slots[name] = spec.Path
	}
	stamps := make([]memberStamp, len(members))
	seen := map[identity]bool{}
	for i, m := range members {
		prior := verified[m.Path]
		if registered != nil {
			prior = registered[i]
		}
		plain := !m.Companion && a.formats[m.Slot].mime == "text/plain"
		id, stamp, e := verifyFile(AdmittedFile{Root: root, Path: m.Path, Size: m.Size, SHA256: m.SHA}, Checksum{Status: "unavailable"}, plain && !prior.plain, prior.value)
		if e != nil {
			return nil, nil, e
		}
		if seen[id] {
			return nil, nil, errAliased
		}
		seen[id] = true
		stamps[i] = memberStamp{stamp + ":" + m.SHA, plain || prior.plain}
	}
	return slots, stamps, nil
}

// Reserves reports whether a foreign file or one of its parent directories
// would occupy the slot or change its admitted inventory.
func (s ReferenceSlot) Reserves(name string) bool {
	return name == s.Path || strings.HasPrefix(name, s.Path+"/") || s.Kind == "prefix" && s.prefixEntry(name)
}

func (s ReferenceSlot) prefixEntry(name string) bool {
	if !strings.HasPrefix(name, s.Path+".") {
		return false
	}
	// A nested input also creates an entry in the directory of the prefix.
	suffix, _, _ := strings.Cut(name[len(s.Path):], "/")
	ext := path.Ext(suffix)
	return ext == ".bt2" || ext == ".bt2l"
}

// Verify the actual namespace as well as every listed byte. Never follow
// directory links, and retain only a bounded batch of directory entries.
func (s ReferenceSlot) check(root *safefs.Root, declared []string) error {
	if s.Kind == "file" {
		if len(declared) != 1 || declared[0] != s.Path {
			return errClosure
		}
		return nil
	}
	pending := []string{s.Path}
	if s.Kind == "prefix" {
		ext := path.Ext(declared[0])
		if len(declared) != 6 || ext != ".bt2" && ext != ".bt2l" {
			return errClosure
		}
		for i, suffix := range []string{".1", ".2", ".3", ".4", ".rev.1", ".rev.2"} {
			if declared[i] != s.Path+suffix+ext {
				return errClosure
			}
		}
		pending[0] = path.Dir(s.Path)
	}
	found := map[string]bool{}
	for len(pending) > 0 {
		dir := pending[0]
		pending = pending[1:]
		fd, e := root.Directory(dir)
		if e != nil {
			return errClosure
		}
		for {
			entries, err := fd.ReadDir(128)
			for _, entry := range entries {
				name := path.Join(dir, entry.Name())
				if s.Kind == "prefix" && !s.prefixEntry(name) {
					continue
				}
				switch {
				case !ReferencePath(name):
					err = errClosure
				case entry.IsDir() && s.Kind == "directory":
					pending = append(pending, name)
				case entry.Type().IsRegular():
					found[name] = true
				default:
					err = errClosure
				}
				if len(found) > len(declared) || len(pending) > 16384 {
					err = errClosure
				}
				if err != nil {
					break
				}
			}
			if err != nil {
				_ = fd.Close()
				if err != io.EOF {
					return errClosure
				}
				break
			}
		}
	}
	if !slices.Equal(slices.Sorted(maps.Keys(found)), declared) {
		return errClosure
	}
	return nil
}
