package pack

import (
	"errors"
	"io"
	"maps"
	"path"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type ReferenceMember struct {
	Slot     string            `json:"slot"`
	Path     string            `json:"relative_path"`
	Size     int64             `json:"size_bytes"`
	SHA      string            `json:"sha256"`
	Metadata map[string]string `json:"metadata,omitempty"`
}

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

var errClosure = errors.New("reference closure mismatch")
var errDeclaration = errors.New("reference declaration mismatch")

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
	contract := a.decl.Reference
	if contract == nil && ref == nil {
		return nil, nil, nil
	}
	if root == nil || root.Role() != safefs.Reference {
		return nil, nil, errDeclaration
	}
	specs, err := a.declaredSlots(ref)
	if err != nil {
		return nil, nil, err
	}
	members := ref.Members
	b, e := canonical(members)
	if e != nil || len(members) == 0 || Digest(b) != ref.ClosureSHA256 || registered != nil && len(registered) != len(members) {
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
		if !ReferencePath(m.Path) || contract.Bind[m.Slot] == "" || m.Size < 0 || m.Size > 9007199254740991 {
			return nil, nil, errClosure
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
		plain := a.formats[m.Slot].mime == "text/plain"
		id, stamp, e := verifyFile(AdmittedFile{Root: root, Path: m.Path, Size: m.Size, SHA256: m.SHA}, Checksum{Status: "unavailable"}, plain && !prior.plain, prior.value)
		if e != nil {
			return nil, nil, e
		}
		if seen[id] {
			return nil, nil, errors.New("aliased reference members")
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
