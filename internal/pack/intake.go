package pack

import (
	"crypto/md5" // Legacy source checksums are evidence alongside the mandatory SHA-256.
	"crypto/sha256"
	"encoding/hex"

	"errors"
	"fmt"
	"io"
	"maps"
	"reflect"
	"slices"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Checksum struct {
	Status    string `json:"status"`
	Algorithm string `json:"algorithm,omitempty"`
	Digest    string `json:"digest,omitempty"`
}
type Binding struct {
	ID         string   `json:"id"`
	Kind       string   `json:"kind"`
	Scope      string   `json:"scope"`
	SourceFile *string  `json:"source_file_id"`
	Root       *string  `json:"root_id"`
	Path       *string  `json:"relative_path"`
	Read       *int     `json:"source_read_number"`
	Size       *int64   `json:"size_bytes"`
	Checksum   Checksum `json:"checksum"`
	SHA        *string  `json:"admitted_sha256"`
}
type Row struct {
	ID         string  `json:"row_id"`
	Sample     *string `json:"sample_id"`
	Library    *string `json:"library_id"`
	Lane       *string `json:"lane_id"`
	Layout     *string `json:"layout"`
	Assay      *string `json:"assay"`
	Role       *string `json:"role"`
	Control    *string `json:"control_sample_id"`
	Experiment *string `json:"experiment_id"`
	Biological *int    `json:"biological_replicate"`
	Technical  *int    `json:"technical_replicate"`
	R1         *string `json:"r1_binding_id"`
	R2         *string `json:"r2_binding_id"`
	Fields     object  `json:"pack_fields"`
}
type DraftIssue struct {
	Code     string `json:"code"`
	Path     string `json:"path"`
	Severity string `json:"severity"`
}
type IntakeDraftV1 struct {
	Kind     string       `json:"kind"`
	Version  string       `json:"schema_version"`
	ID       string       `json:"draft_id"`
	Revision int64        `json:"revision"`
	Pack     string       `json:"pack_id"`
	Source   object       `json:"source"`
	Bindings []Binding    `json:"bindings"`
	Rows     []Row        `json:"rows"`
	Issues   []DraftIssue `json:"issues"`
}

func ParseIntake(b []byte) (*IntakeDraftV1, error) {
	v, e := JSON(b)
	if e != nil {
		return nil, e
	}
	if e = validate(intakeSchema, v); e != nil {
		return nil, e
	}
	var d IntakeDraftV1
	if e = decode(v, &d); e != nil {
		return nil, e
	}
	bindings := map[string]Binding{}
	sources := map[[2]string]bool{}
	for _, v := range d.Bindings {
		if _, ok := bindings[v.ID]; ok {
			return nil, errors.New("duplicate binding")
		}
		bindings[v.ID] = v
		if v.SourceFile != nil {
			k := [2]string{*v.SourceFile, v.Kind}
			if sources[k] {
				return nil, errors.New("duplicate source file")
			}
			sources[k] = true
		}
		if v.Path != nil && !ReferencePath(*v.Path) || v.Kind == "local" && (v.Path == nil || v.Root == nil || v.SHA == nil || v.Size == nil) || v.Kind != "local" && (v.SHA != nil || v.Root != nil || v.Path != nil) {
			return nil, errors.New("invalid binding provenance")
		}
	}
	ids := map[string]bool{}
	used := map[string]bool{}
	for _, row := range d.Rows {
		if ids[row.ID] {
			return nil, errors.New("duplicate row")
		}
		ids[row.ID] = true
		for i, p := range []*string{row.R1, row.R2} {
			if p == nil {
				continue
			}
			v, ok := bindings[*p]
			if !ok || used[*p] || v.Read != nil && *v.Read != i+1 {
				return nil, errors.New("ambiguous read binding")
			}
			used[*p] = true
		}
	}
	return &d, nil
}

// AdmittedFile is resolved by the caller from its subject-scoped scan registry.
type AdmittedFile struct {
	Root                 *safefs.Root
	RootID, Path, SHA256 string
	Size                 int64
}
type identity struct{ dev, ino uint64 }

func verifyFile(f AdmittedFile, checksum Checksum) (identity, error) {
	var key identity
	if f.Root == nil || !ReferencePath(f.Path) || !hash.MatchString(f.SHA256) {
		return key, errors.New("invalid file admission")
	}
	fd, e := f.Root.Read(f.Path)
	if e != nil {
		return key, errors.New("input unavailable")
	}
	defer func() { _ = fd.Close() }()
	st, e := fd.Stat()
	if e != nil || st.Size() != f.Size {
		return key, errors.New("input size mismatch")
	}
	stat := st.Sys().(*syscall.Stat_t)
	key = identity{uint64(stat.Dev), stat.Ino}
	h := sha256.New()
	w := io.Writer(h)
	var sourceMD5 = md5.New()
	if checksum.Algorithm == "md5" {
		w = io.MultiWriter(h, sourceMD5)
	}
	n, e := io.Copy(w, io.LimitReader(fd, f.Size+1))
	sha := hex.EncodeToString(h.Sum(nil))
	if e != nil || n != f.Size || sha != f.SHA256 {
		return key, errors.New("input digest mismatch")
	}
	if checksum.Status != "unavailable" {
		src := sha
		if checksum.Algorithm == "md5" {
			src = hex.EncodeToString(sourceMD5.Sum(nil))
		}
		if src != checksum.Digest {
			return key, errors.New("source checksum mismatch")
		}
	}
	return key, nil
}
func str(p *string) string {
	if p == nil {
		return ""
	}
	return *p
}

// Confirm consumes wire bytes so edits after parsing cannot bypass structural checks.
func (a *AST) Confirm(b []byte, revision int64, admitted map[string]AdmittedFile) error {
	d, e := ParseIntake(b)
	if e != nil {
		return e
	}
	if revision != d.Revision || d.Pack != a.ID() || len(d.Rows) == 0 {
		return errors.New("draft revision or pack mismatch")
	}
	for _, i := range d.Issues {
		if i.Severity == "error" || i.Severity == "needs_review" {
			return errors.New("unresolved draft issue")
		}
	}
	bindings := map[string]Binding{}
	for _, b := range d.Bindings {
		bindings[b.ID] = b
	}
	lanes := map[[3]string]bool{}
	owners := map[string]Row{}
	files := map[identity]string{}
	for _, row := range d.Rows {
		sample := str(row.Sample)
		if !a.validSample(sample) || row.Library == nil || row.Lane == nil || row.Assay == nil || row.Layout == nil || row.R1 == nil || (*row.Layout == "PE") != (row.R2 != nil) {
			return fmt.Errorf("incomplete sample at %s", row.ID)
		}
		lane := [3]string{sample, *row.Library, *row.Lane}
		if lanes[lane] {
			return errors.New("duplicate sample lane")
		}
		lanes[lane] = true
		if prev, ok := owners[sample]; ok {
			if str(prev.Layout) != str(row.Layout) || str(prev.Assay) != str(row.Assay) || str(prev.Role) != str(row.Role) || str(prev.Control) != str(row.Control) || str(prev.Experiment) != str(row.Experiment) || !reflect.DeepEqual(prev.Biological, row.Biological) || !reflect.DeepEqual(prev.Fields["strandedness"], row.Fields["strandedness"]) {
				return errors.New("sample identity conflict")
			}
		}
		owners[sample] = row
		for _, p := range []*string{row.R1, row.R2} {
			if p == nil {
				continue
			}
			binding := bindings[*p]
			f, ok := admitted[*p]
			if !ok || binding.Kind != "local" || f.Path != *binding.Path || f.RootID != *binding.Root || f.SHA256 != *binding.SHA || f.Size != *binding.Size {
				return errors.New("unconfirmed read binding")
			}
			key, e := verifyFile(f, binding.Checksum)
			if e != nil {
				return e
			}
			if prev, used := files[key]; used {
				return fmt.Errorf("input reused by %s and %s", prev, row.ID)
			}
			files[key] = row.ID
		}
	}
	for sample, row := range owners {
		if row.Control != nil {
			ctrl, ok := owners[*row.Control]
			if !ok || sample == *row.Control || str(ctrl.Role) != "control" || str(row.Role) != "treatment" || row.Experiment == nil || str(ctrl.Experiment) != *row.Experiment {
				return errors.New("invalid control relationship")
			}
		}
	}
	return nil
}

type ReferenceMember struct {
	Slot string `json:"slot"`
	Path string `json:"relative_path"`
	Size int64  `json:"size_bytes"`
	SHA  string `json:"sha256"`
}
type Reference struct {
	Name, Version, Assembly, Contract string
	ClosureSHA256                     string `json:"closure_sha256"`
	Members                           []ReferenceMember
}

func (a *AST) BindReference(root *safefs.Root, ref *Reference) (map[string]string, error) {
	contract := a.decl.Reference
	if contract == nil && ref == nil {
		return nil, nil
	}
	if contract == nil || ref == nil || root == nil || root.Role() != safefs.Reference || contract.Contract != ref.Contract || ref.Assembly == "" || ref.Version == "" || !ident.MatchString(ref.Name) {
		return nil, errors.New("reference declaration mismatch")
	}
	slots := map[string]string{}
	seen := map[identity]bool{}
	var members []object
	for _, m := range ref.Members {
		if !ident.MatchString(m.Slot) || slots[m.Slot] != "" {
			return nil, errors.New("invalid reference slot")
		}
		id, e := verifyFile(AdmittedFile{Root: root, Path: m.Path, Size: m.Size, SHA256: m.SHA}, Checksum{Status: "unavailable"})
		if e != nil {
			return nil, e
		}
		if seen[id] {
			return nil, errors.New("aliased reference members")
		}
		seen[id] = true
		slots[m.Slot] = m.Path
		members = append(members, object{"slot": m.Slot, "relative_path": m.Path, "size_bytes": m.Size, "sha256": m.SHA})
	}
	b, e := canonical(members)
	if e != nil || Digest(b) != ref.ClosureSHA256 || !slices.Equal(slices.Sorted(maps.Keys(slots)), slices.Sorted(maps.Keys(contract.Bind))) {
		return nil, errors.New("reference closure mismatch")
	}
	return slots, nil
}

type HandoffPack struct {
	ID       string `json:"id"`
	Version  string `json:"version"`
	Tier     string `json:"qualification_tier"`
	Contract string `json:"contract_sha256"`
	Lock     string `json:"lock_sha256"`
}
type FileDigest struct {
	Size int64  `json:"size_bytes"`
	SHA  string `json:"sha256"`
}
type Profile struct {
	Profile string   `json:"profile"`
	Status  string   `json:"status"`
	Members []string `json:"member_artifact_ids,omitempty"`
	Reasons []string `json:"reason_codes,omitempty"`
}
type BundleHandoff struct {
	Kind       string                `json:"kind"`
	Version    string                `json:"schema_version"`
	Run        string                `json:"run_id"`
	Attempt    string                `json:"attempt_id"`
	Generation string                `json:"generation_id"`
	Exit       int                   `json:"engine_exit_code"`
	Pack       HandoffPack           `json:"pack"`
	Reference  object                `json:"reference"`
	Documents  map[string]FileDigest `json:"documents"`
	Handoffs   []Profile             `json:"handoffs"`
}

// ParseHandoff binds all ready profiles and reference evidence to the same generation inventory.
func ParseHandoff(b []byte, artifactIDs map[string]bool) (*BundleHandoff, error) {
	v, e := JSON(b)
	if e != nil {
		return nil, e
	}
	if e = validate(handoffSchema, v); e != nil {
		return nil, e
	}
	var h BundleHandoff
	if e = decode(v, &h); e != nil {
		return nil, e
	}
	seen := map[string]bool{}
	for _, p := range h.Handoffs {
		if seen[p.Profile] {
			return nil, errors.New("duplicate handoff profile")
		}
		seen[p.Profile] = true
		for _, id := range p.Members {
			if !artifactIDs[id] {
				return nil, errors.New("unknown handoff artifact")
			}
		}
	}
	if id, ok := h.Reference["source_artifact_id"].(string); ok && !artifactIDs[id] {
		return nil, errors.New("unknown reference evidence")
	}
	return &h, nil
}
