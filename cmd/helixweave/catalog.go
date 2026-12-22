package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"flag"
	"io"
	"maps"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type catalogVersion struct {
	Version   string   `json:"version,omitempty"`
	Lock      string   `json:"lock_sha256,omitempty"`
	Revisions []string `json:"reference_revisions,omitzero"`
}

// Catalog edits are local to the operator. They never rewrite the live file,
// open the control database or activate an executor.
type catalogChange struct {
	OK bool   `json:"ok"`
	ID string `json:"pack_id,omitempty"`
	catalogVersion
	Previous         *catalogVersion           `json:"previous,omitempty"`
	Action           string                    `json:"action,omitempty"`
	Apply            string                    `json:"apply,omitempty"`
	Written          bool                      `json:"written"`
	Contract         string                    `json:"reference_contract,omitempty"`
	Slots            []string                  `json:"reference_slots,omitempty"`
	Candidates       []pack.ReferenceCandidate `json:"reference_candidates,omitzero"`
	Checked          string                    `json:"checked_reference,omitempty"`
	DefaultRevisions []string                  `json:"default_reference_revisions,omitzero"`
	Missing          []string                  `json:"missing,omitempty"`
	Code             string                    `json:"code,omitempty"`
	Hint             string                    `json:"hint,omitempty"`
}

func (r *catalogChange) fail(code, hint string) error {
	r.Code, r.Hint = code, hint
	return errors.New(code)
}

type catalogLock struct{ ID, Version string }

// Consult the approved file list only on failure. The successful path
// opens and validates the incoming Pack once.
func (r *catalogChange) diagnose(root *safefs.Root, approved string) error {
	raw, err := pack.ApprovedLock(root, approved)
	var lock struct{ Files map[string]string }
	switch {
	case errors.Is(err, os.ErrNotExist):
		r.Missing = []string{"pack.lock.json"}
	case err != nil || json.Unmarshal(raw, &lock) != nil || len(lock.Files) == 0:
		return r.fail("LOCK_INVALID", "Check the approved SHA-256 and installed lock file.")
	default:
		lock.Files["workbench.schema.json"] = ""
		for name := range lock.Files {
			if !pack.ReferencePath(name) {
				continue
			}
			f, e := root.Read(name)
			if e == nil {
				_ = f.Close()
			} else if errors.Is(e, os.ErrNotExist) {
				r.Missing = append(r.Missing, name)
			}
		}
		slices.Sort(r.Missing)
	}
	if len(r.Missing) > 0 {
		return r.fail("MISSING_FILES", "Restore the missing files from the approved release and retry.")
	}
	return r.fail("INVALID_PACK", "Restore the approved Pack sources, lock and workbench schema together.")
}

func (p localPack) identity() (catalogLock, error) {
	var l catalogLock
	if p.PackDir == "" {
		return l, errors.New("missing PackDir")
	}
	src, err := openReference(p.PackDir)
	if err != nil {
		return l, err
	}
	defer func() { _ = src.Close() }()
	raw, err := pack.ApprovedLock(src, p.PackLockSHA256)
	if err != nil {
		return l, err
	}
	err = json.Unmarshal(raw, &l)
	if err != nil || l.ID == "" || l.Version == "" {
		return l, errors.New("invalid registered lock")
	}
	return l, nil
}

func catalogDocument(path string, dst any) map[string]any {
	doc, _ := catalogSnapshot(path, dst)
	return doc
}

func catalogSnapshot(path string, dst any) (map[string]any, []byte) {
	raw, err := os.ReadFile(path)
	if err != nil {
		return nil, nil
	}
	parsed, err := parseManifest(raw, dst)
	if err != nil {
		return nil, nil
	}
	doc, _ := parsed.(map[string]any)
	return doc, raw
}

func catalogCommand(args []string) (any, error) {
	flags := flag.NewFlagSet("pack "+args[0], flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	config := flags.String("config", "", "current site configuration")
	out := flags.String("out", "", "write a new candidate configuration")
	var approved, version, check, switchID string
	switching := args[0] == "switch-execution"
	execution := args[0] == "add-execution" || switching
	if args[0] != "disable" {
		flags.StringVar(&approved, "lock-sha256", "", "approved Pack lock digest")
	}
	if switching {
		flags.StringVar(&switchID, "workflow", "", "active workflow ID to replace")
	}
	if execution {
		flags.StringVar(&version, "version", "", "approved Pack version")
	} else if args[0] == "import" {
		flags.Func("check-reference", "check one registered revision", func(id string) error {
			if strings.TrimSpace(id) == "" {
				return errors.New("missing reference revision")
			}
			check = id
			return nil
		})
	}
	var r catalogChange
	if len(args) < 2 || strings.TrimSpace(args[1]) == "" || flags.Parse(args[2:]) != nil || flags.NArg() != 0 || *config == "" ||
		args[0] != "disable" && strings.TrimSpace(approved) == "" || execution && strings.TrimSpace(version) == "" ||
		switching && strings.TrimSpace(switchID) == "" {
		hint := "Use pack import <dir> --config <site> --lock-sha256 <approved> or pack disable <id> --config <site>. Add --out <new-site> to write."
		if execution {
			usage := args[0] + " <entry.json>"
			if switching {
				usage += " --workflow <id>"
			}
			hint = "Use pack " + usage + " --config <site> --version <approved-version> --lock-sha256 <approved>. Add --out <new-site> to write."
		}
		err := r.fail("INVALID_ARGUMENTS", hint)
		return r, err
	}
	var d deployment
	doc := catalogDocument(*config, &d)
	if doc == nil {
		err := r.fail("INVALID_SITE", "Check the site configuration and its field names.")
		return r, err
	}
	var candidate executionPack
	var entry map[string]any
	switch args[0] {
	case "add-execution", "switch-execution":
		entry = catalogDocument(args[1], &candidate)
		if entry == nil || candidate.RecoveryOnly || !filepath.IsAbs(candidate.PackDir) || !filepath.IsAbs(candidate.SiteProfile) {
			err := r.fail("INVALID_EXECUTION", "Supply one active ExecutionPacks entry with absolute PackDir and SiteProfile paths. Omit site settings.")
			return r, err
		}
		if candidate.PackLockSHA256 != approved {
			err := r.fail("LOCK_INVALID", "Check the entry's PackLockSHA256 against the independently approved digest.")
			return r, err
		}
		if candidate.ReferenceRevisions == nil {
			candidate.ReferenceRevisions = []string{}
			entry[fieldKey(entry, "ReferenceRevisions")] = candidate.ReferenceRevisions
		}
	case "import":
		dir, err := filepath.Abs(args[1])
		if err != nil {
			return nil, errors.New("cannot resolve Pack directory")
		}
		candidate.localPack = localPack{dir, approved}
	case "disable":
		r.ID = args[1]
	}
	if candidate.PackDir != "" {
		if err := r.inspect(candidate, d, check, version); err != nil {
			return r, err
		}
	}
	err := r.plan(d, candidate, doc, entry, switchID, nil)
	if err == nil && *out != "" && r.Action != "unchanged" {
		err = r.output(d, candidate.PackDir, doc, *out)
	}
	r.OK = err == nil
	if !r.OK {
		r.ID, r.Lock, r.Action, r.Apply = "", "", "", ""
		r.Revisions, r.DefaultRevisions, r.Previous = nil, nil, nil
	}
	return r, err
}

func (r *catalogChange) inspect(p executionPack, d deployment, check, version string) error {
	src, err := openReference(p.PackDir)
	if err != nil {
		return r.fail("PACK_UNAVAILABLE", "Check the local Pack directory.")
	}
	defer func() { _ = src.Close() }()
	wf, err := pack.Load(src, p.PackLockSHA256)
	if err != nil {
		return r.diagnose(src, p.PackLockSHA256)
	}
	r.ID, r.Version, r.Lock = wf.ID(), wf.Version(), wf.LockDigest()
	r.Contract, r.Slots = wf.ReferenceRequirements()
	if version != "" {
		if wf.Version() != version {
			return r.fail("VERSION_CONFLICT", "Check the installed Pack version against the independent approval.")
		}
		return r.checkExecution(p, d, src, wf)
	}
	var selected *pack.Reference
	if r.Contract != "" {
		r.Candidates, selected, err = wf.ReferenceCandidates(d.Reference, d.References, check)
	}
	const registryHint = "Cannot list candidates. Use one reference registry with unique, valid revision IDs."
	if check == "" {
		if err != nil {
			r.Hint = registryHint
		}
		return nil
	}
	const invalid = "REFERENCE_INVALID"
	switch {
	case err != nil:
		return r.fail(invalid, registryHint)
	case r.Contract == "":
		return r.fail(invalid, "This Pack does not require a reference. Omit --check-reference.")
	case selected == nil:
		return r.fail(invalid, "No matching revision. Use an exact ID from reference_candidates or register a revision matching the Pack's contract and slots.")
	}
	if err := r.checkReferences(d, wf, []string{check}); err != nil {
		return err
	}
	r.Checked = check
	return nil
}

const pendingReferenceHint = " 待补参考，可先保存草稿。运行前请管理员登记兼容修订，在此流程的 ReferenceRevisions 中指定修订号并重启服务。"

func (r *catalogChange) checkExecution(p executionPack, d deployment, src *safefs.Root, wf *pack.AST) error {
	site, err := p.checkExecution(src, wf, true)
	if err != nil {
		return r.fail("INVALID_EXECUTION", auth.NewRedactor(nil, nil).Text(err.Error()))
	}
	if wf.Driver() == "nextflow" {
		if _, err := site.TaskBindings(wf.Processes()); err != nil {
			return r.fail("INVALID_EXECUTION", "Check Runtime, Version and the TaskImages mapping and digests for every declared process.")
		}
	}
	if err := checkHostBinding(site); err != nil {
		r.Hint = "启动前请补齐站点绑定。" + err.Error()
	}
	if r.Contract != "" && len(p.ReferenceRevisions) == 0 {
		r.Hint += pendingReferenceHint
	}
	return r.checkReferences(d, wf, p.ReferenceRevisions)
}

func (r *catalogChange) checkReferences(d deployment, wf *pack.AST, revisions []string) error {
	var root *safefs.Root
	if d.Reference != nil || len(d.References) != 0 {
		const unavailable = "Cannot access the reference root. Check the reference_root setting, mount and read permissions."
		dir := d.Volumes[safefs.Reference]
		if dir == "" {
			return r.fail("REFERENCE_INVALID", unavailable)
		}
		var err error
		root, err = openReference(dir)
		if err != nil {
			return r.fail("REFERENCE_INVALID", unavailable)
		}
		defer func() { _ = root.Close() }()
	}
	registry, err := pack.NewReferenceRegistry(root, d.Reference, d.References)
	if err == nil {
		_, err = registry.Register(wf, revisions)
	}
	if err != nil {
		return r.fail("REFERENCE_INVALID", "Reference selection or content verification failed. Check ReferenceRevisions against the site registry. Restore files and manifests from the approved source.")
	}
	return nil
}

// Existing registrations need only their approved identity. A switch must
// match the requested active ID and avoid every lock retained for recovery.
func (r *catalogChange) plan(d deployment, candidate executionPack, doc, entry map[string]any, switchID string, known map[localPack]catalogLock) error {
	install := known != nil
	if switchID != "" && r.ID != switchID {
		return r.fail("PACK_ID_MISMATCH", "Check --workflow against the approved Pack ID.")
	}
	importing := candidate.PackDir != ""
	r.Action, r.Apply = "unchanged", "none"
	invalid := func() error {
		return r.fail("INVALID_SITE", "Check the registered Pack directories and approved locks.")
	}
	conflict := func() error { return r.fail("VERSION_CONFLICT", "Use a distinct version for a different lock.") }
	var sameVersion bool
	active := -1
	var previous catalogVersion
	executions := d.executions()
	for pos, p := range executions {
		lock, ok := known[p.localPack]
		if !ok {
			var err error
			lock, err = p.identity()
			if err != nil {
				return invalid()
			}
		}
		if lock.ID != r.ID {
			continue
		}
		if importing {
			if p.PackLockSHA256 == r.Lock {
				if entry != nil && !reflect.DeepEqual(p, candidate) {
					return r.fail("VERSION_CONFLICT", "This lock is already registered with different execution settings or for recovery only.")
				}
				// Only install can select a verified revision for a pending
				// active entry. Keep its original profile and all other fields.
				if install && len(p.ReferenceRevisions) == 0 && len(r.Revisions) != 0 {
					r.Action, r.Apply = "grant_reference", "restart"
					r.Previous = &catalogVersion{lock.Version, p.PackLockSHA256, p.ReferenceRevisions}
					item := doc
					if pos != 0 {
						item = doc[fieldKey(doc, "ExecutionPacks")].([]any)[pos-1].(map[string]any)
					}
					item[fieldKey(item, "ReferenceRevisions")] = r.Revisions
				}
				if switchID != "" {
					r.Revisions = p.ReferenceRevisions
				}
				return nil
			}
			// Look for an exact recovery lock before rejecting the import.
			sameVersion = sameVersion || lock.Version == r.Version
			if !p.RecoveryOnly {
				if (install || switchID != "") && active >= 0 {
					return invalid()
				}
				active = pos
				previous = catalogVersion{lock.Version, p.PackLockSHA256, p.ReferenceRevisions}
			}
			continue
		}
		if pos == 0 {
			return r.fail("DEFAULT_PACK", "Select a replacement default before retiring this workflow.")
		}
		r.Version, r.Lock = lock.Version, p.PackLockSHA256
		if p.RecoveryOnly {
			continue
		}
		r.Action, r.Apply = "recovery_only", "restart"
		item := doc[fieldKey(doc, "ExecutionPacks")].([]any)[pos-1].(map[string]any)
		item[fieldKey(item, "RecoveryOnly")] = true
		return nil
	}
	if sameVersion {
		return conflict()
	}
	if install && active >= 0 {
		switchID = r.ID
	}
	if active >= 0 && switchID == "" {
		return r.fail("ACTIVE_PACK", "An active workflow cannot be replaced by another registration.")
	}
	key := fieldKey(doc, "ReadOnlyPacks")
	entries, _ := doc[key].([]any)
readonly:
	for i, p := range d.ReadOnlyPacks {
		lock, err := p.identity()
		if err != nil {
			return invalid()
		}
		if lock.ID != r.ID {
			continue
		}
		switch {
		case !importing:
			r.Version, r.Lock = lock.Version, p.PackLockSHA256
			r.Action, r.Apply = "remove", "reload"
			doc[key] = slices.Delete(entries, i, i+1)
		case install && active < 0:
			if lock.Version == r.Version && p.PackLockSHA256 != r.Lock {
				return conflict()
			}
			r.Previous = &catalogVersion{Version: lock.Version, Lock: p.PackLockSHA256}
			doc[key] = slices.Delete(entries, i, i+1)
			break readonly
		case entry != nil:
			return r.fail("READ_ONLY_PACK", "Review and remove the read-only registration separately before adding execution.")
		case p.PackLockSHA256 == r.Lock:
			return nil
		case lock.Version == r.Version:
			return conflict()
		default:
			r.Action, r.Apply = "replace", "reload"
			entries[i] = candidate.localPack
		}
		return nil
	}
	if entry != nil {
		key := fieldKey(doc, "ExecutionPacks")
		entries, _ := doc[key].([]any)
		r.Apply, r.Revisions = "restart", candidate.ReferenceRevisions
		if switchID != "" {
			if active < 0 {
				return r.fail("PACK_NOT_FOUND", "Select an active workflow ID at this site.")
			}
			if r.Contract != "" && len(candidate.ReferenceRevisions) == 0 {
				r.Missing = append(r.Missing, "ReferenceRevisions")
				return r.fail("REFERENCE_INVALID", "换版前请指定兼容修订，保留当前可用版本。")
			}
			r.Action, r.Previous = "switch_execution", &previous
			old := replaceExecution(doc, entries, active, entry, previous.Revisions)
			doc[key] = append(entries, old)
			return nil
		}
		r.Action = "add_execution"
		if r.Previous != nil {
			r.Action = "promote_execution"
		}
		doc[key] = append(entries, entry)
		if d.ReferenceRevisions == nil {
			r.DefaultRevisions = executions[0].ReferenceRevisions
			doc[fieldKey(doc, "ReferenceRevisions")] = r.DefaultRevisions
		}
		return nil
	}
	if importing {
		r.Action, r.Apply = "add", "reload"
		doc[key] = append(entries, candidate.localPack)
		return nil
	}
	if r.Lock == "" {
		return r.fail("PACK_NOT_FOUND", "Check the workflow ID in this site's catalog.")
	}
	return nil
}

// Replace the active entry in place and return its old settings for recovery.
// Only the default shares an object with site settings. Move its original
// fields verbatim, expanding the implicit grant before changing positions.
func replaceExecution(doc map[string]any, entries []any, pos int, entry map[string]any, revisions []string) map[string]any {
	var old map[string]any
	if pos == 0 {
		old = make(map[string]any)
		for _, field := range reflect.VisibleFields(reflect.TypeFor[executionSettings]()) {
			key := fieldKey(doc, field.Name)
			if value, ok := doc[key]; ok {
				old[key] = value
				delete(doc, key)
			}
		}
		old[fieldKey(old, "ReferenceRevisions")] = revisions
		delete(entry, fieldKey(entry, "RecoveryOnly"))
		maps.Copy(doc, entry)
	} else {
		old = entries[pos-1].(map[string]any)
		entries[pos-1] = entry
	}
	old[fieldKey(old, "RecoveryOnly")] = true
	return old
}

// Site JSON accepts different field casing. Change only the selected field
// and keep the original numeric values, including large engine parameters.
func fieldKey(doc map[string]any, name string) string {
	for key := range doc {
		if strings.EqualFold(key, name) {
			return key
		}
	}
	return name
}

// Check only the destination directory at write time. A new file below a
// registered root can invalidate a directory reference or a sealed generation.
func (d deployment) permitsOutput(dst *safefs.Root, incoming string) bool {
	var dirs []string
	if incoming != "" {
		dirs = append(dirs, incoming)
	}
	for _, p := range d.executions() {
		dirs = append(dirs, p.PackDir)
	}
	for _, p := range d.ReadOnlyPacks {
		dirs = append(dirs, p.PackDir)
	}
	dirs = slices.AppendSeq(dirs, maps.Values(d.Volumes))
	dirs = slices.AppendSeq(dirs, maps.Values(d.ScanRoots))
	for _, dir := range dirs {
		src, err := openReference(dir)
		if err != nil {
			return false
		}
		inside := src.Contains(dst)
		_ = src.Close()
		if inside {
			return false
		}
	}
	return true
}

func (r *catalogChange) output(d deployment, incoming string, doc map[string]any, out string) error {
	unavailable := func() error {
		return r.fail("OUTPUT_UNAVAILABLE", "Choose a new file in a writable directory outside Packs, site volumes and input roots.")
	}
	root, err := openRoot(filepath.Dir(out), safefs.Work)
	if err != nil {
		return unavailable()
	}
	defer func() { _ = root.Close() }()
	if !d.permitsOutput(root, incoming) {
		return unavailable()
	}
	data, err := json.MarshalIndent(doc, "", "  ")
	if err != nil || root.Write(filepath.Base(out), bytes.NewReader(append(data, '\n')), false) != nil {
		return unavailable()
	}
	r.Written = true
	return nil
}
