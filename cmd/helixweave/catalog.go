package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"flag"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Catalog edits are local to the operator. They never rewrite the live file,
// open the control database or activate an executor.
type catalogChange struct {
	OK       bool     `json:"ok"`
	ID       string   `json:"pack_id,omitempty"`
	Version  string   `json:"version,omitempty"`
	Lock     string   `json:"lock_sha256,omitempty"`
	Action   string   `json:"action,omitempty"`
	Apply    string   `json:"apply,omitempty"`
	Written  bool     `json:"written"`
	Contract string   `json:"reference_contract,omitempty"`
	Slots    []string `json:"reference_slots,omitempty"`
	Checked  string   `json:"checked_reference,omitempty"`
	Missing  []string `json:"missing,omitempty"`
	Code     string   `json:"code,omitempty"`
	Hint     string   `json:"hint,omitempty"`
}

func (r *catalogChange) fail(code, hint string) error {
	r.Code, r.Hint = code, hint
	return errors.New(code)
}

type catalogLock struct {
	ID, Version string
	Files       map[string]string
}

// Consult the approved file list only on failure. The successful path
// opens and validates the incoming Pack once.
func (r *catalogChange) diagnose(root *safefs.Root, approved string) error {
	raw, err := pack.ApprovedLock(root, approved)
	var lock catalogLock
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

func catalogCommand(args []string) (any, error) {
	flags := flag.NewFlagSet("pack "+args[0], flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	config := flags.String("config", "", "current site configuration")
	out := flags.String("out", "", "write a new candidate configuration")
	var candidate localPack
	var check string
	importing := args[0] == "import"
	if importing {
		flags.StringVar(&candidate.PackLockSHA256, "lock-sha256", "", "approved Pack lock digest")
		flags.Func("check-reference", "check one registered revision", func(id string) error {
			if strings.TrimSpace(id) == "" {
				return errors.New("missing reference revision")
			}
			check = id
			return nil
		})
	}
	var r catalogChange
	if len(args) < 2 || strings.TrimSpace(args[1]) == "" || flags.Parse(args[2:]) != nil || flags.NArg() != 0 || *config == "" || importing && candidate.PackLockSHA256 == "" {
		err := r.fail("INVALID_ARGUMENTS", "Use pack import <dir> --config <site> --lock-sha256 <approved> or pack disable <id> --config <site>. Add --out <new-site> to write.")
		return r, err
	}
	var d deployment
	raw, err := os.ReadFile(*config)
	parsed, parseErr := parseManifest(raw, &d)
	doc, object := parsed.(map[string]any)
	if err != nil || parseErr != nil || !object {
		err = r.fail("INVALID_SITE", "Check the site configuration and its field names.")
		return r, err
	}
	if importing {
		candidate.PackDir, err = filepath.Abs(args[1])
		if err != nil {
			return nil, errors.New("cannot resolve Pack directory")
		}
		if err = r.inspect(candidate, d, check); err != nil {
			return r, err
		}
	} else {
		r.ID = args[1]
	}
	err = r.plan(d, candidate, doc, *out)
	r.OK = err == nil
	if !r.OK {
		r.ID, r.Lock, r.Action, r.Apply = "", "", "", ""
	}
	return r, err
}

func (r *catalogChange) inspect(p localPack, d deployment, check string) error {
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
	if check != "" && !d.checkReference(wf, check) {
		return r.fail("REFERENCE_INVALID", "Check the registered revision, contract, slots and reference files.")
	}
	r.Checked = check
	return nil
}

// Existing registrations need only their approved identity. They stay in
// place, including any execution versions kept for historical Runs.
func (r *catalogChange) plan(d deployment, candidate localPack, doc map[string]any, out string) error {
	importing := candidate.PackDir != ""
	r.Action, r.Apply = "unchanged", "none"
	invalid := func() error {
		return r.fail("INVALID_SITE", "Check the registered Pack directories and approved locks.")
	}
	conflict := func() error { return r.fail("VERSION_CONFLICT", "Use a distinct version for a different lock.") }
	// The default entry is first and cannot be retired here.
	primary := executionPack{PackDir: d.PackDir, PackLockSHA256: d.PackLockSHA256}
	for pos, p := range append([]executionPack{primary}, d.ExecutionPacks...) {
		lock, err := (localPack{p.PackDir, p.PackLockSHA256}).identity()
		if err != nil {
			return invalid()
		}
		if lock.ID != r.ID {
			continue
		}
		if importing {
			if p.PackLockSHA256 == r.Lock {
				return nil
			}
			if lock.Version == r.Version {
				return conflict()
			}
			if !p.RecoveryOnly {
				return r.fail("ACTIVE_PACK", "An active workflow cannot be replaced by a catalog entry.")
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
		return r.output(doc, out, nil, pos-1)
	}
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
			d.ReadOnlyPacks = slices.Delete(d.ReadOnlyPacks, i, i+1)
		case p.PackLockSHA256 == r.Lock:
			return nil
		case lock.Version == r.Version:
			return conflict()
		default:
			r.Action, r.Apply = "replace", "reload"
			d.ReadOnlyPacks[i] = candidate
		}
		return r.output(doc, out, d.ReadOnlyPacks, -1)
	}
	if importing {
		r.Action, r.Apply = "add", "reload"
		return r.output(doc, out, append(d.ReadOnlyPacks, candidate), -1)
	}
	if r.Lock == "" {
		return r.fail("PACK_NOT_FOUND", "Check the workflow ID in this site's catalog.")
	}
	return nil
}

func (d deployment) checkReference(wf *pack.AST, id string) bool {
	if d.Volumes[safefs.Reference] == "" {
		return false
	}
	root, err := openReference(d.Volumes[safefs.Reference])
	if err != nil {
		return false
	}
	defer func() { _ = root.Close() }()
	reg, err := pack.NewReferenceRegistry(root, d.Reference, d.References)
	if err != nil {
		return false
	}
	_, err = reg.Register(wf, []string{id})
	return err == nil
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

func (r *catalogChange) output(doc map[string]any, out string, entries []localPack, retire int) error {
	if out == "" {
		return nil
	}
	if retire >= 0 {
		item := doc[fieldKey(doc, "ExecutionPacks")].([]any)[retire].(map[string]any)
		item[fieldKey(item, "RecoveryOnly")] = true
	} else {
		doc[fieldKey(doc, "ReadOnlyPacks")] = entries
	}
	data, err := json.MarshalIndent(doc, "", "  ")
	if err != nil {
		return err
	}
	root, err := openRoot(filepath.Dir(out), safefs.Work)
	if err == nil {
		defer func() { _ = root.Close() }()
		err = root.Write(filepath.Base(out), bytes.NewReader(append(data, '\n')), false)
	}
	if err != nil {
		return r.fail("OUTPUT_UNAVAILABLE", "Choose a new file in a writable directory. Existing files are never replaced.")
	}
	r.Written = true
	return nil
}
