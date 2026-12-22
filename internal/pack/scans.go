package pack

import (
	"context"
	"crypto/rand"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
	js "github.com/santhosh-tekuri/jsonschema/v6"
	"io"
	"io/fs"
	"maps"
	"path"
	"regexp"
	"slices"
	"strconv"
	"strings"
	"sync"
	"syscall"
	"time"
)

type ScanBinding struct {
	Owner, Column string
	SHA           string
	Root, Path    string
	Size          int64
	Stamp         string
	Modified      int64 `json:"-"`
}

var ErrScanTooLarge = errors.New("scan exceeds the directory or page limit")

func (b ScanBinding) file(ref string) object {
	return object{"file_ref": ref, "display_path": b.Path, "size_bytes": b.Size, "mtime": time.Unix(0, b.Modified).UTC()}
}

type scanRecord struct {
	user, draft, contract, root, prefix string
	revision                            int64
	expires                             time.Time
	proposal                            json.RawMessage
	digest                              string
	pathCols                            []string
	files                               []object
	grouped                             bool
	meta                                object
	entries, issues                     []object
	bindings                            map[string]ScanBinding
}
type Scanner struct {
	Roots map[string]*safefs.Root
	mu    sync.Mutex
	scans map[string]*scanRecord
}

func (s *Scanner) RootsView() []object {
	out := []object{}
	if s != nil {
		for _, k := range slices.Sorted(maps.Keys(s.Roots)) {
			out = append(out, object{"root_id": k, "display_name": k})
		}
	}
	return out
}
func (s *Scanner) stat(root, name string) (ScanBinding, error) {
	if s == nil || s.Roots[root] == nil {
		return ScanBinding{}, fs.ErrNotExist
	}
	f, e := s.Roots[root].Read(name)
	if e != nil {
		return ScanBinding{}, e
	}
	defer func() { _ = f.Close() }()
	info, e := f.Stat()
	if e != nil {
		return ScanBinding{}, e
	}
	return ScanBinding{Root: root, Path: name, Size: info.Size(), Stamp: FileStamp(info), Modified: info.ModTime().UnixNano()}, nil
}

// FileStamp identifies the same object and revision across a reopen.
func FileStamp(info fs.FileInfo) string {
	st := info.Sys().(*syscall.Stat_t)
	// JCS numbers cannot represent nanoseconds or all inode numbers exactly.
	return fmt.Sprintf("%d:%d:%d:%d:%d", st.Dev, st.Ino, info.ModTime().UnixNano(), st.Ctim.Sec, st.Ctim.Nsec)
}
func (s *Scanner) Check(b ScanBinding) error {
	got, e := s.stat(b.Root, b.Path)
	b.SHA, b.Owner, b.Column = "", "", ""
	got.Modified, b.Modified = 0, 0
	if e != nil || got != b {
		return fs.ErrInvalid
	}
	return nil
}
func (a *AST) PathColumns() []string { return slices.Clone(a.decl.Engine.Sheet.Paths) }

var mate = regexp.MustCompile(`(?i)^(.+?)[_.-]R?([12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$`)

func genericSampleName(name string) string {
	if strings.HasPrefix(name, ".") {
		return ""
	}
	base := name
	if strings.HasSuffix(strings.ToLower(base), ".gz") && len(base) > 3 {
		base = base[:len(base)-3]
	}
	if ext := path.Ext(base); ext != "" && ext != base {
		base = base[:len(base)-len(ext)]
	}
	return base
}

// GroupPageFit checks a candidate without modifying it. Scan uses the raw
// file view when the check is nil.
type GroupPageFit func(page object) (bool, error)

func (s *Scanner) Scan(ctx context.Context, a *AST, user, draft, contract string, revision int64, root, prefix, cursor string, fits GroupPageFit) (object, error) {
	grouped := fits != nil
	if s == nil || s.Roots[root] == nil {
		return nil, fs.ErrNotExist
	}
	if prefix != "" && !ReferencePath(prefix) {
		return nil, fs.ErrInvalid
	}
	s.mu.Lock()
	defer s.mu.Unlock()
	now := time.Now()
	s.expire(now)
	var v *scanRecord
	var proposalID string
	offset := 0
	if cursor != "" {
		key, num, ok := strings.Cut(cursor, ".")
		n, e := strconv.Atoi(num)
		v = s.scans[key]
		if !ok || e != nil || v == nil || v.user != user || v.draft != draft || v.revision != revision || v.contract != contract || v.root != root || v.prefix != prefix || v.grouped != grouped || n < 0 || n >= v.count() {
			return nil, fs.ErrInvalid
		}
		offset, proposalID = n, key
	} else {
		if len(s.scans) >= 32 {
			return nil, errors.New("scan capacity reached")
		}
		proposalID = rand.Text()
		var colSchema *js.Schema
		if col, ok := a.genericPathColumn(); ok {
			if raw := asObject(a.cells[col]); raw != nil {
				var err error
				colSchema, err = compileSchema(raw)
				if err != nil {
					return nil, err
				}
			}
		}
		v = &scanRecord{grouped: grouped, user: user, draft: draft, contract: contract, revision: revision, root: root, prefix: prefix, expires: now.Add(5 * time.Minute), pathCols: a.PathColumns(), files: []object{}}
		pending := []string{prefix}
		visited := 0
		var files []scanFile
		for len(pending) > 0 {
			if err := ctx.Err(); err != nil {
				return nil, err
			}
			dir := pending[0]
			pending = pending[1:]
			name := dir
			if name == "" {
				name = "."
			}
			fd, e := s.Roots[root].Directory(name)
			if e != nil {
				return nil, e
			}
			children, e := fd.ReadDir(2001 - visited)
			_ = fd.Close()
			if e != nil && !errors.Is(e, io.EOF) {
				return nil, e
			}
			visited += len(children)
			if visited > 2000 {
				return nil, ErrScanTooLarge
			}
			slices.SortFunc(children, func(a, b fs.DirEntry) int { return strings.Compare(a.Name(), b.Name()) })
			for _, f := range children {
				name := path.Join(dir, f.Name())
				if !ReferencePath(name) {
					continue
				}
				if f.IsDir() {
					pending = append(pending, name)
					continue
				}
				if !f.Type().IsRegular() {
					continue
				}
				b, e := s.stat(root, name)
				if e != nil {
					return nil, e
				}
				ref := "file-" + rand.Text()
				if !grouped {
					v.files = append(v.files, b.file(ref))
				}
				files = append(files, scanFile{ref, b})
			}
		}
		entries, issues, bindings := a.groupFiles(files, colSchema)
		v.bindings = bindings
		return s.seal(v, proposalID, entries, issues, now, fits)
	}
	return v.page(offset, proposalID, fits)
}

type scanFile struct {
	ref     string
	binding ScanBinding
}

// groupFiles uses traversal order for conflict hints and sample order for rows.
func (a *AST) groupFiles(files []scanFile, colSchema *js.Schema) (entries, issues []object, bindings map[string]ScanBinding) {
	genericCol, genericMode := a.genericPathColumn()
	bindings = map[string]ScanBinding{}
	pairs := map[string]map[string]string{}
	generic := map[string]string{}
	issues = []object{}
	addIssue := func(code, path string) object {
		issue := object{"code": code, "message": code, "path": path, "severity": "error"}
		issues = append(issues, issue)
		return issue
	}
	for _, file := range files {
		ref, b := file.ref, file.binding
		name := b.Path
		if genericMode {
			if colSchema != nil && validate(colSchema, name) != nil {
				continue
			}
			sample := genericSampleName(path.Base(name))
			if !a.validSample(sample) {
				addIssue("INVALID_SAMPLE_ID", name)
				continue
			}
			if prev, exists := generic[sample]; exists {
				issue := addIssue("AMBIGUOUS_SAMPLE_FILE", name)
				if prev != "" {
					issue["hint"] = bindings[prev].Path
					generic[sample] = ""
					delete(bindings, prev)
				}
				continue
			}
			b.Owner, b.Column = sample, genericCol
			bindings[ref] = b
			generic[sample] = ref
			continue
		}
		m := mate.FindStringSubmatch(path.Base(name))
		if m == nil {
			continue
		}
		sample := m[1]
		if !a.validSample(sample) {
			addIssue("INVALID_SAMPLE_ID", name)
			continue
		}
		if pairs[sample] == nil {
			pairs[sample] = map[string]string{}
		}
		if prev := pairs[sample][m[2]]; prev != "" {
			addIssue("AMBIGUOUS_READ_PAIR", name)["hint"] = bindings[prev].Path
		}
		b.Owner, b.Column = sample, "fastq_"+m[2]
		bindings[ref] = b
		pairs[sample][m[2]] = ref
	}
	entries = []object{}
	sampleCol := "sample"
	if a.cells["sample_id"] != nil {
		sampleCol = "sample_id"
	}
	if genericMode {
		for _, sample := range slices.Sorted(maps.Keys(generic)) {
			if generic[sample] == "" {
				continue
			}
			entries = append(entries, object{"operation": "add", "row_id": nil, "cells": map[string]string{sampleCol: sample, genericCol: generic[sample]}})
		}
		if len(entries) == 0 && len(issues) == 0 {
			addIssue("NO_COMPATIBLE_FILES", "samples")
		}
		return entries, issues, bindings
	}
	cols := a.decl.Engine.Sheet.Paths
	for _, sample := range slices.Sorted(maps.Keys(pairs)) {
		reads := pairs[sample]
		if len(cols) == 0 || reads["1"] == "" || len(cols) == 1 && reads["2"] != "" || len(cols) > 1 && reads["2"] == "" && !slices.Contains(a.optional, "fastq_2") {
			addIssue("INCOMPLETE_READ_PAIR", sample)
			continue
		}
		cells := map[string]string{sampleCol: sample, "fastq_1": reads["1"]}
		if len(cols) > 1 {
			cells["fastq_2"] = reads["2"]
		}
		if a.cells["layout"] != nil {
			cells["layout"] = "SE"
			if reads["2"] != "" {
				cells["layout"] = "PE"
			}
		}
		entries = append(entries, object{"operation": "add", "row_id": nil, "cells": cells})
	}
	if len(entries) == 0 && len(issues) == 0 {
		addIssue("NO_COMPATIBLE_READS", "samples")
	}
	return entries, issues, bindings
}

func (s *Scanner) expire(now time.Time) {
	if s.scans == nil {
		s.scans = map[string]*scanRecord{}
	}
	for k, v := range s.scans {
		if !now.Before(v.expires) {
			delete(s.scans, k)
		}
	}
}

func (s *Scanner) seal(v *scanRecord, proposalID string, entries, issues []object, now time.Time, fits GroupPageFit) (object, error) {
	proposal := object{"schema_version": "pairing-proposal-v1", "proposal_id": proposalID, "scan_id": rand.Text(), "draft_id": v.draft, "base_revision": v.revision, "contract_sha256": v.contract, "entries": entries, "issues": issues, "created_at": now.UTC(), "expires_at": v.expires.UTC()}
	raw, e := json.Marshal(proposal)
	if e != nil {
		return nil, e
	}
	v.proposal, e = jcs.Transform(raw)
	if e != nil {
		return nil, e
	}
	v.digest = Digest(v.proposal)
	if v.grouped {
		proposal["proposal_digest"] = v.digest
		v.meta, v.entries, v.issues = proposal, entries, issues
	}
	page, err := v.page(0, proposalID, fits)
	if err == nil {
		s.scans[proposalID] = v
	}
	return page, err
}

func (v *scanRecord) count() int {
	if v.grouped {
		return len(v.entries) + len(v.issues)
	}
	return len(v.files)
}

func (v *scanRecord) page(offset int, proposalID string, fits GroupPageFit) (object, error) {
	total := v.count()
	end := min(offset+100, total)
	for {
		out := object{"proposal_digest": v.digest, "pairing_proposal": nil, "next_cursor": nil, "complete": end == total}
		if end < total {
			out["next_cursor"] = proposalID + "." + strconv.Itoa(end)
		}
		if !v.grouped {
			var proposal object
			if err := json.Unmarshal(v.proposal, &proposal); err != nil {
				return nil, err
			}
			proposal["proposal_digest"] = v.digest
			out["scan_id"], out["pairing_proposal"], out["files"] = proposal["scan_id"], proposal, v.files[offset:end]
			return out, nil
		}
		out["scan_id"], out["total_entries"], out["total_issues"] = v.meta["scan_id"], len(v.entries), len(v.issues)
		key := "pairing_page"
		if offset == 0 && end == total {
			key = "pairing_proposal"
		}
		out[key], out["files"] = v.groupPage(offset, end)
		ok, err := fits(out)
		if err != nil {
			return nil, err
		}
		if ok {
			return out, nil
		}
		if end-offset <= 1 {
			return nil, ErrScanTooLarge
		}
		end = offset + (end-offset)/2
	}
}

// Each cursor advances over whole entries, followed by any diagnostics.
func (v *scanRecord) groupPage(start, end int) (object, []object) {
	n := len(v.entries)
	entries := v.entries[min(start, n):min(end, n)]
	part := maps.Clone(v.meta)
	part["entries"], part["issues"] = entries, v.issues[max(start-n, 0):max(end-n, 0)]
	files := []object{}
	for _, entry := range entries {
		cells := entry["cells"].(map[string]string)
		for _, col := range v.pathCols {
			if ref := cells[col]; ref != "" {
				files = append(files, v.bindings[ref].file(ref))
			}
		}
	}
	return part, files
}

type Pairing struct {
	Scan    string `json:"scan_id"`
	Entries []struct {
		Cells       map[string]string `json:"cells"`
		Annotations map[string]string `json:"annotations,omitempty"`
	} `json:"entries"`
	Issues []DraftIssue `json:"issues"`
}

func (s *Scanner) Confirm(ctx context.Context, user, draft, contract, id, digest string, revision int64) (out Pairing, bindings map[string]ScanBinding, err error) {
	if s == nil {
		return out, nil, fs.ErrInvalid
	}
	s.mu.Lock()
	v := s.scans[id]
	s.mu.Unlock() // Records are immutable after publication.
	if v == nil || v.user != user || v.draft != draft || v.contract != contract || v.revision != revision || !time.Now().Before(v.expires) || v.digest != digest {
		return out, nil, fs.ErrInvalid
	}
	if e := json.Unmarshal(v.proposal, &out); e != nil || len(out.Issues) > 0 {
		return out, nil, fs.ErrInvalid
	}
	bindings = map[string]ScanBinding{}
	for _, entry := range out.Entries {
		for _, col := range v.pathCols {
			ref := entry.Cells[col]
			if ref == "" {
				continue
			}
			b, ok := v.bindings[ref]
			if !ok || b.Column != col {
				return out, nil, fs.ErrInvalid
			}
			if e := ctx.Err(); e != nil {
				return out, nil, e
			}
			expected := b.SHA
			b, e := s.pin(b)
			if e != nil || expected != "" && expected != b.SHA {
				return out, nil, fs.ErrInvalid
			}
			bindings[ref] = b
		}
	}
	return out, bindings, ctx.Err()
}

func (s *Scanner) pin(b ScanBinding) (ScanBinding, error) {
	if e := s.Check(b); e != nil {
		return b, e
	}
	fd, e := s.Roots[b.Root].Read(b.Path)
	if e != nil {
		return b, e
	}
	h := sha256.New()
	n, e := io.Copy(h, io.LimitReader(fd, b.Size+1))
	_ = fd.Close()
	if e != nil || n != b.Size || s.Check(b) != nil {
		return b, fs.ErrInvalid
	}
	b.SHA = fmt.Sprintf("%x", h.Sum(nil))
	return b, nil
}
