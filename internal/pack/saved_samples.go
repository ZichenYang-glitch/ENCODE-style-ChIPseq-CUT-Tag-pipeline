package pack

import (
	"crypto/rand"
	"io/fs"
	"time"
)

// SavedCells projects only declared, non-file cells. A file can only return
// through a fresh sealed proposal bound to the destination draft.
func (a *AST) SavedCells(row WorkbenchRow) map[string]string {
	cells := map[string]string{}
	for k, v := range row.Cells {
		if a.cells[k] != nil {
			cells[k] = v
		}
	}
	for _, k := range a.decl.Engine.Sheet.Paths {
		delete(cells, k)
	}
	return cells
}

// SavedReads verifies the same owner, column and file revision used at
// admission. Confirm will reopen and hash each selected file before saving.
func (a *AST) SavedReads(s *Scanner, row WorkbenchRow, bindings map[string]ScanBinding) (map[string]ScanBinding, error) {
	reads := map[string]ScanBinding{}
	owner, ok := row.Cells["sample_id"]
	if !ok {
		owner = row.Cells["sample"]
	}
	for _, k := range a.decl.Engine.Sheet.Paths {
		ref := row.Cells[k]
		if ref == "" {
			continue
		}
		b, ok := bindings[ref]
		if !ok || b.Owner != owner || b.Column != k || b.SHA == "" || s.Check(b) != nil {
			return nil, fs.ErrInvalid
		}
		reads[k] = b
	}
	return reads, nil
}

// ProposeSaved reissues handles only for the selected records, without listing a directory.
func (s *Scanner) ProposeSaved(a *AST, user, draft, contract string, revision int64, rows []WorkbenchRow, bindings map[string]ScanBinding, bound map[string]bool) (object, error) {
	if s == nil || len(rows) == 0 {
		return nil, fs.ErrInvalid
	}
	now := time.Now()
	v := &scanRecord{user: user, draft: draft, contract: contract, revision: revision, expires: now.Add(5 * time.Minute), pathCols: a.PathColumns(), files: []object{}, bindings: map[string]ScanBinding{}}
	entries := []object{}
	for _, row := range rows {
		reads, e := a.SavedReads(s, row, bindings)
		if e != nil || len(reads) == 0 {
			return nil, fs.ErrInvalid
		}
		cells := a.SavedCells(row)
		for _, k := range a.decl.Engine.Sheet.Paths {
			cells[k] = ""
			if b, ok := reads[k]; ok {
				if bound[b.Stamp] {
					return nil, fs.ErrInvalid
				}
				bound[b.Stamp] = true
				ref := "file-" + rand.Text()
				cells[k] = ref
				v.bindings[ref] = b
			}
		}
		entry := object{"operation": "add", "row_id": nil, "cells": cells}
		if len(row.Annotations) > 0 {
			entry["annotations"] = row.Annotations
		}
		entries = append(entries, entry)
	}
	s.mu.Lock()
	defer s.mu.Unlock()
	s.expire(now)
	if len(s.scans) >= 32 {
		return nil, fs.ErrInvalid
	}
	return s.seal(v, rand.Text(), entries, []object{}, now, nil)
}
