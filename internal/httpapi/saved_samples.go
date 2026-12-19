package httpapi

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"strconv"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

const samplePageSize = 20

// A saved source is the caller's current draft or the frozen inputs of
// an active Run. Never infer bindings from fields supplied by a client.
func (s *server) savedSamples(ctx context.Context, p run.Principal, d draft, m object) (object, error) {
	if _, ok := m["sample_run_id"]; ok {
		return s.savedProposal(ctx, p, d, m)
	}
	query, ok := m["sample_query"].(string)
	if !ok || utf8.RuneCountInString(query) > 256 || !exact(m, "sample_query") && !exact(m, "sample_query", "cursor") {
		return nil, invalid
	}
	query = strings.ToLower(strings.TrimSpace(query))
	offset := 0
	if v, present := m["cursor"]; present {
		n, e := strconv.Atoi(str(v))
		if e != nil || n < 0 {
			return nil, invalid
		}
		offset = n
	}
	out := object{"scan_id": rand.Text(), "files": []object{}, "pairing_proposal": nil, "next_cursor": nil, "has_runs": false, "incompatible_runs": false}
	hits := []object{}
	skip := offset
	bound := d.boundFiles()
	add := func(id, created string, rows []row, bindings map[string]pack.ScanBinding) bool {
		for i, r := range rows {
			cells := s.Workflow.SavedCells(r)
			matched := false
			for _, v := range cells {
				if v != "" && strings.Contains(strings.ToLower(v), query) {
					matched = true
					break
				}
			}
			if !matched {
				continue
			}
			if skip > 0 {
				skip--
				continue
			}
			if len(hits) == samplePageSize {
				out["next_cursor"] = strconv.Itoa(offset + len(hits))
				return false
			}
			reads, e := s.Workflow.SavedReads(s.Scanner, r, bindings)
			inDraft := false
			for _, b := range reads {
				inDraft = inDraft || bound[b.Stamp]
			}
			hits = append(hits, object{
				"run_id": nullable(id), "created_at": created, "record": i + 1, "cells": cells,
				"has_files": len(reads) > 0, "needs_pairing": e != nil, "already_bound": inDraft,
			})
		}
		return true
	}
	more := add("", d.Updated, d.Rows, d.bindings)
	err := s.Store.VisitSampleRuns(ctx, p, d.Workflow, "", func(item run.SampleRun) bool {
		out["has_runs"] = true
		if !more {
			return false
		}
		rows, bindings := s.runRows(item)
		if rows == nil {
			out["incompatible_runs"] = true
			return true
		}
		return add(item.ID, item.Created, rows, bindings)
	})
	out["saved_samples"] = hits
	return out, err
}

func (s *server) runRows(item run.SampleRun) ([]row, map[string]pack.ScanBinding) {
	if item.Contract != s.contract {
		return nil, nil
	}
	var v struct {
		Lock     string `json:"pack_lock_sha256"`
		Inputs   json.RawMessage
		Bindings map[string]pack.ScanBinding
	}
	if json.Unmarshal(item.Payload, &v) != nil || v.Lock != s.Workflow.LockDigest() {
		return nil, nil
	}
	inputs, e := parseObject(v.Inputs)
	if e != nil {
		return nil, nil
	}
	rows, e := normalizedRows(inputs)
	if e != nil {
		return nil, nil
	}
	return rows, v.Bindings
}

func (d draft) boundFiles() map[string]bool {
	bound := map[string]bool{}
	for _, b := range d.bindings {
		bound[b.Stamp] = true
	}
	return bound
}

func (s *server) savedProposal(ctx context.Context, p run.Principal, d draft, m object) (object, error) {
	id := str(m["sample_run_id"])
	records, _ := m["records"].([]any)
	if !exact(m, "sample_run_id", "records") || !identifier.MatchString(id) || len(records) == 0 || len(records) > samplePageSize {
		return nil, invalid
	}
	var rows []row
	var bindings map[string]pack.ScanBinding
	err := s.Store.VisitSampleRuns(ctx, p, d.Workflow, id, func(item run.SampleRun) bool {
		rows, bindings = s.runRows(item)
		return false
	})
	if err != nil {
		return nil, err
	}
	selected := []row{}
	seen := map[int64]bool{}
	for _, v := range records {
		n := revision(v)
		if n < 1 || n > int64(len(rows)) || seen[n] {
			return nil, invalid
		}
		seen[n] = true
		selected = append(selected, rows[n-1])
	}
	proposal, err := s.Scanner.ProposeSaved(s.Workflow, p.User, d.ID, d.Contract, d.Revision, selected, bindings, d.boundFiles())
	if err != nil {
		return nil, problem{422, "PAIRING_CONFIRMATION_REQUIRED"}
	}
	return proposal, nil
}
