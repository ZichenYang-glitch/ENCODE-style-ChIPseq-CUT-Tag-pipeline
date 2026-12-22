package httpapi

import (
	"context"
	"crypto/rand"
	"encoding/json"
	"fmt"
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
	// A page can end inside the draft, before the first Run has been
	// returned. Keep that first visible Run as the upper bound throughout.
	var through int64
	var start, nextDraft int
	inDraft := true
	cursor := func(draft bool, position int64, index int) string {
		key := fmt.Sprintf("%d.%d", position, index)
		if draft {
			key = "d" + key
		}
		return key + "." + pack.Digest([]byte(fmt.Sprintf("%s/%d/%s/%s", d.ID, d.Revision, key, query)))
	}
	v, present := m["cursor"]
	if present {
		fields := strings.Split(str(v), ".")
		if len(fields) != 3 {
			return nil, invalid
		}
		var pos string
		pos, inDraft = strings.CutPrefix(fields[0], "d")
		through, _ = strconv.ParseInt(pos, 10, 64)
		start, _ = strconv.Atoi(fields[1])
		if through < 0 || !inDraft && through == 0 || start < 0 || str(v) != cursor(inDraft, through, start) {
			return nil, invalid
		}
	}
	out := object{"scan_id": rand.Text(), "files": []object{}, "pairing_proposal": nil, "next_cursor": nil, "has_runs": false, "incompatible_runs": false}
	hits := []object{}
	resumeAt := through
	if inDraft {
		resumeAt = 0
	}
	matches := func(fields map[string]string) bool {
		for _, v := range fields {
			if v != "" && strings.Contains(strings.ToLower(v), query) {
				return true
			}
		}
		return false
	}
	bound := d.boundFiles()
	add := func(position int64, id, created string, rows []row, bindings map[string]pack.ScanBinding) bool {
		for i, r := range rows {
			if position == resumeAt && i < start {
				continue
			}
			cells := s.Workflow.SavedCells(r)
			if !matches(cells) && !matches(r.Annotations) {
				continue
			}
			if len(hits) == samplePageSize {
				if position == 0 {
					nextDraft = i
				} else {
					out["next_cursor"] = cursor(false, position, i)
				}
				return false
			}
			reads, e := s.Workflow.SavedReads(s.Scanner, r, bindings)
			alreadyBound := false
			for _, b := range reads {
				alreadyBound = alreadyBound || bound[b.Stamp]
			}
			hit := object{
				"run_id": nullable(id), "created_at": created, "record": i + 1, "cells": cells,
				"has_files": len(reads) > 0, "needs_pairing": e != nil, "already_bound": alreadyBound,
			}
			if len(r.Annotations) > 0 {
				hit["annotations"] = r.Annotations
			}
			hits = append(hits, hit)
		}
		return true
	}
	more := !inDraft || add(0, "", d.Updated, d.Rows, d.bindings)
	var err error
	if !present || through != 0 {
		err = s.Store.VisitSampleRuns(ctx, p, d.Workflow, "", through, func(item run.SampleRun) bool {
			out["has_runs"] = true
			if !more {
				through = item.Position
				return false
			}
			rows, bindings := s.runRows(item)
			if rows == nil {
				out["incompatible_runs"] = true
				return true
			}
			return add(item.Position, item.ID, item.Created, rows, bindings)
		})
	}
	if !more {
		out["next_cursor"] = cursor(true, through, nextDraft)
	}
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
		Notes    []pack.FrozenSample `json:"sample_annotations"`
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
	if len(v.Notes) > 0 {
		ids := pack.SampleIDs(inputs)
		if len(ids) != len(rows) || len(v.Notes) != len(rows) {
			return nil, nil
		}
		for i, note := range v.Notes {
			if note.SampleID != ids[i] {
				return nil, nil
			}
			rows[i].Annotations = note.Annotations
		}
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
	err := s.Store.VisitSampleRuns(ctx, p, d.Workflow, id, 0, func(item run.SampleRun) bool {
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

// Only the owner may attach the frozen annotations to a handoff. A grant
// to read the published generation alone does not grant access to inputs.
func (s *server) sampleAnnotations(ctx context.Context, p run.Principal, workflow, id string) ([]pack.FrozenSample, error) {
	var snapshot struct {
		Notes []pack.FrozenSample `json:"sample_annotations"`
	}
	result := run.ErrDenied
	err := s.Store.VisitSampleRuns(ctx, p, workflow, id, 0, func(item run.SampleRun) bool {
		result = json.Unmarshal(item.Payload, &snapshot)
		return false
	})
	if err != nil {
		return nil, err
	}
	if result != nil {
		return nil, result
	}
	if snapshot.Notes == nil {
		return []pack.FrozenSample{}, nil
	}
	return snapshot.Notes, nil
}
