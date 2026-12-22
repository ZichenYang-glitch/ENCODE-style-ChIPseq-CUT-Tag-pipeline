package sqlite

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"fmt"
	"os"
	"reflect"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func openViewTestStore(t *testing.T) *Store {
	t.Helper()
	dir, err := os.Open(t.TempDir())
	must(t, err)
	t.Cleanup(func() { _ = dir.Close() })
	s, err := Open(t.Context(), dir)
	must(t, err)
	t.Cleanup(func() { _ = s.Close() })
	return s
}

func testPrincipal(t *testing.T, s *Store, user string, scope auth.Scope) run.Principal {
	t.Helper()
	ctx := t.Context()
	must(t, s.PutUser(ctx, user, user, "hash", "member"))
	now := time.Now()
	cred, err := auth.NewToken(user, scope, now, now.Add(time.Hour))
	must(t, err)
	must(t, s.PutSession(ctx, cred.Record))
	return run.Principal{User: user, Session: cred.Record.SessionID, Scopes: uint8(scope)}
}

func TestDraftSummaries(t *testing.T) {
	ctx := t.Context()
	s := openViewTestStore(t)
	alice := testPrincipal(t, s, "alice", auth.Read|auth.Draft)
	bob := testPrincipal(t, s, "bob", auth.Read|auth.Draft)
	contract := strings.Repeat("a", 64)

	// Workbench draft with explicit updated_at and sample_rows.
	wbPayload, err := json.Marshal(map[string]any{
		"updated_at": "2026-12-21T07:30:00.123456Z",
		"sample_rows": []map[string]any{
			{"row_id": "r1", "cells": map[string]string{"sample": "S1"}},
			{"row_id": "r2", "cells": map[string]string{"sample": "S2"}},
		},
		"samples": []map[string]any{{"sample": "ignored"}},
	})
	must(t, err)
	_, err = s.SaveDraft(ctx, alice, DraftInput{Workflow: "wf-wb", Contract: contract, Payload: wbPayload})
	must(t, err)

	// Legacy normalized draft using samples and falling back to created_at.
	legacySaved, err := s.SaveDraft(ctx, alice, DraftInput{
		Workflow: "wf-legacy",
		Contract: contract,
		Payload:  []byte(`{"config":{},"options":{},"samples":[{"sample":"A"},{"sample":"B"},{"sample":"C"}]}`),
	})
	must(t, err)

	// Empty sample_rows and non-string/empty updated_at fall back to created_at.
	emptySaved, err := s.SaveDraft(ctx, alice, DraftInput{
		Workflow: "wf-empty",
		Contract: contract,
		Payload:  []byte(`{"sample_rows":[],"updated_at":""}`),
	})
	must(t, err)
	numTimeSaved, err := s.SaveDraft(ctx, alice, DraftInput{
		Workflow: "wf-num-time",
		Contract: contract,
		Payload:  []byte(`{"sample_rows":[{"row_id":"r1","cells":{}}],"updated_at":123}`),
	})
	must(t, err)
	nullRowsLegacySaved, err := s.SaveDraft(ctx, alice, DraftInput{
		Workflow: "wf-null-rows",
		Contract: contract,
		Payload:  []byte(`{"sample_rows":null,"samples":[{"sample":"A"}]}`),
	})
	must(t, err)

	// Snapshot-only workflow (no draft) must never be reported as a draft.
	snapDraft, err := s.SaveDraft(ctx, alice, DraftInput{
		Workflow: "wf-snap-only",
		Contract: contract,
		Payload:  []byte(`{"config":{},"options":{},"samples":[]}`),
	})
	must(t, err)
	_, err = s.IssueSnapshot(ctx, alice, run.SnapshotRequest{
		DraftInput:  DraftInput{Workflow: "wf-snap-only", Contract: contract, Revision: snapDraft.Revision, Payload: []byte(`{"config":{},"options":{},"samples":[]}`)},
		DraftID:     snapDraft.SnapshotID,
		DraftDigest: snapDraft.Digest,
	}, []byte("[]"), time.Now().Add(time.Hour))
	must(t, err)
	must(t, s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(ctx, "UPDATE input_snapshots SET source_draft_id=NULL WHERE workflow_id='wf-snap-only'")
		if e != nil {
			return e
		}
		_, e = q.db.ExecContext(ctx, "DELETE FROM input_snapshots WHERE owner_id='alice' AND workflow_id='wf-snap-only' AND kind='draft'")
		return e
	}))

	// Bob owns a different draft on wf-wb and a corrupt draft on wf-bob-corrupt.
	_, err = s.SaveDraft(ctx, bob, DraftInput{
		Workflow: "wf-wb",
		Contract: contract,
		Payload:  []byte(`{"sample_rows":[{"row_id":"b1","cells":{}}],"updated_at":"2026-12-21T08:00:00Z"}`),
	})
	must(t, err)
	must(t, s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at)
			VALUES('bad-bob','bob','wf-bob-corrupt',1,'draft','{broken','00','`+contract+`','[]','2026-12-21T00:00:00.000000Z','9999-12-31T23:59:59.999999Z')`)
		return e
	}))

	// Alice also has a corrupt draft on an off-page/read-only workflow.
	must(t, s.write(ctx, func(q *Queries) error {
		_, e := q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at)
			VALUES('bad-offpage','alice','wf-offpage',1,'draft','{"config":{}}','00','`+contract+`','[]','2026-12-21T00:00:00.000000Z','9999-12-31T23:59:59.999999Z')`)
		return e
	}))

	got, err := s.DraftSummaries(ctx, alice, []string{"wf-wb", "wf-legacy", "wf-empty", "wf-num-time", "wf-null-rows", "wf-missing", "wf-snap-only", "wf-bob-corrupt"})
	must(t, err)
	want := map[string]map[string]any{
		"wf-wb":        {"sample_count": int64(2), "updated_at": "2026-12-21T07:30:00.123456Z"},
		"wf-legacy":    {"sample_count": int64(3), "updated_at": legacySaved.Created},
		"wf-empty":     {"sample_count": int64(0), "updated_at": emptySaved.Created},
		"wf-num-time":  {"sample_count": int64(1), "updated_at": numTimeSaved.Created},
		"wf-null-rows": {"sample_count": int64(1), "updated_at": nullRowsLegacySaved.Created},
	}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("got %#v, want %#v", got, want)
	}

	// Empty workflow list still succeeds for an authorized principal.
	empty, err := s.DraftSummaries(ctx, alice, nil)
	must(t, err)
	if len(empty) != 0 {
		t.Fatalf("expected empty summaries, got %#v", empty)
	}

	// Verify read-only transaction succeeds concurrently while BEGIN IMMEDIATE holds the writer lock.
	writeErr := make(chan error, 1)
	started := make(chan struct{})
	release := make(chan struct{})
	go func() {
		writeErr <- s.write(ctx, func(_ *Queries) error {
			close(started)
			<-release
			return nil
		})
	}()
	<-started
	readCtx, cancel := context.WithTimeout(ctx, 2*time.Second)
	defer cancel()
	concurrent, err := s.DraftSummaries(readCtx, alice, []string{"wf-wb"})
	close(release)
	must(t, <-writeErr)
	must(t, err)
	if !reflect.DeepEqual(concurrent, map[string]map[string]any{"wf-wb": want["wf-wb"]}) {
		t.Fatalf("concurrent read mismatch: %#v", concurrent)
	}
}

func TestDraftSummariesAuthAndCorruptDrafts(t *testing.T) {
	ctx := t.Context()
	s := openViewTestStore(t)
	alice := testPrincipal(t, s, "alice", auth.Read|auth.Draft)
	contract := strings.Repeat("b", 64)

	// Draft-only token lacks Read scope, even with no requested workflows.
	now := time.Now()
	draftOnly, err := auth.NewToken("alice", auth.Draft, now, now.Add(time.Hour))
	must(t, err)
	must(t, s.PutSession(ctx, draftOnly.Record))
	if _, err := s.DraftSummaries(ctx, run.Principal{User: "alice", Session: draftOnly.Record.SessionID, Scopes: run.Draft}, nil); !errors.Is(err, run.ErrDenied) {
		t.Fatalf("expected ErrDenied for draft-only scope, got %v", err)
	}
	if _, err := s.DraftSummaries(ctx, run.Principal{User: "other", Session: alice.Session, Scopes: run.Read}, []string{"wf-bad"}); !errors.Is(err, run.ErrDenied) {
		t.Fatalf("expected ErrDenied for mismatched user, got %v", err)
	}

	// Every abnormal draft shape fails closed with run.ErrInvalidDraft.
	for i, payload := range []string{
		"{broken",
		"{sample_rows:[]}",
		`{"sample_rows":[],}`,
		"",
		"[]",
		"null",
		"123",
		`"text"`,
		"true",
		"{}",
		`{"config":{}}`,
		`{"sample_rows":null}`,
		`{"sample_rows":{}}`,
		`{"sample_rows":"bad"}`,
		`{"samples":null}`,
		`{"samples":{}}`,
		`{"samples":42}`,
	} {
		wf := "wf-bad-" + string(rune('a'+i))
		must(t, s.write(ctx, func(q *Queries) error {
			_, e := q.db.ExecContext(ctx, `INSERT INTO input_snapshots(snapshot_id,owner_id,workflow_id,revision,kind,canonical_payload,payload_sha256,pack_contract_sha256,reference_set_json,created_at,expires_at)
				VALUES(?,?,?,1,'draft',?,'00',?,'[]','2026-12-21T00:00:00.000000Z','9999-12-31T23:59:59.999999Z')`, "snap-"+wf, "alice", wf, payload, contract)
			return e
		}))
		if _, err := s.DraftSummaries(ctx, alice, []string{wf}); !errors.Is(err, run.ErrInvalidDraft) {
			t.Fatalf("payload %q: got err=%v, want ErrInvalidDraft", payload, err)
		}
	}

	// Revoking session or disabling user denies subsequent reads.
	must(t, s.Logout(ctx, alice))
	if _, err := s.DraftSummaries(ctx, alice, []string{"wf-missing"}); !errors.Is(err, run.ErrDenied) {
		t.Fatalf("expected ErrDenied after logout, got %v", err)
	}
}

func draftAndAttemptFixture(t *testing.T) (*Store, run.Principal, run.Snapshot, string) {
	t.Helper()
	ctx := t.Context()
	s := openViewTestStore(t)
	alice := testPrincipal(t, s, "alice", auth.Read|auth.Draft|auth.Execute)
	d := DraftInput{Workflow: "wf", Contract: strings.Repeat("a", 64), Payload: []byte(`{"config":{},"options":{},"samples":[]}`)}
	saved, err := s.SaveDraft(ctx, alice, d)
	must(t, err)
	d.Revision = saved.Revision
	snap, err := s.IssueSnapshot(ctx, alice, run.SnapshotRequest{DraftInput: d, DraftID: saved.SnapshotID, DraftDigest: saved.Digest}, []byte("[]"), time.Now().Add(time.Hour))
	must(t, err)
	r, err := s.CreateRun(ctx, alice, run.CreateRequest{Key: "create", Workflow: d.Workflow, Contract: d.Contract, SnapshotID: snap.SnapshotID, Digest: snap.Digest})
	must(t, err)
	id := r.RunID
	first := InsertAttemptParams{RunID: id, AttemptID: "first", AttemptNo: 1, OwnerEpoch: 1, OperationKey: "one", CreatedAt: stamp(time.Now())}
	must(t, s.write(ctx, func(q *Queries) error { return q.InsertAttempt(ctx, first) }))
	return s, alice, saved, id
}

func TestDraftAndAttemptReadDuringWrite(t *testing.T) {
	ctx := t.Context()
	s, alice, saved, id := draftAndAttemptFixture(t)

	// Hold BEGIN IMMEDIATE until both readers have observed the committed versions.
	next := `{"sample_rows":[]}`
	at := time.Now().UTC().Truncate(time.Microsecond)
	done := make(chan string, 2)
	var pending map[string]bool
	err := s.write(ctx, func(q *Queries) error {
		_, err := q.db.ExecContext(ctx, "UPDATE input_snapshots SET revision=revision+1, canonical_payload=?, payload_sha256=? WHERE snapshot_id=?", next, digest([]byte(next)), saved.SnapshotID)
		if err != nil {
			return err
		}
		_, err = q.db.ExecContext(ctx, "UPDATE run_attempts SET state='failed', claimed_at=?, finished_at=?, exit_code=1 WHERE attempt_id='first'", stamp(at), stamp(at))
		if err != nil {
			return err
		}
		if err = q.InsertAttempt(ctx, InsertAttemptParams{RunID: id, AttemptID: "second", AttemptNo: 2, OwnerEpoch: 2, OperationKey: "two", CreatedAt: stamp(at)}); err != nil {
			return err
		}
		pending = map[string]bool{"GetDraft": true, "Attempt": true}
		go func() {
			got, err := s.GetDraft(ctx, alice, saved.Workflow, run.Read)
			if err != nil || !reflect.DeepEqual(got, saved) {
				t.Errorf("draft during write: %+v, %v", got, err)
			}
			done <- "GetDraft"
		}()
		go func() {
			got, err := s.Attempt(ctx, alice, id, "")
			if err != nil || got.Intent.Attempt != "first" || got.Phase != "reserved" || got.Exit != nil || !got.Finished.IsZero() {
				t.Errorf("attempt during write: %+v, %v", got, err)
			}
			done <- "Attempt"
		}()
		timeout := time.After(2 * time.Second)
		for len(pending) > 0 {
			select {
			case name := <-done:
				delete(pending, name)
			case <-timeout:
				return fmt.Errorf("readers still waiting for writer: %v", pending)
			}
		}
		return nil
	})
	// A regression to s.write blocks on the writer mutex even after cancellation.
	for range len(pending) {
		<-done
	}
	must(t, err)
	draft, err := s.GetDraft(ctx, alice, saved.Workflow, run.Draft)
	must(t, err)
	if draft.Revision != saved.Revision+1 || string(draft.Payload) != next || draft.Digest != digest(draft.Payload) {
		t.Fatalf("draft after commit: %+v", draft)
	}
	current, err := s.Attempt(ctx, alice, id, "")
	must(t, err)
	if current.Intent.Attempt != "second" || current.Intent.Number != 2 {
		t.Fatalf("latest attempt: %+v", current)
	}
	prior, err := s.Attempt(ctx, alice, id, "first")
	must(t, err)
	if prior.Intent.Attempt != "first" || prior.Phase != "failed" || prior.Exit == nil || *prior.Exit != 1 || !prior.Claimed.Equal(at) || !prior.Finished.Equal(at) {
		t.Fatalf("specified attempt: %+v", prior)
	}
	if _, err := s.Attempt(ctx, alice, id, "missing"); !errors.Is(err, sql.ErrNoRows) {
		t.Fatalf("missing attempt: %v", err)
	}
}

func TestDraftAndAttemptReadAccessAndCancellation(t *testing.T) {
	ctx := t.Context()
	s, p, saved, id := draftAndAttemptFixture(t)
	bob := testPrincipal(t, s, "bob", auth.Read)
	if _, err := s.GetDraft(ctx, p, saved.Workflow, run.Execute); !errors.Is(err, run.ErrDenied) {
		t.Fatalf("invalid draft scope: %v", err)
	}
	if _, err := s.GetDraft(ctx, bob, saved.Workflow, run.Read); !errors.Is(err, sql.ErrNoRows) {
		t.Fatalf("foreign draft: %v", err)
	}
	if _, err := s.GetDraftIdentity(ctx, bob, saved.Workflow); !errors.Is(err, sql.ErrNoRows) {
		t.Fatalf("foreign draft identity: %v", err)
	}
	if _, err := s.Attempt(ctx, bob, id, "first"); !errors.Is(err, run.ErrDenied) {
		t.Fatalf("foreign attempt: %v", err)
	}

	check := func(ctx context.Context, want error) {
		t.Helper()
		if _, err := s.GetDraft(ctx, p, saved.Workflow, run.Read); !errors.Is(err, want) {
			t.Errorf("GetDraft: got %v, want %v", err, want)
		}
		if _, err := s.GetDraftIdentity(ctx, p, saved.Workflow); !errors.Is(err, want) {
			t.Errorf("GetDraftIdentity: got %v, want %v", err, want)
		}
		if _, err := s.Attempt(ctx, p, id, ""); !errors.Is(err, want) {
			t.Errorf("Attempt: got %v, want %v", err, want)
		}
	}
	cancelled, cancel := context.WithCancel(ctx)
	cancel()
	check(cancelled, context.Canceled)
	must(t, s.Logout(ctx, p))
	check(ctx, run.ErrDenied)
}
