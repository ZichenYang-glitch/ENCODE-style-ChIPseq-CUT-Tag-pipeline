//go:build faultinject

package fault_test

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Release all participants at one barrier and collect their results by identity.
func race(actions ...func() error) []error {
	start := make(chan struct{})
	errs := make([]error, len(actions))
	var wg sync.WaitGroup
	for n, action := range actions {
		wg.Go(func() { <-start; errs[n] = action() })
	}
	close(start)
	wg.Wait()
	return errs
}

func waitPhase(t *testing.T, f *fixture, want string) run.State {
	t.Helper()
	ctx, cancel := context.WithTimeout(t.Context(), 10*time.Second)
	defer cancel()
	for {
		must(t, f.svc.Reconcile(ctx, f.start.Run))
		st := f.state(t)
		if st.Phase == want {
			return st
		}
		select {
		case <-ctx.Done():
			t.Fatalf("wanted %s, got %+v", want, st)
		case <-time.After(10 * time.Millisecond):
		}
	}
}

func claimAndLaunch(t *testing.T) {
	for _, order := range []string{"cancel-before-permit", "lost-handle"} {
		t.Run(order, func(t *testing.T) {
			f := newFixture(t)
			f.planned(t)
			ctx := t.Context()
			first := f.reserve(t)
			if replay := f.reserve(t); replay != first {
				t.Fatal("start replay changed attempt")
			}
			claim := func(worker string) func() error {
				return func() error { return f.svc.ClaimAttempt(ctx, first, worker, time.Now().Add(time.Minute)) }
			}
			errs := race(claim("alice"), claim("bob"))
			if (errs[0] == nil) == (errs[1] == nil) || !errors.Is(errors.Join(errs...), run.ErrConflict) {
				t.Fatalf("claims %v", errs)
			}
			st := f.state(t)
			worker := st.Attempt.Worker
			if order == "cancel-before-permit" {
				must(t, f.svc.Cancel(ctx, f.user, first.Run, st.Revision, "before-permit"))
				if err := f.svc.Launch(ctx, first, worker); !errors.Is(err, run.ErrConflict) {
					t.Fatal("late launch", err)
				}
				if !f.state(t).Attempt.Permitted.IsZero() {
					t.Fatal("cancelled attempt obtained permit")
				}
				return
			}
			// Drop the return message after the real supervisor starts.
			f.svc.Driver = lostHandle{f.local}
			must(t, f.local.Materialize(first, map[string][]byte{"samples.tsv": []byte("sample\tfragments\nA\t12\n")}))
			if err := f.svc.Launch(ctx, first, worker); !errors.Is(err, runner.ErrUnknown) {
				t.Fatal(err)
			}
			if f.state(t).Attempt.Handle != nil {
				t.Fatal("unexpected handle receipt")
			}
			must(t, f.db.Close())
			f.openDB(t)
			waitPhase(t, f, "verifying")
			if err := f.svc.Launch(ctx, first, worker); !errors.Is(err, run.ErrConflict) {
				t.Fatal(err)
			}
			if f.count(t, "SELECT count(*) FROM run_attempts WHERE launch_permitted_at IS NOT NULL") != 1 {
				t.Fatal("launch count")
			}
			b, err := pack.Read(f.local.Work, "runs/"+first.Run+"/attempts/"+first.Attempt+"/stdout", 1024)
			must(t, err)
			if string(b) != "fragments\n12\n" {
				t.Fatalf("unexpected engine output %q", b)
			}
		})
	}
	t.Run("supervisor-before-drain-receipt", func(t *testing.T) {
		f := newFixture(t)
		f.planned(t)
		f.local.Site.Runtime = "docker"
		i := f.reserve(t)
		must(t, f.svc.ClaimAttempt(t.Context(), i, "worker", time.Now().Add(time.Minute)))
		// Reconstruct the durable prefix left when a container submission
		// outlives its supervisor. No container identity or local exit is known.
		f.svc.Driver = lostSupervisor{f.local}
		if err := f.svc.Launch(t.Context(), i, "worker"); !errors.Is(err, runner.ErrUnknown) {
			t.Fatal(err)
		}
		must(t, f.db.Close())
		f.openDB(t)
		must(t, f.svc.Cancel(t.Context(), f.user, i.Run, f.state(t).Revision, "cancel"))
		for range 2 {
			must(t, f.svc.Reconcile(t.Context(), i.Run))
		}
		st := f.state(t)
		if st.Active != i.Attempt || st.Cache != "held" || st.Attempt.Drained || !st.Attempt.Ack.IsZero() || st.Attempt.Exit != nil {
			t.Fatal("missing proof released attempt", st)
		}
		due, err := f.db.Due(t.Context())
		must(t, err)
		if len(due) != 0 {
			t.Fatal(due)
		}
	})
}

type lostHandle struct{ *runner.Local }

func (d lostHandle) Launch(ctx context.Context, i runner.LaunchIntent) (runner.Handle, error) {
	_, err := d.Local.Launch(ctx, i)
	if err != nil {
		return runner.Handle{}, err
	}
	return runner.Handle{}, runner.ErrUnknown
}

type lostSupervisor struct{ *runner.Local }

func (d lostSupervisor) Launch(_ context.Context, i runner.LaunchIntent) (runner.Handle, error) {
	dir := "locks/" + i.Run + "/executions/" + i.Attempt
	h := runner.Handle{Version: 1, Scope: i.CleanupScope, Operation: i.Operation}
	if err := d.DB.EnsureDir(dir); err != nil {
		return h, err
	}
	data, err := json.Marshal(h)
	if err != nil {
		return h, err
	}
	for _, file := range []string{"permit", "submission"} {
		if err := d.DB.Write(dir+"/"+file, bytes.NewReader(data), false); err != nil {
			return h, err
		}
	}
	return h, runner.ErrUnknown
}

func retryable(t *testing.T) (*fixture, run.Intent, run.Start) {
	t.Helper()
	f := newFixture(t)
	// A deterministic unsuccessful engine invocation produces a real, drained
	// retryable receipt. No site scheduler or scientific workflow is required.
	f.local.Site.Engine = "snakemake"
	f.local.Site.Program = "/usr/bin/false"
	f.planned(t)
	first := f.reserve(t)
	ctx := t.Context()
	must(t, f.local.Materialize(first, map[string][]byte{"params.json": []byte("{}")}))
	must(t, f.svc.ClaimAttempt(ctx, first, "worker", time.Now().Add(time.Minute)))
	must(t, f.svc.Launch(ctx, first, "worker"))
	st := waitPhase(t, f, "retryable")
	if !st.Attempt.Drained || st.Attempt.Exit == nil || *st.Attempt.Exit == 0 {
		t.Fatal(st)
	}
	next := f.start
	next.Parent, next.Revision, next.Key = first.Attempt, st.Revision, "resume"
	return f, first, next
}

func cancelAndResume(t *testing.T) {
	for _, order := range []string{"cancel-first", "resume-first", "simultaneous"} {
		t.Run(order, func(t *testing.T) {
			f, first, next := retryable(t)
			ctx := t.Context()
			resume := func(key string) func() error {
				return func() error { v := next; v.Key = key; _, err := f.svc.Reserve(ctx, f.user, v); return err }
			}
			cancel := func() error { return f.svc.Cancel(ctx, f.user, first.Run, next.Revision, "first") }
			var results []error
			switch order {
			case "cancel-first":
				must(t, cancel())
				results = append(race(resume("r1"), resume("r2")), nil)
			case "resume-first":
				must(t, resume("r1")())
				results = append([]error{nil}, race(resume("r2"), cancel)...)
			default:
				results = race(resume("r1"), resume("r2"), cancel)
			}
			wins := 0
			for _, err := range results {
				if err == nil {
					wins++
				} else if !errors.Is(err, run.ErrConflict) {
					t.Fatal(results)
				}
			}
			if wins != 1 {
				t.Fatal("competing decisions", results)
			}
			st := f.state(t)
			if results[2] == nil {
				if st.Epoch != first.Epoch || st.Phase != "cancelled" || st.Active != "" || f.count(t, "SELECT count(*) FROM run_attempts") != 1 {
					t.Fatal(st)
				}
			} else {
				if st.Epoch != first.Epoch+1 || st.Attempt.Intent.Parent != first.Attempt || st.Active == first.Attempt || f.count(t, "SELECT count(*) FROM run_attempts") != 2 {
					t.Fatal(st)
				}
				if err := f.svc.CheckPermit(ctx, first); !errors.Is(err, run.ErrDenied) {
					t.Fatal("stale permit", err)
				}
				must(t, f.svc.Cancel(ctx, f.user, first.Run, st.Revision, "first"))
			}
			must(t, f.svc.Cancel(ctx, f.user, first.Run, f.state(t).Revision, "later"))
			if f.state(t).CancelReason != "first" {
				t.Fatal("first cancellation lost")
			}
		})
	}
}

func workGC(t *testing.T) {
	f, first, next := retryable(t)
	ctx := t.Context()
	cache := "runs/" + first.Run + "/cache"
	marker := cache + "/work/input"
	must(t, f.local.Work.Write(marker, strings.NewReader("cached"), false))
	op := run.Cleanup{Run: first.Run, Mode: "work", Operation: "ttl", Revision: next.Revision}
	if err := f.collect(ctx, nil, op); !errors.Is(err, run.ErrConflict) {
		t.Fatal("early TTL", err)
	}
	held, err := f.svc.Reserve(ctx, f.user, next)
	must(t, err)
	if err = f.collect(ctx, nil, op); !errors.Is(err, run.ErrConflict) {
		t.Fatal("active cache", err)
	}
	if data, e := pack.Read(f.local.Work, marker, 64); e != nil || string(data) != "cached" {
		t.Fatal("cache lost", e)
	}
	f.svc.CacheTTL = time.Nanosecond
	must(t, f.svc.Cancel(ctx, f.user, first.Run, f.state(t).Revision, "terminal"))
	due, err := f.db.Due(ctx)
	must(t, err)
	if len(due) != 1 || due[0].Mode != "work" {
		t.Fatal("due", due)
	}
	// A materializer still holding work.lock prevents even an otherwise
	// eligible cleanup. Only its original operation may finish the eviction.
	lock, err := f.local.DB.Lock("locks/"+first.Run+"/work.lock", false, false)
	must(t, err)
	err = f.collect(ctx, nil, due[0])
	must(t, lock.Close())
	if !errors.Is(err, run.ErrConflict) {
		t.Fatal("locked work", err)
	}
	must(t, f.collect(ctx, nil, due[0]))
	must(t, f.collect(ctx, nil, due[0]))
	if f.state(t).Cache != "purged" {
		t.Fatal("cache wasn't retired")
	}
	if _, err = os.Stat(filepath.Join(f.root, string(safefs.Work), cache)); !os.IsNotExist(err) {
		t.Fatal("cache still exists", err)
	}
	if _, err := os.Stat(filepath.Join(f.root, string(safefs.Work), "runs", first.Run, "attempts", first.Attempt, "stdout")); err != nil {
		t.Fatal("attempt diagnostics lost", err)
	}
	if err = f.local.Materialize(held, map[string][]byte{}); !errors.Is(err, run.ErrDenied) {
		t.Fatal("late materializer", err)
	}
}
