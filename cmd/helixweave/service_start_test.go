package main

import (
	"context"
	"errors"
	"io"
	"net"
	"net/http"
	"net/http/httptest"
	"path/filepath"
	"strings"
	"sync/atomic"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

type serviceState struct {
	user, payload, digest                      string
	drafts, revision, sessions, audit, version int
}

// PRAGMA data_version is comparable only on the same connection.
func observeService(t *testing.T, s serviceTest) func() serviceState {
	db := serviceDB(t, s.volumes[safefs.Database])
	t.Cleanup(func() { _ = db.Close() })
	c, err := db.Conn(t.Context())
	requireOK(t, err)
	t.Cleanup(func() { _ = c.Close() })
	return func() serviceState {
		var v serviceState
		requireOK(t, c.QueryRowContext(t.Context(), "PRAGMA data_version").Scan(&v.version))
		requireOK(t, c.QueryRowContext(t.Context(), `SELECT
			(SELECT user_id FROM users WHERE login_name='tester'),
			(SELECT count(*) FROM auth_sessions), (SELECT count(*) FROM security_audit_events),
			count(*),coalesce(max(revision),0),coalesce(max(canonical_payload),''),coalesce(max(payload_sha256),'')
			FROM input_snapshots WHERE kind='draft'`).
			Scan(&v.user, &v.sessions, &v.audit, &v.drafts, &v.revision, &v.payload, &v.digest))
		if v.drafts == 1 {
			var owner string
			requireOK(t, c.QueryRowContext(t.Context(), "SELECT owner_id FROM input_snapshots WHERE kind='draft' AND workflow_id='sample-count'").Scan(&owner))
			if owner != v.user || v.payload == "" || v.digest == "" {
				t.Fatal("unexpected draft owner or content")
			}
		}
		return v
	}
}

func TestServicePortReuse(t *testing.T) {
	bin := buildService(t)
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	const draft = countAPI + "intake-draft"
	save := func(t *testing.T, s serviceTest) record {
		s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
		put := editing(s.request("GET", draft, nil, true, 200))
		put["sample_rows"] = []record{{"row_id": "r1", "cells": record{"sample": "A", "fragments": "8"}}, {"row_id": "r2", "cells": record{"sample": "B", "fragments": "9"}}}
		if put["base_revision"] != float64(0) || s.request("PUT", draft, put, true, 200)["revision"] != float64(1) {
			t.Fatal("expected first save at revision 1")
		}
		return put
	}
	t.Run("reserved_between_starts", func(t *testing.T) {
		a := prepareService(t, t.Context(), bin, dir, 0)
		addr, err := net.ResolveTCPAddr("tcp4", strings.TrimPrefix(a.origin, "http://"))
		requireOK(t, err)
		candidate := &unix.SockaddrInet4{Addr: [4]byte(addr.IP.To4()), Port: addr.Port}
		// Force an exclusive allocator to pick this exact candidate instead of
		// hoping a second bind to port zero happens to pick it.
		check := func() {
			t.Helper()
			fd, err := unix.Socket(unix.AF_INET, unix.SOCK_STREAM|unix.SOCK_CLOEXEC, 0)
			requireOK(t, err)
			defer func() { _ = unix.Close(fd) }()
			if err := unix.Bind(fd, candidate); !errors.Is(err, unix.EADDRINUSE) {
				t.Fatalf("exclusive bind: got %v, want EADDRINUSE", err)
			}
		}
		check()
		a.restart()
		a.stop()
		check()
		a.restart()
		defer a.stop()
	})
	t.Run("independent", func(t *testing.T) {
		a := startService(t, t.Context(), bin, dir, 0)
		defer a.stop()
		b := startService(t, t.Context(), bin, dir, 0)
		defer b.stop()
		readA, readB := observeService(t, a), observeService(t, b)
		save(t, b)
		stale := save(t, a)
		first, second := readA(), readB()
		if a.origin == b.origin || first.user == second.user || first.drafts != 1 || second.drafts != 1 || first.revision != 1 || second.revision != 1 {
			t.Fatal("expected two independent saves")
		}
		cl := serviceClient()
		defer cl.CloseIdleConnections()
		if err := waitService(t.Context(), cl, b.origin, a.token, first.user); err == nil || !strings.Contains(err.Error(), "HTTP 401") || readB() != second {
			t.Fatal("B did not reject A's token without a write")
		}
		stale["sample_rows"] = []record{{"row_id": "r3", "cells": record{"sample": "C", "fragments": "7"}}}
		if a.request("PUT", draft, stale, true, 409)["code"] != "REVISION_CONFLICT" || readA() != first || readB() != second {
			t.Fatal("stale revision did not preserve both drafts")
		}
		a.restart()
		if after := readA(); after.payload != first.payload || after.revision != 1 || readB() != second {
			t.Fatal("restart changed saved drafts")
		}
	})
	t.Run("exit_during_probe", func(t *testing.T) {
		// Keep the port open without answering. Only the real child's bind
		// failure can cancel the probe before its deadline.
		l, err := net.Listen("tcp", "127.0.0.1:0")
		requireOK(t, err)
		defer func() { _ = l.Close() }()
		a := prepareService(t, t.Context(), bin, dir, 0, func(d *deployment) {
			d.Listen = l.Addr().String()
			d.Origin = "http://" + d.Listen
		})
		err = a.start()
		if !errors.Is(err, context.Canceled) || !strings.Contains(err.Error(), "exit status 1, address already in use") ||
			strings.Contains(err.Error(), l.Addr().String()) || strings.Contains(err.Error(), a.token) {
			t.Fatal("bind failure did not interrupt the probe with sanitized diagnostics")
		}
		t.Log(err)
	})
	for _, phase := range []string{"start", "restart"} {
		for _, mode := range []string{"A_only", "B_first"} {
			t.Run(phase+"/"+mode, func(t *testing.T) {
				a := prepareService(t, t.Context(), bin, dir, 0)
				if phase == "restart" {
					a.restart()
					a.stop()
				}
				// B takes A's released port before A launches its child.
				b := startService(t, t.Context(), bin, dir, 0, func(d *deployment) {
					d.Listen, d.Origin = strings.TrimPrefix(a.origin, "http://"), a.origin
				})
				defer b.stop()
				readA, readB := observeService(t, a), observeService(t, b)
				want := 0
				if mode == "B_first" {
					save(t, b)
					want = 1
				}
				before := readB()
				if a.origin != b.origin || readA().user == before.user || before.drafts != want || before.revision != want {
					t.Fatal("invalid port reuse setup")
				}
				err := a.start()
				if err == nil || !strings.Contains(err.Error(), "HTTP 401") && !strings.Contains(err.Error(), "address already in use") {
					t.Fatal("expected wrong instance or bind failure")
				}
				a.stop()
				if b.request("GET", "auth/session", nil, false, 200)["user_id"] != before.user || readB() != before || readA().drafts != 0 {
					t.Fatal("rejected startup affected a draft or B's state")
				}
				t.Logf("A rejected before login or PUT, B unchanged at revision %d: %v", want, err)
			})
		}
	}
}

func TestServiceSessionProbe(t *testing.T) {
	for _, tc := range []struct{ name, body string }{
		{"failed", `{"ok":false,"authenticated":true,"user_id":"a","principal":{"user_id":"a"}}`},
		{"anonymous", `{"ok":true,"authenticated":false,"user_id":"a","principal":{"user_id":"a"}}`},
		{"foreign_user", `{"ok":true,"authenticated":true,"user_id":"b","principal":{"user_id":"a"}}`},
		{"foreign_principal", `{"ok":true,"authenticated":true,"user_id":"a","principal":{"user_id":"b"}}`},
		{"malformed", `{"ok":true`},
		{"unauthorized", ""},
		{"redirect", ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var requests atomic.Int32
			s := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
				attempt := requests.Add(1)
				if r.URL.Path != "/api/v1/auth/session" || r.Method != "GET" || r.Header.Get("Authorization") != "Bearer test" {
					t.Error("unexpected session probe")
				}
				if tc.name == "unauthorized" && attempt == 1 {
					w.WriteHeader(http.StatusUnauthorized)
					return
				}
				if tc.name == "redirect" {
					http.Redirect(w, r, "/login", http.StatusTemporaryRedirect)
					return
				}
				_, _ = io.WriteString(w, tc.body)
			}))
			defer s.Close()
			if err := waitService(t.Context(), serviceClient(), s.URL, "test", "a"); err == nil || requests.Load() != 1 {
				t.Fatal("unexpected session accepted or retried")
			}
		})
	}
}
