package main

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestAdminMaintenance(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := prepareService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	// Supply only the host identity result and the two-input terminal prompt.
	// All command routing, locking, config and account operations are real.
	prompts := 0
	manage := func(registered bool, action, name string, extra ...string) error {
		t.Helper()
		args := append([]string{action, "--config", s.cfg, "--username", name}, extra...)
		_, err := authCommand(args, func() bool { return registered }, func() (string, error) {
			prompts++
			return "successor-password", nil
		})
		return err
	}
	reject := func(err error, want string) {
		t.Helper()
		if err == nil || !strings.Contains(err.Error(), want) {
			t.Fatalf("expected %s: %v", want, err)
		}
	}
	reject(manage(false, "appoint-admin", "next", "--create"), "登记")
	reject(manage(false, "dismiss-admin", "tester"), "登记")
	s.restart()
	type obj = map[string]any
	login := func() string {
		t.Helper()
		return s.request("POST", "auth/login", obj{"username": "tester", "password": "fixture-password"}, true, 200)["principal"].(obj)["user_id"].(string)
	}
	id := login()
	reject(manage(true, "appoint-admin", "next", "--create"), "维护窗口")
	reject(manage(true, "dismiss-admin", "tester"), "维护窗口")
	if prompts != 0 {
		t.Fatal("requested password before authorization and exclusive lock")
	}
	s.request("GET", "auth/accounts", nil, false, 403)
	s.request("POST", "auth/accounts", obj{"username": "next", "password": "member-password", "role": "admin"}, true, 422)
	s.request("POST", "auth/accounts", obj{"username": "next", "password": "member-password"}, true, 200)
	s.request("POST", "auth/accounts/"+id+"/status", obj{"disabled": true}, true, 403)
	s.request("POST", "auth/logout", obj{}, true, 200)
	s.stop()
	reject(manage(false, "appoint-admin", "next"), "登记")
	requireOK(t, manage(true, "appoint-admin", "next"))
	reject(manage(true, "dismiss-admin", "tester"), "独立登录")
	s.restart()
	login()
	list := s.request("GET", "auth/accounts", nil, true, 200)["accounts"].([]any)
	if len(list) != 2 {
		t.Fatal("missing admin")
	}
	for _, row := range list {
		a := row.(obj)
		if a["role"] != "admin" || a["disabled"] != false {
			t.Fatal("expected two enabled admins")
		}
		path := "auth/accounts/" + a["user_id"].(string)
		for _, disabled := range []bool{false, true} {
			s.request("POST", path+"/status", obj{"disabled": disabled}, true, 403)
		}
		s.request("POST", path+"/password", obj{"password": "changed-password"}, true, 403)
		s.request("POST", path+"/sessions/revoke", obj{}, true, 403)
	}
	s.request("POST", "auth/logout", obj{}, true, 200)
	s.request("GET", "auth/accounts", nil, true, 401)
	s.stop()
	reject(manage(true, "appoint-admin", "next", "--create"), "已存在")
	requireOK(t, manage(true, "appoint-admin", "third", "--create"))
	requireOK(t, manage(true, "dismiss-admin", "third"))
	if prompts != 3 {
		t.Fatal("unexpected password prompt count", prompts)
	}
}

func TestAdminMaintenanceNoSite(t *testing.T) {
	root := t.TempDir()
	cfg := filepath.Join(t.TempDir(), "site.json")
	data, err := json.Marshal(deployment{TemporaryCI: true, Volumes: map[safefs.Role]string{safefs.Database: root}})
	requireOK(t, err)
	requireOK(t, os.WriteFile(cfg, data, 0600))
	_, err = authCommand([]string{"appoint-admin", "--config", cfg, "--username", "alice", "--create"}, func() bool { return true }, nil)
	if err == nil || !strings.Contains(err.Error(), "已有控制库") {
		t.Fatal(err)
	}
	files, err := os.ReadDir(root)
	requireOK(t, err)
	if len(files) != 0 {
		t.Fatal("maintenance initialized site")
	}
}
