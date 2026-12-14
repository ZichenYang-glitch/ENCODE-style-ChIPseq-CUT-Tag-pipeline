package main

import (
	"database/sql"
	"encoding/json"
	"math"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestDraftPUTNumberFidelity(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	s := startService(t, t.Context(), buildService(t), dir, 0)
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	const path = countAPI + "intake-draft"
	db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
	requireOK(t, err)
	defer func() { _ = db.Close() }()
	body := editing(s.request("GET", path, nil, true, 200))
	body["sample_rows"] = []record{}
	put := func(base, config, options string, want int) record {
		t.Helper()
		body["base_revision"] = json.Number(base)
		body["config"], body["options"] = json.RawMessage(config), json.RawMessage(options)
		got := s.request("PUT", path, body, true, want)
		if want == 422 && got["code"] != "INVALID_REQUEST" {
			t.Fatal(got)
		}
		return got
	}
	put("0.0", `{}`, `{"x":9007199254740993}`, 422)
	put("0e0", `{}`, `{"x":1e-400}`, 422)
	put("0", `{"x":[1e-`+strings.Repeat("9", 4096)+`]}`, `{}`, 422)
	if (controlSQL{db, t}).count("SELECT count(*) FROM input_snapshots WHERE kind='draft'") != 0 {
		t.Fatal("lossy first save created a draft")
	}

	saved := put("0e0", `{"x":[{"k":1.25e-2},0.1000]}`, `{"x":[9007199254740994,-0.0,"1e-400"]}`, 200)
	put("1.0", `{}`, `{"x":1.00000000000000001}`, 422)
	put("1", `{}`, `{"x":[1,{"k":-9007199254740993}]}`, 422)
	put("10e-1", `{"x":[{"k":1.00000000000000001}]}`, `{}`, 422)
	var rev int64
	var payload []byte
	var hash string
	requireOK(t, db.QueryRow("SELECT revision,canonical_payload,payload_sha256 FROM input_snapshots WHERE snapshot_id=?", body["draft_id"]).Scan(&rev, &payload, &hash))
	var stored struct{ Config, Options json.RawMessage }
	requireOK(t, json.Unmarshal(payload, &stored))
	if rev != 1 || pack.Digest(payload) != hash || string(stored.Config) != `{"x":[{"k":0.0125},0.1]}` || string(stored.Options) != `{"x":[9007199254740994,0,"1e-400"]}` {
		t.Fatal("draft content, digest or revision changed")
	}
	config, err := pack.JSON(stored.Config)
	requireOK(t, err)
	options, err := pack.JSON(stored.Options)
	requireOK(t, err)
	for _, got := range []record{saved, s.request("GET", path, nil, true, 200)} {
		if got["revision"] != float64(1) || got["intake"].(record)["source"].(record)["snapshot_sha256"] != hash ||
			!pack.EqualJSON(got["config"], config) || !pack.EqualJSON(got["options"], options) {
			t.Fatal("PUT/GET disagree with the saved draft")
		}
	}
}

func TestDraftPUTNumbers(t *testing.T) {
	bin := buildService(t)
	dir, err := filepath.Abs("../../packs/sample-count")
	requireOK(t, err)
	for _, zero := range []string{"0", "0.0", "0e0"} {
		t.Run(zero, func(t *testing.T) {
			s := startService(t, t.Context(), bin, dir, 0)
			defer s.stop()
			s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
			const path = countAPI + "intake-draft"
			d := s.request("GET", path, nil, true, 200)
			db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
			requireOK(t, err)
			defer func() { _ = db.Close() }()
			ctrl := controlSQL{db, t}

			// Keep the exact JSON tokens on the wire. Read large revisions as
			// SQLite integers, independent of the test client's float64 decoder.
			body := editing(d)
			body["sample_rows"] = []record{}
			put := func(base, x string, status int, code string) {
				t.Helper()
				t.Logf("PUT base_revision=%.32s x=%s, want %d %s", base, x, status, code)
				body["base_revision"] = json.RawMessage(base)
				body["options"] = record{"x": json.Number(x)}
				got := s.request("PUT", path, body, true, status)
				if code != "" && got["code"] != code {
					t.Fatalf("base %s, x %s: got %v, want %s", base, x, got["code"], code)
				}
			}
			check := func(rev int64, x int) {
				t.Helper()
				var stored int64
				var payload []byte
				requireOK(t, db.QueryRow("SELECT revision,canonical_payload FROM input_snapshots WHERE snapshot_id=?", d["draft_id"]).Scan(&stored, &payload))
				var saved struct{ Options struct{ X int } }
				requireOK(t, json.Unmarshal(payload, &saved))
				if stored != rev || saved.Options.X != x {
					t.Fatalf("stored revision %d, x %d, want %d, %d", stored, saved.Options.X, rev, x)
				}
			}
			if zero != "0" {
				put(zero, "1", 200, "")
				check(1, 1)
				return
			}
			const invalid, conflict = "INVALID_REQUEST", "REVISION_CONFLICT"
			for _, base := range []string{
				`"0"`, "null", "false", "-1", "0.5", "1e-400", "1e400", "1e" + strings.Repeat("9", 4096),
				"9223372036854775808", "9.223372036854775808e18",
			} {
				put(base, "9", 422, invalid)
			}
			put("0", "1e400", 422, invalid)
			put("9223372036854775807.0", "9", 409, conflict)
			body["draft_id"] = "wrong"
			put("0.0", "9", 409, conflict)
			body["draft_id"], body["contract_sha256"] = d["draft_id"], strings.Repeat("0", 64)
			put("0e0", "9", 409, "CONTRACT_CONFLICT")
			body["contract_sha256"] = d["contract_sha256"]
			if ctrl.count("SELECT count(*) FROM input_snapshots WHERE kind='draft'") != 0 {
				t.Fatal("rejected PUT created a draft")
			}
			put(zero, "1", 200, "")
			put("1.0000000000000000001", "9", 422, invalid)
			put("1", "-1e400", 422, invalid)
			put("-0.0e10", "9", 409, conflict)
			check(1, 1)
			put("10e-1", "2", 200, "")
			check(2, 2)
			if got := s.request("GET", path, nil, true, 200); got["revision"] != float64(2) || got["options"].(record)["x"] != float64(2) {
				t.Fatal("draft readback", got)
			}
			put("0."+strings.Repeat("0", 4095)+"2e4096", "3", 200, "")
			check(3, 3)

			const seed = "UPDATE input_snapshots SET revision=? WHERE snapshot_id=?"
			ctrl.exec(seed, 1<<53, d["draft_id"])
			put("9007199254740993.0", "9", 409, conflict)
			put("9007199254740992.1", "9", 422, invalid)
			check(1<<53, 3)
			put("9007199254740992", "3", 200, "")
			put("9.007199254740993E+15", "4", 200, "")
			check(1<<53+2, 4)
			ctrl.exec(seed, math.MaxInt64-1, d["draft_id"])
			put("9.223372036854775807e18", "9", 409, conflict)
			put("92233720368547758060e-1", "5", 200, "")
			check(math.MaxInt64, 5)

			ctrl.exec(seed, 42, d["draft_id"])
			ctrl.exec("CREATE TRIGGER reject_write BEFORE UPDATE ON input_snapshots BEGIN SELECT RAISE(ABORT, 'storage failure'); END")
			put("42.0", "9", 500, "INTERNAL_ERROR")
			check(42, 5)
		})
	}
}
