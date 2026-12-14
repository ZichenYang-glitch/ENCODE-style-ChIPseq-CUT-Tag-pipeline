package main

import (
	"bytes"
	"context"
	"database/sql"
	"encoding/json"
	"fmt"
	"io"
	"net/http"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

// The synthetic originals deliberately have different inventory names,
// native types, concrete roles, IDs, paths and policy classes.
const deliveryOutputs = `
    - {role: z_align, glob: '{sample}/orig.bam', scope: sample, cardinality: one, format_profile: binary, inventory_id: inventoryA, manifest_output_type: aligned, artifact_role: intermediate_alignment}
    - {role: z_index, glob: '{sample}/orig.bam.bai', scope: sample, cardinality: optional, format_profile: binary, artifact_role: intermediate_alignment}
    - {role: z_large_coord, glob: high.bed, scope: run, cardinality: one, format_profile: binary}
    - {role: z_pairs, glob: links.bedpe, scope: run, cardinality: one, format_profile: binary, artifact_role: track}
    - {role: z_partial, glob: '{sample}/note', scope: sample, cardinality: optional, format_profile: binary, inventory_id: no_native_row}
    - {role: z_signal, glob: native.bw, scope: run, cardinality: one, format_profile: binary, artifact_role: track}
    - {role: z_wait, glob: wait.bed, scope: run, cardinality: one, format_profile: binary}
handoffs:
  - {profile: delivery, required: true, include_artifact_roles: [primary_result, evidence, intermediate_alignment, qc_report]}
  - {profile: downstream, required: false, include_roles: [absent, counts]}
  - {profile: annotations, required: false, include_roles: [z_partial]}
tracks:
  - {source_role: z_align, content_format: bam, converter_id: native-bai}
  - {source_role: z_signal, content_format: bigwig, converter_id: native}
  - {source_role: z_pairs, content_format: bedpe, converter_id: bedpe-longrange-v1}
  - {source_role: z_large_coord, content_format: bed, converter_id: bed-bgzip-tabix-v1}
  - {source_role: z_wait, content_format: bed, converter_id: bed-bgzip-tabix-v1}
`

func deliveryPack(t *testing.T, mode string) (string, record, map[string]string) {
	t.Helper()
	b := tableBodies()
	makePack := tablePack
	if mode != "single" {
		makePack = summaryPack(true)
		b["general_stats.tsv"] = groupedSummary
	}
	if mode == "unknown" {
		b["counts.tsv"] = "gene_id\ts000002\ng\t3.25\nh\t2\n"
	}
	type file struct{ id, name string }
	var extra []file
	add := func(id, name, body string) {
		b[name] = body
		extra = append(extra, file{id, name})
	}
	for _, role := range []string{"z_align", "z_index"} {
		for i := 1; i <= 3; i++ {
			if mode == "missing-index" && role == "z_index" && i == 2 {
				continue
			}
			token := fmt.Sprintf("s%06d", i)
			name := token + "/orig.bam"
			if role == "z_index" {
				name += ".bai"
				if mode == "short-index" {
					name = token + "/orig.bai"
				}
			}
			add(role+"."+token, name, "synthetic:"+role+":"+token)
		}
	}
	if mode == "two-indexes" {
		add("z_other.s000002", "s000002/orig.bai", "other index")
	}
	add("z_large_coord", "high.bed", "chr1\t0\t536870913\n")
	add("z_pairs", "links.bedpe", "chr3\t5\t7\tchr2\t8\t12\nchr1\t10\t14\tchr1\t10\t14\n")
	add("z_partial.s000001", "s000001/note", "A only")
	add("z_signal", "native.bw", "synthetic-bigwig")
	add("z_wait", "wait.bed", "chr1\t5\t14\n")
	if strings.HasPrefix(mode, "bad-bed-") {
		b["wait.bed"] = "chr1\t5\t5\n"
	}
	switch mode {
	case "overflow-bad-tail":
		b["high.bed"] += "chr1\t5\t5\n"
	case "overflow-bad-mate":
		b["links.bedpe"] = "chr1\t0\t536870913\tchr2\t5\t5\n"
	case "overflow-control":
		b["high.bed"] += "chr1\t5\t14\n"
		b["links.bedpe"] = "chr1\t0\t536870913\tchr2\t5\t14\n"
	}
	dir, c, _ := makePack(t, b)
	decl := strings.NewReplacer(
		"\nqc:", deliveryOutputs+"qc:",
		"role: summary, glob:", "role: summary, artifact_role: qc_report, glob:",
		"role: stats, glob:", "role: stats, artifact_role: evidence, glob:",
		"role: counts, glob:", "role: counts, artifact_role: primary_result, glob:",
		"role: tpm, glob:", "role: tpm, artifact_role: primary_result, glob:",
		"role: quant, glob:", "role: quant, artifact_role: primary_result, glob:",
	).Replace(readFixture(t, dir, "workflow.yaml"))
	switch mode {
	case "short-index":
		decl = strings.Replace(decl, "orig.bam.bai", "orig.bai", 1)
	case "two-indexes", "unused-glob":
		decl = strings.Replace(decl, "\nhandoffs:", "\n    - {role: z_other, glob: '{sample}/or*g.bai', scope: sample, cardinality: optional, format_profile: binary}\nhandoffs:", 1)
	case "signal-policy":
		decl = strings.Replace(decl, "native.bw, scope: run, cardinality: one, format_profile: binary, artifact_role: track", "native.bw, scope: run, cardinality: one, format_profile: binary, artifact_role: intermediate_alignment", 1)
	case "bad-bed-zero", "bad-bed-partial", "bad-bed-full":
		decl = strings.Replace(decl, "\ntracks:", "\n  - {profile: wait, required: true, include_roles: [z_wait]}\ntracks:", 1)
	case "overflow-bad-tail", "overflow-bad-mate", "overflow-control":
		decl = strings.Replace(decl, "\ntracks:", "\n  - {profile: ranges, required: true, include_roles: [z_large_coord, z_pairs]}\ntracks:", 1)
	}
	if mode == "required" {
		decl = strings.Replace(decl, "annotations, required: false", "annotations, required: true", 1)
	}
	writeFixture(t, dir, "workflow.yaml", decl)
	var dict record
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "dictionary.json")), &dict))
	dict["formats"].(record)["binary"] = record{"reader": "bytes", "media_type": "application/octet-stream", "visibility": "public", "columns": []any{}, "entity_level": "file", "unit": "bytes", "scaling": "none", "encoding": "identity"}
	writeFixture(t, dir, "dictionary.json", dict)
	engine := c["engine"].(record)
	extract := c["results"].(record)["extract"].(record)
	for _, f := range extra {
		role, _, _ := strings.Cut(f.id, ".")
		writeFixture(t, dir, "fixtures/"+f.id+".golden", b[f.name])
		engine["outputs"] = append(engine["outputs"].([]record), record{"role": role, "artifact_id": f.id, "output": f.name, "golden": f.id + ".golden"})
		extract["artifacts"] = append(extract["artifacts"].([]record), record{"output_type": role, "relative_path": "results/" + f.name, "mime_type": "application/octet-stream"})
	}
	writeFixture(t, dir, "fixtures/conformance.json", []record{c})
	a := lockInputPack(t, dir)
	requireOK(t, bundle.CheckContract(a.ResultContract()))
	return dir, c, b
}

func offlineDelivery(t *testing.T, bin, src, verb string, ok bool, flags ...string) record {
	t.Helper()
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(src)))
	args := append([]string{"-Urn", bin, "bundle", verb, dir, "--json"}, flags...)
	cmd := exec.CommandContext(t.Context(), "unshare", args...)
	cmd.Dir = t.TempDir()
	cmd.Env = []string{"PATH=/usr/bin:/bin", "HOME=" + cmd.Dir}
	raw, e := cmd.CombinedOutput()
	var out record
	if json.Unmarshal(raw, &out) != nil || out["ok"] != ok || (e == nil) != ok {
		t.Fatalf("%s: %v %s", verb, e, raw)
	}
	return out
}

func TestDeliveryPublication(t *testing.T) {
	t.Parallel()
	bin := buildService(t)
	for _, mode := range []string{
		"mixed", "single", "required", "unknown", "missing-index", "two-indexes", "short-index", "unused-glob",
		"bad-bed-zero", "bad-bed-partial", "bad-bed-full", "signal-policy", "overflow-bad-tail", "overflow-bad-mate", "overflow-control",
	} {
		t.Run(mode, func(t *testing.T) {
			ctx, cancel := context.WithTimeout(t.Context(), time.Minute)
			defer cancel()
			dir, c, b := deliveryPack(t, mode)
			ok := slices.Contains([]string{"mixed", "single", "short-index", "unused-glob", "signal-policy", "overflow-control"}, mode)
			cli := exec.CommandContext(ctx, bin, "pack", "conformance", dir, "--json")
			out, e := cli.CombinedOutput()
			var report suiteReport
			if json.Unmarshal(out, &report) != nil || len(report.Cases) != 2 || report.Cases[0].Status != "pass" || report.OK != ok || (e == nil) != ok {
				t.Fatal(e, string(out))
			}
			t.Logf("conformance %s", out)
			exit := 4
			if ok {
				exit = 0
			}
			s := startService(t, ctx, bin, dir, exit, tableSite(t, bin), func(d *deployment) {
				d.HeavyRoles = []string{"z_align", "z_index", "z_signal", "z_pairs", "z_partial", "summary", "stats", "counts", "intermediate_alignment"}
				d.TrackPrecompute = track.Budget{Tracks: 2, Seconds: 15, Bytes: 32 << 20}
				switch mode {
				case "bad-bed-zero":
					d.TrackPrecompute = track.Budget{}
				case "bad-bed-full", "overflow-bad-tail", "overflow-bad-mate", "overflow-control":
					d.TrackPrecompute.Tracks = 3
				}
			})
			defer s.stop()
			start := time.Now()
			st := submitTables(t, s, c)
			id := st["run_id"].(string)
			base := filepath.Join(s.volumes[safefs.Bundle], "runs", id)
			if !ok {
				if _, err := os.Stat(filepath.Join(base, "CURRENT")); !os.IsNotExist(err) || st["state"] != "verification_failed" || st["current_generation_id"] != nil {
					t.Fatal(st, err)
				}
				s.stop()
				db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
				requireOK(t, err)
				defer func() { _ = db.Close() }()
				ctrl := controlSQL{db, t}
				for _, table := range []string{"run_generations", "run_artifacts", "run_qc_metrics"} {
					if ctrl.count("SELECT count(*) FROM "+table) != 0 {
						t.Fatal(table)
					}
				}
				return
			}
			g := st["current_generation_id"].(string)
			src := filepath.Join(base, "generations", g)
			endpoint := "runs/" + id + "/"
			view := s.request("GET", endpoint+"qc-metrics?generation_id="+g, nil, false, 200)
			checkTableView(t, view)
			if view["ready_handoff"] != true {
				t.Fatal(view)
			}
			for _, m := range view["metrics"].([]any) {
				if m.(record)["sample_id"] == "B" && m.(record)["membership"] != "unknown" {
					t.Fatal(m)
				}
			}
			hand := s.request("GET", endpoint+"generations/"+g+"/handoff", nil, false, 200)
			raw := readFixture(t, src, "bundle.json")
			if hand["bundle_json"] != raw || hand["bundle_json_sha256"] != pack.Digest([]byte(raw)) {
				t.Fatal(hand)
			}
			h := hand["handoffs"].([]any)
			if mode == "overflow-control" {
				inspect := offlineDelivery(t, bin, src, "inspect", true)
				tracks := inspect["tracks"].([]any)
				if len(h) != 4 || h[3].(record)["status"] != "ready" || !pack.EqualJSON(h, inspect["bundle"].(record)["handoffs"]) ||
					tracks[3].(record)["status"] != "unindexable" || tracks[4].(record)["status"] != "unindexable" {
					t.Fatal(h, tracks)
				}
				return
			}
			members := 14
			if mode == "signal-policy" {
				members++ // classified into the delivery profile without granting delete permission
			}
			if len(h) != 3 || h[0].(record)["status"] != "ready" || len(h[0].(record)["member_artifact_ids"].([]any)) != members ||
				!pack.EqualJSON(h[1].(record)["reason_codes"], []any{"MISSING_ROLE.absent"}) ||
				!pack.EqualJSON(h[2].(record)["reason_codes"], []any{"MISSING_OWNER.z_partial.s000002", "MISSING_OWNER.z_partial.s000003"}) {
				t.Fatal(h)
			}
			t.Logf("first ready in %s, %d originals, profiles %v", time.Since(start), len(b), h)
			inspect := offlineDelivery(t, bin, src, "inspect", true)
			if !pack.EqualJSON(inspect["bundle"].(record)["handoffs"], h) || !pack.EqualJSON(inspect["artifacts"].(record)["matrix_membership"], view["matrix_membership"]) {
				t.Fatal(inspect)
			}
			if mode == "single" {
				return
			}
			if mode == "short-index" || mode == "unused-glob" {
				want := "results/s000002/orig.bam.bai"
				if mode == "short-index" {
					want = "results/s000002/orig.bai"
				}
				if inspect["tracks"].([]any)[1].(record)["index_path"] != want {
					t.Fatal(inspect["tracks"])
				}
				return
			}
			if mode == "mixed" {
				checkDeliveryBytes(t, s, endpoint, g, src, b)
				checkDeliveryCopies(t, bin, src)
			}
			checkDeliveryRetention(t, bin, s, st, hand, src, b)
		})
	}
}

func checkDeliveryBytes(t *testing.T, s serviceTest, ep, g, src string, b map[string]string) {
	t.Helper()
	session := s.request("GET", ep+"browser-session?generation_id="+g, nil, false, 200)
	var tracks []bundle.Track
	requireOK(t, json.Unmarshal(readManifest(t, src).Tracks, &tracks))
	if len(tracks) != 7 || len(session["tracks"].([]any)) != len(tracks) {
		t.Fatal(session)
	}
	status := []string{"ready", "ready", "ready", "unindexable", "ready", "ready", "deferred"}
	for i, tr := range tracks {
		row := session["tracks"].([]any)[i].(record)
		if tr.Status != status[i] || tr.ID != row["artifact_id"] || tr.Generation != g || row["status"] != tr.Status || row["revision"] != tr.Revision {
			t.Fatal(tr, row)
		}
	}
	if *tracks[4].Anchors != 4 || *tracks[4].Pairs != 2 || tracks[3].Reason != "TBI_COORDINATE_RANGE" || tracks[6].Reason != "PRECOMPUTE_BUDGET" {
		t.Fatal(tracks)
	}
	base := ep + "browser-tracks/"
	summary := s.request("GET", base+"z_pairs/region-summary/"+g+"/"+tracks[4].Revision+"?chrom=chr1&start=10&end=14", nil, false, 200)
	if summary["records"] != float64(2) || summary["complete"] != true {
		t.Fatal(summary)
	}
	for _, i := range []int{3, 6} {
		tr := tracks[i]
		body := record{"generation_id": g, "revision": tr.Revision}
		got := s.request("POST", base+tr.ID+"/derivative", body, false, 200)
		if i == 3 && got["preparation"] != "unindexable" || i == 6 && got["preparation"] != "cache_only" {
			t.Fatal(got)
		}
		body["revision"] = "other"
		s.request("POST", base+tr.ID+"/derivative", body, false, 409)
	}
	for _, tr := range tracks {
		if tr.Status != "ready" {
			continue
		}
		for part, name := range map[string]string{"data": tr.Data, "index": tr.Index, "provenance": tr.Provenance} {
			if name == "" {
				continue
			}
			data := []byte(readFixture(t, src, name))
			if orig, ok := b[strings.TrimPrefix(name, "results/")]; ok && !bytes.Equal(data, []byte(orig)) {
				t.Fatal(name)
			}
			url := s.origin + "/api/v1/" + ep + "browser-tracks/" + tr.ID + "/bytes/" + g + "/" + part
			for _, priv := range []bool{false, true} {
				r, e := http.NewRequestWithContext(t.Context(), "GET", url, nil)
				requireOK(t, e)
				if priv {
					r.Header.Set("Authorization", "Bearer "+s.token)
				}
				r.Header.Set("Range", "bytes=1-5")
				res, e := http.DefaultClient.Do(r)
				requireOK(t, e)
				got, e := io.ReadAll(res.Body)
				requireOK(t, e)
				requireOK(t, res.Body.Close())
				if !priv {
					if res.StatusCode != 401 || res.Header.Get("ETag") != "" {
						t.Fatal(res.StatusCode)
					}
				} else if res.StatusCode != 206 || res.Header.Get("ETag") != strconv.Quote(pack.Digest(data)) || !bytes.Equal(got, data[1:6]) || res.Header.Get("Content-Range") != fmt.Sprintf("bytes 1-5/%d", len(data)) {
					t.Fatalf("%s %d %v %q", part, res.StatusCode, res.Header, got)
				}
			}
		}
	}
	// Corruption of a companion (or cached source) must invalidate the
	// data read even when the replacement has precisely the original size.
	for _, test := range []struct {
		tr   bundle.Track
		name string
	}{
		{tracks[0], tracks[0].Index}, {tracks[4], tracks[4].Index}, {tracks[4], tracks[4].Provenance},
		{tracks[4], "results/links.bedpe"}, {tracks[6], "results/wait.bed"},
	} {
		raw := []byte(readFixture(t, src, test.name))
		raw[0] ^= 1
		writeFixture(t, src, test.name, string(raw))
		url := s.origin + "/api/v1/" + base + test.tr.ID + "/bytes/" + g + "/data"
		req, err := http.NewRequestWithContext(t.Context(), "GET", url, nil)
		requireOK(t, err)
		req.Header.Set("Authorization", "Bearer "+s.token)
		res, err := http.DefaultClient.Do(req)
		requireOK(t, err)
		requireOK(t, res.Body.Close())
		if res.StatusCode != 500 || res.Header.Get("ETag") != "" {
			t.Fatal(test.name, res.StatusCode)
		}
		s.request("GET", ep+"browser-session?generation_id="+g, nil, false, 500)
		if strings.HasPrefix(test.name, "results/") {
			s.request("GET", ep+"generations/"+g+"/handoff", nil, false, 500)
			s.request("GET", ep+"qc-metrics?generation_id="+g, nil, false, 500)
		}
		raw[0] ^= 1
		writeFixture(t, src, test.name, string(raw))
	}

}

func checkDeliveryCopies(t *testing.T, bin, src string) {
	t.Helper()
	checkTraceCopy(t, bin, src, nil)
	t.Run("unclaimed", func(t *testing.T) {
		dst := t.TempDir()
		requireOK(t, os.CopyFS(dst, os.DirFS(src)))
		m := readManifest(t, dst)
		writeFixture(t, dst, "tracks/extra", "not in inventory")
		m.Files["tracks/extra"] = bundle.File{}
		resealCopy(t, dst, m)
		if got := offlineDelivery(t, bin, dst, "verify", false); !pack.EqualJSON(got["issues"], []any{"invalid track inventory"}) {
			t.Fatal(got)
		}
	})
	for _, mode := range []string{"member", "substitute", "foreign", "reason", "ready", "reference", "ambiguous", "generation", "revision", "pair", "display", "provenance", "index", "source", "class", "downgrade"} {
		t.Run(mode, func(t *testing.T) {
			checkTraceCopy(t, bin, src, func(dst string) {
				m := readManifest(t, dst)
				var tracks []bundle.Track
				requireOK(t, json.Unmarshal(m.Tracks, &tracks))
				var h pack.BundleHandoff
				requireOK(t, json.Unmarshal([]byte(readFixture(t, dst, "bundle.json")), &h))
				var lock bundle.TraceLock
				requireOK(t, json.Unmarshal([]byte(readFixture(t, dst, "lock.json")), &lock))
				p := &h.Handoffs[0]
				switch mode {
				case "member":
					p.Members = p.Members[1:]
				case "substitute":
					p.Members[0] = "z_signal"
					slices.Sort(p.Members)
				case "foreign":
					h.Generation = "other"
				case "reason":
					h.Handoffs[1].Reasons[0] = "MISSING_ROLE.something"
				case "ready":
					h.Handoffs[1] = pack.Profile{Profile: "downstream", Status: "ready", Members: []string{"counts"}}
				case "reference":
					h.Reference = record{"name": "ref", "version": "v2", "assembly": "demo", "closure_sha256": strings.Repeat("c", 64), "source_artifact_id": "counts"}
				case "ambiguous":
					writeFixture(t, dst, "track-inventory.json", record{"schema_version": "1.0", "tracks": tracks})
					m.Files["track-inventory.json"] = bundle.File{}
				case "generation":
					tracks[0].Generation = "other"
				case "revision":
					tracks[4].Revision = tracks[0].Revision
				case "pair":
					tracks[0].Index, tracks[1].Index = tracks[1].Index, tracks[0].Index
					tracks[0].IndexHash, tracks[1].IndexHash = tracks[1].IndexHash, tracks[0].IndexHash
				case "display":
					*tracks[4].Anchors--
				case "provenance", "index":
					tr := &tracks[4]
					name, sha := tr.Index, &tr.IndexHash
					if mode == "provenance" {
						name, sha = tr.Provenance, &tr.ProvenanceHash
					}
					b := []byte(readFixture(t, dst, name))
					b[len(b)/2] ^= 1
					writeFixture(t, dst, name, string(b))
					*sha = pack.Digest(b)
				case "source":
					writeFixture(t, dst, tracks[0].Index, readFixture(t, dst, tracks[1].Index))
					tracks[0].IndexHash = tracks[1].IndexHash
				case "class":
					raw := readFixture(t, dst, "artifacts.json")
					writeFixture(t, dst, "artifacts.json", strings.Replace(raw, "intermediate_alignment", "evidence", 1))
				case "downgrade":
					lock.Version = 3
				}
				var err error
				m.Tracks, err = json.Marshal(tracks)
				requireOK(t, err)
				writeFixture(t, dst, "bundle.json", h)
				resealCopy(t, dst, m)
				lock.Delivery = lock.DeliveryDigest(pack.Digest([]byte(readFixture(t, dst, "bundle.json"))), m.Tracks)
				writeFixture(t, dst, "lock.json", lock)
			})
		})
	}
}

// A reader keeps its own pin even after the caller closes the generation.
func deliveryReader(t *testing.T, s serviceTest, id, g string) *bundle.Reader {
	t.Helper()
	open := func(role safefs.Role) *safefs.Root {
		r, e := safefs.Open(role, s.volumes[role], safefs.Options{TemporaryCI: true})
		requireOK(t, e)
		t.Cleanup(func() { _ = r.Close() })
		return r
	}
	store, e := bundle.New(open(safefs.Database), open(safefs.Bundle), id)
	requireOK(t, e)
	pin, e := store.Pin(g)
	requireOK(t, e)
	f, e := pin.Open("results/s000001/orig.bam")
	requireOK(t, e)
	requireOK(t, pin.Close())
	return f
}

func checkDeliveryRetention(t *testing.T, bin string, s serviceTest, st, hand record, src string, b map[string]string) {
	t.Helper()
	id, g := st["run_id"].(string), st["current_generation_id"].(string)
	ep := "runs/" + id + "/"
	get := func(path string) record { return s.request("GET", ep+path, nil, false, 200) }
	qc := func() record { return get("qc-metrics?generation_id=" + g) }
	handoff := func() record { return get("generations/" + g + "/handoff") }
	initial := qc()
	s.stop()
	db, err := sql.Open("sqlite", filepath.Join(s.volumes[safefs.Database], "control.sqlite"))
	requireOK(t, err)
	defer func() { _ = db.Close() }()
	db.SetMaxIdleConns(0)
	ctrl := controlSQL{db, t}
	reindex := func(ok bool) {
		t.Helper()
		out, err := exec.CommandContext(t.Context(), bin, "admin", "reindex", "--config", s.cfg, "--run", id, "--generation", g, "--json").CombinedOutput()
		if (err == nil) != ok {
			t.Fatal(err, string(out))
		}
	}
	rebuild := func(n int) {
		t.Helper()
		for range 2 {
			ctrl.exec("DELETE FROM run_qc_metrics")
			ctrl.exec("DELETE FROM run_artifacts")
			reindex(true)
			if ctrl.count("SELECT count(*) FROM run_artifacts") != len(b) || ctrl.count("SELECT count(*) FROM run_qc_metrics") != 12 ||
				ctrl.count("SELECT count(*) FROM run_artifacts WHERE availability='pruned' AND pruned_at IS NOT NULL") != n ||
				ctrl.count("SELECT count(*) FROM security_audit_events WHERE detail_code='artifact_claimed'") != n ||
				ctrl.count("SELECT count(*) FROM security_audit_events WHERE detail_code='published'") != 1 {
				t.Fatal("projection or audit differs", n)
			}
		}
	}
	rebuild(0)
	ctrl.exec("UPDATE run_generations SET retention_policy='pinned'")
	s.restart()
	if !pack.EqualJSON(initial, qc()) || !pack.EqualJSON(hand, handoff()) {
		t.Fatal("intact handoff changed")
	}
	if session := get("browser-session?generation_id=" + g); session["tracks"].([]any)[6].(record)["status"] != "deferred" {
		t.Fatal(session)
	}
	remove := func(key, selector string, items []string, want int) {
		t.Helper()
		input := record{"mode": "artifacts", "generation_id": g, "expected_revision": st["revision"], "operation_key": key, "manifest_sha256": hand["manifest_sha256"], "artifact_" + selector: items}
		s.request("DELETE", ep+"generations", input, false, want)
		if want == 202 {
			s.request("DELETE", ep+"generations", input, false, want)
			st = s.request("GET", "runs/"+id, nil, false, 200)["run"].(record)
		}
	}
	remove("pinned", "roles", []string{"z_align"}, 409)
	s.stop()
	ctrl.exec("UPDATE run_generations SET retention_policy='standard'")
	s.restart()
	for _, role := range []string{"inventoryA", "aligned", "intermediate_alignment"} {
		remove("reject-"+role, "roles", []string{role}, 422)
	}
	remove("signal-role", "roles", []string{"z_signal"}, 403)
	remove("signal-id", "ids", []string{"z_signal"}, 403)
	remove("signal-mixed", "roles", []string{"z_align", "z_signal"}, 403)
	for i, id := range []string{"stats.s000002", "counts", "summary", "z_partial.s000001", "z_pairs", "z_signal"} {
		remove(fmt.Sprintf("protected%d", i), "ids", []string{"z_align.s000001", id}, 403)
	}
	if readFixture(t, src, "results/native.bw") != b["native.bw"] || ctrl.count("SELECT count(*) FROM security_audit_events WHERE detail_code='artifact_claimed'") != 0 {
		t.Fatal("protected selection changed bytes or claimed a partial deletion")
	}
	// Reuse exactly the URLs and validators warmed on this service instance.
	// Removing just the index invalidates the pair but leaves the BAM download.
	download := func(id string) string { return "artifacts/" + id + "/download?generation_id=" + g }
	pair := "browser-tracks/z_align.s000002/bytes/" + g + "/"
	expectRange := func(t *testing.T, method, route, name string, status int) {
		t.Helper()
		raw := []byte(b[name])
		tag := strconv.Quote(pack.Digest(raw))
		req, e := http.NewRequestWithContext(t.Context(), method, s.origin+"/api/v1/"+ep+route, nil)
		requireOK(t, e)
		req.Header.Set("Authorization", "Bearer "+s.token)
		req.Header.Set("Range", "bytes=1-5")
		req.Header.Set("If-Range", tag)
		res, e := http.DefaultClient.Do(req)
		requireOK(t, e)
		body, e := io.ReadAll(res.Body)
		requireOK(t, e)
		requireOK(t, res.Body.Close())
		etag, span := res.Header.Get("ETag"), res.Header.Get("Content-Range")
		if res.StatusCode != status {
			t.Fatalf("%s %s got %d, want %d", method, route, res.StatusCode, status)
		}
		if status == 500 {
			if etag != "" || span != "" || res.Header.Get("Accept-Ranges") != "" ||
				bytes.Contains(body, raw[1:6]) || bytes.Contains(body, []byte("ARTIFACT_PRUNED")) || method == "HEAD" && len(body) != 0 {
				t.Fatalf("%s %s leaked bytes, successful headers or a prune verdict", method, route)
			}
		} else if status == 410 {
			var problem record
			requireOK(t, json.Unmarshal(body, &problem))
			if problem["code"] != "ARTIFACT_PRUNED" || etag != "" || span != "" {
				t.Fatal(route, res.StatusCode, etag, span)
			}
		} else if etag != tag || span != fmt.Sprintf("bytes 1-5/%d", len(raw)) || !bytes.Equal(body, raw[1:6]) {
			t.Fatal(route, res.StatusCode, etag, span)
		}
	}
	checkRange := func(route, name string, gone bool) {
		t.Helper()
		if gone {
			expectRange(t, "GET", route, name, 410)
		} else {
			expectRange(t, "GET", route, name, 206)
		}
	}
	ranges := func(pruned []any) {
		const bam = "s000002/orig.bam"
		data, index := slices.Contains(pruned, any("z_align.s000002")), slices.Contains(pruned, any("z_index.s000002"))
		checkRange(download("z_align.s000002"), bam, data)
		checkRange(pair+"data", bam, data || index)
		checkRange(pair+"index", bam+".bai", data || index)
		checkRange(download("z_index.s000002"), bam+".bai", index)
		checkRange(download("summary"), "general_stats.tsv", false)
	}
	ranges(nil)
	f := deliveryReader(t, s, id, g)
	remove("reader", "roles", []string{"z_align"}, 409)
	got, err := io.ReadAll(f)
	requireOK(t, err)
	requireOK(t, f.Close())
	if string(got) != b["s000001/orig.bam"] || !pack.EqualJSON(hand, handoff()) {
		t.Fatal("protected originals changed")
	}
	remove("index", "ids", []string{"z_index.s000002"}, 202)
	check := func(ids []any, missing int) {
		t.Helper()
		ranges(ids)
		view := qc()
		checkTableView(t, view)
		h := handoff()
		profile := h["handoffs"].([]any)[0].(record)
		if view["ready_handoff"] != false || h["bundle_json"] != hand["bundle_json"] || h["manifest_sha256"] != hand["manifest_sha256"] ||
			!pack.EqualJSON(h["pruned_artifact_ids"], ids) || profile["status"] != "blocked" || !pack.EqualJSON(profile["reason_codes"], []any{"ARTIFACT_PRUNED"}) {
			t.Fatal(h["handoffs"], h["pruned_artifact_ids"], view["ready_handoff"])
		}
		session := get("browser-session?generation_id=" + g)
		if len(session["unavailable"].([]any)) != missing || len(session["tracks"].([]any)) != 7-missing {
			t.Fatal(session)
		}
		for _, part := range []string{"data", "index"} {
			gone := s.request("GET", ep+"browser-tracks/z_align.s000002/bytes/"+g+"/"+part, nil, false, 410)
			if gone["code"] != "ARTIFACT_PRUNED" {
				t.Fatal(gone)
			}
		}
		for _, id := range ids {
			s.request("GET", ep+"artifacts/"+id.(string)+"/download?generation_id="+g, nil, false, 410)
		}
	}
	check([]any{"z_index.s000002"}, 1)
	// A track depends on both catalog IDs, even for HEAD and a warm cache.
	// The independent download must only depend on its own retention state.
	const dataFile = "s000002/orig.bam"
	const indexFile = dataFile + ".bai"
	conflict := func(label string, dataStatus, indexStatus int) {
		t.Run(label, func(t *testing.T) {
			for _, method := range []string{"GET", "HEAD"} {
				expectRange(t, method, pair+"data", dataFile, 500)
				expectRange(t, method, pair+"index", indexFile, 500)
			}
			expectRange(t, "GET", download("z_align.s000002"), dataFile, dataStatus)
			expectRange(t, "GET", download("z_index.s000002"), indexFile, indexStatus)
			expectRange(t, "GET", download("summary"), "general_stats.tsv", 206)
		})
	}
	marker := func(file string) string {
		return filepath.Join(s.volumes[safefs.Database], "locks", id, "pruned-"+g+"-"+pack.Digest([]byte("results/"+file)))
	}
	indexMarker, indexPath := marker(indexFile), filepath.Join(src, "results", indexFile)
	original, err := os.ReadFile(indexMarker)
	requireOK(t, err)
	bad := bytes.Replace(original, []byte(hand["manifest_sha256"].(string)), bytes.Repeat([]byte("0"), 64), 1)
	if bytes.Equal(original, bad) || !json.Valid(bad) {
		t.Fatal("invalid test record")
	}
	requireOK(t, os.WriteFile(indexMarker, bad, 0600))
	conflict("index-wrong-manifest", 206, 500)
	hiddenPeer := filepath.Join(t.TempDir(), "hidden")
	requireOK(t, os.Rename(indexMarker, hiddenPeer))
	conflict("index-missing-tombstone", 206, 500)
	requireOK(t, os.WriteFile(indexPath, []byte(b[indexFile]), 0600))
	conflict("index-restored", 206, 500)
	conflict("index-restored-repeat", 206, 500)
	s.stop()
	reindex(false)
	reindex(false)
	s.restart()
	conflict("index-restored-restart", 206, 500)
	requireOK(t, os.WriteFile(indexMarker, original, 0600))
	conflict("index-present-with-tombstone", 206, 500)
	requireOK(t, os.Remove(indexPath))
	ctrl.exec("UPDATE run_artifacts SET availability='present',pruned_at=NULL WHERE artifact_id='z_index.s000002'")
	conflict("index-projection-mismatch", 206, 500)
	s.stop()
	reindex(true)
	s.restart()
	dataPath := filepath.Join(src, "results", dataFile)
	requireOK(t, os.Rename(dataPath, hiddenPeer+"-data"))
	expectRange(t, "GET", pair+"index", indexFile, 500)
	// A matching path record alone cannot explain an unclaimed absence.
	orphan, err := json.Marshal(record{"Generation": g, "ArtifactID": "z_align.s000002", "Path": "results/" + dataFile,
		"Role": "z_align", "ManifestSHA256": hand["manifest_sha256"]})
	requireOK(t, err)
	requireOK(t, os.WriteFile(marker(dataFile), orphan, 0600))
	conflict("data-tombstone-without-claim", 500, 410)
	requireOK(t, os.Remove(marker(dataFile)))
	requireOK(t, os.Rename(hiddenPeer+"-data", dataPath))
	ranges([]any{"z_index.s000002"})
	get("artifacts/z_align.s000002?generation_id=" + g)
	remove("align", "roles", []string{"z_align"}, 202)
	ids := []any{"z_align.s000001", "z_align.s000002", "z_align.s000003", "z_index.s000002"}
	check(ids, 3)
	// A valid 410 on one side cannot hide conflicting evidence on the other.
	requireOK(t, os.Rename(marker(dataFile), hiddenPeer+"-source"))
	conflict("data-missing-tombstone", 500, 410)
	requireOK(t, os.Rename(hiddenPeer+"-source", marker(dataFile)))
	requireOK(t, os.Rename(indexMarker, hiddenPeer+"-index"))
	conflict("pruned-source-missing-peer-tombstone", 410, 500)
	requireOK(t, os.Rename(hiddenPeer+"-index", indexMarker))
	final := handoff()
	// A retained file cannot be explained away by unrelated tombstones.
	name, hidden := filepath.Join(src, "results", "general_stats.tsv"), filepath.Join(t.TempDir(), "summary")
	requireOK(t, os.Rename(name, hidden))
	s.request("GET", ep+"generations/"+g+"/handoff", nil, false, 500)
	s.request("GET", ep+"qc-metrics?generation_id="+g, nil, false, 500)
	s.stop()
	reindex(false)
	requireOK(t, os.Rename(hidden, name))
	// Both the SQL claims and the per-path tombstone are mandatory.
	tomb := marker("s000001/orig.bam")
	requireOK(t, os.Rename(tomb, hidden))
	reindex(false)
	requireOK(t, os.Rename(hidden, tomb))
	if ctrl.count("SELECT count(*) FROM run_artifacts WHERE availability='pruned'") != 4 {
		t.Fatal("failed reindex changed the projection")
	}
	rebuild(4)
	s.restart()
	check(ids, 3)
	if !pack.EqualJSON(final, handoff()) {
		t.Fatal("pruned handoff changed")
	}
	var missing []any
	for name, body := range b {
		got, e := os.ReadFile(filepath.Join(src, "results", name))
		if strings.HasSuffix(name, ".bam") || name == "s000002/orig.bam.bai" {
			if !os.IsNotExist(e) {
				t.Fatal("unpruned", name)
			}
			missing = append(missing, "unreadable member results/"+name)
		} else if e != nil || string(got) != body {
			t.Fatal("retained bytes changed", name, e)
		}
	}
	slices.SortFunc(missing, func(a, b any) int { return strings.Compare(a.(string), b.(string)) })
	v := offlineDelivery(t, bin, src, "verify", false)
	if len(missing) != 4 || !pack.EqualJSON(v["issues"], missing) {
		t.Fatal(v, missing)
	}
	t.Log("offline after pruning", v["issues"])
}

func TestDeliveryDeclaration(t *testing.T) {
	dir, _, _ := deliveryPack(t, "mixed")
	const name = "workflow.yaml"
	decl := readFixture(t, dir, name)
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	for _, tc := range []struct{ name, from, to string }{
		{"class-as-role", "role: z_partial", "role: intermediate_alignment"},
		{"class-as-member", "[z_partial]", "[intermediate_alignment]"},
		{"unknown-class", "[primary_result,", "[other,"},
		{"both-selectors", "include_roles: [z_partial]", "include_roles: [z_partial], include_artifact_roles: [track]"},
		{"duplicate-role", "[z_partial]", "[z_partial, z_partial]"},
		{"duplicate-profile", "profile: annotations", "profile: delivery"},
		{"required-external", "downstream, required: false", "downstream, required: true"},
		{"required-native-name", "include_artifact_roles: [primary_result, evidence, intermediate_alignment, qc_report]", "include_roles: [aligned]"},
		{"inventory-as-member", "[z_partial]", "[inventoryA]"},
		{"type-as-member", "[z_partial]", "[aligned]"},
		{"missing-inventory", "inventory_id: inventoryA, ", ""},
		{"private", "artifact_role: track", "artifact_role: private_intermediate"},
		{"misclassified", "artifact_role: evidence", "artifact_role: intermediate_alignment"},
		{"inventory-as-track", "source_role: z_signal", "source_role: inventoryA"},
		{"native-type-as-track", "source_role: z_signal", "source_role: aligned"},
		{"duplicate-track", "source_role: z_signal", "source_role: z_align"},
		{"index-as-track", "source_role: z_signal", "source_role: z_index"},
		{"missing-index", "/orig.bam.bai", "/other.bam.bai"},
		{"two-index-rules", "high.bed, scope: run", "'{sample}/orig.bai', scope: sample"},
		{"mismatched-converter", "native-bai", "native"},
		{"table-track", "source_role: z_signal", "source_role: summary"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			input := strings.Replace(decl, tc.from, tc.to, 1)
			if input == decl {
				t.Fatal("fixture edit missing")
			}
			writeFixture(t, dir, name, input)
			if _, err := pack.Compile(root); err == nil {
				t.Fatal("accepted invalid declaration")
			}
		})
	}
	writeFixture(t, dir, name, strings.Replace(decl, "orig.bam.bai", "orig.bai", 1))
	a, err := pack.Compile(root)
	requireOK(t, err)
	requireOK(t, bundle.CheckContract(a.ResultContract()))
}
