package httpapi

import (
	"net/http/httptest"
	"slices"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func TestQCUsesSealedMembership(t *testing.T) {
	meta := pack.BundleHandoff{Handoffs: []pack.Profile{{Status: "ready"}}}
	samples := object{"samples": []any{object{"sample_id": "A"}, object{"sample_id": "B"}}}
	member := object{"artifact_id": "counts", "published": []any{"A"}, "excluded_trim": []any{"B"}}
	catalog := object{"matrix_membership": []any{member}, "artifacts": []any{object{"id": "counts", "details": object{"sample_columns": []any{object{"column": "A counts", "sample_id": "A"}}}}}}
	qc := object{"metrics": []any{object{"sample_id": "B", "metric_key": "count", "reason_code": "NOT_MEASURED"}}}
	out, err := projectQC(meta, samples, qc, catalog, object{})
	if err != nil || out["ready_handoff"] != true || !slices.Equal(out["matrix_columns"].([]string), []string{"A counts"}) {
		t.Fatal(out, err)
	}
	m := out["metrics"].([]object)[0]
	if m["membership"] != "excluded_trim" || m["metric"] != "count" || m["value"] != nil || m["reason_code"] != "NOT_MEASURED" {
		t.Fatal(m)
	}
	scoped := object{"metrics": []any{object{
		"scope": object{"kind": "sample", "id": "B"}, "metric_key": "count", "status": "missing",
		"source_artifact_ids": []any{}, "reason_code": "NOT_MEASURED",
	}}}
	out, err = projectQC(meta, samples, scoped, catalog, object{})
	if err != nil {
		t.Fatal(err)
	}
	m = out["metrics"].([]object)[0]
	if out["ready_handoff"] != true || m["sample_id"] != "B" || m["membership"] != "excluded_trim" || m["value"] != nil || m["reason_code"] != "NOT_MEASURED" {
		t.Fatal(out)
	}
	member["unknown"], member["excluded_trim"] = member["excluded_trim"], nil
	out, err = projectQC(meta, samples, qc, catalog, object{})
	if err != nil || out["ready_handoff"] != false {
		t.Fatal(out, err)
	}
	member["published"] = []any{"B"}
	if _, err = projectQC(meta, samples, qc, catalog, object{}); err == nil {
		t.Fatal("accepted inconsistent matrix header")
	}
}

func TestArtifactPages(t *testing.T) {
	entries := []any{"a", "b", "c"}
	for _, tc := range []struct {
		cursor string
		items  []any
		next   any
	}{
		{"0", entries[:2], "2"}, {"2", entries[2:], nil}, {"9223372036854775807", []any{}, nil},
	} {
		r := httptest.NewRequest("GET", "/artifacts?limit=2&cursor="+tc.cursor, nil)
		got, next, err := artifactPage(r, entries)
		if err != nil || !slices.Equal(got, tc.items) || next != tc.next {
			t.Fatalf("cursor %s: got %v, next %v, err %v", tc.cursor, got, next, err)
		}
	}
}

func TestQCRejectsAmbiguousSource(t *testing.T) {
	for _, status := range []string{"measured", "missing", "not_applicable"} {
		m := object{"metric_key": "count", "status": status, "source_artifact_ids": []any{"first", "second"}}
		if _, err := projectQC(pack.BundleHandoff{}, object{}, object{"metrics": []any{m}}, object{}, object{}); err == nil {
			t.Fatal(status)
		}
	}
}

func TestCrossMatrixReady(t *testing.T) {
	meta := pack.BundleHandoff{Handoffs: []pack.Profile{{Status: "ready"}}}
	samples := object{"samples": []any{object{"sample_id": "A"}, object{"sample_id": "B"}}}
	counts := object{
		"artifact_id": "counts", "role": "counts",
		"published": []any{"B", "A"}, "excluded_trim": []any{}, "excluded_mapping": []any{}, "unknown": []any{},
	}
	tpm := object{
		"artifact_id": "tpm", "role": "tpm",
		"published": []any{"A"}, "excluded_trim": []any{},
		"excluded_mapping": []any{object{"sample_id": "B", "evidence_ids": []any{"summary", "stats.B", "mapped"}}},
		"unknown":          []any{},
	}
	catalog := object{
		"matrix_membership": []any{counts, tpm},
		"artifacts": []any{
			object{"id": "counts", "details": object{"sample_columns": []any{
				object{"column": "B", "sample_id": "B"}, object{"column": "A", "sample_id": "A"},
			}}},
			object{"id": "tpm", "details": object{"sample_columns": []any{
				object{"column": "A", "sample_id": "A"},
			}}},
		},
	}
	qc := object{"metrics": []any{object{"sample_id": "B", "metric_key": "trim", "status": "measured", "value": "10001"}}}
	out, err := projectQC(meta, samples, qc, catalog, object{})
	if err != nil {
		t.Fatal(err)
	}
	if !out["ready_handoff"].(bool) || out["metrics"].([]object)[0]["membership"] != "unknown" {
		t.Fatal(out)
	}
	for _, mode := range []string{"unknown", "missing", "duplicate", "blocked"} {
		t.Run(mode, func(t *testing.T) {
			meta := pack.BundleHandoff{Handoffs: []pack.Profile{{Status: "ready"}}}
			tpm["unknown"], tpm["excluded_trim"] = []any{}, []any{}
			excluded := []any{object{"sample_id": "B", "evidence_ids": []any{"summary", "stats.B", "mapped"}}}
			tpm["excluded_mapping"] = excluded
			switch mode {
			case "unknown":
				tpm["excluded_mapping"], tpm["unknown"] = []any{}, []any{"B"}
			case "missing":
				tpm["excluded_mapping"] = []any{}
			case "duplicate":
				tpm["excluded_trim"] = []any{"B"}
			case "blocked":
				meta.Handoffs[0].Status = "blocked"
			}
			v, err := projectQC(meta, samples, qc, catalog, object{})
			if err != nil || v["ready_handoff"] != false {
				t.Fatal(v, err)
			}
		})
	}
}
