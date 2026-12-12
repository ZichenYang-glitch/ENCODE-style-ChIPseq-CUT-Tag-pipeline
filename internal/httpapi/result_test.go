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
