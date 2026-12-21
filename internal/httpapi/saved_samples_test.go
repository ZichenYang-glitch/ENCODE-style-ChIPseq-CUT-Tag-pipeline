package httpapi

import (
	"context"
	"encoding/json"
	"fmt"
	"path/filepath"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type sampleHistory struct {
	Store
	latest, visits int64
	lock           string
}

func (h *sampleHistory) VisitSampleRuns(_ context.Context, _ run.Principal, _, _ string, through int64, visit func(run.SampleRun) bool) error {
	if through == 0 {
		through = h.latest
	}
	for pos := through; pos > 0; pos-- {
		id := fmt.Sprintf("r-%03d", pos)
		payload, _ := json.Marshal(object{"pack_lock_sha256": h.lock, "inputs": object{"samples": []object{{"sample": id}, {"sample": id + "b"}}}})
		h.visits++
		if !visit(run.SampleRun{Position: pos, ID: id, Payload: payload}) {
			break
		}
	}
	return nil
}

func TestResumeSampleSearchAcrossNewRuns(t *testing.T) {
	dir, err := filepath.Abs("../../packs/sample-count")
	if err != nil {
		t.Fatal(err)
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()
	wf, err := pack.Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	h := &sampleHistory{latest: 50, lock: wf.LockDigest()}
	s := &server{Config: Config{Workflow: wf, Store: h}}
	d := draft{ID: "draft", Rows: []row{{Cells: map[string]string{"sample": "current"}}}}
	search := func(q object, draft draft) (object, error) {
		return s.savedSamples(t.Context(), run.Principal{}, draft, q)
	}
	q := object{"sample_query": ""}
	count := 0
	for {
		page, err := search(q, d)
		if err != nil {
			t.Fatal(err)
		}
		for _, hit := range page["saved_samples"].([]object) {
			if count == 0 {
				if hit["run_id"] != nil {
					t.Fatal("draft omitted")
				}
			} else if hit["run_id"] != fmt.Sprintf("r-%03d", 50-(count-1)/2) || hit["record"] != 1+(count-1)%2 {
				t.Fatal("skipped or repeated row", count, hit)
			}
			count++
		}
		if page["next_cursor"] == nil {
			break
		}
		h.latest++
		q["cursor"] = page["next_cursor"]
		if count == 20 {
			if _, err := search(object{"sample_query": "other", "cursor": q["cursor"]}, d); err == nil {
				t.Fatal("reused cursor across queries")
			}
			changed := d
			changed.Revision++
			if _, err := search(q, changed); err == nil {
				t.Fatal("reused cursor across revisions")
			}
		}
	}
	if count != 101 || h.visits != 55 {
		t.Fatal(count, h.visits)
	}
}
