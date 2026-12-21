package httpapi

import "testing"

func TestSamePairUsesDeclaredPathColumns(t *testing.T) {
	before := map[string]string{"sample": "a", "input_file": "file-1", "group": "ctrl"}
	pathCols := []string{"input_file"}

	// Metadata edit keeps pairing intact.
	if !samePair(before, map[string]string{"sample": "a", "input_file": "file-1", "group": "treat"}, pathCols) {
		t.Fatal("metadata edit invalidated pairing")
	}
	// Changing or clearing the declared generic path column invalidates pairing.
	for _, after := range []map[string]string{
		{"sample": "a", "input_file": "file-2", "group": "ctrl"},
		{"sample": "a", "input_file": "", "group": "ctrl"},
		{"sample": "b", "input_file": "file-1", "group": "ctrl"},
	} {
		if samePair(before, after, pathCols) {
			t.Fatalf("expected pairing invalidation for %+v", after)
		}
	}
	// Empty generic path cell changed to non-empty also invalidates pairing.
	if samePair(map[string]string{"sample": "a", "input_file": ""}, map[string]string{"sample": "a", "input_file": "file-1"}, pathCols) {
		t.Fatal("adding handle to empty generic path cell preserved pairing")
	}
	// FASTQ SE/PE behavior remains intact.
	se := map[string]string{"sample_id": "S1", "fastq_1": "f1", "fastq_2": "", "lane_id": ""}
	if !samePair(se, map[string]string{"sample_id": "S1", "fastq_1": "f1", "fastq_2": "", "lane_id": "L1"}, []string{"fastq_1", "fastq_2"}) {
		t.Fatal("filling empty lane_id invalidated SE pairing")
	}
	if samePair(se, map[string]string{"sample_id": "S1", "fastq_1": "f1", "fastq_2": "f2", "lane_id": ""}, []string{"fastq_1", "fastq_2"}) {
		t.Fatal("attaching fastq_2 to SE row preserved pairing")
	}
}
