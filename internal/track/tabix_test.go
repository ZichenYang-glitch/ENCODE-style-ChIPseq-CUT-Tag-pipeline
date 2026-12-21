package track

import (
	"bytes"
	"fmt"
	"math"
	"testing"
)

func TestBedIndexAcrossBlocks(t *testing.T) {
	rows := make([]interval, 12000)
	for i := range rows {
		rows[i] = interval{"chr1", i * 7, i*7 + 4, fmt.Sprintf("chr1\t%d\t%d", i*7, i*7+4)}
	}
	data, idx, e := encodeBounded(t.Context(), rows, math.MaxInt64)
	if e != nil {
		t.Fatal(e)
	}
	for _, tc := range []struct {
		chr        string
		a, b, want int
	}{{"chr1", 0, 1, 1}, {"chr1", 4, 7, 0}, {"chr1", 1000, 70004, 9858}, {"chr2", 0, 1, 0}, {"chr1", 0, 90000, 12000}} {
		want := 0
		for _, r := range rows {
			if r.chrom == tc.chr && r.start < tc.b && r.end > tc.a {
				want++
			}
		}
		got, e := countRegion(bytes.NewReader(data), bytes.NewReader(idx), tc.chr, tc.a, tc.b)
		if e != nil || got != want {
			t.Fatalf("%+v: count %d want %d err %v", tc, got, want, e)
		}
	}
}
