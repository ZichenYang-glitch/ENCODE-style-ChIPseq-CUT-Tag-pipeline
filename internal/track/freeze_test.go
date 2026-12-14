package track

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

func TestTrackPrecompute(t *testing.T) {
	const normal = "chr1\t1\t3\n"
	budget := Budget{Tracks: 1, Seconds: 10, Bytes: 16 << 20}
	for _, tc := range []struct {
		name, format, body, want string
		b                        Budget
	}{
		{"zero", "bed", normal, "PRECOMPUTE_BUDGET", Budget{}},
		{"time", "bed", normal, "PRECOMPUTE_BUDGET", Budget{Tracks: 1, Bytes: 16 << 20}},
		{"memory", "bed", normal, "PRECOMPUTE_BUDGET", Budget{Tracks: 1, Seconds: 10, Bytes: (8 << 20) + 40}},
		{"sparse", "bed", "c\t0\t536870912\n", "PRECOMPUTE_BUDGET", Budget{Tracks: 1, Seconds: 10, Bytes: (8 << 20) + 10000}},
		{"edge", "bed", "c\t0\t536870912\n", "ready", budget},
		{"second-anchor", "bedpe", "c\t1\t2\td\t0\t536870913\n", "TBI_COORDINATE_RANGE", budget},
		{"hard-limit", "bed", strings.Repeat("x", 65537), "LINE_LIMIT", budget},
		{"empty", "bed", "", "ready", budget},
		{"bad-coordinate", "bed", "c\t4\t4\n", "invalid", budget},
		{"invalid-deferred", "bed", "c\t5\t5\n", "invalid", Budget{}},
		{"invalid-after-budget", "bed", normal + "c\t5\t5\n", "invalid", Budget{Tracks: 1, Seconds: 10, Bytes: (8 << 20) + 128}},
		{"invalid-after-overflow", "bed", "c\t0\t536870913\nc\t5\t5\n", "invalid", budget},
		{"overflow-deferred", "bed", "c\t0\t536870913\n", "PRECOMPUTE_BUDGET", Budget{}},
		{"annotation-deferred", "annotation", normal, "PRECOMPUTE_BUDGET", Budget{}},
		{"invalid-annotation", "annotation", "c\t-1\t5\n", "invalid", Budget{}},
		{"invalid-first", "bedpe", "c\t5\t5\td\t0\t2\n", "invalid", Budget{}},
		{"invalid-second", "bedpe", "c\t0\t1\td\t5\t5\n", "invalid", Budget{}},
		{"invalid-mate-after-overflow", "bedpe", "c\t0\t536870913\td\t5\t5\n", "invalid", budget},
		{"invalid-gzip-deferred", "bed", "\x1f\x8bshort", "invalid", Budget{}},
		{"short-pair", "bedpe", normal, "invalid", budget},
		{"bad-gzip", "bed", "\x1f\x8bshort", "invalid", budget},
		{"corrupt", "bed", normal, "invalid", budget},
		{"valid", "bed", normal, "ready", budget},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			raw := []byte(tc.body)
			sha, n := identity(raw)
			if tc.name == "corrupt" {
				raw[0] ^= 1
			}
			if err := os.WriteFile(filepath.Join(dir, "test"), raw, 0600); err != nil {
				t.Fatal(err)
			}
			open := func(name string) (*os.File, error) { return os.Open(filepath.Join(dir, name)) }
			input := bundle.TrackInput{Track: Track{ID: "orig", Role: "file", Revision: sha, Format: tc.format, Kind: tc.format, Converter: "bed-bgzip-tabix-v1", Status: "deferred", Reason: "PRECOMPUTE_BUDGET", Coordinates: "0-based-half-open"}, Source: bundle.PruneTarget{Path: "results/test", File: bundle.File{SHA256: sha, Size: *n}}}
			if tc.format == "bedpe" {
				input.Converter = "bedpe-longrange-v1"
			}
			b, parts, err := tc.b.Freeze(t.Context(), "g1", []bundle.TrackInput{input}, open)
			if tc.name != "corrupt" {
				// A sealed deferred track needs the same source checks but
				// no generated rows, hashes, indexes or provenance.
				got, e := Replay(input.Track, raw, true)
				if (e != nil) != (tc.want == "invalid") || !reflect.DeepEqual(got, input.Track) {
					t.Fatal("deferred replay", got, e)
				}
			}
			if tc.want == "invalid" {
				if err == nil || len(parts) != 0 {
					t.Fatal(string(b), err)
				}
				return
			}
			var tracks []Track
			if err != nil || json.Unmarshal(b, &tracks) != nil || len(tracks) != 1 {
				t.Fatal(string(b), err)
			}
			got := tracks[0]
			if tc.want != "ready" {
				if len(parts) != 0 || got.Reason != tc.want || got.Data != "" || got.Index != "" || got.Provenance != "" {
					t.Fatal(got)
				}
				return
			}
			input.Generation = "g1"
			want, err := Replay(input.Track, raw, false)
			if err != nil || got.Status != "ready" || len(parts) != 3 || !reflect.DeepEqual(got, want) {
				t.Fatal(got, err)
			}
			all := map[string][]byte{}
			for name, part := range parts {
				content, err := io.ReadAll(part.Content)
				hash, size := identity(content)
				if err != nil || part.Expected.SHA256 != hash || part.Expected.Size != *size {
					t.Fatal(name, err)
				}
				all[name] = content
			}
			gotN, err := countRegion(bytes.NewReader(all[got.Data]), bytes.NewReader(all[got.Index]), "chr1", 1, 3)
			if err != nil || tc.name == "valid" && gotN != 1 || tc.name != "valid" && gotN != 0 {
				t.Fatal(gotN, err)
			}
		})
	}
	ctx, cancel := context.WithCancel(t.Context())
	cancel()
	if _, _, err := budget.Freeze(ctx, "g1", []bundle.TrackInput{{}}, nil); !errors.Is(err, context.Canceled) {
		t.Fatal(err)
	}
}
