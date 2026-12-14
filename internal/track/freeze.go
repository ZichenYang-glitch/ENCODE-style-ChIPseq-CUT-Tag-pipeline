package track

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"context"
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"math"
	"os"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

var errBudget = errors.New("track precompute budget exhausted")
var errDisplay = errors.New("display exceeds hard limit")

func identity(data []byte) (string, *int64) {
	n := int64(len(data))
	return fmt.Sprintf("%x", sha256.Sum256(data)), &n
}

// scanSource checks bounded source intervals with or without a display
// consumer. After TBI overflow, keep checking both ends and later records.
func scanSource(ctx context.Context, format string, raw []byte, emit func(string, interval, interval) error) (string, error) {
	var reader io.Reader = bytes.NewReader(raw)
	if bytes.HasPrefix(raw, []byte{31, 139}) {
		gz, e := gzip.NewReader(reader)
		if e != nil {
			return "", e
		}
		defer func() { _ = gz.Close() }()
		reader = gz
	}
	limited := &io.LimitedReader{R: reader, N: (256 << 20) + 1}
	lines := bufio.NewScanner(limited)
	lines.Buffer(make([]byte, 4096), 65536)
	ends := 1
	if format == "bedpe" {
		ends = 2
	}
	rows, reason := 0, ""
	for lines.Scan() {
		if ctx.Err() != nil {
			return "", ctx.Err()
		}
		line := lines.Text()
		if line == "" || strings.HasPrefix(line, "#") || strings.HasPrefix(line, "track ") || strings.HasPrefix(line, "browser ") {
			continue
		}
		cols := strings.SplitN(line, "\t", 7)
		var pair [2]interval
		for i := range ends {
			r, err := parseInterval(cols[3*i:])
			if errors.Is(err, errCoordinateRange) {
				reason = errCoordinateRange.Error()
			} else if err != nil {
				return "", err
			}
			pair[i] = r
		}
		rows += ends
		if rows > 2000000 {
			return "ROW_LIMIT", nil
		}
		if emit != nil && reason == "" {
			if err := emit(line, pair[0], pair[1]); err != nil {
				return "", err
			}
		}
	}
	if errors.Is(lines.Err(), bufio.ErrTooLong) {
		return "LINE_LIMIT", nil
	}
	if e := lines.Err(); e != nil {
		return "", e
	}
	if limited.N == 0 {
		return "EXPANSION_LIMIT", nil
	}
	return reason, nil
}

// Cache preparation and immutable publication must agree even for two
// identical anchors, empty inputs, and hard tabix coordinate limits.
func render(ctx context.Context, t Track, raw []byte, sourceSHA string, remaining int64) (Track, map[string][]byte, error) {
	original := t
	var rows []interval
	var pairs int64
	reason, err := scanSource(ctx, t.Format, raw, func(line string, r, mate interval) error {
		// Charge the sort buffer, output strings and worst-case per-record index.
		remaining -= int64(4*len(line) + 1024)
		if remaining < 0 {
			return errBudget
		}
		if t.Format == "bedpe" {
			if r != mate || t.Converter == "bedpe-longrange-v1" {
				mate.text += fmt.Sprintf("\t%s:%d-%d,1", r.chrom, r.start, r.end)
				rows = append(rows, mate)
			}
			r.text += fmt.Sprintf("\t%s:%d-%d,1", mate.chrom, mate.start, mate.end)
			pairs++
		} else {
			r.text = line
		}
		rows = append(rows, r)
		return nil
	})
	if err != nil {
		return t, nil, err
	}
	if reason != "" {
		t.Status, t.Reason = "source_too_large", reason
		if reason == errCoordinateRange.Error() {
			t.Status = "unindexable"
		}
		return t, nil, nil
	}
	data, index, e := encodeBounded(ctx, rows, remaining)
	if errors.Is(e, errDisplay) {
		t.Status, t.Reason = "source_too_large", "DISPLAY_LIMIT"
		return t, nil, nil
	}
	if e != nil {
		return t, nil, e
	}
	count := int64(len(rows))
	t.Anchors = &count
	t.Region = json.RawMessage("null")
	if t.Format == "bedpe" {
		t.Pairs = &pairs
		score := "display_flag_1"
		t.Score = &score
	}
	base := "tracks/" + t.ID + "/track.bed.gz"
	t.Status, t.Reason = "ready", ""
	t.Data, t.Index, t.Provenance = base, base+".tbi", "tracks/"+t.ID+"/provenance.json"
	t.DataHash, t.DataSize = identity(data)
	t.IndexHash, t.IndexSize = identity(index)
	provenance, e := json.Marshal(map[string]any{"artifact_id": t.ID, "source_generation": t.Generation, "source_revision": t.Revision, "source_sha256": sourceSHA, "converter_id": t.Converter, "anchor_row_count": count, "pair_count": t.Pairs, "data_sha256": t.DataHash, "index_sha256": t.IndexHash})
	if e != nil {
		return t, nil, e
	}
	parts := map[string][]byte{"data": data, "index": index, "provenance": provenance}
	size := len(data) + len(index) + len(provenance)
	if size > 64<<20 {
		t = original
		t.Status, t.Reason = "source_too_large", "DISPLAY_LIMIT"
		return t, nil, nil
	}
	t.ProvenanceHash, t.ProvenanceSize = identity(provenance)
	return t, parts, nil
}

type Budget struct {
	Tracks  uint32 `json:"max_tracks"`
	Seconds uint32 `json:"max_total_seconds"`
	Bytes   int64  `json:"max_peak_bytes"`
}

// Freeze receives the immutable attempt view, rooted below results/.
// Derivatives remain private until the ordinary publication transaction.
func (b Budget) Freeze(ctx context.Context, g string, inputs []bundle.TrackInput, open func(string) (*os.File, error)) (json.RawMessage, map[string]bundle.Source, error) {
	if b.Bytes < 0 {
		return nil, nil, fs.ErrInvalid
	}
	deadline, cancel := context.WithTimeout(ctx, time.Duration(b.Seconds)*time.Second)
	defer cancel()
	sources := map[string]bundle.Source{}
	tracks := make([]Track, 0, len(inputs))
	for _, input := range inputs {
		if ctx.Err() != nil {
			return nil, nil, ctx.Err()
		}
		t := input.Track
		t.Generation = g
		src := input.Source
		remaining := b.Bytes - 2*src.Size - (8 << 20)
		if t.Status == "deferred" {
			raw, err := readOriginal(src, open)
			if err != nil {
				return nil, nil, err
			}
			var parts map[string][]byte
			if remaining > 0 && b.Tracks > 0 && deadline.Err() == nil {
				b.Tracks--
				var out Track
				out, parts, err = render(deadline, t, raw, src.SHA256, remaining)
				if err != nil && !errors.Is(err, errBudget) && !errors.Is(err, context.DeadlineExceeded) {
					return nil, nil, err
				}
				if err == nil && deadline.Err() == nil {
					t = out
				}
			}
			// A deadline or memory limit may have interrupted a partial scan.
			// Finish validation without sorting or allocating display rows.
			if t.Status == "deferred" {
				if _, err := scanSource(ctx, t.Format, raw, nil); err != nil {
					return nil, nil, err
				}
			}
			if ctx.Err() != nil {
				return nil, nil, ctx.Err()
			}
			if t.Status == "ready" {
				for part, name := range map[string]string{"data": t.Data, "index": t.Index, "provenance": t.Provenance} {
					raw := parts[part]
					b.Bytes -= int64(len(raw))
					sha, n := identity(raw)
					sources[name] = bundle.Source{Content: bytes.NewReader(raw), Expected: bundle.File{Size: *n, SHA256: sha}}
				}
			}
		}
		tracks = append(tracks, t)
	}
	raw, err := json.Marshal(tracks)
	if len(raw) > MaxInventory-64 {
		return nil, nil, fs.ErrInvalid
	}
	return raw, sources, err
}

func readOriginal(src bundle.PruneTarget, open func(string) (*os.File, error)) ([]byte, error) {
	if src.Size < 0 || src.Size > 32<<20 {
		return nil, fs.ErrInvalid
	}
	f, err := open(strings.TrimPrefix(src.Path, "results/"))
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	raw := make([]byte, src.Size+1)
	n, err := io.ReadFull(f, raw)
	raw = raw[:n]
	sha, _ := identity(raw)
	if err != io.EOF && err != io.ErrUnexpectedEOF || int64(n) != src.Size || sha != src.SHA256 {
		return nil, fs.ErrInvalid
	}
	return raw, nil
}

// Replay validates a deferred source without generating a display. For
// completed displays it regenerates metadata including all three digests.
func Replay(t Track, raw []byte, deferred bool) (Track, error) {
	if deferred {
		_, err := scanSource(context.Background(), t.Format, raw, nil)
		return t, err
	}
	got, _, err := render(context.Background(), t, raw, t.Revision, math.MaxInt64)
	return got, err
}
