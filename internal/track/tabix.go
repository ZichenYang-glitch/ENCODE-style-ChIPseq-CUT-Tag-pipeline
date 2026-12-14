package track

import (
	"bytes"
	"cmp"
	"compress/gzip"
	"context"
	"encoding/binary"
	"errors"
	"github.com/biogo/hts/bgzf"
	"io"
	"io/fs"
	"math"
	"regexp"
	"slices"
	"strconv"
	"strings"
)

type interval struct {
	chrom      string
	start, end int
	text       string
}
type chunk struct{ lo, hi uint64 }
type bins map[uint32]chunk

var chromID = regexp.MustCompile(`^[A-Za-z0-9_.:-]{1,128}$`)
var errCoordinateRange = errors.New("TBI_COORDINATE_RANGE")

func parseInterval(cols []string) (interval, error) {
	if len(cols) < 3 || !chromID.MatchString(cols[0]) {
		return interval{}, fs.ErrInvalid
	}
	a, e := strconv.Atoi(cols[1])
	b, f := strconv.Atoi(cols[2])
	if e != nil || f != nil || a < 0 || a >= b {
		return interval{}, fs.ErrInvalid
	}
	if b > 1<<29 {
		return interval{}, errCoordinateRange
	}
	return interval{chrom: cols[0], start: a, end: b, text: strings.Join(cols[:3], "\t")}, nil
}

var shifts = []uint{26, 23, 20, 17, 14}
var bases = []uint32{1, 9, 73, 585, 4681}

func bin(a, b int) uint32 {
	for j := len(shifts) - 1; j >= 0; j-- {
		shift := shifts[j]
		if a>>shift == (b-1)>>shift {
			return bases[j] + uint32(a>>shift)
		}
	}
	return 0
}
func overlapsBin(k uint32, a, b int) bool {
	if k == 0 {
		return true
	}
	for i, shift := range shifts {
		if k >= bases[i]+uint32(a>>shift) && k <= bases[i]+uint32((b-1)>>shift) {
			return true
		}
	}
	return false
}
func encodeIntervals(rows []interval) ([]byte, []byte, error) {
	return encodeBounded(context.Background(), rows, math.MaxInt64)
}

func encodeBounded(ctx context.Context, rows []interval, remaining int64) ([]byte, []byte, error) {
	slices.SortStableFunc(rows, func(a, b interval) int {
		return cmp.Or(strings.Compare(a.chrom, b.chrom), cmp.Compare(a.start, b.start), cmp.Compare(a.end, b.end))
	})
	var data, idx bytes.Buffer
	w := bgzf.NewWriter(&data, 1)
	defer func() { _ = w.Close() }()
	names := []string{}
	index := map[string]bins{}
	linear := map[string][]uint64{}
	tileCount := 0
	block, off := 0, 0
	for _, r := range rows {
		if ctx.Err() != nil {
			return nil, nil, ctx.Err()
		}
		line := []byte(r.text + "\n")
		if len(line) > bgzf.BlockSize {
			return nil, nil, errDisplay
		}
		if off+len(line) >= bgzf.BlockSize {
			if e := w.Flush(); e != nil {
				return nil, nil, e
			}
			if e := w.Wait(); e != nil {
				return nil, nil, e
			}
			block, off = data.Len(), 0
		}
		if _, e := w.Write(line); e != nil {
			return nil, nil, e
		}
		if index[r.chrom] == nil {
			if len(names) >= 65536 {
				return nil, nil, errDisplay
			}
			names = append(names, r.chrom)
			index[r.chrom] = bins{}
		}
		k := bin(r.start, r.end)
		c, ok := index[r.chrom][k]
		if !ok {
			c.lo = uint64(block)<<16 | uint64(off)
		}
		tiles := linear[r.chrom]
		last := (r.end - 1) >> 14
		first := max(r.start>>14, len(tiles))
		if last >= len(tiles) {
			remaining -= int64(last+1-len(tiles)) * 32
			if remaining < 0 {
				return nil, nil, errBudget
			}
			tileCount += last + 1 - len(tiles)
			if tileCount > 2<<20 {
				return nil, nil, errDisplay
			}
			tiles = append(tiles, make([]uint64, last+1-len(tiles))...)
		}
		for j := first; j <= last; j++ {
			if tiles[j] == 0 {
				tiles[j] = (uint64(block)<<16 | uint64(off)) + 1
			}
		}
		linear[r.chrom] = tiles
		off += len(line)
		c.hi = uint64(block)<<16 | uint64(off)
		index[r.chrom][k] = c
	}
	if e := w.Close(); e != nil {
		return nil, nil, e
	}
	var buf bytes.Buffer
	buf.WriteString("TBI\x01")
	put := func(n uint32) { buf.Write(binary.LittleEndian.AppendUint32(nil, n)) }
	nameBytes := strings.Join(names, "\x00")
	if len(names) > 0 {
		nameBytes += "\x00"
	}
	for _, v := range []uint32{uint32(len(names)), 65536, 1, 2, 3, 35, 0, uint32(len(nameBytes))} {
		put(v)
	}
	buf.WriteString(nameBytes)
	for _, name := range names {
		bs := index[name]
		put(uint32(len(bs)))
		keys := make([]uint32, 0, len(bs))
		for k := range bs {
			keys = append(keys, k)
		}
		slices.Sort(keys)
		for _, k := range keys {
			c := bs[k]
			put(k)
			put(1)
			buf.Write(binary.LittleEndian.AppendUint64(nil, c.lo))
			buf.Write(binary.LittleEndian.AppendUint64(nil, c.hi))
		}
		tiles := linear[name]
		put(uint32(len(tiles)))
		for _, start := range tiles {
			if start > 0 {
				start--
			}
			buf.Write(binary.LittleEndian.AppendUint64(nil, start))
		}
	}
	if buf.Len() > 16<<20 {
		return nil, nil, errDisplay
	}
	z := bgzf.NewWriter(&idx, 1)
	if _, e := z.Write(buf.Bytes()); e != nil {
		return nil, nil, e
	}
	if e := z.Close(); e != nil {
		return nil, nil, e
	}
	return data.Bytes(), idx.Bytes(), nil
}

// Decode only bounded TBI fields, including unused references, before seeking.
func selectChunks(src io.Reader, chrom string, a, b int) ([]chunk, error) {
	gz, e := gzip.NewReader(src)
	if e != nil {
		return nil, e
	}
	defer func() { _ = gz.Close() }()
	data, e := io.ReadAll(io.LimitReader(gz, (16<<20)+1))
	if e != nil || len(data) > 16<<20 || len(data) < 36 || string(data[:4]) != "TBI\x01" {
		return nil, fs.ErrInvalid
	}
	header := data[4:36]
	u32 := binary.LittleEndian.Uint32
	refs, n := int(u32(header)), int(u32(header[28:]))
	if refs > 65536 || n > len(data)-36 || u32(header[4:]) != 65536 || u32(header[8:]) != 1 || u32(header[12:]) != 2 || u32(header[16:]) != 3 {
		return nil, fs.ErrInvalid
	}
	names := strings.Split(string(data[36:36+n]), "\x00")
	if len(names) != refs+1 || names[refs] != "" {
		return nil, fs.ErrInvalid
	}
	rest := data[36+n:]
	take := func() (int, bool) {
		if len(rest) < 4 {
			return 0, false
		}
		n := int(u32(rest))
		rest = rest[4:]
		return n, true
	}
	chunks := []chunk{}
	for _, name := range names[:refs] {
		count, ok := take()
		if !ok || count > 37451 {
			return nil, fs.ErrInvalid
		}
		for range count {
			id, ok := take()
			nc, ok2 := take()
			if !ok || !ok2 || nc > len(rest)/16 {
				return nil, fs.ErrInvalid
			}
			for range nc {
				lo, hi := binary.LittleEndian.Uint64(rest), binary.LittleEndian.Uint64(rest[8:])
				rest = rest[16:]
				if id == 37450 {
					continue
				}
				if lo > hi {
					return nil, fs.ErrInvalid
				}
				if name == chrom && lo < hi && overlapsBin(uint32(id), a, b) {
					chunks = append(chunks, chunk{lo, hi})
				}
			}
		}
		n, ok := take()
		if !ok || n > len(rest)/8 {
			return nil, fs.ErrInvalid
		}
		rest = rest[n*8:]
	}
	if len(rest) != 0 && len(rest) != 8 {
		return nil, fs.ErrInvalid
	}
	slices.SortFunc(chunks, func(a, b chunk) int { return cmp.Compare(a.lo, b.lo) })
	out := chunks[:0]
	for _, c := range chunks {
		n := len(out)
		if n > 0 && out[n-1].hi >= c.lo {
			out[n-1].hi = max(out[n-1].hi, c.hi)
		} else {
			out = append(out, c)
		}
	}
	return out, nil
}
func countRegion(data io.ReadSeeker, index io.Reader, chrom string, a, b int) (int, error) {
	if !chromID.MatchString(chrom) || a < 0 || b <= a || b > 1<<29 {
		return 0, fs.ErrInvalid
	}
	chunks, e := selectChunks(index, chrom, a, b)
	if e != nil || len(chunks) == 0 {
		return 0, e
	}
	gz, e := bgzf.NewReader(data, 1)
	if e != nil {
		return 0, e
	}
	defer func() { _ = gz.Close() }()
	count, total := 0, 0
	for _, c := range chunks {
		if e = gz.Seek(bgzf.Offset{File: int64(c.lo >> 16), Block: uint16(c.lo)}); e != nil {
			return 0, e
		}
		pos := c.lo
		line := make([]byte, 0, 256)
		for pos < c.hi {
			ch, e := gz.ReadByte()
			if e != nil {
				return 0, e
			}
			loc := gz.LastChunk().End
			pos = uint64(loc.File)<<16 | uint64(loc.Block)
			total++
			if total > 256<<20 || len(line) > 65536 {
				return 0, fs.ErrInvalid
			}
			if ch != '\n' {
				line = append(line, ch)
				continue
			}
			r, e := parseInterval(strings.SplitN(string(line), "\t", 4))
			if e != nil {
				return 0, e
			}
			if r.chrom == chrom && r.start < b && r.end > a {
				count++
				if count > 100000 {
					return count, nil
				}
			}
			line = line[:0]
		}
		if len(line) != 0 {
			return 0, fs.ErrInvalid
		}
	}
	return count, nil
}
