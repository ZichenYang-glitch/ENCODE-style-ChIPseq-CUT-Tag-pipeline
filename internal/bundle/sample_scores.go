package bundle

import (
	"math/big"
	"slices"
	"strings"
)

// A file-keyed score row names another mandatory member of the same plan.
// The first cell is a lookup key only. Never open a path supplied by a table.
func (d dictionary) validSampleScores() bool {
	active := false
	for _, f := range d.Formats {
		if !f.FileRole.present {
			if slices.ContainsFunc(f.Columns, func(c column) bool { return c.ScoreMax.present }) {
				return false
			}
			continue
		}
		active = true
		if d.Version != "1.10" || f.Reader != "tsv" || f.Entity != "sample" || f.Unit != "row" || f.Scaling != "none" ||
			f.Visibility != "public" || f.Media != "text/tab-separated-values" || f.Encoding != "identity" || len(f.Columns) < 2 {
			return false
		}
		if c := f.Columns[0]; c.Type != "string" || c.Unit != "id" || c.ScoreMax.present {
			return false
		}
		for _, c := range f.Columns[1:] {
			if c.Type != "decimal" || c.Unit != "score" || c.ScoreMax.value == 0 {
				return false
			}
		}
	}
	if !active {
		return true
	}
	fixedSample := func(role string) bool {
		r := d.Roles[role]
		return r.Scope == "sample" && r.Cardinality == "one" && !r.When.present && !strings.Contains(r.Glob.value, "*")
	}
	measured := map[string]bool{}
	for _, m := range d.Metrics {
		f := d.Formats[d.Roles[m.Role].Profile]
		if f.FileRole.present && (m.Owner == nil || *m.Owner != f.Columns[0].Name || m.Scope != "sample" ||
			m.Unit != "score" || m.Policy != "required" || m.Denominator != nil ||
			!slices.ContainsFunc(f.Columns[1:], func(c column) bool { return c.Name == m.Column })) {
			return false
		}
		measured[m.Role] = true
	}
	for role, r := range d.Roles {
		f := d.Formats[r.Profile]
		if f.FileRole.present && (!measured[role] || !fixedSample(role) || !fixedSample(f.FileRole.value) || role == f.FileRole.value) {
			return false
		}
	}
	return true
}

// Check the source before rounding. Resolve exact ties to even in decimal
// units, without a binary float conversion or changing the original bytes.
func boundedScore(raw string, max uint32) (string, bool) {
	if !indexedDecimal.MatchString(raw) || raw[0] == '-' {
		return "", false
	}
	n, ok := new(big.Rat).SetString(raw)
	if !ok || n.Cmp(big.NewRat(int64(max), 1)) > 0 {
		return "", false
	}
	scale := big.NewInt(1_000_000_000_000)
	q, rem := new(big.Int).QuoRem(new(big.Int).Mul(n.Num(), scale), n.Denom(), new(big.Int))
	if cmp := rem.Lsh(rem, 1).Cmp(n.Denom()); cmp > 0 || cmp == 0 && q.Bit(0) == 1 {
		q.Add(q, big.NewInt(1))
	}
	return decimalText(new(big.Rat).SetFrac(q, scale)), q.Sign() == n.Sign()
}
