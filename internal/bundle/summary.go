package bundle

import (
	"math/big"
	"regexp"
	"slices"
	"strings"
)

type readGroups struct {
	When   scalars `json:"when_config"`
	First  string  `json:"read1_role"`
	Second string  `json:"read2_role"`
}

var configName = regexp.MustCompile(`^[A-Za-z_][A-Za-z0-9_]{0,127}$`)

func validCondition(when scalars) bool {
	if len(when) == 0 || len(when) > 64 {
		return false
	}
	for key, value := range when {
		if kind, _ := scalar(value); kind == 0 || !configName.MatchString(key) {
			return false
		}
	}
	return true
}

func (d dictionary) validReadGroups(role string, f format) bool {
	r := d.Roles[role]
	g := r.ReadGroups.value
	if g == nil || !validCondition(g.When) {
		return false
	}
	// A projection may repeat the owner's values. Distinct read values
	// require a separate witness at the corresponding read level.
	valid := func(entity, witness string) bool {
		f.Entity = entity
		return witness == r.Witness.value || d.validSummary(role, f, witness)
	}
	return valid("read1", g.First) && valid("read2", g.Second)
}

func decimalText(v *big.Rat) string {
	return strings.TrimRight(strings.TrimRight(v.FloatString(12), "0"), ".")
}

// The selector, owner and all numeric columns belong to one registered
// projection. Never allow a second semantic name for the same observation.
func (d dictionary) validSummary(role string, f format, witness string) bool {
	w := d.Roles[witness]
	wf := d.Formats[w.Profile]
	if w.Scope != "sample" || w.Cardinality != "one" || w.When.present || strings.Contains(w.Glob.value, "*") {
		return false
	}
	switch wf.Reader {
	case "tsv":
		if wf.Entity != f.Entity {
			return false
		}
	case "salmon_quant":
		if f.Entity != "sample" {
			return false
		}
	default:
		return false
	}
	seen := map[string]bool{}
	for _, m := range d.Metrics {
		if m.Role != role {
			continue
		}
		if m.Scope != "sample" || m.Owner == nil || *m.Owner != "Sample" || seen[m.Column] {
			return false
		}
		seen[m.Column] = true
		idx := slices.IndexFunc(f.Columns, func(c column) bool { return c.Name == m.Column })
		if idx < 1 {
			return false
		}
		c := f.Columns[idx]
		if m.Quantity != c.Quantity.value || m.Quantity == "mapped_fraction" && c.Unit != "percent" ||
			(m.Denominator != nil) != c.Denominator.present || m.Denominator != nil && *m.Denominator != c.Denominator.value {
			return false
		}
		if c.Unit == "percent" {
			if m.Unit != "fraction" || m.Denominator == nil {
				return false
			}
		} else if m.Unit != c.Unit {
			return false
		}
		if wf.Reader == "salmon_quant" {
			if m.Quantity != "estimated_count" || m.Unit != "estimated_count" || m.Denominator != nil {
				return false
			}
			continue
		}
		has := func(name, unit string) bool {
			return slices.ContainsFunc(wf.Columns, func(col column) bool {
				return col.Name == name && col.Unit == unit && (unit == "count" && col.Type == "integer" || unit != "count" && col.Type == "decimal")
			})
		}
		if m.Denominator != nil {
			if (m.Unit != "ratio" && m.Unit != "fraction") || !has(c.Numerator.value, "count") || !has(*m.Denominator, "count") {
				return false
			}
		} else if !has(c.Name, c.Unit) {
			return false
		}
	}
	return len(seen) == len(f.Columns)-1
}

// quotient keeps the independent counts exact. A nil value with ok=true
// means a missing pair or 0/0. The display precision must not affect the
// physical domain or a threshold decision.
func quotient(values map[string]string, c column) (*big.Rat, bool) {
	n, d := values[c.Numerator.value], values[c.Denominator.value]
	if n == "" && d == "" && values != nil {
		return nil, true
	}
	num, a := new(big.Rat).SetString(n)
	den, b := new(big.Rat).SetString(d)
	if !a || !b || num.Sign() < 0 || den.Sign() < 0 || c.Unit != "ratio" && num.Cmp(den) > 0 {
		return nil, false
	}
	if den.Sign() == 0 {
		return nil, num.Sign() == 0
	}
	return num.Quo(num, den), true
}

func (t *tables) expected(witness, id string, c column) (string, bool) {
	src := source{witness, id}
	if q, ok := t.quant[src]; ok {
		value, ok := q.totals[c.Quantity.value]
		return value, ok
	}
	values := t.rows[src].values
	if c.Numerator.present {
		q, ok := quotient(values, c)
		if q == nil {
			return "", ok
		}
		value := decimalText(q)
		return value, q.Sign() == 0 || value != "0"
	}
	value, ok := values[c.Name]
	return value, ok
}

func reportValue(raw string, c column) (string, bool) {
	if raw == "" || raw == "NA" {
		return "", true
	}
	value, ok := number(raw, c.Unit == "score", c.Type == "integer")
	if !ok || c.Unit == "fraction" && !inUnitInterval(value) {
		return "", false
	}
	if c.Unit == "percent" {
		n, _ := new(big.Rat).SetString(value)
		n.Quo(n, big.NewRat(100, 1))
		value = decimalText(n)
		exact, _ := new(big.Rat).SetString(value)
		if n.Cmp(big.NewRat(1, 1)) > 0 || exact.Cmp(n) != 0 {
			return "", false
		}
	}
	return value, true
}

func (t *tables) summary(a Artifact, b binding) error {
	f := t.dict.Formats[a.Profile]
	r := t.dict.Roles[a.Role]
	w := r.Witness.value
	if (b.column != "") != (w != "") {
		return errEvidence
	}
	owners := t.plan.byScope["sample"]
	wantRows := len(owners)
	// Consume each exact mate key once. Only primary rows enter t.rows,
	// the source of sample metrics and matrix decisions.
	var reads map[string]source
	if g := r.ReadGroups.value; g != nil {
		reads = map[string]source{}
		for label, witness := range map[string]string{" Read 1": g.First, " Read 2": g.Second} {
			for _, o := range t.plan.Owners {
				if t.plan.grouped[a.Role] && string(o.Paired) == "true" {
					reads[o.Token+label] = source{witness, o.ID}
				} else if witness != w && !t.emptyRead(witness, o.ID, f) {
					return errEvidence
				}
			}
		}
		wantRows += len(reads)
	} else if f.Entity != "sample" {
		owners = map[string]string{}
		wantRows = 0
		mate := strings.TrimPrefix(f.Entity, "read")
		for _, o := range t.plan.Owners {
			if string(o.Paired) == "true" {
				owners[o.Token+" Read "+mate] = o.ID
				owners[o.Token+"_"+mate] = o.ID
				wantRows++
			} else if !t.emptyRead(w, o.ID, f) {
				return errEvidence
			}
		}
	}
	err := t.scan(a, func(row []string, header bool) error {
		if header {
			return nil
		}
		evidence, read := reads[row[0]]
		if read {
			delete(reads, row[0])
		} else {
			id, ok := owners[row[0]]
			if !ok || t.rows[source{a.Role, id}].values != nil {
				return errEvidence
			}
			evidence = source{w, id}
		}
		values := map[string]string{}
		for i, c := range f.Columns[1:] {
			value, ok := reportValue(row[i+1], c)
			if !ok {
				return errEvidence
			}
			if w != "" {
				want, ok := t.expected(evidence.role, evidence.owner, c)
				if !ok || want != value {
					return errEvidence
				}
			} else if value == "" {
				return errEvidence
			}
			if !read {
				values[c.Name] = strings.Clone(value)
			}
		}
		if !read {
			t.rows[source{a.Role, evidence.owner}] = observation{values: values}
		}
		return nil
	})
	if err != nil || len(reads) != 0 || w != "" && t.checks[a.ID].Rows != wantRows {
		return errEvidence
	}
	return nil
}

func (t *tables) emptyRead(witness, id string, f format) bool {
	// An absent read needs blank source fields. Computing the quotient
	// would conflate two blanks with an observed zero over zero.
	values := t.rows[source{witness, id}].values
	blank := func(name string) bool {
		v, ok := values[name]
		return ok && v == ""
	}
	for _, c := range f.Columns[1:] {
		if c.Numerator.present {
			if !blank(c.Numerator.value) || !blank(c.Denominator.value) {
				return false
			}
		} else if !blank(c.Name) {
			return false
		}
	}
	return true
}
