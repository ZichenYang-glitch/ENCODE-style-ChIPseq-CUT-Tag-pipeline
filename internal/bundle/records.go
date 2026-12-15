package bundle

import (
	"regexp"
	"slices"
	"strconv"
	"strings"
)

type integerHeader struct {
	Prefix *string `json:"prefix"`
	Param  string  `json:"param"`
	Suffix *string `json:"suffix"`
}

func (f format) bindIntegers(config scalars, keys map[string]bool) bool {
	if key := f.ScoreMin.value; key != "" {
		keys[key] = true
		if _, err := strconv.ParseUint(string(config[key]), 10, 8); err != nil {
			return false
		}
	}
	for _, c := range f.Columns {
		if h := c.Header.value; h != nil {
			keys[h.Param] = true
			kind, raw := scalar(config[h.Param])
			if kind != '0' || strings.ContainsAny(string(raw), ".eE") {
				return false
			}
		}
	}
	return true
}

// Each measured column has its own fixed sample file. The file supplies
// independent evidence only, never the value or the summary's source ID.
func (d dictionary) validRecordCounts() bool {
	if d.Version != "1.9" {
		for _, m := range d.Metrics {
			if m.Records.present {
				return false
			}
		}
		return true
	}
	counted := map[string]bool{}
	columns := map[[2]string]bool{}
	summaries := map[string]string{}
	for _, m := range d.Metrics {
		r := d.Roles[m.Role]
		f := d.Formats[r.Profile]
		if !m.Records.present {
			if f.BlankIndex.present {
				return false
			}
			continue
		}
		w := m.Records.value
		key := [2]string{m.Role, m.Column}
		if !f.BlankIndex.value || len(f.Columns) < 2 || m.Owner == nil || *m.Owner != f.Columns[0].Name ||
			m.Selector == "" || summaries[m.Role] != "" && summaries[m.Role] != m.Selector {
			return false
		}
		if m.Scope != "sample" || m.Policy != "required" || m.Unit != "count" || m.Denominator != nil ||
			columns[key] || counted[w] || d.Formats[d.Roles[w].Profile].Reader != "bedpe" {
			return false
		}
		if !slices.ContainsFunc(f.Columns[1:], func(c column) bool { return c.Name == m.Column && c.Type == "integer" && c.Unit == "count" }) {
			return false
		}
		counted[w], columns[key], summaries[m.Role] = true, true, m.Selector
	}
	for role, r := range d.Roles {
		f := d.Formats[r.Profile]
		if f.Reader != "bedpe" && !f.BlankIndex.present {
			continue
		}
		if r.Cardinality != "one" || r.When.present || strings.Contains(r.Glob.value, "*") || r.Witness.present {
			return false
		}
		if f.Reader == "bedpe" {
			if !counted[role] || r.Scope != "sample" || f.Encoding != "gzip" || f.Media != "application/octet-stream" ||
				f.Unit != "record" || f.Scaling != "none" || f.Columns == nil || len(f.Columns) != 0 {
				return false
			}
		} else if r.Scope != "run" || summaries[role] == "" {
			return false
		}
	}
	return len(counted) > 0
}

var bedContig = regexp.MustCompile(`^[A-Za-z0-9_.:-]{1,128}$`)

func validBEDPEEnd(fields []string) bool {
	start, a := strconv.ParseUint(fields[1], 10, 63)
	end, b := strconv.ParseUint(fields[2], 10, 63)
	return a == nil && b == nil && start < end && bedContig.MatchString(fields[0])
}

func (t *tables) countBEDPE(a Artifact) error {
	f := t.dict.Formats[a.Profile]
	minimum, err := strconv.ParseUint(string(t.plan.selection.Config[f.ScoreMin.value]), 10, 8)
	if err != nil {
		return errEvidence
	}
	return t.scan(a, func(fields []string, _ bool) error {
		score, err := strconv.ParseUint(fields[7], 10, 8)
		if err != nil || score < minimum || !validBEDPEEnd(fields) || !validBEDPEEnd(fields[3:]) ||
			fields[6] == "" || strings.ContainsAny(fields[6], " \v\f") ||
			fields[8] != "+" && fields[8] != "-" || fields[9] != "+" && fields[9] != "-" {
			return errEvidence
		}
		return nil
	})
}
