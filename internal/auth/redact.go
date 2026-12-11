package auth

import (
	"regexp"
	"slices"
	"strings"
)

// Redactor removes configured roots and known secret values in diagnostic text.
// External projections should publish controlled fields, never raw environments.
type Redactor struct{ values []string }

func NewRedactor(roots, secrets []string) Redactor {
	values := append(slices.Clone(roots), secrets...)
	slices.SortFunc(values, func(a, b string) int { return len(b) - len(a) })
	return Redactor{values}
}

var sensitive = []*regexp.Regexp{
	regexp.MustCompile(`(?im)\b(authorization|proxy-authorization|cookie|set-cookie|x-csrf-token|x-api-key)\s*:[^\r\n]*`),
	regexp.MustCompile(`\b(hw_pat_v1_|hw_sess_v1_)[A-Za-z0-9_.-]+`),
	regexp.MustCompile(`(?i)\bbearer[ \t]+[^\s,;]+`),
	regexp.MustCompile(`\b[A-Za-z_][A-Za-z0-9_]*=(?:"[^"]*"|'[^']*'|[^\s;]*)`),
	regexp.MustCompile(`(?:[A-Za-z]:[\\/]|/)[^\s'"<>]*`),
}

func (r Redactor) Text(s string) string {
	for _, v := range r.values {
		if v != "" {
			s = strings.ReplaceAll(s, v, "[redacted]")
		}
	}
	for _, re := range sensitive {
		s = re.ReplaceAllString(s, "[redacted]")
	}
	return s
}
