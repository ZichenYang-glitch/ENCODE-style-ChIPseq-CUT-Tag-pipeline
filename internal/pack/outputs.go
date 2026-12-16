package pack

import (
	"cmp"
	"maps"
	"path"
	"slices"
	"strconv"
	"strings"
)

func (a *AST) effective(inputs any) object {
	values := maps.Clone(a.defaults)
	maps.Copy(values, asObject(asObject(inputs)["config"]))
	maps.Copy(values, a.decl.Schema.Locked)
	return values
}

func (r ArtifactRule) fixed() bool {
	return r.Cardinality == "one" && r.When == nil && !strings.Contains(r.Glob, "*")
}

func literalOutput(name string) bool {
	prefix, _, nested := strings.Cut(name, "/")
	return safePath(name) && len(name) <= 4095 && strings.Count(name, "/") < 32 &&
		!strings.Contains("/"+name, "/.") && !strings.ContainsAny(name, "*[]{}$") &&
		(!nested || !slices.Contains([]string{"results", "data", "tracks", "sources"}, prefix))
}

// A grouped summary is always a fixed file. Only its row set is conditional.
func (r ArtifactRule) condition() object {
	if r.ReadGroups != nil {
		return r.ReadGroups.When
	}
	return r.When
}

var ownerPattern = strings.NewReplacer("{sample}", "s*", "{experiment}", "*")

// A fixed prefix pins the only possible sample token in a literal component.
// Re-expand it to check the exact spelling and any repeated placeholders.
func matchesLiteral(pattern, name string) bool {
	if prefix, _, ok := strings.Cut(pattern, "{sample}"); ok && !strings.Contains(prefix, "*") {
		start := len(prefix) + 1 // skip the token's leading s
		if len(name) < start+sampleDigits {
			return false
		}
		n, err := strconv.Atoi(name[start : start+sampleDigits])
		if err != nil || n < 1 || n > maxSampleRows {
			return false
		}
		pattern = strings.ReplaceAll(pattern, "{sample}", sampleToken(n))
	}
	match, _ := path.Match(ownerPattern.Replace(pattern), name)
	return match
}

// Require a proof of exclusion. A file cannot also be a directory, so
// exhaustion of just the shorter path does not prove safety.
func disjoint(a, b ArtifactRule) bool {
	for key, x := range a.When {
		if y, ok := b.When[key]; ok && !EqualJSON(x, y) {
			return true
		}
	}
	// Destinations are global. A source belongs to just one task and must
	// not be claimed again there, including by a non-renamed rule.
	if (a.TaskPath != "" || b.TaskPath != "") && a.Process == b.Process && a.Scope == b.Scope && a.RunTag == b.RunTag &&
		!disjointPaths(cmp.Or(a.TaskPath, a.Glob), cmp.Or(b.TaskPath, b.Glob)) {
		return false
	}
	return disjointPaths(a.Glob, b.Glob)
}

// Each {sample} expands to 's' and sampleDigits digits. Stars and
// experiment names have no fixed width.
func componentWidth(pattern string) (int, bool) {
	if strings.Contains(pattern, "*") || strings.Contains(pattern, "{experiment}") {
		return 0, false
	}
	const delta = 1 + sampleDigits - len("{sample}")
	return len(pattern) + strings.Count(pattern, "{sample}")*delta, true
}

func disjointPaths(first, second string) bool {
	left, right := strings.Split(first, "/"), strings.Split(second, "/")
	for i := range min(len(left), len(right)) {
		x, y := left[i], right[i]
		if x == y {
			continue
		}
		if !strings.ContainsAny(y, "*{") {
			x, y = y, x
		}
		if !strings.ContainsAny(x, "*{") {
			if !matchesLiteral(y, x) {
				return true
			}
			continue
		}
		// Compare widths before ownerPattern turns sample tokens into globs.
		nx, fixedX := componentWidth(x)
		ny, fixedY := componentWidth(y)
		if fixedX && fixedY && nx != ny {
			return true
		}
		// Two dynamic components may still have incompatible ends.
		x, y = ownerPattern.Replace(x), ownerPattern.Replace(y)
		px, _, _ := strings.Cut(x, "*")
		py, _, _ := strings.Cut(y, "*")
		sx, sy := x[strings.LastIndex(x, "*")+1:], y[strings.LastIndex(y, "*")+1:]
		if !strings.HasPrefix(px, py) && !strings.HasPrefix(py, px) || !strings.HasSuffix(sx, sy) && !strings.HasSuffix(sy, sx) {
			return true
		}
	}
	return false
}

func (r ArtifactRule) thresholds() []string {
	var keys []string
	for _, stage := range []string{"trim", "mapping"} {
		if f, ok := r.Matrix[stage].(object); ok {
			keys = append(keys, f["threshold"].(string))
		}
	}
	return keys
}
