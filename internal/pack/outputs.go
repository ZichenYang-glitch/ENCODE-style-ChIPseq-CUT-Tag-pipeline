package pack

import (
	"maps"
	"path"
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

var ownerPattern = strings.NewReplacer("{sample}", "s*", "{experiment}", "*")

// Require a proof of exclusion. Replace owner placeholders by wildcards,
// then look for incompatible path components. A file cannot also be a
// directory, so exhaustion of just the shorter path does not prove safety.
func disjoint(a, b ArtifactRule) bool {
	for key, x := range a.When {
		if y, ok := b.When[key]; ok && !EqualJSON(x, y) {
			return true
		}
	}
	parts := func(r ArtifactRule) []string {
		return strings.Split(ownerPattern.Replace(r.Glob), "/")
	}
	left, right := parts(a), parts(b)
	for i := range min(len(left), len(right)) {
		x, y := left[i], right[i]
		if !strings.Contains(y, "*") {
			x, y = y, x
		}
		if !strings.Contains(x, "*") {
			if match, _ := path.Match(y, x); !match {
				return true
			}
			continue
		}
		px, _, _ := strings.Cut(x, "*")
		py, _, _ := strings.Cut(y, "*")
		sx, sy := x[strings.LastIndex(x, "*")+1:], y[strings.LastIndex(y, "*")+1:]
		if !strings.HasPrefix(px, py) && !strings.HasPrefix(py, px) || !strings.HasSuffix(sx, sy) && !strings.HasSuffix(sy, sx) {
			return true
		}
	}
	return false
}
