package bundle

import (
	"bytes"
	"cmp"
	"crypto/sha256"
	"encoding/json"
	"encoding/json/jsontext"
	"fmt"
	"maps"
	"path"
	"regexp"
	"slices"
	"strings"
)

type owner struct {
	Protocol   json.RawMessage `json:"assay_protocol,omitempty"`
	Paired     json.RawMessage `json:"paired,omitempty"`
	ID         string          `json:"sample_id"`
	Token      string          `json:"execution_token"`
	Experiment *string         `json:"experiment_id"`
	Reference  *string         `json:"reference_id"`
}

type samples struct {
	Samples   []string              `json:"samples"`
	Owners    planField[[]owner]    `json:"owners,omitempty"`
	Selection planField[*selection] `json:"selection,omitempty"`
}

type scalars = map[string]jsontext.Value

type selection struct {
	Labels     json.RawMessage   `json:"reference_labels,omitempty"`
	Config     scalars           `json:"config"`
	References map[string]string `json:"references"`
	Members    []Member          `json:"members"`
}

type route struct {
	Kind  string `json:"scope"`
	Owner string `json:"owner"`
	Route string `json:"route_id"`
}

type Member struct {
	route
	Role  string `json:"role"`
	Path  string `json:"relative_path"`
	ID    string `json:"-"`
	Token string `json:"-"`
}

type pattern struct {
	Member
	cardinality string
}

// TaskRule is an expanded, active rule. Only these selectors and owners
// can contribute task bytes, including when two branches share a path.
type TaskRule struct {
	Process            string `json:"process"`
	Tag                string `json:"tag"`
	Role               string `json:"role"`
	Pattern            string `json:"pattern"`
	Scope              Scope  `json:"scope"`
	Cardinality        string `json:"cardinality"`
	PublishedDirectory string `json:"published_directory,omitempty"`
	TaskPath           string `json:"task_path,omitempty"` // literal source when different from Pattern
}

// OutputPlan is derived from the admitted owners and dictionary, never from
// the directory entries or the order of observations returned by the engine.
type OutputPlan struct {
	Processes map[string]string `json:"-"`
	// Active process -> selector -> observed tag -> owner. Share each
	// selector's lookup table across all processes, including sample tags.
	AuxiliaryTags   map[string]string            `json:"-"`
	AuxiliaryOwners map[string]map[string]string `json:"-"`
	// lock.json only admits lowercase field names. Preserve case-sensitive
	// process keys in the dictionary and seal their mapping by digest here.
	ProcessesSHA string `json:"processes_sha256,omitempty"`
	// A producer's image may also be available to internal tasks. Freeze
	// that permission separately from the producer's output mode.
	InternalImages []string `json:"internal_images,omitempty"`

	Source    *SourceIdentity              `json:"source,omitempty"`
	Tasks     []TaskRule                   `json:"tasks,omitempty"`
	Owners    []owner                      `json:"owners"`
	Rows      []string                     `json:"sample_rows,omitempty"`
	Routes    []route                      `json:"routes"`
	Members   []Member                     `json:"expected_members"`
	byScope   map[string]map[string]string // token -> display ID
	selection *selection
	grouped   map[string]bool
	fixed     map[string]pattern
	globs     []pattern
}

var label = regexp.MustCompile(`^[A-Za-z0-9_. -]{1,255}$`)

func Plan(raw, data []byte) (OutputPlan, error) {
	var d dictionary
	var s samples
	if !d.decode(raw) || !decodeDocument(data, &s) {
		return OutputPlan{}, ErrInventory
	}
	return d.plan(s)
}

func (s ResultSchema) named() bool { return s.Version == "1.2" || s.selects() }

func (s ResultSchema) selects() bool {
	return s.Version == "1.3" || s.fileDelivery() || s.requiresTables() || s.requiresTrace()
}

func (d dictionary) plan(s samples) (OutputPlan, error) {
	tokens := map[string]string{}
	p := OutputPlan{Processes: d.modes, Source: d.Source.value, Owners: s.Owners.value, byScope: map[string]map[string]string{"run": {"": ""}, "sample": tokens, "experiment": {}}, selection: s.Selection.value}
	if d.InternalImages.present {
		p.InternalImages = d.InternalImages.value
		p.ProcessesSHA = traceDigest(p.Processes)
	} else if d.Processes.present {
		p.ProcessesSHA = traceDigest(d.Processes.value)
	}
	if d.selects() != s.Selection.present || s.Selection.present && p.selection == nil {
		return p, ErrInventory
	}
	if p.selection != nil {
		// Seal every lane before constructing the distinct owner table.
		p.Rows = s.Samples
	}
	if !d.named() {
		if s.Owners.present {
			return p, ErrInventory
		}
		for _, id := range s.Samples {
			if d.Version != "1.0" && !identifier.MatchString(id) {
				return p, ErrInventory
			}
			tokens[id] = id
		}
		return p, nil
	}
	seen := map[string]bool{}
	missingExperiment := false
	refs := map[string]bool{}
	for _, id := range s.Samples {
		if seen[id] {
			continue
		}
		n := len(seen)
		if n >= len(p.Owners) || !label.MatchString(id) || strings.TrimSpace(id) == "" || id == "." || id == ".." {
			return p, ErrInventory
		}
		o := p.Owners[n]
		if d.annotated != (o.Protocol != nil) || d.annotated && string(o.Protocol) != "null" {
			return p, ErrInventory
		}
		if d.tables() != (o.Paired != nil) || d.tables() && string(o.Paired) != "true" && string(o.Paired) != "false" {
			return p, ErrInventory
		}
		if o.ID != id || o.Token != fmt.Sprintf("s%06d", n+1) || o.Reference != nil && !identifier.MatchString(*o.Reference) {
			return p, ErrInventory
		}
		if sel := p.selection; sel != nil {
			if o.Reference != nil {
				if !sha256Hex.MatchString(sel.References[*o.Reference]) {
					return p, ErrInventory
				}
				refs[*o.Reference] = true
			} else if len(sel.References) > 0 {
				return p, ErrInventory
			}
		}
		tokens[o.Token], seen[id] = id, true
		if o.Experiment != nil {
			if !identifier.MatchString(*o.Experiment) {
				return p, ErrInventory
			}
			p.byScope["experiment"][*o.Experiment] = *o.Experiment
		} else {
			missingExperiment = true
		}
	}
	if len(seen) == 0 || len(p.Owners) != len(seen) || d.Anchors.value == nil {
		return p, ErrInventory
	}
	if sel := p.selection; sel != nil && (sel.Config == nil || sel.Members == nil || sel.References == nil || len(sel.References) != len(refs)) {
		return p, ErrInventory
	}
	if sel := p.selection; sel != nil {
		if d.delivery() != (sel.Labels != nil) || d.delivery() && !sel.validReferences() {
			return p, ErrInventory
		}
		if v := d.Validation.value; v != nil && v.Reference.present && (len(refs) > 0) != *v.Reference.value {
			return p, ErrInventory
		}
	}
	if err := p.expand(d, missingExperiment); err != nil {
		return p, err
	}
	err := p.freeze(d.Anchors.value)
	return p, err
}

func (p *OutputPlan) expand(d dictionary, missingExperiment bool) error {
	p.fixed = map[string]pattern{}
	p.grouped = map[string]bool{}
	p.Members = []Member{}
	ids := map[string]bool{}
	routes := map[route]bool{}
	keys := map[string]bool{}
	overrides := map[[2]string][]TaskRule{}
	if len(d.tagged) != 0 {
		p.AuxiliaryTags = map[string]string{}
		p.AuxiliaryOwners = map[string]map[string]string{}
	}
	for name, aux := range d.tagged {
		active, err := p.applies(aux.When.value, keys)
		if err != nil {
			return err
		}
		if !active {
			continue
		}
		p.AuxiliaryTags[name] = aux.Tag
		if aux.Tag == "{sample}" {
			p.AuxiliaryOwners[aux.Tag] = p.byScope["sample"]
		} else {
			p.AuxiliaryOwners[aux.Tag] = map[string]string{aux.Tag: ""}
		}
	}
	for _, role := range slices.Sorted(maps.Keys(d.Roles)) {
		r := d.Roles[role]
		owners, glob := p.byScope[r.Scope], r.Glob.value
		if r.Process.present && strings.Contains("/"+glob, "/.") || owners == nil || !artifactID.MatchString(role) || !slices.Contains([]string{"one", "optional", "many"}, r.Cardinality) ||
			r.Witness.present && !artifactID.MatchString(r.Witness.value) ||
			strings.Contains(glob, "{sample}") != (r.Scope == "sample") || strings.Contains(glob, "{experiment}") != (r.Scope == "experiment") ||
			!validOriginal(glob) || len(glob) > 4095 || strings.Count(glob, "/") >= 32 || strings.Contains(glob, "**") ||
			strings.ContainsAny(strings.ReplaceAll(glob, "{"+r.Scope+"}", ""), "[]{}$") || strings.Contains(glob, "{run}") {
			return ErrInventory
		}
		routeID := "default"
		if d.Version == "1.9" && !d.Formats[r.Profile].bindIntegers(p.selection.Config, keys) {
			return ErrInventory
		}
		if r.When.present || r.Cardinality != "one" || strings.Contains(glob, "*") {
			if p.selection == nil || r.When.present && len(r.When.value) == 0 {
				return ErrInventory
			}
			routeID = role
		}
		if m := r.Matrix.value; m != nil {
			for _, f := range []*filter{m.Trim, m.Mapping} {
				if f == nil {
					continue
				}
				keys[f.Threshold] = true
				if _, ok := f.limit(*p, f == m.Mapping); !ok {
					return ErrInventory
				}
			}
		}
		if groups := r.ReadGroups.value; groups != nil {
			grouped, err := p.applies(groups.When, keys)
			if err != nil {
				return err
			}
			p.grouped[role] = grouped
		}
		active, err := p.applies(r.When.value, keys)
		if err != nil {
			return err
		}
		if !active {
			continue
		}
		if r.Scope == "experiment" && missingExperiment && p.selection == nil || len(owners) == 0 && r.Cardinality == "one" || len(owners)+len(p.fixed)+len(p.globs) > 4096 {
			return ErrInventory
		}
		for _, token := range slices.Sorted(maps.Keys(owners)) {
			rt := route{r.Scope, owners[token], routeID}
			if !routes[rt] {
				routes[rt] = true
				p.Routes = append(p.Routes, rt)
			}
			name, id := glob, role
			if token != "" {
				name = strings.ReplaceAll(glob, "{"+r.Scope+"}", token)
				id += "." + token
				// The role and experiment each have their own 128-byte limit.
				// Compact only the generated key, never the owner or file path.
				if r.Scope == "experiment" && len(id) > 128 {
					id = fmt.Sprintf("experiment.%x", sha256.Sum256([]byte(role+"\x00"+token)))
				}
			}
			if !artifactID.MatchString(id) || ids[id] || !validOriginal(name) || len(name) > 4095 {
				return ErrInventory
			}
			ids[id] = true
			if r.Process.present {
				task := TaskRule{Process: r.Process.value, Tag: cmp.Or(r.RunTag.value, token, "-"),
					Role: role, Pattern: name, Scope: Scope{r.Scope, owners[token]}, Cardinality: r.Cardinality, TaskPath: r.TaskPath.value, PublishedDirectory: strings.ReplaceAll(r.PublishedDirectory.value, "{sample}", token)}
				p.Tasks = append(p.Tasks, task)
				if r.RunTag.present || r.TaskPath.present {
					key := [2]string{task.Process, task.Tag}
					overrides[key] = append(overrides[key], task)
				}
			}
			entry := pattern{Member: Member{rt, role, name, id, token}, cardinality: r.Cardinality}
			if strings.Contains(name, "*") {
				p.globs = append(p.globs, entry)
				continue
			}
			if _, duplicate := p.fixed[name]; duplicate {
				return ErrInventory
			}
			p.fixed[name] = entry
		}
	}
	if p.selection != nil && len(keys) != len(p.selection.Config) || len(routes) == 0 {
		return ErrInventory
	}
	// A fixed tag may spell an execution token. Reject conflicting owners
	// and duplicate claims on a file within the same producer only.
	for _, task := range p.Tasks {
		for _, r := range overrides[[2]string{task.Process, task.Tag}] {
			if r.Scope != task.Scope || r.Role != task.Role && r.TaskPath != "" && overlapsSource(r.TaskPath, cmp.Or(task.TaskPath, task.Pattern)) {
				return ErrInventory
			}
		}
	}
	return nil
}

// Compare a literal task file with another source, including a wildcard
// or a path that would require the file to be a directory.
func overlapsSource(name, pattern string) bool {
	for {
		x, xs, moreX := strings.Cut(name, "/")
		y, ys, moreY := strings.Cut(pattern, "/")
		if match, _ := path.Match(y, x); !match {
			return false
		}
		if !moreX || !moreY {
			return true
		}
		name, pattern = xs, ys
	}
}

func (p *OutputPlan) freeze(requiredAnchors []string) error {
	paths := map[string]bool{}
	for name, entry := range p.fixed {
		if entry.cardinality == "one" {
			paths[name] = true
		}
		for parent := path.Dir(name); parent != "."; parent = path.Dir(parent) {
			if _, ok := p.fixed[parent]; ok {
				return ErrInventory
			}
		}
	}
	anchors := map[string]bool{}
	for _, name := range requiredAnchors {
		if anchors[name] {
			return ErrInventory
		}
		anchors[name], paths[name] = true, true
	}
	if p.selection != nil {
		for _, m := range p.selection.Members {
			entry, ok := p.match(m.Path)
			if !ok || paths[m.Path] || m.Role != entry.Role || m.route != entry.route {
				return ErrInventory
			}
			paths[m.Path] = true
		}
	}
	required, err := p.Select(slices.Collect(maps.Keys(paths)))
	if err != nil {
		return err
	}
	p.Members = required
	if raw, err := json.Marshal(p); err != nil || len(raw) > 16<<20 {
		return ErrInventory
	}
	return nil
}

// Both the dictionary and selection use canonical numeric literals. Never
// round an untrusted value in order to decide a route.
func scalar(v jsontext.Value) (jsontext.Kind, jsontext.Value) {
	kind := v.Kind()
	if kind == 'f' {
		kind = 't'
	}
	canonical := v.Clone()
	if !slices.Contains([]jsontext.Kind{'t', '0', '"'}, kind) || canonical.Canonicalize() != nil || kind == '0' && !bytes.Equal(v, canonical) {
		return 0, nil
	}
	return kind, canonical
}

// OutputParents includes the parents of optional fixed paths even when
// no required member shares the directory. It never expands a wildcard.
func (p OutputPlan) OutputParents() []string {
	dirs := make(map[string]bool)
	for name := range p.fixed {
		dirs[path.Dir(name)] = true
	}
	for _, m := range p.Members {
		dirs[path.Dir(m.Path)] = true
	}
	return slices.Sorted(maps.Keys(dirs))
}

func (p OutputPlan) applies(when scalars, keys map[string]bool) (bool, error) {
	active := true
	for key, literal := range when {
		keys[key] = true
		kind, have := scalar(p.selection.Config[key])
		target, want := scalar(literal)
		if kind == 0 || kind != target {
			return false, ErrInventory
		}
		active = active && bytes.Equal(have, want)
	}
	return active, nil
}

func (p OutputPlan) match(name string) (pattern, bool) {
	entry, found := p.fixed[name]
	for _, g := range p.globs {
		if ok, _ := path.Match(g.Path, name); ok {
			if found {
				return pattern{}, false
			}
			entry, found = g, true
		}
	}
	return entry, found
}

// Select resolves only witnessed names. Preflight calls it with the union of
// mandatory paths, verification with the complete attempt or manifest list.
func (p OutputPlan) Select(names []string) ([]Member, error) {
	if len(names) > 4096 {
		return nil, ErrInventory
	}
	paths, ids := map[string]bool{}, map[string]bool{}
	// Count the expanded rule (including scope and owner) before deriving
	// the file ID. A many member's ID can spell another role's name.
	hits := map[pattern]int{}
	members := make([]Member, 0, len(names))
	for _, name := range names {
		if paths[name] || !validMemberName(name, len(p.Tasks) != 0) {
			return nil, ErrInventory
		}
		entry, ok := p.match(name)
		if !ok {
			return nil, ErrInventory
		}
		hits[entry]++
		if entry.cardinality != "many" && hits[entry] > 1 {
			return nil, ErrInventory
		}
		m := entry.Member
		m.Path = name
		if entry.cardinality == "many" {
			m.ID += fmt.Sprintf(".%.8x", sha256.Sum256([]byte(name)))
		}
		if ids[m.ID] || !artifactID.MatchString(m.ID) {
			return nil, ErrInventory
		}
		paths[name], ids[m.ID] = true, true
		members = append(members, m)
	}
	for _, m := range p.Members {
		if !paths[m.Path] {
			return nil, ErrInventory
		}
	}
	for _, g := range p.globs {
		if g.cardinality == "one" && hits[g] != 1 {
			return nil, ErrInventory
		}
	}
	for name := range paths {
		for parent := path.Dir(name); parent != "."; parent = path.Dir(parent) {
			if paths[parent] {
				return nil, ErrInventory
			}
		}
	}
	slices.SortFunc(members, func(a, b Member) int {
		return cmp.Or(cmp.Compare(a.Role, b.Role), cmp.Compare(a.Token, b.Token), cmp.Compare(a.Path, b.Path))
	})
	return members, nil
}

func validMemberName(name string, traced bool) bool {
	return (!traced || !strings.Contains("/"+name, "/.")) && len(name) <= 4095 && validOriginal(name) &&
		!strings.ContainsAny(name, "*[]{}$") && strings.Count(name, "/") < 32
}

func validOriginal(name string) bool {
	prefix, _, nested := strings.Cut(name, "/")
	return validPath(name) && !strings.ContainsAny(name, ":?#\r\n\t") && (!nested || !slices.Contains([]string{"results", "data", "tracks", "sources"}, prefix))
}
