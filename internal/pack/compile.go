package pack

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"path"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/goccy/go-yaml"
	"github.com/goccy/go-yaml/ast"
	"github.com/goccy/go-yaml/parser"
	js "github.com/santhosh-tekuri/jsonschema/v6"
)

type Hook struct {
	Interpreter string
	Entry       string
	Timeout     int `json:"timeout_s"`
}
type ArtifactRule struct {
	Role, Glob, Scope, Cardinality string
	Profile                        string `json:"format_profile"`
}
type section struct {
	ID, Title           string
	Expose              []string
	Defaults, Overrides object
}
type sheet struct {
	Format  string
	Schema  string   `json:"upstream_schema"`
	Columns []string `json:"expose_columns"`
	Paths   []string `json:"path_columns"`
}
type declaration struct {
	API               string `json:"api_version"`
	ID, Version, Name string
	Tier              string `json:"qualification_tier"`
	Upstream          struct{ Name, Release, Revision, License string }
	Engine            struct {
		Driver, Entrypoint string
		Profile            string `json:"runtime_profile"`
		Resume             string `json:"resume_capability"`
		Sheet              sheet  `json:"samplesheet"`
	}
	Schema struct {
		Params   string `json:"upstream_params"`
		Sections []section
		Locked   object `json:"locked_params"`
	}
	Reference *struct {
		Contract string
		Bind     map[string]string `json:"bind_params"`
	}
	Outputs struct {
		Anchors   []string `json:"required_anchors"`
		Artifacts []ArtifactRule
	}
	QC struct {
		Dictionary string
		Sources    []struct{ Role, Reader, Selector string }
	}
	Hooks map[string]Hook
}
type AST struct {
	decl                             declaration
	scripts                          map[string][]byte
	native, row, workbench           *js.Schema
	defaults                         object
	lock, projection, resultContract []byte
	dictionary                       Dictionary
}

func (a *AST) Name() string           { return a.decl.Name }
func (a *AST) Upstream() string       { return a.decl.Upstream.Name }
func (a *AST) ID() string             { return a.decl.ID }
func (a *AST) Version() string        { return a.decl.Version }
func (a *AST) Driver() string         { return a.decl.Engine.Driver }
func (a *AST) Entrypoint() string     { return a.decl.Engine.Entrypoint }
func (a *AST) ResultContract() []byte { return bytes.Clone(a.resultContract) }
func (a *AST) Lock() []byte           { return bytes.Clone(a.lock) }
func (a *AST) Projection() []byte     { return bytes.Clone(a.projection) }
func (a *AST) Hook(verb string) (Hook, []byte, bool) {
	h, ok := a.decl.Hooks[verb]
	return h, bytes.Clone(a.scripts[verb]), ok
}
func (a *AST) Rule(role string) (ArtifactRule, bool) {
	for _, r := range a.decl.Outputs.Artifacts {
		if r.Role == role {
			return r, true
		}
	}
	return ArtifactRule{}, false
}
func (a *AST) Anchored(name string) bool { return slices.Contains(a.decl.Outputs.Anchors, name) }
func (a *AST) Metric(name string) (Metric, bool) {
	m, ok := a.dictionary.Metrics[name]
	if m.Owner != nil {
		owner := *m.Owner
		m.Owner = &owner
	}
	if m.Denominator != nil {
		denom := *m.Denominator
		m.Denominator = &denom
	}
	return m, ok
}

type yamlVisitor struct {
	bad   bool
	count int
}

func (v *yamlVisitor) Visit(n ast.Node) ast.Visitor {
	if n == nil || v.bad {
		return nil
	}
	v.count++
	if v.count > 50000 {
		v.bad = true
		return nil
	}
	switch n.Type() {
	case ast.AnchorType, ast.AliasType, ast.TagType, ast.MergeKeyType, ast.DirectiveType, ast.InfinityType, ast.NanType:
		v.bad = true
	}
	if m, ok := n.(*ast.MappingValueNode); ok && m.Key.Type() != ast.StringType {
		v.bad = true
	}
	return v
}

type resources struct {
	root   *safefs.Root
	hashes map[string]string
	sum    int
}

func (r *resources) read(p string) ([]byte, error) {
	b, e := Read(r.root, p, 2<<20)
	if e != nil {
		return nil, e
	}
	h := Digest(b)
	if prev, ok := r.hashes[p]; ok {
		if prev != h {
			return nil, errors.New("resource changed during compile")
		}
	} else {
		r.sum += len(b)
		if r.sum > 16<<20 || len(r.hashes) >= 256 {
			return nil, errors.New("pack exceeds resource budget")
		}
		r.hashes[p] = h
	}
	return b, nil
}

// Compile snapshots the declared local resources. No Pack files are installed or modified.
func Compile(root *safefs.Root) (*AST, error) {
	r := resources{root: root, hashes: map[string]string{}}
	b, e := r.read("workflow.yaml")
	if e != nil {
		return nil, e
	}
	if !utf8.Valid(b) {
		return nil, errors.New("invalid workflow encoding")
	}
	f, e := parser.ParseBytes(b, 0)
	if e != nil || len(f.Docs) != 1 {
		return nil, errors.New("expected one valid YAML document")
	}
	visitor := new(yamlVisitor)
	ast.Walk(visitor, f.Docs[0])
	if visitor.bad {
		return nil, errors.New("workflow must use the JSON data model")
	}
	b, e = yaml.YAMLToJSON(b)
	if e != nil {
		return nil, e
	}
	v, e := JSON(b)
	if e != nil {
		return nil, e
	}
	if e = workflowSchema.Validate(v); e != nil {
		return nil, e
	}
	a := &AST{scripts: map[string][]byte{}, defaults: object{}}
	if e = decode(v, &a.decl); e != nil {
		return nil, e
	}
	d := &a.decl
	s := d.Engine.Sheet
	if (d.Engine.Resume != "none" && d.Engine.Driver != d.Engine.Resume) || !safePath(d.Engine.Entrypoint) || d.Tier == "standard" && len(d.Hooks) > 0 {
		return nil, errors.New("invalid engine or qualification tier")
	}
	for _, p := range s.Paths {
		if !slices.Contains(s.Columns, p) {
			return nil, errors.New("path column outside sheet")
		}
	}
	for verb, h := range d.Hooks {
		if h.Timeout > Timeout(verb) || (h.Interpreter == "sh" && (verb == "validate" || verb == "plan")) {
			return nil, errors.New("hook exceeds verb capabilities")
		}
		a.scripts[verb], e = r.read(h.Entry)
		if e != nil {
			return nil, e
		}
	}
	if e = a.compileDictionary(&r); e != nil {
		return nil, e
	}
	if e = a.compileInputs(&r); e != nil {
		return nil, e
	}
	a.lock, e = canonical(object{"result_contract_sha256": Digest(a.resultContract), "generator": "helixweave-pack-v1", "id": d.ID, "version": d.Version, "contract_sha256": Digest(a.projection), "files": r.hashes})
	return a, e
}
func Timeout(verb string) int {
	return map[string]int{"validate": 10, "plan": 30, "extract": 120, "qc": 300}[verb]
}

type Format struct {
	Media                                       string `json:"media_type"`
	Encoding, Unit, Scaling, Reader, Visibility string
	Entity                                      string `json:"entity_level"`
	Columns                                     []struct{ Name, Type, Unit string }
}
type Metric struct {
	Role                  string `json:"source_role"`
	Selector              string
	Owner                 *string `json:"owner_column"`
	Value                 string  `json:"value_column"`
	Quantity, Unit, Scope string
	Denominator           *string
	Missing               string `json:"missing_policy"`
}
type Dictionary struct {
	Version string
	Formats map[string]Format
	Metrics map[string]Metric
}

func (a *AST) compileDictionary(r *resources) error {
	d := a.decl
	b, e := r.read(d.QC.Dictionary)
	if e != nil {
		return e
	}
	v, e := JSON(b)
	if e != nil {
		return e
	}
	if e = dictionarySchema.Validate(v); e != nil {
		return e
	}
	if e = decode(v, &a.dictionary); e != nil {
		return e
	}
	roles := map[string]bool{}
	for _, p := range d.Outputs.Anchors {
		if !safePath(p) {
			return errors.New("invalid output anchor")
		}
	}
	for _, rule := range d.Outputs.Artifacts {
		if _, ok := a.dictionary.Formats[rule.Profile]; !ok || roles[rule.Role] || !safePath(rule.Glob) || strings.ContainsAny(strings.ReplaceAll(rule.Glob, "{sample}", "sample"), "[]?{}$\\") {
			return errors.New("invalid artifact rule")
		}
		roles[rule.Role] = true
	}
	for _, s := range d.QC.Sources {
		if !roles[s.Role] {
			return errors.New("unknown QC source role")
		}
	}
	for _, m := range a.dictionary.Metrics {
		found := false
		for _, s := range d.QC.Sources {
			if m.Role == s.Role && m.Selector == s.Selector {
				found = true
			}
		}
		if !found {
			return fmt.Errorf("unknown metric source for %s", m.Value)
		}
		rule, _ := a.Rule(m.Role)
		f := a.dictionary.Formats[rule.Profile]
		names := []string{}
		for _, col := range f.Columns {
			names = append(names, col.Name)
		}
		if !slices.Contains(names, m.Value) || (m.Scope == "run") != (m.Owner == nil) || m.Owner != nil && !slices.Contains(names, *m.Owner) {
			return errors.New("unknown metric column")
		}
	}
	rolesOut, formatsOut, metricsOut := object{}, object{}, object{}
	raw := asObject(v)
	for _, r := range d.Outputs.Artifacts {
		f := a.dictionary.Formats[r.Profile]
		if f.Visibility != "public" {
			continue
		}
		rolesOut[r.Role] = object{"scope": r.Scope, "cardinality": r.Cardinality, "format_profile": r.Profile}
		formatsOut[r.Profile] = asObject(raw["formats"])[r.Profile]
	}
	for key, m := range a.dictionary.Metrics {
		if _, ok := rolesOut[m.Role]; ok {
			metricsOut[key] = asObject(raw["metrics"])[key]
		}
	}
	a.resultContract, e = canonical(object{"schema_version": "1.0", "roles": rolesOut, "formats": formatsOut, "metrics": metricsOut})
	return e
}
func (a *AST) Matches(role, name, sample string) bool {
	rule, ok := a.Rule(role)
	if !ok || !safePath(name) {
		return false
	}
	if strings.Contains(rule.Glob, "{sample}") && !ident.MatchString(sample) {
		return false
	}
	ok, _ = path.Match(strings.ReplaceAll(rule.Glob, "{sample}", sample), name)
	return ok
}
func reserved(key string) bool {
	k := strings.ToLower(strings.NewReplacer("-", "", "_", "").Replace(key))
	return slices.Contains(strings.Fields("input outdir profile c config workdir resume customconfigbase publishdirmode executor plugins plugin container withdocker withapptainer withsingularity rerunincomplete snakefile directory cores jobs configfile configfiles workdirectory outputdirectory"), k) || strings.HasPrefix(k, "extra") && strings.HasSuffix(k, "args")
}
func closed(props object, required []string) object {
	m := object{"type": "object", "properties": props, "additionalProperties": false}
	if len(required) > 0 {
		m["required"] = required
	}
	return m
}
func normalized(v any) (any, error) {
	b, e := json.Marshal(v)
	if e != nil {
		return nil, e
	}
	return JSON(b)
}

// Parameters maps only exposed user fields and site-owned reference slots. The
// runner supplies its own engine parameters separately before native validation.
func (a *AST) Parameters(inputs any, reference map[string]string, engine map[string]any) (map[string]any, error) {
	if err := a.ValidateInputs(inputs); err != nil {
		return nil, err
	}
	obj, ok := inputs.(object)
	if !ok {
		return nil, errors.New("expected JSON object")
	}
	cfg, ok := obj["config"].(object)
	if !ok {
		return nil, errors.New("expected configuration object")
	}
	result := maps.Clone(a.defaults)
	maps.Copy(result, cfg)
	maps.Copy(result, a.decl.Schema.Locked)
	if a.decl.Reference != nil {
		if len(reference) != len(a.decl.Reference.Bind) {
			return nil, errors.New("reference slots differ")
		}
		for slot, key := range a.decl.Reference.Bind {
			if reference[slot] == "" {
				return nil, errors.New("missing reference slot")
			}
			result[key] = reference[slot]
		}
	} else if len(reference) > 0 {
		return nil, errors.New("unexpected reference")
	}
	for key, val := range engine {
		if !reserved(key) {
			return nil, errors.New("unexpected engine key")
		}
		result[key] = val
	}
	value, e := normalized(result)
	if e != nil {
		return nil, e
	}
	if e = validate(a.native, value); e != nil {
		return nil, e
	}
	return value.(object), nil
}

func (a *AST) Format(profile string) Format { return a.dictionary.Formats[profile] }
func (a *AST) MIME(role string) string {
	r, ok := a.Rule(role)
	if !ok {
		return ""
	}
	return a.dictionary.Formats[r.Profile].Media
}

func (a *AST) Revision() string { return a.decl.Upstream.Revision }

func (a *AST) Tier() string          { return a.decl.Tier }
func (a *AST) Rules() []ArtifactRule { return slices.Clone(a.decl.Outputs.Artifacts) }
