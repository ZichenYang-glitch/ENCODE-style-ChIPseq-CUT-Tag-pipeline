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
	Process                        string `json:"process,omitempty"`
	Profile                        string `json:"format_profile"`
	Witness                        string `json:"owner_evidence_role"`
	When                           object `json:"when_config"`
}
type section struct {
	ID, Title           string
	Expose              []string
	Defaults, Overrides object
}
type sheet struct {
	Format    string
	Schema    string             `json:"upstream_schema"`
	Columns   []string           `json:"expose_columns"`
	Paths     []string           `json:"path_columns"`
	ColumnMap map[string]*string `json:"column_map"`
	Internal  []string           `json:"internal_columns"`
}
type declaration struct {
	API               string `json:"api_version"`
	ID, Version, Name string
	Tier              string `json:"qualification_tier"`
	Upstream          struct{ Name, Release, Revision, License string }
	Engine            struct {
		Driver, Entrypoint string
		OutputMode         string `json:"output_mode"`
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
	columns                          []string // Canonical keys parallel to the native sheet header.
	optional                         []string // String cells whose empty editing value means absent.
	cells                            object
	preview                          object
	engineKeys                       map[string]bool
	selection                        bool
	formats                          map[string]fileFormat
	lock, projection, resultContract []byte
	dictionary                       Dictionary
}

func (a *AST) Name() string           { return a.decl.Name }
func (a *AST) Upstream() string       { return a.decl.Upstream.Name }
func (a *AST) ID() string             { return a.decl.ID }
func (a *AST) Version() string        { return a.decl.Version }
func (a *AST) FileOutputs() bool      { return a.decl.Engine.OutputMode == "files" }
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
			r.When = maps.Clone(r.When)
			return r, true
		}
	}
	return ArtifactRule{}, false
}
func (a *AST) Processes() map[string]bool {
	m := map[string]bool{}
	for _, r := range a.decl.Outputs.Artifacts {
		if r.Process != "" {
			m[r.Process] = true
		}
	}
	return m
}
func (a *AST) AllAnchors(n int) bool     { return len(a.decl.Outputs.Anchors) == n }
func (a *AST) Anchors() []string         { return slices.Clone(a.decl.Outputs.Anchors) }
func (a *AST) Anchored(name string) bool { return slices.Contains(a.decl.Outputs.Anchors, name) }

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
	traced := a.Driver() == "nextflow"
	if traced && (!a.FileOutputs() || d.Engine.Resume != "nextflow") || a.FileOutputs() && !traced && a.Driver() != "custom" {
		return errors.New("invalid named output driver or resume capability")
	}
	a.selection = traced || a.FileOutputs() && d.Reference != nil
	for _, f := range a.dictionary.Formats {
		if f.Reader == "bytes" {
			if !a.FileOutputs() || f.Media != "application/octet-stream" || f.Encoding != "identity" || len(f.Columns) != 0 {
				return errors.New("invalid opaque format")
			}
		} else if len(f.Columns) == 0 {
			return errors.New("missing table columns")
		}
	}
	roles := map[string]bool{}
	for _, p := range d.Outputs.Anchors {
		if !safePath(p) {
			return errors.New("invalid output anchor")
		}
	}
	for i, rule := range d.Outputs.Artifacts {
		if traced != (rule.Process != "") {
			return errors.New("each Nextflow output needs a process selector")
		}
		pattern := strings.ReplaceAll(rule.Glob, "{sample}", "sample")
		if a.FileOutputs() {
			pattern = strings.ReplaceAll(pattern, "{experiment}", "experiment")
			if !ValidArtifactID(rule.Role) || strings.Contains(pattern, "**") || len(rule.Glob) > 4095 || strings.Count(pattern, "/") >= 32 ||
				strings.Contains(rule.Glob, "{sample}") != (rule.Scope == "sample") ||
				strings.Contains(rule.Glob, "{experiment}") != (rule.Scope == "experiment") ||
				a.dictionary.Formats[rule.Profile].Visibility != "public" {
				return errors.New("invalid public output pattern")
			}
			if !rule.fixed() {
				a.selection = true
			}
			for _, prev := range d.Outputs.Artifacts[:i] {
				if !disjoint(prev, rule) {
					return fmt.Errorf("overlapping output rules %s and %s", prev.Role, rule.Role)
				}
			}
		} else if rule.Witness != "" || rule.When != nil {
			return errors.New("owner evidence or conditions need named outputs")
		}
		if _, ok := a.dictionary.Formats[rule.Profile]; !ok || roles[rule.Role] || !safePath(rule.Glob) || strings.ContainsAny(pattern, "[]?{}$\\") {
			return errors.New("invalid artifact rule")
		}
		roles[rule.Role] = true
	}
	sources := map[[2]string]bool{}
	for _, s := range d.QC.Sources {
		rule, ok := a.Rule(s.Role)
		key := [2]string{s.Role, s.Selector}
		if !ok || sources[key] || s.Reader != a.dictionary.Formats[rule.Profile].Reader {
			return errors.New("invalid QC source")
		}
		sources[key] = true
	}
	shared := map[string][3]string{}
	for _, m := range a.dictionary.Metrics {
		rule, _ := a.Rule(m.Role)
		f := a.dictionary.Formats[rule.Profile]
		if !sources[[2]string{m.Role, m.Selector}] || f.Visibility != "public" || a.FileOutputs() && !rule.fixed() {
			return fmt.Errorf("unknown public metric source for %s", m.Value)
		}
		if rule.Witness != "" {
			w, _ := a.Rule(rule.Witness)
			if m.Scope != w.Scope || m.Owner == nil {
				return errors.New("invalid shared owner")
			}
			binding := [3]string{m.Scope, *m.Owner, m.Selector}
			if prev, ok := shared[m.Role]; ok && prev != binding {
				return errors.New("inconsistent shared row key")
			}
			shared[m.Role] = binding
		} else if m.Scope != rule.Scope {
			return errors.New("metric has no owner evidence")
		}
		names := []string{}
		for _, col := range f.Columns {
			names = append(names, col.Name)
		}
		if !slices.Contains(names, m.Value) || (m.Scope == "run") != (m.Owner == nil) || m.Owner != nil && !slices.Contains(names, *m.Owner) {
			return errors.New("unknown metric column")
		}
	}
	rolesOut, formatsOut := object{}, object{}
	raw := asObject(v)
	for _, r := range d.Outputs.Artifacts {
		f := a.dictionary.Formats[r.Profile]
		if f.Visibility != "public" {
			continue
		}
		role := object{"scope": r.Scope, "cardinality": r.Cardinality, "format_profile": r.Profile, "artifact_role": nil}
		if a.FileOutputs() {
			role["glob"] = r.Glob
			if traced {
				role["process"] = r.Process
			}
			if r.When != nil {
				if _, e := canonicalObject(r.When); e != nil {
					return e
				}
				role["when_config"] = r.When
			}
			if r.Witness != "" {
				witness, ok := a.Rule(r.Witness)
				if !ok || !witness.fixed() || shared[r.Role][0] == "" || witness.Scope == "run" || r.Scope != "run" || witness.Profile != r.Profile || f.Reader != "tsv" {
					return errors.New("invalid owner evidence role")
				}
				role["owner_evidence_role"] = r.Witness
			}
		}
		rolesOut[r.Role] = role
		formatsOut[r.Profile] = asObject(raw["formats"])[r.Profile]
	}
	contract := object{"schema_version": "1.1", "roles": rolesOut, "formats": formatsOut, "metrics": raw["metrics"], "handoffs": []any{}, "tracks": []any{}}
	if a.FileOutputs() {
		contract["schema_version"] = "1.2"
		contract["required_anchors"] = d.Outputs.Anchors
		if a.selection {
			contract["schema_version"] = "1.3"
		}
		if traced {
			contract["schema_version"] = "1.4"
		}
	}
	a.resultContract, e = canonical(contract)
	return e
}
func (a *AST) Matches(role, name, sample string) bool {
	rule, ok := a.Rule(role)
	if !ok || !safePath(name) {
		return false
	}
	if (strings.Contains(rule.Glob, "{sample}") || strings.Contains(rule.Glob, "{experiment}")) && !ident.MatchString(sample) {
		return false
	}
	if a.FileOutputs() {
		ok, _ = path.Match(strings.ReplaceAll(rule.Glob, "{"+rule.Scope+"}", sample), name)
		return ok
	}
	ok, _ = path.Match(strings.ReplaceAll(rule.Glob, "{sample}", sample), name)
	return ok
}

var separators = strings.NewReplacer("-", "", "_", "")

func spelling(key string) string { return strings.ToLower(separators.Replace(key)) }

func reserved(key string) bool {
	k := spelling(key)
	return slices.Contains(strings.Fields("input outdir profile c config workdir resume customconfigbase publishdirmode executor plugins plugin container withdocker withapptainer withsingularity rerunincomplete snakefile directory cores jobs configfile configfiles workdirectory outputdirectory samples genomeresources controlbam"), k) || strings.HasPrefix(k, "extra") && strings.HasSuffix(k, "args")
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
func (a *AST) Parameters(inputs any, reference map[string]any, engine map[string]any) (map[string]any, error) {
	if err := a.ValidateInputs(inputs); err != nil {
		return nil, err
	}
	return a.parameters(inputs, reference, engine)
}

func (a *AST) parameters(inputs any, reference map[string]any, engine map[string]any) (map[string]any, error) {
	obj, ok := inputs.(object)
	if !ok {
		return nil, errors.New("expected JSON object")
	}
	_, ok = obj["config"].(object)
	if !ok {
		return nil, errors.New("expected configuration object")
	}
	result := a.effective(inputs)
	if a.decl.Reference != nil {
		if len(reference) != len(a.decl.Reference.Bind) {
			return nil, errors.New("reference slots differ")
		}
		for slot, key := range a.decl.Reference.Bind {
			if a.formats[slot].perRow {
				values, ok := reference[slot].([]string)
				if !ok || len(values) != len(asArray(obj["samples"])) || slices.ContainsFunc(values, func(v string) bool { return !ReferencePath(v) }) {
					return nil, errors.New("missing row reference")
				}
			} else if value, ok := reference[slot].(string); !ok || !ReferencePath(value) {
				return nil, errors.New("missing reference slot")
			}
			result[key] = reference[slot]
		}
	} else if len(reference) > 0 {
		return nil, errors.New("unexpected reference")
	}
	for key, val := range engine {
		if p, ok := val.(string); !ok || !ReferencePath(p) || !a.engineKeys[key] {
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

func (a *AST) Tier() string { return a.decl.Tier }
