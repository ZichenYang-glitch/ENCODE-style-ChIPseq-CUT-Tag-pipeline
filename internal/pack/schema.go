package pack

import (
	"bytes"
	"embed"
	"encoding/json"
	"errors"
	"fmt"
	"maps"
	"net/url"
	"path"
	"slices"
	"strings"

	js "github.com/santhosh-tekuri/jsonschema/v6"
)

//go:embed contracts/*.json
var contracts embed.FS

func MustContract(contracts embed.FS, name string) *js.Schema {
	b, e := contracts.ReadFile("contracts/" + name + ".json")
	if e != nil {
		panic(e)
	}
	v, e := JSON(b)
	if e != nil {
		panic(e)
	}
	s, e := compileSchema(v)
	if e != nil {
		panic(e)
	}
	return s
}

var workflowSchema, dictionarySchema, intakeSchema, handoffSchema = MustContract(contracts, "workflow"), MustContract(contracts, "dictionary"), MustContract(contracts, "intake"), MustContract(contracts, "handoff")

const draft = "https://json-schema.org/draft/2020-12/schema"
const prefix = "https://pack.invalid/"

type schemas struct {
	r        *resources
	docs     map[string]object
	compiler *js.Compiler
	expanded int
}

func (s *schemas) Load(loc string) (any, error) {
	name, ok := strings.CutPrefix(loc, prefix)
	if !ok || !safePath(name) || strings.Contains(name, "%") {
		return nil, errors.New("nonlocal schema reference")
	}
	if doc, ok := s.docs[loc]; ok {
		return doc, nil
	}
	b, e := s.r.read(name)
	if e != nil {
		return nil, e
	}
	v, e := JSON(b)
	if e != nil {
		return nil, e
	}
	doc, ok := v.(object)
	if !ok {
		return nil, errors.New("expected schema object")
	}
	if id, ok := doc["$id"].(string); ok {
		// A native identifier names this local file. It never authorizes a fetch.
		doc["$id"] = loc
		if e := localRefs(doc, id, loc, true); e != nil {
			return nil, e
		}
	}
	s.docs[loc] = doc
	return doc, nil
}

// Rewrite self-qualified references before registering the local resource.
func localRefs(m object, id, loc string, root bool) error {
	if _, ok := m["$id"]; ok && !root {
		return errors.New("nested schema resources unsupported")
	}
	if ref, ok := m["$ref"].(string); ok && (ref == id || strings.HasPrefix(ref, id+"#")) {
		m["$ref"] = loc + strings.TrimPrefix(ref, id)
	}
	for _, key := range []string{"properties", "patternProperties", "$defs", "definitions", "dependentSchemas"} {
		for _, child := range asObject(m[key]) {
			if e := localRefs(asObject(child), id, loc, false); e != nil {
				return e
			}
		}
	}
	for _, key := range []string{"additionalProperties", "items", "contains", "not", "if", "then", "else", "propertyNames", "allOf", "anyOf", "oneOf", "prefixItems"} {
		if child := asObject(m[key]); child != nil {
			if e := localRefs(child, id, loc, false); e != nil {
				return e
			}
		}
		for _, child := range asArray(m[key]) {
			if e := localRefs(asObject(child), id, loc, false); e != nil {
				return e
			}
		}
	}
	return nil
}
func (s *schemas) native(name string) (*js.Schema, object, error) {
	loc := prefix + name
	v, e := s.Load(loc)
	if e != nil {
		return nil, nil, e
	}
	doc := v.(object)
	dialect, _ := doc["$schema"].(string)
	if dialect != draft && dialect != "http://json-schema.org/draft-07/schema#" {
		return nil, nil, errors.New("unsupported native dialect")
	}
	n, e := s.compiler.Compile(loc)
	return n, doc, e
}
func (s *schemas) resolve(node object, loc string) (object, string, error) {
	ref, ok := node["$ref"].(string)
	if !ok {
		return node, loc, nil
	}
	if len(node) != 1 {
		return nil, "", errors.New("unsupported reference siblings")
	}
	u, e := url.Parse(loc)
	if e != nil {
		return nil, "", e
	}
	u, e = u.Parse(ref)
	if e != nil {
		return nil, "", e
	}
	ptr := u.Fragment
	u.Fragment = ""
	v, e := s.Load(u.String())
	if e != nil {
		return nil, "", e
	}
	if ptr != "" {
		if !strings.HasPrefix(ptr, "/") {
			return nil, "", errors.New("unsupported schema anchor")
		}
		for _, k := range strings.Split(ptr[1:], "/") {
			m, _ := v.(object)
			v = m[strings.NewReplacer("~1", "/", "~0", "~").Replace(k)]
		}
	}
	m, ok := v.(object)
	if !ok {
		return nil, "", errors.New("schema pointer unavailable")
	}
	return m, u.String(), nil
}
func (s *schemas) budget(depth int) error {
	s.expanded++
	if depth > 40 || s.expanded > 16000 {
		return errors.New("cyclic or excessive schema projection")
	}
	return nil
}

type fields struct {
	props    object
	required []string
}

func (s *schemas) fields(node object, loc string, depth int, selected map[string]bool) (fields, error) {
	f := fields{props: object{}}
	if e := s.budget(depth); e != nil {
		return f, e
	}
	if _, ok := node["$ref"]; ok {
		n, l, e := s.resolve(node, loc)
		if e != nil {
			return f, e
		}
		return s.fields(n, l, depth+1, selected)
	}
	for k := range node {
		if !slices.Contains(strings.Fields("$schema $id title description type properties additionalProperties definitions $defs required allOf"), k) {
			return f, fmt.Errorf("unsupported group assertion %s", k)
		}
	}
	if t, ok := node["type"]; ok && t != "object" {
		return f, errors.New("expected object schema")
	}
	for k, v := range asObject(node["properties"]) {
		if !selected[k] {
			continue
		}
		p, e := s.project(asObject(v), loc, depth+1)
		if e != nil {
			return f, fmt.Errorf("%s: %w", k, e)
		}
		f.props[k] = p
	}
	for _, v := range asArray(node["required"]) {
		f.required = append(f.required, v.(string))
	}
	for _, sub := range asArray(node["allOf"]) {
		g, e := s.fields(asObject(sub), loc, depth+1, selected)
		if e != nil {
			return f, e
		}
		for k, v := range g.props {
			if _, ok := f.props[k]; ok {
				return f, fmt.Errorf("ambiguous allOf field %s", k)
			}
			f.props[k] = v
		}
		f.required = append(f.required, g.required...)
	}
	return f, nil
}
func asObject(v any) object { m, _ := v.(object); return m }
func asArray(v any) []any   { a, _ := v.([]any); return a }
func (s *schemas) project(node object, loc string, depth int) (object, error) {
	if e := s.budget(depth); e != nil {
		return nil, e
	}
	if node == nil {
		return nil, errors.New("unsupported property schema")
	}
	if _, ok := node["$ref"]; ok {
		n, l, e := s.resolve(node, loc)
		if e != nil {
			return nil, e
		}
		return s.project(n, l, depth+1)
	}
	// Type unions are closed if each container branch is closed. A const
	// or finite enum also fixes the entire value, including nested keys.
	types := asArray(node["type"])
	if kind, ok := node["type"].(string); ok {
		types = []any{kind}
	}
	_, constant := node["const"]
	if len(types) == 0 && !constant && len(asArray(node["enum"])) == 0 {
		return nil, errors.New("projected field admits untyped values")
	}
	if slices.Contains(types, any("array")) && asObject(node["items"]) == nil {
		return nil, errors.New("projected array needs a typed item schema")
	}
	out := maps.Clone(node)
	for k, v := range node {
		switch k {
		case "type", "enum", "const", "minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum", "multipleOf", "maxLength", "minLength", "pattern", "description", "title", "default", "examples", "required", "minItems", "maxItems", "uniqueItems":
		case "items":
			sub, e := s.project(asObject(v), loc, depth+1)
			if e != nil {
				return nil, e
			}
			out[k] = sub
		case "properties":
			props := object{}
			for field, raw := range asObject(v) {
				sub, e := s.project(asObject(raw), loc, depth+1)
				if e != nil {
					return nil, e
				}
				props[field] = sub
			}
			out[k] = props
		case "additionalProperties":
			if v != false {
				return nil, errors.New("open nested parameters unsupported")
			}
		default:
			return nil, fmt.Errorf("unsupported projected assertion %s", k)
		}
	}
	if slices.Contains(types, any("object")) {
		out["additionalProperties"] = false
	}
	return out, nil
}
func claim(seen map[string]bool, f fields, k string) error {
	normalized := strings.ToLower(strings.ReplaceAll(k, "_", ""))
	if _, ok := f.props[k]; !ok || seen[normalized] || reserved(k) {
		return fmt.Errorf("UPSTREAM_PARAMETER_CONFLICT: %s", k)
	}
	seen[normalized] = true
	return nil
}
func propertyValue(p object, v any) error {
	s, e := compileSchema(p)
	if e != nil {
		return e
	}
	return validate(s, v)
}
func (a *AST) compileInputs(r *resources) error {
	s := schemas{r: r, docs: map[string]object{}, compiler: js.NewCompiler()}
	s.compiler.UseLoader(&s)
	d := a.decl
	var raw object
	var e error
	a.native, raw, e = s.native(d.Schema.Params)
	if e != nil {
		return e
	}
	paramKeys := make(map[string]bool)
	for _, section := range d.Schema.Sections {
		for _, k := range section.Expose {
			paramKeys[k] = true
		}
	}
	for k := range d.Schema.Locked {
		paramKeys[k] = true
	}
	if d.Reference != nil {
		for _, k := range d.Reference.Bind {
			paramKeys[k] = true
		}
	}
	f, e := s.fields(raw, prefix+d.Schema.Params, 0, paramKeys)
	if e != nil {
		return e
	}
	seen := map[string]bool{}
	cfg := object{}
	required := []string{}
	sections := map[string]bool{}
	for _, section := range d.Schema.Sections {
		if sections[section.ID] {
			return errors.New("duplicate section")
		}
		sections[section.ID] = true
		for k := range section.Defaults {
			if !slices.Contains(section.Expose, k) {
				return errors.New("unexposed default")
			}
		}
		for k := range section.Overrides {
			if !slices.Contains(section.Expose, k) {
				return errors.New("unexposed override")
			}
		}
		for _, k := range section.Expose {
			if e = claim(seen, f, k); e != nil {
				return e
			}
			p := maps.Clone(asObject(f.props[k]))
			if v, ok := section.Overrides[k]; ok {
				o := asObject(v)
				if len(o) == 0 {
					return errors.New("invalid override")
				}
				for key := range o {
					if !slices.Contains([]string{"enum", "minimum", "maximum"}, key) {
						return errors.New("unsupported override")
					}
				}
				p = object{"allOf": []any{p, o}}
			}
			if v, ok := section.Defaults[k]; ok {
				if e = propertyValue(p, v); e != nil {
					return e
				}
				a.defaults[k] = v
				p["default"] = v
			} else if slices.Contains(f.required, k) {
				required = append(required, k)
			}
			cfg[k] = p
		}
	}
	for k, v := range d.Schema.Locked {
		if e = claim(seen, f, k); e != nil {
			return e
		}
		if e = propertyValue(asObject(f.props[k]), v); e != nil {
			return e
		}
	}
	if d.Reference != nil {
		for _, k := range d.Reference.Bind {
			if e = claim(seen, f, k); e != nil {
				return e
			}
		}
	}
	sheet := d.Engine.Sheet
	a.row, raw, e = s.native(sheet.Schema)
	if e != nil {
		return e
	}
	loc := prefix + sheet.Schema
	if raw["type"] == "array" {
		raw = asObject(raw["items"])
	}
	columns := make(map[string]bool, len(sheet.Columns))
	for _, k := range sheet.Columns {
		columns[k] = true
	}
	rows, e := s.fields(raw, loc, 0, columns)
	if e != nil {
		return e
	}
	props := object{}
	req := []string{}
	for _, k := range sheet.Columns {
		p, ok := rows.props[k]
		if !ok {
			return fmt.Errorf("unknown sample column %s", k)
		}
		if !slices.Contains([]any{"string", "integer", "number"}, asObject(p)["type"]) {
			return errors.New("invalid column type")
		}
		if slices.Contains(rows.required, k) {
			req = append(req, k)
		} else if k == "fastq_2" {
			p = object{"anyOf": []any{p, object{"const": ""}}}
		}
		props[k] = p
	}
	samples := object{"type": "array", "minItems": 1, "items": closed(props, req)}
	proj := closed(object{"config": closed(cfg, required), "samples": samples, "options": closed(object{}, nil)}, []string{"config", "samples", "options"})
	proj["$schema"] = draft
	canonicalSchema, e := canonical(proj)
	if e != nil {
		return e
	}
	var pretty bytes.Buffer
	e = json.Indent(&pretty, canonicalSchema, "", "  ")
	a.projection = pretty.Bytes()
	if e != nil {
		return e
	}
	a.projection = append(a.projection, '\n')
	v, e := JSON(a.projection)
	if e != nil {
		return e
	}
	a.workbench, e = compileSchema(v)
	return e
}

// SampleSheet validates the native representation before serializing columns in Pack order.
func (a *AST) SampleSheet(inputs any) ([]byte, error) {
	if err := a.ValidateInputs(inputs); err != nil {
		return nil, err
	}
	return a.renderRows(asArray(asObject(inputs)["samples"]))
}
func ReferencePath(name string) bool { return safePath(name) && path.Clean(name) == name }
