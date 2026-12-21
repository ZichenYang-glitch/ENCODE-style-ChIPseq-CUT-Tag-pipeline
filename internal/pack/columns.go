package pack

import (
	"errors"
	"fmt"
	"slices"
	"strings"
)

type fileFormat struct {
	kind, mime string
	perRow     bool
}

// Non-standard file assertions have no meaning to the JSON Schema library.
// Only admit constraints that the owning input channel can enforce.
func fileConstraint(p object) (fileFormat, error) {
	var f fileFormat
	for _, k := range []string{"format", "exists", "mimetype", "schema"} {
		if _, present := p[k]; !present {
			continue
		}
		if p["type"] != "string" || p["format"] != "file-path" && p["format"] != "directory-path" && p["format"] != "path" {
			return f, errors.New("unsupported file format")
		}
		f.kind = p["format"].(string)
	}
	if v, ok := p["exists"]; ok && v != true {
		return f, errors.New("unsupported existence assertion")
	}
	if v, ok := p["mimetype"]; ok {
		if f.kind != "file-path" || v != "text/plain" && v != "text/csv" {
			return f, errors.New("unsupported MIME constraint")
		}
		f.mime = v.(string)
	}
	return f, nil
}

func (a *AST) compileFiles(f fields, sheetID string) error {
	sheet := a.decl.Engine.Sheet
	a.formats = map[string]fileFormat{}
	a.preview = object{}
	bound := map[string]string{}
	if ref := a.decl.Reference; ref != nil {
		for name, key := range ref.Bind {
			bound[key] = name
		}
	}
	for _, k := range f.required {
		if f.props[k] == nil {
			return fmt.Errorf("unbound required parameter %s", k)
		}
		switch k {
		case "input":
			a.preview[k] = "plan/samples." + sheet.Format
		case "outdir":
			a.preview[k] = "out"
		}
	}
	for k, raw := range f.props {
		p := asObject(raw)
		file, e := fileConstraint(p)
		if e != nil {
			return fmt.Errorf("%s: %w", k, e)
		}
		if v, ok := p["schema"]; ok {
			name, _ := v.(string)
			if k != "input" || !ReferencePath(name) || name != sheet.Schema && !strings.HasSuffix(sheetID, "/"+name) {
				return fmt.Errorf("%s: unbound file schema", k)
			}
		}
		switch {
		case k == "input":
			if file.kind == "directory-path" || file.mime == "text/plain" || file.mime == "text/csv" && sheet.Format != "csv" {
				return errors.New("incompatible sample sheet format")
			}
		case k == "outdir":
			if file.kind == "file-path" || p["exists"] != nil {
				return errors.New("incompatible output directory")
			}
		case bound[k] != "":
			file.perRow = a.FileOutputs() && p["type"] == "array" && asObject(p["items"])["type"] == "string"
			if !file.perRow && p["type"] != "string" || file.mime == "text/csv" {
				return fmt.Errorf("unsupported reference binding %s", k)
			}
			a.formats[bound[k]] = file
		// A Nextflow locked directory-path may name only the prepared launch directory.
		case spelling(k) == "bowtie2index" || file.kind != "" &&
			(a.Driver() != "nextflow" || file.kind != "directory-path" || a.decl.Schema.Locked[k] != "."):
			return fmt.Errorf("UPSTREAM_PARAMETER_CONFLICT: %s requires a bound slot", k)
		}
	}
	return nil
}

func (a *AST) compileColumns(s *schemas, raw object) (object, error) {
	sheet := &a.decl.Engine.Sheet
	if raw["type"] == "array" {
		for k, v := range raw {
			if !annotation(k, v) && !slices.Contains(strings.Fields("$schema $id title description definitions $defs type items minItems maxItems uniqueItems"), k) {
				return nil, fmt.Errorf("unsupported sheet assertion %s", k)
			}
		}
		raw = asObject(raw["items"])
		if raw == nil {
			return nil, errors.New("missing native row schema")
		}
	}
	native := map[string]bool{}
	for _, k := range sheet.Columns {
		native[k] = true
	}
	rows, e := s.fields(raw, prefix+sheet.Schema, 0, native)
	if e != nil {
		return nil, e
	}
	for _, k := range rows.required {
		if !native[k] {
			return nil, fmt.Errorf("missing required column %s", k)
		}
	}
	// Invert the explicit mappings once. Unmapped native names fall back
	// to themselves and participate in the same collision checks.
	keys := map[string]string{}
	for k, target := range sheet.ColumnMap {
		if target == nil && slices.Contains(sheet.Internal, k) {
			continue
		}
		if target == nil || !native[*target] || keys[*target] != "" || slices.Contains(sheet.Internal, k) || native[k] && *target != k {
			return nil, fmt.Errorf("invalid column mapping %s", k)
		}
		keys[*target] = k
	}
	props := object{}
	req := []string{}
	seen := map[string]bool{}
	for _, col := range slices.Concat(sheet.Columns, sheet.Internal) {
		internal := slices.Contains(sheet.Internal, col)
		key := col
		if keys[col] != "" {
			key = keys[col]
		}
		for _, name := range []string{col, key} {
			if reserved(name) || spelling(name) == "bowtie2index" || a.flagKeys[spelling(name)] {
				return nil, fmt.Errorf("forbidden sample column %s", name)
			}
		}
		if seen[spelling(key)] || internal && native[col] || key == "reference_id" && a.decl.Reference == nil {
			return nil, fmt.Errorf("ambiguous sample column %s", key)
		}
		seen[spelling(key)] = true
		required := internal || slices.Contains(rows.required, col)
		var p object
		if internal {
			p = object{"type": "string", "pattern": ident.String()}
			switch key {
			case "sample_id", "control_sample_id":
				p = object{"type": "string"}
			case "layout":
				p = object{"type": "string", "enum": []string{"SE", "PE"}}
			case "role":
				p = object{"type": "string", "enum": []string{"control", "treatment"}}
			case "biological_replicate", "technical_replicate":
				p = object{"type": "integer", "minimum": 0, "maximum": 9007199254740991}
			}
			if key == "control_sample_id" {
				required = false
			}
		} else {
			p = asObject(rows.props[col])
			if !slices.Contains([]any{"string", "integer", "number"}, p["type"]) {
				return nil, fmt.Errorf("unknown or invalid column %s", col)
			}
			if e := a.column(col, key, p); e != nil {
				return nil, fmt.Errorf("%s: %w", col, e)
			}
			a.columns = append(a.columns, key)
			// Existing unbound declarations keep their exact projection and
			// contract digest when the output mode changes.
			if a.Controlled() && a.FileOutputs() && (key == "sample" || key == "sample_id" || key == "control_sample_id") {
				// Native patterns apply to tokens, never to display labels.
				p = object{"type": "string", "pattern": displayName.String()}
			}
		}
		if a.Controlled() && !required && p["type"] == "string" {
			a.optional = append(a.optional, key)
			if !internal {
				p = object{"type": "string", "anyOf": []any{p, object{"const": ""}}}
			}
		}
		if required {
			req = append(req, key)
		}
		props[key] = p
	}
	if len(props) > 64 || props["sample"] != nil && props["sample_id"] != nil || (len(sheet.Paths) > 0 || len(sheet.Internal) > 0) && props["sample"] == nil && props["sample_id"] == nil {
		return nil, errors.New("invalid sample identity or column count")
	}
	if len(sheet.Paths) > 0 {
		reads := 0
		for _, col := range sheet.Paths {
			if col == "fastq_1" || col == "fastq_2" {
				reads++
			}
		}
		switch {
		case reads > 0:
			if reads != len(sheet.Paths) || !slices.Contains(sheet.Paths, "fastq_1") {
				return nil, errors.New("missing read one")
			}
		case len(sheet.Paths) != 1:
			return nil, errors.New("only a single generic path column is supported")
		}
	}
	a.cells = props
	return object{"type": "array", "minItems": 1, "items": closed(props, req)}, nil
}

func (a *AST) hasReadPaths() bool {
	return slices.Contains(a.decl.Engine.Sheet.Paths, "fastq_1") || slices.Contains(a.decl.Engine.Sheet.Paths, "fastq_2")
}

func (a *AST) genericPathColumn() (string, bool) {
	if len(a.decl.Engine.Sheet.Paths) == 1 && !a.hasReadPaths() {
		return a.decl.Engine.Sheet.Paths[0], true
	}
	return "", false
}

var intakeKeys = strings.Fields("sample_id experiment_id control_sample_id role layout lane_id library_id reference_id fastq_1 fastq_2 assay biological_replicate technical_replicate")

func (a *AST) column(col, key string, p object) error {
	aliases := map[string]string{"sample": "sample_id", "experiment": "experiment_id", "control_sample": "control_sample_id"}
	if want := aliases[col]; want != "" && key != want && (key != "sample" || col != "sample") {
		return errors.New("missing canonical identity mapping")
	}
	if col != key && (slices.Contains(intakeKeys, col) || !slices.Contains(intakeKeys, key)) {
		return errors.New("cannot repurpose identity column")
	}
	f, e := fileConstraint(p)
	if e != nil {
		return e
	}
	read := key == "fastq_1" || key == "fastq_2"
	paths := a.decl.Engine.Sheet.Paths
	i := slices.Index(paths, col)
	isPath := i >= 0
	identityCol := key == "sample" || slices.Contains(intakeKeys, key)
	if read && !isPath || isPath && (!read && identityCol || p["type"] != "string") || !isPath && f.kind != "" || f.kind == "directory-path" || f.mime != "" || p["schema"] != nil {
		return errors.New("unbound or incompatible path column")
	}
	if isPath {
		paths[i] = key
		// A present file column must name a file even without a native pattern.
		// Only optional file columns get the separate empty transport value above.
		if p["minLength"] == nil || EqualJSON(p["minLength"], 0) {
			p["minLength"] = 1
		}
		for _, k := range []string{"format", "exists"} {
			delete(p, k)
		}
	}
	if key == "biological_replicate" || key == "technical_replicate" {
		if p["type"] != "integer" {
			return errors.New("expected an integer replicate")
		}
	} else if (key == "sample" || slices.Contains(intakeKeys, key)) && p["type"] != "string" {
		return errors.New("expected a string identity")
	}
	return nil
}
