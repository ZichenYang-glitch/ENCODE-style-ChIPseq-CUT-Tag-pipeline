package pack

import (
	"bytes"
	"cmp"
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
	Inventory                      string      `json:"inventory_id,omitempty"`
	OutputType                     string      `json:"manifest_output_type,omitempty"`
	Class                          string      `json:"artifact_role,omitempty"`
	Process                        string      `json:"process,omitempty"`
	PublishedDirectory             string      `json:"published_directory,omitempty"`
	RunTag                         string      `json:"run_tag,omitempty"`
	TaskPath                       string      `json:"task_path,omitempty"`
	Profile                        string      `json:"format_profile"`
	Matrix                         object      `json:"matrix"`
	Mapping                        string      `json:"tx2gene_role,omitempty"`
	Witness                        string      `json:"owner_evidence_role"`
	When                           object      `json:"when_config"`
	ReadGroups                     *readGroups `json:"read_groups,omitempty"`
}
type readGroups struct {
	When   object `json:"when_config"`
	First  string `json:"read1_role"`
	Second string `json:"read2_role"`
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
	ReviewOnly        bool   `json:"review_only"`
	Upstream          struct {
		Name, Release, Revision, License string
		GitRoot                          string `json:"git_root"`
	}
	Engine struct {
		Driver, Entrypoint string
		Processes          object            // mode string or a tagged auxiliary declaration
		InternalImages     []string          `json:"internal_images"`
		Coordinates        map[string]string `json:"task_coordinates"`
		OutputMode         string            `json:"output_mode"`
		Profile            string            `json:"runtime_profile"`
		Resume             string            `json:"resume_capability"`
		Sheet              sheet             `json:"samplesheet"`
	}
	Schema struct {
		Params   string `json:"upstream_params"`
		Sections []section
		Locked   object `json:"locked_params"`
	}
	Reference *struct {
		Contract string
		Bind     map[string]string        `json:"bind_params"`
		Flags    map[string]referenceFlag `json:"bind_flags"`
	}
	Outputs struct {
		Anchors   []string `json:"required_anchors"`
		Artifacts []ArtifactRule
	}
	QC struct {
		Dictionary string
		Sources    []struct{ Role, Reader, Selector string }
	}
	Hooks    map[string]Hook
	Handoffs []struct {
		Profile  string
		Required bool
		Roles    []string `json:"include_roles"`
		Classes  []string `json:"include_artifact_roles"`
	}
	Tracks []struct {
		Role      string `json:"source_role"`
		Format    string `json:"content_format"`
		Converter string `json:"converter_id"`
	}
}
type AST struct {
	publicRoles                          []string
	git                                  GitSource
	decl                                 declaration
	scripts                              map[string][]byte
	native, row, workbench               *js.Schema
	defaults                             object
	conditions                           []object // selectors shared by compilation and the frozen sample document
	resultIntegers                       map[string]bool
	columns                              []string // Canonical keys parallel to the native sheet header.
	optional                             []string // String cells whose empty editing value means absent.
	cells                                object
	preview                              object
	engineKeys                           map[string]bool
	flagKeys                             map[string]bool
	selection, tables, multiQC, delivery bool
	sampleScores                         bool
	formats                              map[string]fileFormat
	lockDigest                           string
	lock, projection, resultContract     []byte
	catalog                              []byte
	dictionary                           Dictionary
}

func (a *AST) Name() string      { return a.decl.Name }
func (a *AST) Upstream() string  { return a.decl.Upstream.Name }
func (a *AST) ID() string        { return a.decl.ID }
func (a *AST) Version() string   { return a.decl.Version }
func (a *AST) ReviewOnly() bool  { return a.decl.ReviewOnly }
func (a *AST) Delivery() bool    { return a.delivery }
func (a *AST) Tables() bool      { return a.tables }
func (a *AST) FileOutputs() bool { return a.decl.Engine.OutputMode == "files" }
func (a *AST) Driver() string    { return a.decl.Engine.Driver }
func (a *AST) Entrypoint() string {
	return path.Join(a.decl.Upstream.GitRoot, a.decl.Engine.Entrypoint)
}
func (a *AST) ResultContract() []byte { return bytes.Clone(a.resultContract) }
func (a *AST) LockDigest() string     { return a.lockDigest }
func (a *AST) Lock() []byte           { return bytes.Clone(a.lock) }
func (a *AST) Projection() []byte     { return bytes.Clone(a.projection) }

// Hook returns just the declaration. Catalog reads never copy script bytes.
func (a *AST) Hook(verb string) (Hook, bool) {
	h, ok := a.decl.Hooks[verb]
	return h, ok
}
func (a *AST) HookScript(verb string) (Hook, []byte, bool) {
	h, ok := a.Hook(verb)
	return h, bytes.Clone(a.scripts[verb]), ok
}
func (a *AST) Rule(role string) (ArtifactRule, bool) {
	for _, r := range a.decl.Outputs.Artifacts {
		if r.Role == role {
			r.When = maps.Clone(r.When)
			if r.ReadGroups != nil {
				g := *r.ReadGroups
				g.When = maps.Clone(g.When)
				r.ReadGroups = &g
			}
			r.Matrix = maps.Clone(r.Matrix)
			for k, v := range r.Matrix {
				if m, ok := v.(object); ok {
					r.Matrix[k] = maps.Clone(m)
				}
			}
			return r, true
		}
	}
	return ArtifactRule{}, false
}

// DeclaredResults describes potential outputs, never publication or QC status.
// Do not project file locations, selectors or task names to the catalog.
func (a *AST) DeclaredResults() ([]string, int) {
	return slices.Clone(a.publicRoles), len(a.dictionary.Metrics)
}

// ProcessInventory binds each admitted name to its role in the workflow.
type ProcessInventory map[string]string

// Names lists required image bindings. Task admission uses the modes themselves.
func (p ProcessInventory) Names() map[string]bool {
	m := map[string]bool{}
	for name, mode := range p {
		m[name] = mode == "output" || mode == "internal" || mode == "auxiliary" || mode == "tagged_auxiliary" || mode == "image_only"
	}
	return m
}

func (a *AST) HasProcessInventory() bool { return a.decl.Engine.Processes != nil }

// InternalImages lists the site image keys available to non-output tasks.
func (a *AST) InternalImages() []string { return slices.Clone(a.decl.Engine.InternalImages) }

// TaskCoordinates returns the installation hints covered by the workflow hash.
func (a *AST) TaskCoordinates() map[string]string { return maps.Clone(a.decl.Engine.Coordinates) }

// Processes is the entire image inventory, independent of this Run's branches.
func (a *AST) Processes() map[string]bool {
	names := a.OutputProcesses()
	for name := range a.decl.Engine.Processes {
		names[name] = true
	}
	for _, name := range a.decl.Engine.InternalImages {
		names[name] = true
	}
	return names
}

// OutputProcesses reserves every producer, including those on inactive branches.
func (a *AST) OutputProcesses() map[string]bool {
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
	return compile(root, map[string]string{}, nil)
}

const MaxCompiledFile = 2 << 20

// CompileForAuthor validates the same snapshot for preview, conformance and
// optional installation. The CLI supplies the independent table reader's check.
func CompileForAuthor(root *safefs.Root, write bool, checkContract func([]byte) error) (*AST, error) {
	files := map[string]string{}
	a, err := compile(root, files, nil)
	if err != nil {
		return nil, err
	}
	if a.Tables() || a.Delivery() || a.sampleScores {
		if err := checkContract(a.ResultContract()); err != nil {
			return nil, err
		}
	}
	if !write {
		return a, nil
	}
	const schema, lock = "workbench.schema.json", "pack.lock.json"
	for _, name := range []string{schema, lock} {
		if files[name] != "" || a.Entrypoint() == name {
			return nil, fmt.Errorf("%s is a pack input", name)
		}
	}
	if len(a.projection) > MaxCompiledFile || len(a.lock) > MaxCompiledFile {
		return nil, errors.New("compiled pack file exceeds 2 MiB")
	}
	if err := root.WritePair(schema, a.projection, lock, a.lock); err != nil {
		return nil, fmt.Errorf("write compiled pack: %w", err)
	}
	return a, nil
}

func parseDeclaration(b []byte) (*AST, error) {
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
	if coords := a.decl.Engine.Coordinates; coords != nil {
		keys := a.Processes()
		if a.Driver() != "nextflow" || a.Tier() != "standard" || a.ReviewOnly() || len(coords) != len(keys) {
			return nil, errors.New("task_coordinates requires a complete standard Nextflow execution mapping")
		}
		for key := range coords {
			if !keys[key] {
				return nil, fmt.Errorf("unknown task_coordinates key %s", key)
			}
		}
	}
	return a, nil
}

// RegisteredCoordinates reads only the approved declaration when looking for
// reusable site pins. This does not admit the other Pack or remeasure its Git tree.
func RegisteredCoordinates(root *safefs.Root, approved string) map[string]string {
	raw, err := ApprovedLock(root, approved)
	var lock struct{ Files map[string]string }
	if err != nil || json.Unmarshal(raw, &lock) != nil {
		return nil
	}
	b, err := Read(root, "workflow.yaml", MaxCompiledFile)
	if err != nil || Digest(b) != lock.Files["workflow.yaml"] {
		return nil
	}
	a, err := parseDeclaration(b)
	if err != nil {
		return nil
	}
	return a.TaskCoordinates()
}

func compile(root *safefs.Root, files map[string]string, installed []byte) (*AST, error) {
	r := resources{root: root, hashes: files}
	b, e := r.read("workflow.yaml")
	if e != nil {
		return nil, e
	}
	a, e := parseDeclaration(b)
	if e != nil {
		return nil, e
	}
	d := &a.decl
	s := d.Engine.Sheet
	if (d.Engine.Resume != "none" && d.Engine.Driver != d.Engine.Resume) || !safePath(d.Engine.Entrypoint) || d.Tier == "standard" && len(d.Hooks) > 0 {
		return nil, errors.New("invalid engine or qualification tier")
	}
	if dir := d.Upstream.GitRoot; dir != "" {
		if a.Driver() != "nextflow" || !safePath(dir) {
			return nil, errors.New("invalid upstream Git root")
		}
		a.git, e = measureGit(root, dir, d.Engine.Entrypoint, a.Revision())
		if e != nil {
			return nil, errors.New("upstream commit or source tree mismatch")
		}
		files[a.Entrypoint()] = a.git.EntrySHA256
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
	contract := object{"handoffs": []any{}, "tracks": []any{}}
	if e = a.compileDictionary(&r, contract); e != nil {
		return nil, e
	}
	if e = a.compileInputs(&r); e != nil {
		return nil, e
	}
	if e = a.seal(contract, files); e != nil {
		return nil, e
	}
	// Only custom could already have a 1.6 lock for this exact declaration.
	// Reuse the same input snapshot. Never infer approval from a version hint.
	if a.delivery && !a.tables && a.Driver() == "custom" {
		if installed == nil {
			installed, _ = Read(root, "pack.lock.json", MaxCompiledFile)
		}
		if len(installed) != 0 && !bytes.Equal(installed, a.lock) {
			legacy := *a
			legacy.tables = true
			if err := legacy.seal(contract, files); err != nil {
				return nil, err
			}
			if bytes.Equal(installed, legacy.lock) {
				return &legacy, nil
			}
		}
	}
	return a, nil
}

func (a *AST) seal(contract object, files map[string]string) error {
	contract["schema_version"] = a.resultVersion()
	if a.tables {
		a.tableContract(contract)
	}
	var err error
	a.resultContract, err = canonical(contract)
	if err != nil {
		return err
	}
	a.lock, err = canonical(object{"result_contract_sha256": Digest(a.resultContract), "generator": "helixweave-pack-v1", "id": a.ID(), "version": a.Version(), "contract_sha256": Digest(a.projection), "files": files})
	a.lockDigest = Digest(a.lock)
	return err
}

func Timeout(verb string) int {
	return map[string]int{"validate": 10, "plan": 30, "extract": 120, "qc": 300}[verb]
}

type Format struct {
	Media                                       string `json:"media_type"`
	Encoding, Unit, Scaling, Reader, Visibility string
	Entity                                      string `json:"entity_level"`
	BlankIndex                                  bool   `json:"blank_sample_index"`
	SampleFileRole                              string `json:"sample_file_role"`
	ScoreMin                                    string `json:"score_min_param"`
	Columns                                     []struct {
		Name, Type, Unit, Quantity, Numerator, Denominator string
		ScoreMax                                           uint32                                  `json:"score_max"`
		Header                                             *struct{ Prefix, Param, Suffix string } `json:"header_integer"`
	}
}
type Metric struct {
	Role                  string `json:"source_role"`
	Records               string `json:"record_count_role"`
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

// Process and image inventories can carry Git provenance. All three can
// carry table validation and delivery mappings without changing version.
func (a *AST) resultVersion() string {
	switch {
	case len(a.resultIntegers) != 0:
		return "1.9"
	case a.HasProcessInventory():
		return "1.8"
	case a.decl.Engine.InternalImages != nil:
		return "1.10"
	case a.git.Commit != "":
		return "1.7"
	case a.tables && a.delivery:
		return "1.6"
	case a.tables:
		return "1.5"
	case a.delivery:
		return "1.11"
	case a.Driver() == "nextflow":
		return "1.4"
	case a.selection:
		return "1.3"
	case a.FileOutputs():
		return "1.2"
	default:
		return "1.1"
	}
}

func (a *AST) tableContract(contract object) {
	validation := object{"driver": a.Driver(), "validator_id": "helixweave-tables", "validator_version": "1"}
	if a.delivery {
		validation["reference_required"] = a.decl.Reference != nil
	}
	if script, ok := a.scripts["qc"]; ok {
		validation["qc_hook_sha256"] = Digest(script)
	}
	contract["validation"] = validation
}

func (a *AST) compileDictionary(r *resources, contract object) error {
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
	if traced && (!a.FileOutputs() || d.Engine.Resume != "nextflow") || a.FileOutputs() && !traced && d.Engine.Resume != "none" {
		return errors.New("invalid named output driver or resume capability")
	}
	if d.Engine.InternalImages != nil {
		if !traced || d.Tier != "standard" || a.HasProcessInventory() {
			return errors.New("internal_images requires standard Nextflow outputs without processes")
		}
		if len(a.Processes()) > 4096 {
			return errors.New("too many output and internal image bindings")
		}
	}
	a.selection = traced || a.FileOutputs() && d.Reference != nil
	a.resultIntegers = map[string]bool{}
	for _, f := range a.dictionary.Formats {
		if f.BlankIndex && f.Reader != "tsv" || (f.Reader == "bedpe") != (f.ScoreMin != "") {
			return errors.New("invalid indexed table or record format")
		}
		if f.Reader == "bytes" {
			if !a.FileOutputs() || f.Media != "application/octet-stream" || f.Encoding != "identity" || len(f.Columns) != 0 {
				return errors.New("invalid opaque format")
			}
		} else if f.Reader == "bedpe" {
			if !a.FileOutputs() || f.Media != "application/octet-stream" || f.Encoding != "gzip" || len(f.Columns) != 0 {
				return errors.New("invalid BEDPE format")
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
	inventory := a.HasProcessInventory() || d.Engine.InternalImages != nil
	for i, rule := range d.Outputs.Artifacts {
		if traced != (rule.Process != "") {
			return errors.New("each Nextflow output needs a process selector")
		}
		if (rule.RunTag != "" || rule.TaskPath != "") && (!traced || !inventory || rule.Scope != "run") {
			return errors.New("run_tag and task_path require a Nextflow run output with processes or internal_images")
		}
		if rule.PublishedDirectory != "" {
			dir, file, _ := strings.Cut(rule.Glob, "/")
			if d.Engine.InternalImages == nil || !rule.fixed() || rule.Scope != "sample" ||
				dir != rule.PublishedDirectory || strings.Contains(file, "/") || !literalOutput(file) {
				return errors.New("published_directory requires one fixed file directly under the sample directory")
			}
		}
		if rule.TaskPath != "" && (rule.Cardinality == "many" || !literalOutput(rule.TaskPath) || !literalOutput(rule.Glob)) {
			return errors.New("task_path requires a single literal file and destination")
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
		f := a.dictionary.Formats[rule.Profile]
		if rule.ReadGroups != nil && (!rule.fixed() || rule.Scope != "run" || f.Reader != "multiqc" || f.Entity != "sample" || rule.Witness == "") {
			return errors.New("read_groups requires a fixed sample summary with owner evidence")
		}
		if (f.Reader == "matrix") != (rule.Matrix != nil) || (f.Reader == "salmon_quant") != (rule.Mapping != "") {
			return errors.New("format needs matching matrix or mapping declaration")
		}
		if f.Reader == "bedpe" {
			if !rule.fixed() || rule.Scope != "sample" {
				return errors.New("record evidence needs one fixed file per sample")
			}
			a.resultIntegers[f.ScoreMin] = true
		} else if f.Reader != "tsv" && f.Reader != "bytes" {
			if !a.FileOutputs() || f.Encoding != "identity" || f.Media != "text/tab-separated-values" || rule.Cardinality == "many" || strings.Contains(rule.Glob, "*") {
				return errors.New("invalid structured table")
			}
			a.tables, a.selection = true, true
			a.multiQC = a.multiQC || f.Reader == "multiqc"
		}
		a.sampleScores = a.sampleScores || f.SampleFileRole != ""
		seen := map[string]bool{}
		for i, c := range f.Columns {
			a.sampleScores = a.sampleScores || c.ScoreMax != 0
			if c.Header != nil {
				if !f.BlankIndex || i == 0 {
					return errors.New("integer header requires an indexed sample table")
				}
				a.resultIntegers[c.Header.Param] = true
			}
			if seen[c.Name] || strings.ContainsAny(c.Name, "\t\r\n\x00") || f.Reader != "multiqc" && (c.Quantity != "" || c.Numerator != "" || c.Denominator != "") {
				return errors.New("invalid or duplicate column")
			}
			seen[c.Name] = true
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
		if f.BlankIndex != (m.Records != "") {
			return errors.New("indexed counts require record evidence")
		}
		if witness := cmp.Or(m.Records, rule.Witness); witness != "" {
			w, ok := a.Rule(witness)
			if !ok || m.Scope != w.Scope || m.Owner == nil {
				return errors.New("invalid shared owner")
			}
			if m.Records != "" && (a.Format(w.Profile).Reader != "bedpe" || rule.Witness != "" || rule.Scope != "run" ||
				m.Unit != "count" || m.Missing != "required" || *m.Owner != f.Columns[0].Name) {
				return errors.New("invalid sample count evidence")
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
		if f.Reader == "multiqc" && (rule.Witness == "" || m.Owner == nil || *m.Owner != "Sample" || m.Scope != "sample") {
			return errors.New("MultiQC needs an independent sample source")
		}
		if !slices.Contains(names, m.Value) || (m.Scope == "run") != (m.Owner == nil) || m.Owner != nil && !slices.Contains(names, *m.Owner) {
			return errors.New("unknown metric column")
		}
	}
	rolesOut, formatsOut := object{}, object{}
	a.publicRoles = []string{}
	raw := asObject(v)
	for _, r := range d.Outputs.Artifacts {
		f := a.dictionary.Formats[r.Profile]
		if f.Visibility != "public" {
			continue
		}
		a.publicRoles = append(a.publicRoles, r.Role)
		role := object{"scope": r.Scope, "cardinality": r.Cardinality, "format_profile": r.Profile, "artifact_role": nil}
		if r.Class != "" {
			role["artifact_role"] = r.Class
		}
		if r.Inventory != "" {
			role["inventory_id"] = r.Inventory
		}
		if r.OutputType != "" {
			role["manifest_output_type"] = r.OutputType
		}
		if a.FileOutputs() {
			role["glob"] = r.Glob
			if traced {
				role["process"] = r.Process
				if r.PublishedDirectory != "" {
					role["published_directory"] = r.PublishedDirectory
				}
				if r.RunTag != "" {
					role["run_tag"] = r.RunTag
				}
				if r.TaskPath != "" {
					role["task_path"] = r.TaskPath
				}
			}
			if when := r.condition(); when != nil {
				a.conditions = append(a.conditions, when)
				if r.ReadGroups != nil {
					role["read_groups"] = r.ReadGroups
				} else {
					role["when_config"] = when
				}
			}
			if r.Matrix != nil {
				role["matrix"] = r.Matrix
				if q, ok := r.Matrix["quant_role"].(string); ok {
					qr, found := a.Rule(q)
					entity := f.Entity
					if r.Matrix["sum_by_gene"] == true {
						entity = "transcript"
					}
					if !found || a.Format(qr.Profile).Reader != "salmon_quant" || a.Format(qr.Profile).Entity != entity {
						return errors.New("invalid matrix quantification source")
					}
				}
			}
			if r.Mapping != "" {
				link, ok := a.Rule(r.Mapping)
				if !ok || a.Format(link.Profile).Reader != "tx2gene" || !link.fixed() {
					return errors.New("invalid quantification mapping")
				}
				role["tx2gene_role"] = r.Mapping
			}
			if r.Witness != "" {
				witness, ok := a.Rule(r.Witness)
				if !ok || !witness.fixed() || shared[r.Role][0] == "" || witness.Scope == "run" || r.Scope != "run" || (f.Reader != "multiqc" && (witness.Profile != r.Profile || f.Reader != "tsv")) {
					return errors.New("invalid owner evidence role")
				}
				role["owner_evidence_role"] = r.Witness
			}
		}
		rolesOut[r.Role] = role
		formatsOut[r.Profile] = asObject(raw["formats"])[r.Profile]
	}
	contract["roles"], contract["formats"], contract["metrics"] = rolesOut, formatsOut, raw["metrics"]
	if a.FileOutputs() {
		contract["required_anchors"] = d.Outputs.Anchors
	}
	if e := a.compileDelivery(contract); e != nil {
		return e
	}
	if a.tables && a.Driver() == "snakemake" {
		return errors.New("structured tables and mapped delivery require custom or Nextflow, Snakemake supports artifact_role alone on byte outputs")
	}
	if a.git.Commit != "" {
		contract["source"] = object{"commit": a.git.Commit, "entry_sha256": a.git.EntrySHA256}
	}
	if processes := d.Engine.Processes; processes != nil {
		outputs := a.OutputProcesses()
		if !traced || len(outputs) == 0 {
			return errors.New("process inventory requires Nextflow outputs")
		}
		for name, mode := range processes {
			if (mode == "output") != outputs[name] {
				return fmt.Errorf("process %s conflicts with output rules", name)
			}
			if when := asObject(asObject(mode)["when_config"]); when != nil {
				a.conditions = append(a.conditions, when)
			}
			delete(outputs, name)
		}
		if len(outputs) != 0 {
			return errors.New("output process outside process inventory")
		}
		contract["processes"] = processes
	} else if d.Engine.InternalImages != nil {
		contract["internal_images"] = d.Engine.InternalImages
	}
	if len(a.resultIntegers) != 0 && (!a.tables || !a.delivery || a.git.Commit != "" || inventory) {
		return errors.New("record counts require a delivery contract")
	}
	return nil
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
	if ref := a.decl.Reference; ref != nil {
		if len(reference) != len(ref.Bind)+len(ref.Flags) {
			return nil, errors.New("reference slots differ")
		}
		for slot, key := range ref.Bind {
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
		for field, flag := range ref.Flags {
			value, err := flag.resolve(reference[field])
			if err != nil {
				return nil, err
			}
			result[flag.Param] = value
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
