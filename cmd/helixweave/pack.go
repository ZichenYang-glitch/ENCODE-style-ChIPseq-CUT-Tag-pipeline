package main

import (
	"bytes"
	"context"
	"encoding/json"
	"encoding/json/jsontext"
	jsonv2 "encoding/json/v2"
	"errors"
	"flag"
	"fmt"
	"io"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

func openReference(dir string) (*safefs.Root, error) {
	return openRoot(dir, safefs.Reference)
}
func openRoot(dir string, role safefs.Role) (*safefs.Root, error) {
	absolute, e := filepath.Abs(dir)
	if e != nil {
		return nil, e
	}
	return safefs.Open(role, absolute, safefs.Options{})
}
func packCommand(args []string) (any, error) {
	if len(args) > 0 && args[0] == "reference" && (len(args) < 2 || args[1] == "" || strings.HasPrefix(args[1], "-")) {
		return nil, errReferenceUsage
	}
	if len(args) < 2 {
		return nil, errors.New("expected pack compile or conformance and a directory")
	}
	dir := args[1]
	role := safefs.Reference
	write := args[0] == "compile" && len(args) > 2
	if write {
		if len(args) != 3 || args[2] != "--write" {
			return nil, errors.New("expected pack compile <pack-dir> [--write]")
		}
		role = safefs.Work
	}
	root, e := openRoot(dir, role)
	if e != nil {
		return nil, e
	}
	defer func() { _ = root.Close() }()
	a, e := pack.CompileForAuthor(root, write, bundle.CheckContract)
	if e != nil {
		return nil, e
	}
	if args[0] == "reference" {
		return prepareReference(a, args[2:])
	}
	if args[0] == "compile" {
		return map[string]any{"ok": true, "pack_id": a.ID(), "lock": json.RawMessage(a.Lock()), "workbench_schema": json.RawMessage(a.Projection()), "parameter_catalog": a.ParameterCatalog(), "result_contract": json.RawMessage(a.ResultContract())}, nil
	}
	if args[0] != "conformance" {
		return nil, errors.New("unknown pack command")
	}
	flags := flag.NewFlagSet("conformance", flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	fixtures := flags.String("fixtures", filepath.Join(dir, "fixtures"), "fixture directory")
	site := flags.String("site", "local-fixture", "site name")
	inputsOnly := flags.Bool("inputs-only", false, "check input fixtures without qualifying publication")
	if e = flags.Parse(args[2:]); e != nil || flags.NArg() != 0 {
		return nil, errors.New("invalid conformance arguments")
	}
	fr, e := openReference(*fixtures)
	if e != nil {
		return nil, e
	}
	defer func() { _ = fr.Close() }()
	return conformance(root, fr, a, *site, *inputsOnly)
}

var errReferenceUsage = errors.New("use pack reference DIR --reference-root DIR --name ID --version ID --assembly LABEL --file {slot}={relative-path} ... [--metadata {field}={value} ...]")

func prepareReference(a *pack.AST, args []string) (any, error) {
	flags := flag.NewFlagSet("pack reference", flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	options := map[string]string{}
	assignments := map[string]map[string]string{"file": {}, "metadata": {}}
	var problem error
	for _, option := range []string{"reference-root", "name", "version", "assembly", "file", "metadata"} {
		flags.Func(option, "one value per key", func(value string) error {
			key, dst := option, options
			if group := assignments[option]; group != nil {
				key, value, _ = strings.Cut(value, "=")
				dst = group
			}
			if key == "" || value == "" || dst[key] != "" {
				problem = fmt.Errorf("missing or duplicate value for --%s", option)
				return problem
			}
			dst[key] = value
			return nil
		})
	}
	if flags.Parse(args) != nil || flags.NArg() != 0 {
		if problem != nil {
			return nil, problem
		}
		return nil, errReferenceUsage
	}
	if options["reference-root"] == "" {
		return nil, errors.New("provide --reference-root")
	}
	root, err := openReference(options["reference-root"])
	if err != nil {
		return nil, errors.New("cannot open --reference-root, check the directory and read permissions")
	}
	defer func() { _ = root.Close() }()
	ref, err := a.PrepareReference(root, options["name"], options["version"], options["assembly"], assignments["file"], assignments["metadata"])
	if err != nil {
		return nil, err
	}
	// Match the site template without changing persisted Reference snapshots.
	return map[string]any{
		"name": ref.Name, "version": ref.Version, "assembly": ref.Assembly,
		"contract": ref.Contract, "members": ref.Members, "closure_sha256": ref.ClosureSHA256,
	}, nil
}

type fixtureOutput struct {
	Output     string `json:"output"`
	Role       string `json:"role"`
	ArtifactID string `json:"artifact_id"`
	Golden     string `json:"golden"`
}
type fixtureEngine struct {
	fixtureOutput
	Outputs   []fixtureOutput          `json:"outputs"`
	Nextflow  *runner.FixtureRecording `json:"nextflow"`
	Recording *runner.FixtureRecording `json:"recording"`
}
type fixturePublication struct {
	Engine  *fixtureEngine `json:"engine"`
	Results map[string]any `json:"results"`
}
type fixtureCase struct {
	fixturePublication
	ID           string            `json:"case_id"`
	Inputs       any               `json:"inputs"`
	Reference    *pack.Reference   `json:"reference"`
	References   []*pack.Reference `json:"references"`
	SheetSHA     string            `json:"samplesheet_sha256"`
	PlanFiles    pack.PlanFiles    `json:"plan_files"`
	EngineParams map[string]any    `json:"engine_params"`
	Expected     string            `json:"expected"`
	ExpectedCode string            `json:"issue_code"`
	Publication  string            `json:"publication"`
	Inventory    string            `json:"inventory"`
	Generation   string            `json:"generation"`
}
type caseResult struct {
	ID     string   `json:"case_id"`
	Status string   `json:"status"`
	Issues []string `json:"issues"`
}
type suiteReport struct {
	Pack     string       `json:"pack_id"`
	Contract string       `json:"contract_sha256"`
	OK       bool         `json:"ok"`
	Cases    []caseResult `json:"cases"`
}

// Preserve exact decimals in inputs, engine parameters and expected results.
var manifestNumbers = jsonv2.UnmarshalFromFunc(func(d *jsontext.Decoder, v *any) error {
	if d.PeekKind() == '0' {
		*v = json.Number("")
	}
	return errors.ErrUnsupported // Continue decoding into the selected type.
})

func readFixtureJSON(root *safefs.Root, name string, dst any) error {
	raw, err := pack.Read(root, name, 2<<20)
	if err != nil {
		return err
	}
	return decodeManifest(raw, dst)
}

func decodeManifest(raw []byte, dst any) error {
	_, err := parseManifest(raw, dst)
	return err
}

// Keep the lossless representation for tools that edit one field in place.
func parseManifest(raw []byte, dst any, extra ...*jsonv2.Unmarshalers) (any, error) {
	doc, err := pack.JSON(raw)
	if err != nil {
		return nil, err
	}
	// Keep existing spellings (e.g. reference.name and reference.Name).
	// v2 rejects a second match for the same struct field before merging
	// values. Map keys retain their original, case-sensitive identities.
	return doc, jsonv2.Unmarshal(raw, dst, jsonv2.RejectUnknownMembers(true),
		jsonv2.MatchCaseInsensitiveNames(true), json.MatchCaseSensitiveDelimiter(true),
		json.FormatDurationAsNano(true), jsonv2.WithUnmarshalers(jsonv2.JoinUnmarshalers(append(extra, manifestNumbers)...)))
}

// Keep the input cases usable on their own. An external result set extends
// one positive case, never overrides inline engine observations.
func (c *fixtureCase) loadPublication(fr *safefs.Root, driver string, inputsOnly bool) error {
	if inputsOnly && (c.Engine != nil || c.Inventory != "") {
		return errors.New("expected only input fixtures")
	}
	if c.Publication == "" {
		if c.Engine != nil && c.Engine.Recording != nil {
			return errors.New("recording requires external publication")
		}
		return nil
	}
	if c.Expected != "pass" || c.Inventory != "" || c.Engine != nil || c.Results != nil {
		return errors.New("invalid publication fixture reference")
	}
	if inputsOnly {
		return nil
	}
	if readFixtureJSON(fr, c.Publication, &c.fixturePublication) != nil || c.Engine == nil {
		return errors.New("missing or invalid publication fixture")
	}
	if driver == "nextflow" && c.Engine.Recording != nil ||
		driver != "nextflow" && (c.Engine.Recording == nil || c.Engine.Nextflow != nil) {
		return errors.New("invalid publication fixture reference")
	}
	return nil
}

var fixtureVerbs = []string{"validate", "plan", "extract", "qc"}

func fixtureSite(a *pack.AST) (hook.Site, error) {
	return fixtureInterpreters(a, a.Driver() == "custom")
}

func fixtureInterpreters(a *pack.AST, runCustom bool) (hook.Site, error) {
	site := hook.Site{Processes: proctree.Config{AllowSubreaper: true}, Interpreters: map[string]hook.Interpreter{}}
	aliases := map[string]string{"python": "/usr/bin/python3", "r": "/usr/lib/R/bin/exec/R", "sh": "/usr/bin/dash"}
	langs := map[string]bool{}
	if runCustom {
		langs["python"] = true
	}
	for _, verb := range fixtureVerbs {
		h, _, ok := a.Hook(verb)
		if ok {
			langs[h.Interpreter] = true
		}
	}
	for lang := range langs {
		p, e := filepath.EvalSymlinks(aliases[lang])
		if e != nil {
			return site, errors.New("site interpreter unavailable")
		}
		b, e := os.ReadFile(p)
		if e != nil {
			return site, e
		}
		site.Interpreters[lang] = hook.Interpreter{Path: p, SHA256: pack.Digest(b)}
	}
	return site, nil
}
func conformance(root, fr *safefs.Root, a *pack.AST, siteID string, inputsOnly bool) (suiteReport, error) {
	report := suiteReport{Pack: a.ID(), Contract: pack.Digest(a.Projection()), OK: true}
	add := func(id, status string, e error) {
		r := caseResult{ID: id, Status: status, Issues: []string{}}
		if e != nil {
			msg := e.Error()
			var pathErr *os.PathError
			if errors.As(e, &pathErr) {
				msg = "fixture file unavailable"
			}
			r.Issues = append(r.Issues, msg)
			report.OK = false
		}
		report.Cases = append(report.Cases, r)
	}
	for _, file := range []struct {
		name     string
		expected []byte
	}{{"pack.lock.json", a.Lock()}, {"workbench.schema.json", a.Projection()}} {
		data, e := pack.Read(root, file.name, pack.MaxCompiledFile)
		if e != nil || !bytes.Equal(data, file.expected) {
			err := fmt.Errorf("%s differs", file.name)
			add("locked-compile", "fail", err)
			return report, err
		}
	}
	add("locked-compile", "pass", nil)
	var cases []fixtureCase
	e := readFixtureJSON(fr, "conformance.json", &cases)
	if e != nil || len(cases) == 0 || len(cases) > 128 {
		e = errors.New("invalid conformance fixtures")
		add("fixtures", "fail", e)
		return report, e
	}
	// File recordings do not execute the custom entrypoint.
	inline := a.Driver() == "custom" && slices.ContainsFunc(cases, func(c fixtureCase) bool { return c.Engine != nil })
	site, e := fixtureInterpreters(a, inline)
	if e != nil || siteID != "local-fixture" {
		e = errors.New("requested site unavailable")
		add("site", "unverified", e)
		return report, e
	}
	reservePublication := a.Driver() == "nextflow" || slices.ContainsFunc(cases, func(c fixtureCase) bool { return c.Publication != "" })
	seen := map[string]bool{}
	verified := map[string]bool{}
	for _, c := range cases {
		if seen[c.ID] || c.ID == "" || reservePublication && c.ID == "publication" {
			e = errors.New("duplicate, missing or reserved case identity")
		} else if e = c.loadPublication(fr, a.Driver(), inputsOnly); e == nil {
			e = runFixture(root, fr, a, site, c, verified)
		}
		seen[c.ID] = true
		if e != nil {
			add(c.ID, "fail", e)
		} else {
			add(c.ID, "pass", nil)
		}
	}
	for _, v := range []string{"validate", "plan"} {
		if _, _, ok := a.Hook(v); ok && !verified[v] {
			add(v, "fail", errors.New("declared verb lacks passing result fixture"))
		}
	}
	if !inputsOnly {
		if !verified["qc"] && (report.OK || a.Driver() == "nextflow") {
			add("publication", "unverified", errors.New("no passing engine result fixture"))
		} else if report.OK && (a.Driver() == "nextflow" || verified["recording"]) {
			add("publication", "pass", nil)
		}
	}
	if !report.OK {
		return report, errors.New("conformance failed")
	}
	return report, nil
}
func runFixture(root, fr *safefs.Root, a *pack.AST, site hook.Site, c fixtureCase, verified map[string]bool) error {
	for verb := range c.Results {
		if !slices.Contains(fixtureVerbs, verb) {
			return errors.New("unknown fixture result verb")
		}
	}
	if c.Inventory != "" {
		b, e := pack.Read(fr, c.Inventory, track.MaxInventory)
		if e != nil {
			return e
		}
		_, e = track.Parse(bytes.NewReader(b), c.Generation)
		return e
	}
	if !slices.Contains([]string{"pass", "schema-reject", "hook-reject"}, c.Expected) {
		return errors.New("invalid expected outcome")
	}
	confirmed, e := a.AdmitFixture(fr, c.Reference, c.References, c.Inputs, c.EngineParams)
	if c.Expected == "schema-reject" {
		if e == nil {
			return errors.New("invalid inputs accepted")
		}
		return nil
	}
	if e != nil {
		return e
	}
	sheet, slots := confirmed.Sheet, confirmed.Slots
	again, e := a.SampleSheet(confirmed.Inputs)
	if e != nil || !bytes.Equal(sheet, again) || c.SheetSHA != "" && c.SheetSHA != pack.Digest(sheet) {
		return errors.New("sample sheet differs")
	}
	dir, e := os.MkdirTemp("", "conformance-")
	if e != nil {
		return e
	}
	defer func() { _ = os.RemoveAll(dir) }()
	work, e := safefs.Open(safefs.Work, dir, safefs.Options{TemporaryCI: true})
	if e != nil {
		return e
	}
	defer func() { _ = work.Close() }()
	if c.Engine != nil {
		c.PlanFiles = c.PlanFiles.ForDriver(a.Driver())
	}
	call := hook.Call{Inputs: confirmed.Inputs, Reference: slots, PlanFiles: c.PlanFiles, Engine: c.EngineParams, Argv: []string{"python3", a.Entrypoint()}, Root: work}
	if a.Driver() == "nextflow" {
		call.Argv[0] = "nextflow"
	}
	ctx := context.Background()
	if _, _, ok := a.Hook("validate"); ok {
		const v = "validate"
		call.Verb = v
		call.FileRequest = false
		call.FileResponse = false
		first, e := site.Run(ctx, a, call)
		if c.Expected == "hook-reject" {
			for _, i := range first.Issues {
				if e != nil && e.Error() == "HOOK_REJECTED" && i.Code == c.ExpectedCode && i.Severity == "error" {
					return nil
				}
			}
			return errors.New("missing expected scientific rejection")
		}
		if e != nil {
			return fmt.Errorf("%s: %w", v, e)
		}
		if !pack.EqualJSON(first.Object, c.Results[v]) {
			return fmt.Errorf("%s result differs from golden", v)
		}
		call.FileRequest = true
		call.FileResponse = true
		second, e := site.Run(ctx, a, call)
		if e != nil {
			return fmt.Errorf("%s file transport: %w", v, e)
		}
		if !maps.EqualFunc(first.Files, second.Files, bytes.Equal) || !pack.EqualJSON(first.Object, second.Object) {
			return fmt.Errorf("%s replay differs", v)
		}
		if c.Engine == nil {
			if norm, ok := first.Object["normalized_inputs"]; ok {
				if _, e = a.Parameters(norm, slots, c.EngineParams); e != nil {
					return e
				}
				_, e = a.SampleSheet(norm)
				if e != nil {
					return e
				}
				call.Inputs = norm
			}
		}
		verified[v] = true
	}
	if c.Expected != "pass" {
		return errors.New("expected rejection was absent")
	}
	var prepared hook.Result
	var plan bundle.OutputPlan
	_, _, hasPlan := a.Hook("plan")
	if hasPlan || c.Engine != nil {
		prepared, e = site.Plan(ctx, a, call)
		if e != nil {
			return e
		}
		// Exercise built-in determinism here. Site.Plan already replays external plans.
		if !hasPlan {
			again, err := site.Plan(ctx, a, call)
			if err != nil || !maps.EqualFunc(prepared.Files, again.Files, bytes.Equal) {
				return errors.New("plan replay differs")
			}
		}
		samples, e := a.PlanDocument(call.Inputs, confirmed.References, prepared.Object["members"])
		if e != nil {
			return e
		}
		plan, e = bundle.Plan(a.ResultContract(), samples)
		if e != nil {
			return e
		}
		if hasPlan {
			if !pack.EqualJSON(prepared.Object, c.Results["plan"]) {
				return errors.New("plan result differs from golden")
			}
			verified["plan"] = true
		}
	}
	if c.Engine == nil {
		if c.Results["qc"] != nil || c.Results["extract"] != nil {
			return errors.New("result lacks engine evidence")
		}
		return nil
	}
	sheet, ok := prepared.Files[c.PlanFiles.SampleSheet]
	if !ok {
		return errors.New("missing engine sample sheet")
	}
	p := lifecycle.Publication{Run: "fixture", Attempt: "attempt"}
	var files map[string][]byte
	switch {
	case c.Engine.Recording != nil && a.FileOutputs():
		recording := c.Engine.Recording
		digest, err := confirmed.RecordingDigest(a, c.ID, prepared.Files, prepared.Object["members"])
		if err != nil {
			return err
		}
		files, e = recording.ReplayFiles(fr, digest, a.Driver())
		p.Attempt, call.Receipt = recording.Attempt, recording.Receipt
	case a.Driver() == "custom" && c.Engine.Recording == nil:
		if c.Engine.Nextflow != nil {
			return errors.New("unexpected Nextflow recording")
		}
		script, err := pack.Read(root, a.Entrypoint(), 2<<20)
		if err != nil {
			return err
		}
		files, e = site.Fixture(ctx, script, a.Revision(), sheet, prepared.Files, a.FileOutputs())
		call.Receipt = pack.Digest(append([]byte(a.Revision()), sheet...))
	case a.Driver() == "nextflow":
		recording := c.Engine.Nextflow
		if recording == nil || !a.FileOutputs() {
			return errors.New("missing Nextflow task evidence")
		}
		digest, err := confirmed.RecordingDigest(a, c.ID, prepared.Files, prepared.Object["members"])
		if err != nil {
			return err
		}
		files, e = recording.Replay(fr, digest, a.Processes(), lifecycle.TaskPlan(a.GitSource(), plan))
		p.Attempt, call.Receipt = recording.Attempt, recording.Receipt
	default:
		return errors.New("unsupported fixture driver")
	}
	if e != nil {
		return e
	}
	outputs := c.Engine.Outputs
	if a.FileOutputs() {
		var names []string
		for filename := range files {
			name, ok := strings.CutPrefix(filename, "results/")
			if !ok {
				return bundle.ErrInventory
			}
			names = append(names, name)
		}
		call.Sources, e = lifecycle.ExpectedSources(plan, names)
		if e != nil {
			return e
		}
		if c.Engine.fixtureOutput != (fixtureOutput{}) || len(outputs) != len(call.Sources) {
			return errors.New("incomplete fixture inventory")
		}
	} else {
		source, ok := a.DefaultSource(c.Engine.Output)
		if !ok || outputs != nil {
			return errors.New("invalid default source")
		}
		outputs = []fixtureOutput{c.Engine.fixtureOutput}
		call.Sources = []hook.Source{source}
	}
	for i, output := range outputs {
		s := &call.Sources[i]
		if output.Output != s.Path || output.Role != s.Role || output.ArtifactID != s.ID {
			return errors.New("fixture differs from admitted engine output")
		}
		name := "stdout"
		if a.FileOutputs() {
			name = "results/" + s.Path
		}
		out, ok := files[name]
		if (c.Engine.Nextflow != nil || c.Engine.Recording != nil) && !strings.HasPrefix(output.Golden, "golden/") {
			return errors.New("expected independent golden file")
		}
		gold, e := pack.Read(fr, output.Golden, min(16<<20, int64(len(out))))
		if !ok || e != nil || !bytes.Equal(out, gold) {
			return errors.New("engine bytes differ from golden")
		}
		if base := filepath.Dir(s.Path); base != "." {
			if e = work.EnsureDir(base); e != nil {
				return e
			}
		}
		if e = work.Write(s.Path, bytes.NewReader(out), false); e != nil {
			return e
		}
		s.Size, s.SHA = int64(len(out)), pack.Digest(out)
	}
	for _, transport := range []bool{false, true} {
		call.FileRequest, call.FileResponse = transport, transport
		obs, err := lifecycle.Observe(ctx, a, site, call, plan, p, nil)
		if err != nil {
			return fmt.Errorf("%s: %w", obs.Phase, err)
		}
		if len(obs.Tracks) > 0 {
			budget := track.Budget{Tracks: 4096, Seconds: 30, Bytes: 256 << 20}
			raw, _, err := budget.Freeze(ctx, "fixture", obs.Tracks, work.Read)
			if err != nil {
				return err
			}
			doc, _ := json.Marshal(map[string]any{"schema_version": "1.0", "tracks": raw})
			if _, err = track.Parse(bytes.NewReader(doc), "fixture"); err != nil {
				return err
			}
		}
		for verb, actual := range map[string]any{"extract": obs.Extract, "qc": obs.QC} {
			if !pack.EqualJSON(actual, c.Results[verb]) {
				return fmt.Errorf("%s result differs from golden", verb)
			}
		}
	}
	verified["extract"], verified["qc"] = true, true
	if c.Engine.Recording != nil {
		verified["recording"] = true
	}
	return nil
}
