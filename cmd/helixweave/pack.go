package main

import (
	"bytes"
	"context"
	"encoding/json"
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
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

func openReference(dir string) (*safefs.Root, error) {
	absolute, e := filepath.Abs(dir)
	if e != nil {
		return nil, e
	}
	return safefs.Open(safefs.Reference, absolute, safefs.Options{})
}
func packCommand(args []string) (any, error) {
	if len(args) < 2 {
		return nil, errors.New("expected pack compile or conformance and a directory")
	}
	dir := args[1]
	root, e := openReference(dir)
	if e != nil {
		return nil, e
	}
	defer func() { _ = root.Close() }()
	a, e := pack.Compile(root)
	if e != nil {
		return nil, e
	}
	if args[0] == "compile" && len(args) == 2 {
		return map[string]any{"ok": true, "pack_id": a.ID(), "lock": json.RawMessage(a.Lock()), "workbench_schema": json.RawMessage(a.Projection()), "result_contract": json.RawMessage(a.ResultContract())}, nil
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

type fixtureOutput struct {
	Output     string `json:"output"`
	Role       string `json:"role"`
	ArtifactID string `json:"artifact_id"`
	Golden     string `json:"golden"`
}
type fixtureCase struct {
	ID           string            `json:"case_id"`
	Inputs       any               `json:"inputs"`
	Reference    *pack.Reference   `json:"reference"`
	References   []*pack.Reference `json:"references"`
	SheetSHA     string            `json:"samplesheet_sha256"`
	PlanFiles    pack.PlanFiles    `json:"plan_files"`
	EngineParams map[string]any    `json:"engine_params"`
	Expected     string            `json:"expected"`
	ExpectedCode string            `json:"issue_code"`
	Engine       *struct {
		fixtureOutput
		Outputs []fixtureOutput `json:"outputs"`
	} `json:"engine"`
	Results    map[string]any `json:"results"`
	Inventory  string         `json:"inventory"`
	Generation string         `json:"generation"`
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

func fixtureSite(a *pack.AST) (hook.Site, error) {
	site := hook.Site{Processes: proctree.Config{AllowSubreaper: true}, Interpreters: map[string]hook.Interpreter{}}
	aliases := map[string]string{"python": "/usr/bin/python3", "r": "/usr/lib/R/bin/exec/R", "sh": "/usr/bin/dash"}
	langs := map[string]bool{}
	if a.Driver() == "custom" {
		langs["python"] = true
	}
	for _, verb := range []string{"validate", "plan", "extract", "qc"} {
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
		data, e := pack.Read(root, file.name, 2<<20)
		if e != nil || !bytes.Equal(data, file.expected) {
			err := fmt.Errorf("%s differs", file.name)
			add("locked-compile", "fail", err)
			return report, err
		}
	}
	add("locked-compile", "pass", nil)
	var cases []fixtureCase
	b, e := pack.Read(fr, "conformance.json", 2<<20)
	if e == nil {
		_, e = pack.JSON(b)
	}
	if e == nil {
		dec := json.NewDecoder(bytes.NewReader(b))
		dec.UseNumber()
		dec.DisallowUnknownFields()
		e = dec.Decode(&cases)
	}
	if e != nil || len(cases) == 0 || len(cases) > 128 {
		e = errors.New("invalid conformance fixtures")
		add("fixtures", "fail", e)
		return report, e
	}
	site, e := fixtureSite(a)
	if e != nil || siteID != "local-fixture" {
		e = errors.New("requested site unavailable")
		add("site", "unverified", e)
		return report, e
	}
	seen := map[string]bool{}
	verified := map[string]bool{}
	for _, c := range cases {
		if seen[c.ID] || c.ID == "" {
			e = errors.New("duplicate or missing case identity")
		} else if inputsOnly && (c.Engine != nil || c.Inventory != "") {
			e = errors.New("expected only input fixtures")
		} else {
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
	if !inputsOnly && report.OK && !verified["qc"] {
		add("publication", "unverified", errors.New("no passing engine result fixture"))
	}
	if !report.OK {
		return report, errors.New("conformance failed")
	}
	return report, nil
}
func runFixture(root, fr *safefs.Root, a *pack.AST, site hook.Site, c fixtureCase, verified map[string]bool) error {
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
	_, _, hasPlan := a.Hook("plan")
	if hasPlan || c.Engine != nil {
		prepared, e = site.Plan(ctx, a, call)
		if e != nil {
			return e
		}
	}
	var plan bundle.OutputPlan
	if c.Engine != nil || hasPlan {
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
	if a.Driver() != "custom" {
		return errors.New("fixture site requires custom driver")
	}
	script, e := pack.Read(root, a.Entrypoint(), 2<<20)
	if e != nil {
		return e
	}
	sheet, ok := prepared.Files[c.PlanFiles.SampleSheet]
	if !ok {
		return errors.New("missing engine sample sheet")
	}
	files, e := site.Fixture(ctx, script, a.Revision(), sheet, prepared.Files, a.FileOutputs())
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
	call.Receipt = pack.Digest(append([]byte(a.Revision()), sheet...))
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
		gold, e := pack.Read(fr, output.Golden, 16<<20)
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
		obs, err := lifecycle.Observe(ctx, a, site, call, plan, lifecycle.Publication{Run: "fixture", Attempt: "attempt"}, nil)
		if err != nil {
			return fmt.Errorf("%s: %w", obs.Phase, err)
		}
		for verb, actual := range map[string]any{"extract": obs.Extract, "qc": obs.QC} {
			if !pack.EqualJSON(actual, c.Results[verb]) {
				return fmt.Errorf("%s result differs from golden", verb)
			}
			verified[verb] = true
		}
	}
	return nil
}
