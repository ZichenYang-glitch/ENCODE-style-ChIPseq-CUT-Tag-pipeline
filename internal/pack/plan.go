package pack

import (
	"bytes"
	"encoding/json"
	"errors"
	"strings"
)

// PlanFiles names the engine inputs selected by the site for this command.
// Empty paths omit the corresponding file. A Hook cannot introduce other files.
type PlanFiles struct {
	Parameters  string `json:"parameters"`
	SampleSheet string `json:"samplesheet"`
}

func (layout PlanFiles) ForDriver(driver string) PlanFiles {
	if layout == (PlanFiles{}) {
		layout.SampleSheet = "plan/samples.tsv"
		if driver != "custom" {
			layout.Parameters = "plan/params.json"
		}
	}
	return layout
}

// ValidPlanMember is shared by preflight and the local materializer.
// The runner owns the envelope and its generated Nextflow configuration.
func ValidPlanMember(name string) bool {
	return len(name) <= 96 && ident.MatchString(name) && name != "envelope" && name != "nextflow.config"
}

// CheckPlanLayout rejects missing delivery channels before a hook can run.
// Confirmation placeholders never stand in for real engine inputs.
func (a *AST) CheckPlanLayout(layout PlanFiles, engine map[string]any) error {
	for _, name := range []string{layout.Parameters, layout.SampleSheet} {
		if name == "" {
			continue
		}
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || !ValidPlanMember(member) || layout.Parameters == layout.SampleSheet {
			return errors.New("invalid site plan file")
		}
	}
	if a.Driver() == "nextflow" && (layout.Parameters == "" || layout.SampleSheet == "") {
		return errors.New("missing stable Nextflow parameter file or sample sheet")
	}
	if a.Driver() == "snakemake" && a.FileOutputs() && layout.Parameters == "" {
		return errors.New("missing Snakemake config file")
	}
	if (a.decl.Reference != nil || len(engine) > 0) && layout.Parameters == "" {
		return errors.New("reference parameters require an approved parameter file")
	}
	for key := range a.preview {
		if engine[key] == nil {
			return errors.New("missing native engine input")
		}
	}
	if len(a.decl.Engine.Sheet.Paths) > 0 && layout.SampleSheet == "" {
		return errors.New("missing sample sheet for read bindings")
	}
	if input, ok := engine["input"]; ok && (layout.SampleSheet == "" || input != layout.SampleSheet) {
		return errors.New("unbound engine sample sheet")
	}
	if out, ok := engine["outdir"]; ok && a.FileOutputs() && out != "results" {
		return errors.New("unbound engine output directory")
	}
	return nil
}

// planInputs derives the native values once for both rendering and verification.
// Parameters validates the submitted rows before renderRows checks the native schema.
func (a *AST) planInputs(layout PlanFiles, inputs any, reference, engine map[string]any) (object, []byte, error) {
	if err := a.CheckPlanLayout(layout, engine); err != nil {
		return nil, nil, err
	}
	params, err := a.Parameters(inputs, reference, engine)
	if err != nil {
		return nil, nil, err
	}
	if layout.Parameters == "" {
		// The legacy sheet-only command can rely on Pack constants, but
		// cannot convey any choice made by the user (including defaults).
		for key := range params {
			if _, fixed := a.decl.Schema.Locked[key]; !fixed {
				return nil, nil, errors.New("configurable inputs require an approved parameter file")
			}
		}
	}
	var sheet []byte
	if layout.SampleSheet != "" {
		sheet, err = a.renderRows(asArray(asObject(inputs)["samples"]))
	}
	return params, sheet, err
}

func (layout PlanFiles) checkFiles(files map[string][]byte) error {
	expected := 0
	for _, name := range []string{layout.Parameters, layout.SampleSheet} {
		if name == "" {
			continue
		}
		expected++
		if data, ok := files[name]; !ok || len(data) > 2<<20 {
			return errors.New("missing approved engine input")
		}
	}
	if len(files) != expected {
		return errors.New("unapproved engine input")
	}
	return nil
}

// RenderPlan supplies the declared engine inputs when a Pack has no plan hook.
func (a *AST) RenderPlan(layout PlanFiles, inputs any, reference, engine map[string]any) (map[string][]byte, []string, error) {
	params, sheet, err := a.planInputs(layout, inputs, reference, engine)
	if err != nil {
		return nil, nil, err
	}
	files := map[string][]byte{}
	if layout.Parameters != "" {
		files[layout.Parameters], err = json.Marshal(params)
		if err != nil {
			return nil, nil, err
		}
	}
	if layout.SampleSheet != "" {
		files[layout.SampleSheet] = sheet
	}
	if err := layout.checkFiles(files); err != nil {
		return nil, nil, err
	}
	return files, a.Anchors(), nil
}

// CheckPlanFiles checks Hook output and persisted plans against admitted values.
func (a *AST) CheckPlanFiles(layout PlanFiles, inputs any, reference, engine map[string]any, files map[string][]byte) error {
	if err := layout.checkFiles(files); err != nil {
		return err
	}
	params, sheet, err := a.planInputs(layout, inputs, reference, engine)
	if err != nil {
		return err
	}
	if layout.Parameters != "" {
		value, err := JSON(files[layout.Parameters])
		if err != nil || !EqualJSON(value, params) {
			return errors.New("plan parameters differ from admitted inputs")
		}
	}
	if layout.SampleSheet != "" && !bytes.Equal(sheet, files[layout.SampleSheet]) {
		return errors.New("planned sample sheet differs from admitted rows")
	}
	return nil
}
