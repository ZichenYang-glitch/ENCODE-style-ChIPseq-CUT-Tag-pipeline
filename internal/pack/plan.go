package pack

import (
	"bytes"
	"encoding/json"
	"errors"
	"slices"
	"strings"
)

// PlanFiles names the engine inputs selected by the site for this command.
// Empty paths omit the corresponding file. A Hook cannot introduce other files.
type PlanFiles struct {
	Parameters  string `json:"parameters"`
	SampleSheet string `json:"samplesheet"`
}

// NeedsNativePlan distinguishes confirmation-only validation paths from
// engine inputs that the current site can actually materialize.
func (a *AST) NeedsNativePlan() bool { return len(a.preview) > 0 }

// RenderPlan supplies the declared engine inputs when a Pack has no plan hook.
func (a *AST) RenderPlan(layout PlanFiles, inputs any, reference map[string]string, engine map[string]any) (map[string][]byte, []string, error) {
	files := map[string][]byte{}
	params, err := a.Parameters(inputs, reference, engine)
	if err != nil {
		return nil, nil, err
	}
	if layout.Parameters != "" {
		files[layout.Parameters], err = json.Marshal(params)
		if err != nil {
			return nil, nil, err
		}
	}
	if layout.SampleSheet != "" {
		files[layout.SampleSheet], err = a.SampleSheet(inputs)
		if err != nil {
			return nil, nil, err
		}
	}
	if err := a.CheckPlanFiles(layout, inputs, reference, engine, files); err != nil {
		return nil, nil, err
	}
	return files, slices.Clone(a.decl.Outputs.Anchors), nil
}

func (a *AST) CheckPlanFiles(layout PlanFiles, inputs any, reference map[string]string, engine map[string]any, files map[string][]byte) error {
	params, err := a.Parameters(inputs, reference, engine)
	if err != nil {
		return err
	}
	if input, ok := engine["input"]; ok && (layout.SampleSheet == "" || input != layout.SampleSheet) || len(a.decl.Engine.Sheet.Paths) > 0 && layout.SampleSheet == "" {
		return errors.New("unbound engine sample sheet")
	}
	names := map[string]bool{}
	for _, name := range []string{layout.Parameters, layout.SampleSheet} {
		if name == "" {
			continue
		}
		member, ok := strings.CutPrefix(name, "plan/")
		if !ok || !ReferencePath(member) || names[name] {
			return errors.New("invalid site plan file")
		}
		names[name] = true
		if _, ok := files[name]; !ok {
			return errors.New("missing approved engine input")
		}
	}
	if len(files) != len(names) {
		return errors.New("unapproved engine input")
	}
	if layout.Parameters != "" {
		value, err := JSON(files[layout.Parameters])
		if err != nil || !EqualJSON(value, params) {
			return errors.New("plan parameters differ from admitted inputs")
		}
	}
	if layout.SampleSheet != "" {
		sheet, err := a.SampleSheet(inputs)
		if err != nil || !bytes.Equal(sheet, files[layout.SampleSheet]) {
			return errors.New("planned sample sheet differs from admitted rows")
		}
	}
	return nil
}
