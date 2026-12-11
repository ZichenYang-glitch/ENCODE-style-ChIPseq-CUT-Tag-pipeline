package pack

import (
	"bytes"
	"errors"
	"reflect"
	"strings"
)

// PlanFiles names the engine inputs selected by the site for this command.
// Empty paths omit the corresponding file. A Hook cannot introduce other files.
type PlanFiles struct {
	Parameters  string `json:"parameters"`
	SampleSheet string `json:"samplesheet"`
}

func (a *AST) CheckPlanFiles(layout PlanFiles, inputs any, reference map[string]string, engine map[string]any, files map[string][]byte) error {
	params, err := a.Parameters(inputs, reference, engine)
	if err != nil {
		return err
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
		if err != nil || !reflect.DeepEqual(value, params) {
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
