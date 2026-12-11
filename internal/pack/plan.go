package pack

import (
	"bytes"
	"encoding/json"
	"errors"
	"maps"
	"math/big"
	"slices"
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
		if err != nil || !sameJSON(value, params) {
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

// Both values come from JSON with UseNumber, including the admitted parameters.
func sameJSON(left, right any) bool {
	switch x := left.(type) {
	case object:
		y, ok := right.(object)
		return ok && maps.EqualFunc(x, y, sameJSON)
	case []any:
		y, ok := right.([]any)
		return ok && slices.EqualFunc(x, y, sameJSON)
	case json.Number:
		y, ok := right.(json.Number)
		return ok && (x == y || decimalKey(x) == decimalKey(y))
	default:
		return left == right
	}
}

// Express a valid JSON number as a signed coefficient times a power of ten.
// Keeping the exponent separate avoids expanding powers or rounding decimals.
func decimalKey(number json.Number) string {
	mantissa := number.String()
	exponent := ""
	if i := strings.IndexAny(mantissa, "eE"); i >= 0 {
		mantissa, exponent = mantissa[:i], mantissa[i+1:]
	}
	mantissa, negative := strings.CutPrefix(mantissa, "-")
	whole, fraction, _ := strings.Cut(mantissa, ".")
	digits := strings.TrimLeft(whole+fraction, "0")
	if digits == "" {
		return "0"
	}
	coefficient := strings.TrimRight(digits, "0")
	power := new(big.Int)
	if exponent != "" {
		power.SetString(exponent, 10)
	}
	power.Add(power, big.NewInt(int64(len(digits)-len(coefficient)-len(fraction))))
	if negative {
		coefficient = "-" + coefficient
	}
	return coefficient + "e" + power.String()
}
