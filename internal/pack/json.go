// Package pack compiles local workflow declarations into sealed input contracts.
package pack

import (
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"maps"
	"math/big"
	"regexp"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
	js "github.com/santhosh-tekuri/jsonschema/v6"
)

type object = map[string]any

var (
	ident      = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)
	artifactID = regexp.MustCompile(`^[A-Za-z][A-Za-z0-9_.-]{0,127}$`)
	hash       = regexp.MustCompile(`^[a-f0-9]{64}$`)
)

func ValidArtifactID(s string) bool { return artifactID.MatchString(s) }
func Digest(b []byte) string        { h := sha256.Sum256(b); return hex.EncodeToString(h[:]) }
func Read(root *safefs.Root, name string, limit int64) ([]byte, error) {
	if !safePath(name) {
		return nil, errors.New("invalid relative path")
	}
	f, err := root.Read(name)
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	b, err := io.ReadAll(io.LimitReader(f, limit+1))
	if int64(len(b)) > limit {
		return nil, errors.New("file exceeds byte budget")
	}
	return b, err
}
func safePath(s string) bool { return safefs.Valid(s) && !strings.ContainsAny(s, ":?#\r\n\t") }
func JSON(b []byte) (any, error) {
	if !utf8.Valid(b) || !json.Valid(b) {
		return nil, errors.New("invalid JSON")
	}
	d := json.NewDecoder(bytes.NewReader(b))
	d.UseNumber()
	return value(d, 0)
}
func value(d *json.Decoder, depth int) (any, error) {
	if depth > 100 {
		return nil, errors.New("document too deeply nested")
	}
	t, e := d.Token()
	if e != nil {
		return nil, e
	}
	switch t {
	case json.Delim('{'):
		m := object{}
		for d.More() {
			k, e := d.Token()
			if e != nil {
				return nil, e
			}
			key := k.(string)
			if _, dup := m[key]; dup {
				return nil, errors.New("duplicate object member")
			}
			m[key], e = value(d, depth+1)
			if e != nil {
				return nil, e
			}
		}
		_, e = d.Token()
		return m, e
	case json.Delim('['):
		a := []any{}
		for d.More() {
			v, e := value(d, depth+1)
			if e != nil {
				return nil, e
			}
			a = append(a, v)
		}
		_, e = d.Token()
		return a, e
	default:
		return t, nil
	}
}
func decode(v any, dst any) error {
	b, e := json.Marshal(v)
	if e != nil {
		return e
	}
	d := json.NewDecoder(bytes.NewReader(b))
	d.UseNumber()
	d.DisallowUnknownFields()
	return d.Decode(dst)
}

type denyLoader struct{}

func (denyLoader) Load(string) (any, error) { return nil, errors.New("external schema unavailable") }
func compileSchema(v any) (*js.Schema, error) {
	c := js.NewCompiler()
	c.UseLoader(denyLoader{})
	if e := c.AddResource("urn:helixweave:contract", v); e != nil {
		return nil, e
	}
	return c.Compile("urn:helixweave:contract")
}
func validate(s *js.Schema, v any) error {
	if err := s.Validate(v); err != nil {
		return fmt.Errorf("schema validation: %w", err)
	}
	return nil
}

func canonical(v any) ([]byte, error) {
	b, e := json.Marshal(v)
	if e != nil {
		return nil, e
	}
	return jcs.Transform(b)
}

// A selector and the snapshot that supplies its value must survive the
// canonical wire format without rounding two different numbers together.
func canonicalObject(v any) (object, error) {
	b, e := canonical(v)
	if e != nil {
		return nil, e
	}
	value, e := JSON(b)
	obj, ok := value.(object)
	if e != nil || !ok || !EqualJSON(v, obj) {
		return nil, errors.New("input cannot round-trip through canonical JSON")
	}
	return obj, nil
}

// EqualJSON compares valid JSON values structurally, using exact decimal
// equality for numbers and preserving array order and object membership.
func EqualJSON(left, right any) bool {
	switch x := left.(type) {
	case object:
		y, ok := right.(object)
		return ok && maps.EqualFunc(x, y, EqualJSON)
	case []any:
		y, ok := right.([]any)
		return ok && slices.EqualFunc(x, y, EqualJSON)
	case nil, bool, string:
		return left == right
	default:
		a, aOK := jsonNumber(left)
		b, bOK := jsonNumber(right)
		return aOK && bOK && (a == b || decimalKey(a) == decimalKey(b))
	}
}

// Programmatic callers may supply the same numeric types accepted by the
// native schema validator. Compare their JSON encoding with the wire value.
func jsonNumber(v any) (json.Number, bool) {
	switch n := v.(type) {
	case json.Number:
		return n, true
	case int, int8, int16, int32, int64, uint, uint8, uint16, uint32, uint64, float32, float64:
		b, err := json.Marshal(n)
		return json.Number(b), err == nil
	default:
		return "", false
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
