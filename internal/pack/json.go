// Package pack compiles local workflow declarations into sealed input contracts.
package pack

import (
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"encoding/json/jsontext"
	jsonv2 "encoding/json/v2"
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

var errDepth = errors.New("document too deeply nested")

var documentValues = jsonv2.UnmarshalFromFunc(func(d *jsontext.Decoder, v *any) error {
	if d.StackDepth() > 100 {
		return errDepth
	}
	if d.PeekKind() == '0' {
		*v = json.Number("")
	}
	return errors.ErrUnsupported // Let v2 decode into the selected type.
})

func JSON(b []byte) (any, error) {
	// Reject malformed bytes, but keep encoding/json's replacement of lone
	// escaped UTF-16 surrogates with U+FFFD.
	if !utf8.Valid(b) {
		return nil, errors.New("invalid JSON")
	}
	var v any
	err := jsonv2.Unmarshal(b, &v, jsontext.AllowInvalidUTF8(true), jsonv2.WithUnmarshalers(documentValues))
	switch {
	case err == nil:
		return v, nil
	case errors.Is(err, errDepth):
		return nil, errDepth
	case errors.Is(err, jsontext.ErrDuplicateName):
		return nil, errors.New("duplicate object member")
	default:
		return nil, errors.New("invalid JSON")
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
