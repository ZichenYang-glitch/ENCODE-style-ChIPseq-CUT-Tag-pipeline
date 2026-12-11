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
	"regexp"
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
