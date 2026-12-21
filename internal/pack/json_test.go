package pack

import (
	"encoding/json"
	"reflect"
	"strings"
	"testing"
)

func TestJSONPreservesInput(t *testing.T) {
	const raw = ` {"n":[1e400,9007199254740993,-0,1.00E-2],"s":"\ud83d\ude00\ud800"} `
	b := []byte(raw)
	got, err := JSON(b)
	if err != nil || string(b) != raw {
		t.Fatalf("input changed or rejected: %q, %v", b, err)
	}
	clear(b)
	want := object{
		"n": []any{json.Number("1e400"), json.Number("9007199254740993"), json.Number("-0"), json.Number("1.00E-2")},
		"s": "😀\uFFFD",
	}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("decoded after buffer reuse: %#v", got)
	}
}

func TestJSONBoundaries(t *testing.T) {
	nest := func(s string) string { return strings.Repeat("[", 100) + s + strings.Repeat("]", 100) }
	for _, raw := range []string{nest("0"), nest("{}"), nest("[]")} {
		if _, err := JSON([]byte(raw)); err != nil {
			t.Fatal(err)
		}
	}
	for _, raw := range []string{
		nest("[null]"), nest(`{"k":0}`), `[{"a":1,"\u0061":2}]`, `{"\ud800":0,"�":1}`,
		"\"\xff\"", `{} null`, `[1,]`, `1e`, "",
	} {
		if got, err := JSON([]byte(raw)); err == nil || got != nil {
			t.Errorf("JSON(%q) = %#v, %v", raw, got, err)
		}
	}
}

func TestCanonicalObjectNumbers(t *testing.T) {
	if _, err := canonical(object{"n": json.Number("1e400")}); err == nil {
		t.Fatal("canonicalization silently clamped overflow")
	}
	for _, n := range []json.Number{"9007199254740993", "1e-400"} {
		if _, err := canonicalObject(object{"n": n}); err == nil {
			t.Errorf("accepted lossy number %s", n)
		}
	}
	got, err := canonical(object{"z": json.Number("-0"), "a": "<&>\n", "n": json.Number("9007199254740994")})
	if err != nil || string(got) != `{"a":"<&>\n","n":9007199254740994,"z":0}` {
		t.Fatalf("canonical = %s, %v", got, err)
	}
}
