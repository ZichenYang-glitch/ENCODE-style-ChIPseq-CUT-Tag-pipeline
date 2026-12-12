package hook

import (
	"embed"
	"encoding/json"
	"errors"
	"regexp"
	"slices"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	js "github.com/santhosh-tekuri/jsonschema/v6"
)

//go:embed contracts/*.json
var schemas embed.FS
var wire = func() map[string]*js.Schema {
	out := map[string]*js.Schema{}
	for _, name := range strings.Fields("response validate plan extract qc") {
		out[name] = pack.MustContract(schemas, name)
	}
	return out
}()

type Issue struct{ Code, Severity, Path string }

var pathRE = regexp.MustCompile(`^([a-z]+)(?:\[(0|[1-9][0-9]{0,5})\])?((?:\.[A-Za-z_][A-Za-z0-9_]{0,63})*)$`)

func validPath(p string, c Call) bool {
	m := pathRE.FindStringSubmatch(p)
	if m == nil || len(p) > 256 {
		return false
	}
	for _, k := range strings.Split(m[3], ".") {
		if slices.Contains([]string{"__proto__", "prototype", "constructor", "__errors"}, k) {
			return false
		}
	}
	n := len(c.Sources)
	switch c.Verb {
	case "validate", "plan":
		if m[1] != "samples" {
			return (m[1] == "config" || m[1] == "options") && m[2] == ""
		}
		n = len(c.Inputs.(map[string]any)["samples"].([]any))
	case "extract":
		if m[1] != "artifacts" {
			return false
		}
	case "qc":
		if m[1] != "sources" {
			return false
		}
	}
	if m[2] == "" {
		return true
	}
	i, _ := strconv.Atoi(m[2])
	return i < n
}
func objs(v any) []map[string]any {
	var out []map[string]any
	for _, x := range v.([]any) {
		out = append(out, x.(map[string]any))
	}
	return out
}
func checkResponse(a *pack.AST, c Call, b []byte, files map[string][]byte, res Result) (Result, error) {
	v, e := pack.JSON(b)
	if e != nil || wire["response"].Validate(v) != nil {
		return res, errors.New("HOOK_INVALID_ENVELOPE")
	}
	m := v.(map[string]any)
	if m["verb"] != c.Verb {
		return res, errors.New("HOOK_VERB_MISMATCH")
	}
	hasError := false
	for _, i := range objs(m["issues"]) {
		p := i["path"].(string)
		if !validPath(p, c) {
			return res, errors.New("invalid issue path")
		}
		res.Issues = append(res.Issues, Issue{i["code"].(string), i["severity"].(string), p})
		hasError = hasError || i["severity"] == "error"
	}
	if m["ok"] == false {
		if !hasError || m["result"] != nil {
			return res, errors.New("invalid rejection")
		}
		return res, errors.New("HOOK_REJECTED")
	}
	result := m["result"]
	if hasError || wire[c.Verb].Validate(result) != nil {
		return res, errors.New("HOOK_INVALID_RESULT")
	}
	o := result.(map[string]any)
	switch c.Verb {
	case "validate":
		if norm, ok := o["normalized_inputs"]; ok {
			if a.ValidateInputs(norm) != nil || !pack.EqualJSON(norm.(map[string]any)["samples"], c.Inputs.(map[string]any)["samples"]) {
				return res, errors.New("normalized sample identity conflict")
			}
		}
	case "plan":
		e = checkPlan(a, c, o, files)
		if e == nil {
			var canonical []byte
			canonical, e = json.Marshal(v)
			res.response = pack.Digest(canonical)
		}
	case "extract", "qc":
		e = a.CheckEvidence(c.Verb, c.Sources, o)
	}
	if e != nil {
		return res, e
	}
	res.Object, res.Files = o, files
	return res, nil
}
func checkPlan(a *pack.AST, c Call, o map[string]any, files map[string][]byte) error {
	command := o["command"].(map[string]any)
	argv := command["argv"].([]any)
	if len(argv) != len(c.Argv) {
		return errors.New("unapproved command")
	}
	for i, arg := range argv {
		if arg != c.Argv[i] {
			return errors.New("unapproved argument")
		}
	}
	if !a.AllAnchors(len(o["expected_outputs"].([]any))) {
		return errors.New("incomplete expected outputs")
	}
	for _, p := range o["expected_outputs"].([]any) {
		if !a.Anchored(p.(string)) {
			return errors.New("unknown expected output")
		}
	}
	declared := objs(o["writes"])
	if len(declared) != len(files) {
		return errors.New("plan inventory mismatch")
	}
	seen := map[string]bool{}
	for _, write := range declared {
		name := write["path"].(string)
		content, ok := files[name]
		if !ok || seen[name] || pack.Digest(content) != write["sha256"] {
			return errors.New("plan digest mismatch")
		}
		seen[name] = true
	}
	return a.CheckPlanFiles(c.PlanFiles, c.Inputs, c.Reference, c.Engine, files)
}
