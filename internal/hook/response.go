package hook

import (
	"embed"
	"errors"
	"fmt"
	"io"
	"math/big"
	"reflect"
	"regexp"
	"slices"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	js "github.com/santhosh-tekuri/jsonschema/v6"
)

//go:embed contracts/*.json
var schemas embed.FS
var wire = func() map[string]*js.Schema {
	out := map[string]*js.Schema{}
	c := js.NewCompiler()
	for _, name := range strings.Fields("response validate plan extract qc") {
		b, e := schemas.ReadFile("contracts/" + name + ".json")
		if e != nil {
			panic(e)
		}
		v, e := pack.JSON(b)
		if e != nil {
			panic(e)
		}
		url := "urn:hook:" + name
		if e = c.AddResource(url, v); e != nil {
			panic(e)
		}
		out[name] = c.MustCompile(url)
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
func checkResponse(a *pack.AST, c Call, temp *safefs.Root, b []byte, res Result) (Result, error) {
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
			if a.ValidateInputs(norm) != nil || !reflect.DeepEqual(norm.(map[string]any)["samples"], c.Inputs.(map[string]any)["samples"]) {
				return res, errors.New("normalized sample identity conflict")
			}
		}
	case "plan":
		res.Files, e = checkPlan(a, c, temp, o)
	case "extract", "qc":
		e = checkEvidence(a, c, o)
	}
	if e != nil {
		return res, e
	}
	res.Object = o
	return res, nil
}
func checkPlan(a *pack.AST, c Call, temp *safefs.Root, o map[string]any) (map[string][]byte, error) {
	command := o["command"].(map[string]any)
	argv := command["argv"].([]any)
	if len(argv) != len(c.Argv) {
		return nil, errors.New("unapproved command")
	}
	for i, arg := range argv {
		if arg != c.Argv[i] {
			return nil, errors.New("unapproved argument")
		}
	}
	for _, p := range o["expected_outputs"].([]any) {
		if !a.Anchored(p.(string)) {
			return nil, errors.New("unknown expected output")
		}
	}
	files := map[string][]byte{}
	total := 0
	for _, w := range objs(o["writes"]) {
		p := w["path"].(string)
		_, ok := shortPath(p, "plan")
		if !ok || files[p] != nil || len(files) >= 256 {
			return nil, errors.New("invalid plan write")
		}
		b, e := pack.Read(temp, p, 2<<20)
		if e != nil || pack.Digest(b) != w["sha256"] {
			return nil, errors.New("plan digest mismatch")
		}
		total += len(b)
		if total > 16<<20 {
			return nil, errors.New("plan exceeds budget")
		}
		files[p] = b
	}
	dirs := []string{"plan"}
	nodes := 0
	for len(dirs) > 0 {
		d := dirs[0]
		dirs = dirs[1:]
		fd, e := temp.Directory(d)
		if e != nil {
			return nil, e
		}
		items, e := fd.ReadDir(513 - nodes)
		_ = fd.Close()
		if e != nil && !errors.Is(e, io.EOF) {
			return nil, e
		}
		nodes += len(items)
		if nodes > 512 {
			return nil, errors.New("excess plan files")
		}
		for _, item := range items {
			p := d + "/" + item.Name()
			if item.IsDir() {
				dirs = append(dirs, p)
			} else if files[p] == nil || !item.Type().IsRegular() {
				return nil, errors.New("undeclared plan file")
			}
		}
	}
	return files, nil
}
func checkEvidence(a *pack.AST, c Call, o map[string]any) error {
	byPath, byID := map[string]Source{}, map[string]Source{}
	for _, s := range c.Sources {
		byPath["results/"+s.Path] = s
		byID[s.ID] = s
	}
	if c.Verb == "extract" {
		for _, r := range objs(o["artifacts"]) {
			p := r["relative_path"].(string)
			s, ok := byPath[p]
			if !ok || r["output_type"] != s.Role || r["mime_type"] != a.MIME(s.Role) {
				return errors.New("unbound candidate artifact")
			}
			delete(byPath, p)
		}
		return nil
	}
	seen := map[[3]string]bool{}
	for _, r := range objs(o["metrics"]) {
		s, ok := byID[r["source_artifact_id"].(string)]
		m, declared := a.Metric(r["name"].(string))
		if !ok || !declared || m.Role != s.Role || m.Scope != r["scope"] || m.Unit != r["unit"] {
			return errors.New("unbound metric")
		}
		sample, _ := r["sample_id"].(string)
		exp, _ := r["experiment_id"].(string)
		if (m.Scope == "sample") != (sample != "") || (m.Scope == "experiment") != (exp != "") || sample != "" && sample != s.Sample || exp != "" && exp != s.Experiment {
			return errors.New("metric scope conflict")
		}
		key := [3]string{r["name"].(string), sample, exp}
		if seen[key] {
			return errors.New("duplicate metric")
		}
		seen[key] = true
		dec := r["value"].(string)
		v, ok := new(big.Rat).SetString(dec)
		if !ok || dec == "-0" || strings.Contains(dec, ".") && strings.HasSuffix(dec, "0") || m.Unit == "count" && (!v.IsInt() || v.Sign() < 0) || m.Unit == "fraction" && (v.Sign() < 0 || v.Cmp(big.NewRat(1, 1)) > 0) {
			return fmt.Errorf("noncanonical or out-of-domain %s", m.Unit)
		}
	}
	return nil
}
