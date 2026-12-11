package hook

import (
	"context"
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__hook_filter":
			os.Exit(FilterExec(os.Args[2:]))
		}
	}
	os.Exit(m.Run())
}
func TestIsolatedValidate(t *testing.T) {
	dir := t.TempDir()
	if e := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); e != nil {
		t.Fatal(e)
	}
	r, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = r.Close() }()
	p, e := filepath.EvalSymlinks("/usr/bin/python3")
	if e != nil {
		t.Fatal(e)
	}
	b, e := os.ReadFile(p)
	if e != nil {
		t.Fatal(e)
	}
	site := Site{map[string]Interpreter{"python": {p, pack.Digest(b)}}, proctree.Config{AllowSubreaper: true}}
	inputs, e := pack.JSON([]byte(`{"config":{},"options":{},"samples":[{"sample":"S","fragments":1}]}`))
	if e != nil {
		t.Fatal(e)
	}
	decl, e := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if e != nil {
		t.Fatal(e)
	}
	if e = os.WriteFile(filepath.Join(dir, "workflow.yaml"), []byte(strings.Replace(string(decl), "validate: {interpreter: python", "validate: {timeout_s: 2, interpreter: python", 1)), 0600); e != nil {
		t.Fatal(e)
	}
	t.Setenv("HELIXWEAVE_PRIVATE_SENTINEL", "private")
	response := `{"schema_version":"helixweave-hook-v1","verb":"validate","ok":true,"issues":[],"result":{}}`
	probe := `import os, socket
assert 'HELIXWEAVE_PRIVATE_SENTINEL' not in os.environ
assert not os.path.exists('/etc/passwd')
for action in [lambda: open('/work/extra', 'w'), os.fork, socket.socket]:
    try:
        action()
    except OSError:
        continue
    raise AssertionError('unexpected capability')
`
	for _, tc := range []struct{ name, script, err string }{{"permissions", probe + "print('" + response + "')", ""}, {"wrong verb", "print('" + strings.Replace(response, "validate", "plan", 1) + "')", "HOOK_VERB_MISMATCH"}, {"trailing response", "print('" + response + response + "')", "HOOK_INVALID_ENVELOPE"}, {"exit after output", "print('" + response + "');raise SystemExit(3)", "HOOK_EXECUTION_FAILED"}, {"oversize", "print('x' * 1100000)", "HOOK_RESOURCE_LIMIT"}, {"deadline", "import time; time.sleep(60)", "HOOK_EXECUTION_FAILED"}} {
		t.Run(tc.name, func(t *testing.T) {
			if e := os.WriteFile(filepath.Join(dir, "hooks/oneshot.py"), []byte(tc.script), 0600); e != nil {
				t.Fatal(e)
			}
			a, e := pack.Compile(r)
			if e != nil {
				t.Fatal(e)
			}
			res, e := site.Run(context.Background(), a, Call{Verb: "validate", Inputs: inputs})
			if tc.err == "" {
				if e != nil {
					t.Fatal(e, res.Report)
				}
			} else if e == nil || e.Error() != tc.err {
				t.Fatal(e, res.Report)
			}
			if res.Report.State != "drained" || res.Report.Residual {
				t.Fatal(res.Report)
			}
		})
	}
}
func TestMetricChecks(t *testing.T) {
	dir, _ := filepath.Abs("../../packs/sample-count")
	root, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = root.Close() }()
	a, e := pack.Compile(root)
	if e != nil {
		t.Fatal(e)
	}
	c := Call{Verb: "qc", Sources: []Source{{ID: "counts1", Role: "counts", Path: "counts.tsv"}}}
	for _, v := range []string{"0", "1.0", "-0", "99999999999999999999999999", "01", "1e3", "-1", "0.000000000001"} {
		metric := map[string]any{"name": "fragments", "display_name": "Fragments", "value": v, "unit": "count", "scope": "run", "source_artifact_id": "counts1"}
		b, _ := json.Marshal(map[string]any{"schema_version": "helixweave-hook-v1", "verb": "qc", "ok": true, "issues": []any{}, "result": map[string]any{"metrics": []any{metric}}})
		_, e = checkResponse(a, c, nil, b, Result{})
		if (e == nil) != (v == "0" || len(v) == 26) {
			t.Fatalf("%s: %v", v, e)
		}
	}
}

func TestShellObservations(t *testing.T) {
	dir := t.TempDir()
	if e := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); e != nil {
		t.Fatal(e)
	}
	r, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = r.Close() }()
	p, e := filepath.EvalSymlinks("/usr/bin/dash")
	if e != nil {
		t.Fatal(e)
	}
	b, e := os.ReadFile(p)
	if e != nil {
		t.Fatal(e)
	}
	site := Site{map[string]Interpreter{"sh": {p, pack.Digest(b)}}, proctree.Config{AllowSubreaper: true}}
	raw, e := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if e != nil {
		t.Fatal(e)
	}
	for verb, key := range map[string]string{"extract": "artifacts", "qc": "metrics"} {
		decl := strings.Replace(string(raw), verb+": {interpreter: python", verb+": {interpreter: sh", 1)
		if e = os.WriteFile(filepath.Join(dir, "workflow.yaml"), []byte(decl), 0600); e != nil {
			t.Fatal(e)
		}
		reply := `{"schema_version":"helixweave-hook-v1","verb":"` + verb + `","ok":true,"issues":[],"result":{"` + key + `":[]}}`
		if e = os.WriteFile(filepath.Join(dir, "hooks/oneshot.py"), []byte("printf '%s' '"+reply+"'"), 0600); e != nil {
			t.Fatal(e)
		}
		a, e := pack.Compile(r)
		if e != nil {
			t.Fatal(e)
		}
		if res, e := site.Run(context.Background(), a, Call{Verb: verb}); e != nil || res.Object[key] == nil {
			t.Fatal(res, e)
		}
	}
}
