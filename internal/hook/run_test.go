package hook

import (
	"context"
	"encoding/json"
	"os"
	"path/filepath"
	"strconv"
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
		case "__hook_collect":
			os.Exit(Collect(os.Args[2:]))
		case "__hook_filter":
			os.Exit(FilterExec(os.Args[2:]))
		}
	}
	os.Exit(m.Run())
}
func validateFixture(t *testing.T) (string, *safefs.Root, Site, any) {
	t.Helper()
	dir := t.TempDir()
	if e := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); e != nil {
		t.Fatal(e)
	}
	r, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	t.Cleanup(func() { _ = r.Close() })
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
	return dir, r, site, inputs
}

func TestValidateExitStatus(t *testing.T) {
	dir, root, site, inputs := validateFixture(t)
	for _, code := range []int{2, 4, 65} {
		t.Run(strconv.Itoa(code), func(t *testing.T) {
			script := []byte("raise SystemExit(" + strconv.Itoa(code) + ")")
			if err := os.WriteFile(filepath.Join(dir, "hooks/oneshot.py"), script, 0600); err != nil {
				t.Fatal(err)
			}
			a, err := pack.Compile(root)
			if err != nil {
				t.Fatal(err)
			}
			for _, file := range []bool{false, true} {
				result, err := site.Run(context.Background(), a, Call{Verb: "validate", Inputs: inputs, FileRequest: file, FileResponse: file})
				want := "HOOK_EXECUTION_FAILED"
				if code == 4 {
					want = "HOOK_RESOURCE_LIMIT"
				}
				if err == nil || err.Error() != want || result.Report.ExitCode != code || result.Report.State != "drained" || result.Report.Residual || result.Object != nil {
					t.Errorf("file=%v exit=%d: report=%+v result=%v err=%v", file, code, result.Report, result.Object, err)
				}
			}
		})
	}
}

func TestIsolatedValidate(t *testing.T) {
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
	for _, tc := range []struct{ name, script, err string }{
		{"permissions", probe + "print('" + response + "')", ""},
		{"wrong verb", "print('" + strings.Replace(response, "validate", "plan", 1) + "')", "HOOK_VERB_MISMATCH"},
		{"trailing response", "print('" + response + response + "')", "HOOK_INVALID_ENVELOPE"},
		{"exit after output", "print('" + response + "');raise SystemExit(3)", "HOOK_EXECUTION_FAILED"},
		{"oversize", "print('x' * 1100000)", "HOOK_RESOURCE_LIMIT"},
		{"deadline", "import time; time.sleep(60)", "HOOK_EXECUTION_FAILED"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir, r, site, inputs := validateFixture(t)
			// Only the deadline probe needs a short budget. Let protocol checks
			// use the Pack default even when race-instrumented helpers start slowly.
			if tc.name == "deadline" {
				path := filepath.Join(dir, "workflow.yaml")
				decl, err := os.ReadFile(path)
				if err != nil {
					t.Fatal(err)
				}
				short := strings.Replace(string(decl), "validate: {", "validate: {timeout_s: 2, ", 1)
				if short == string(decl) {
					t.Fatal("missing validate hook in fixture")
				}
				if err := os.WriteFile(path, []byte(short), 0600); err != nil {
					t.Fatal(err)
				}
			}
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
		_, e = checkResponse(a, c, b, nil, Result{})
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

// A qualified Pack that only declares validate still uses the built-in planner.
func TestBuiltInPlan(t *testing.T) {
	dir, root, _, inputs := validateFixture(t)
	path := filepath.Join(dir, "workflow.yaml")
	raw, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	decl, _, _ := strings.Cut(string(raw), "\n  plan:")
	decl = strings.Replace(decl, "sections: []", "sections: [{id: settings, title: Settings, expose: [note]}]", 1)
	if err := os.WriteFile(path, []byte(decl), 0600); err != nil {
		t.Fatal(err)
	}
	const schema = `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{"unit":{"type":"string"},"note":{"type":"string"}}}`
	if err := os.WriteFile(filepath.Join(dir, "upstream/params.json"), []byte(schema), 0600); err != nil {
		t.Fatal(err)
	}
	a, err := pack.Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	var site Site
	call := Call{Argv: []string{"engine"}, Inputs: inputs, PlanFiles: pack.PlanFiles{SampleSheet: "plan/sheet.tsv"}}
	got, err := site.Plan(t.Context(), a, call)
	if err != nil || string(got.Files[call.PlanFiles.SampleSheet]) != "sample\tfragments\nS\t1\n" {
		t.Fatal(got, err)
	}
	config := inputs.(map[string]any)["config"].(map[string]any)
	config["note"] = "text"
	if _, err := site.Plan(t.Context(), a, call); err == nil {
		t.Fatal("accepted a user setting with no parameter file")
	}
	call.PlanFiles.Parameters = "plan/params.json"
	got, err = site.Plan(t.Context(), a, call)
	if err != nil || string(got.Files[call.PlanFiles.Parameters]) != `{"note":"text","unit":"fragments"}` {
		t.Fatal(got, err)
	}
	// Apply the cap to the rendered JSON, including escape sequences.
	config["note"] = strings.Repeat("&", 350000)
	if _, err := site.Plan(t.Context(), a, call); err == nil {
		t.Fatal("accepted an oversized rendered parameter file")
	}
}

// Exercise the same response validation used after both transports. Even a
// matching Hook digest cannot authorize different engine inputs.
func TestPlanConsumesAdmittedFiles(t *testing.T) {
	dir := t.TempDir()
	if err := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); err != nil {
		t.Fatal(err)
	}
	decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	write := func(name, data string) {
		if err := os.WriteFile(filepath.Join(dir, name), []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	write("workflow.yaml", strings.Replace(string(decl), "reference: null", "reference: {contract: ref-v1, bind_params: {index: assembly}}", 1))
	write("upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","properties":{"unit":{"type":"string"},"assembly":{"type":"string"}}}`)
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()
	a, err := pack.Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	inputs, err := pack.JSON([]byte(`{"config":{},"options":{},"samples":[{"sample":"R1","fragments":9}]}`))
	if err != nil {
		t.Fatal(err)
	}
	layout := pack.PlanFiles{Parameters: "plan/params.json", SampleSheet: "plan/sheet.tsv"}
	call := Call{Verb: "plan", Inputs: inputs, Reference: map[string]any{"index": "ref/index"},
		Argv: []string{"engine", "--params", layout.Parameters, "--samples", layout.SampleSheet}, PlanFiles: layout}
	const params = `{"assembly":"ref/index","unit":"fragments"}`
	const sheet = "sample\tfragments\nR1\t9\n"
	for _, tc := range []struct {
		name, params, sheet string
		pass                bool
	}{
		{"matched", params, sheet, true},
		{"locked value", strings.Replace(params, "fragments", "reads", 1), sheet, false},
		{"reference slot", strings.Replace(params, "ref/index", "other", 1), sheet, false},
		{"sample identity", params, strings.Replace(sheet, "R1", "R2", 1), false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			files := map[string][]byte{layout.Parameters: []byte(tc.params), layout.SampleSheet: []byte(tc.sheet)}
			var writes []map[string]string
			for name, content := range files {
				writes = append(writes, map[string]string{"path": name, "sha256": pack.Digest(content)})
			}
			obj := map[string]any{"command": map[string]any{"argv": call.Argv, "env": map[string]string{}, "cwd": "work"}, "writes": writes, "expected_outputs": []string{"counts.tsv"}}
			b, err := json.Marshal(map[string]any{"schema_version": "helixweave-hook-v1", "verb": "plan", "ok": true, "issues": []any{}, "result": obj})
			if err != nil {
				t.Fatal(err)
			}
			result, err := checkResponse(a, call, b, files, Result{})
			if (err == nil) != tc.pass || (result.Files != nil) != tc.pass {
				t.Fatalf("exported=%v err=%v", result.Files != nil, err)
			}
		})
	}
}

func TestWritableViewsHaveLiveQuotas(t *testing.T) {
	dir := t.TempDir()
	if err := os.CopyFS(dir, os.DirFS("../../packs/sample-count")); err != nil {
		t.Fatal(err)
	}
	// statvfs reports the quotas of the mounted filesystems seen by the running
	// Hook. Reserve the last response inode and check the kernel refuses one more.
	script := `import errno, json, os
from pathlib import Path
for name, inode_limit in [('plan', 513), ('response', 4)]:
    stat = os.statvfs(name)
    assert 0 < stat.f_blocks * stat.f_frsize <= 16 * 1024**2
    assert 0 < stat.f_files <= inode_limit
with open("plan/first", "wb") as first, open("plan/second", "wb") as second:
    os.posix_fallocate(first.fileno(), 0, 9 * 1024**2)
    try:
        os.posix_fallocate(second.fileno(), 0, 8 * 1024**2)
    except OSError as err:
        assert err.errno == errno.ENOSPC
    else:
        raise AssertionError("aggregate byte quota missing")
Path("plan/first").unlink()
Path("plan/second").unlink()
held = []
for n in range(os.statvfs("response").f_favail):
    member = Path("response") / str(n)
    member.touch()
    held.append(member)
try:
    Path("response/full").touch()
except OSError as err:
    assert err.errno == errno.ENOSPC
else:
    raise AssertionError("inode quota missing")
for member in held:
    member.unlink()
result = dict(command=dict(argv=["engine"],cwd="work",env={}),writes=[],expected_outputs=["counts.tsv"])
Path("response/result.json").write_text(json.dumps(dict(schema_version="helixweave-hook-v1",verb="plan",ok=True,issues=[],result=result)))
`
	if err := os.WriteFile(filepath.Join(dir, "hooks/oneshot.py"), []byte(script), 0600); err != nil {
		t.Fatal(err)
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()
	a, err := pack.Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	p, err := filepath.EvalSymlinks("/usr/bin/python3")
	if err != nil {
		t.Fatal(err)
	}
	b, err := os.ReadFile(p)
	if err != nil {
		t.Fatal(err)
	}
	site := Site{map[string]Interpreter{"python": {p, pack.Digest(b)}}, proctree.Config{AllowSubreaper: true}}
	inputs, err := pack.JSON([]byte(`{"config":{},"options":{},"samples":[{"sample":"S","fragments":1}]}`))
	if err != nil {
		t.Fatal(err)
	}
	if _, err = site.Run(context.Background(), a, Call{Inputs: inputs, Argv: []string{"engine"}, Verb: "plan", FileResponse: true}); err != nil {
		t.Fatal(err)
	}
}
