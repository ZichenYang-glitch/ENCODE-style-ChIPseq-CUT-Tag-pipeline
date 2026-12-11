package main

import (
	"bytes"
	"encoding/json"
	"os"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__probe":
			os.Exit(0)
		}
	}
	os.Exit(m.Run())
}
func TestCLI(t *testing.T) {
	var out bytes.Buffer
	if code := run([]string{"version", "--json"}, &out); code != 0 || !json.Valid(out.Bytes()) {
		t.Fatal(code, out.String())
	}
	out.Reset()
	args := []string{"doctor", "--json", "--temporary-ci", "--cgroup-parent", t.TempDir()}
	for _, flag := range []string{"--db-root", "--bundle-root", "--work-root", "--reference-root"} {
		args = append(args, flag, t.TempDir())
	}
	code := run(args, &out)
	var d diagnostics
	if err := json.Unmarshal(out.Bytes(), &d); err != nil || code != 0 || !d.Openat2 || len(d.Volumes) != 4 || d.Isolation.Level != "subreaper_pgid" {
		t.Fatal(code, out.String(), err)
	}
	out.Reset()
	dir := t.TempDir()
	if code = run([]string{"bundle", "verify", dir, "--json"}, &out); code == 0 || !json.Valid(out.Bytes()) || strings.Contains(out.String(), dir) {
		t.Fatal(code, out.String())
	}
}
