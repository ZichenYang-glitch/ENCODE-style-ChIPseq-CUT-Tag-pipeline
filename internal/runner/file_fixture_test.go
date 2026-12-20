package runner

import (
	"encoding/json"
	"os"
	"path/filepath"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestReplayFiles(t *testing.T) {
	dir := t.TempDir()
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()
	base := filepath.Join(dir, "recording/test")
	if err := os.MkdirAll(filepath.Join(base, "files"), 0700); err != nil {
		t.Fatal(err)
	}
	write := func(name string, b []byte) {
		t.Helper()
		if err := os.WriteFile(filepath.Join(base, name), b, 0600); err != nil {
			t.Fatal(err)
		}
	}
	payload := []byte("sample\t17\n")
	write("files/data.tsv", payload)
	sha := pack.Digest(payload)
	inputs := pack.Digest([]byte("plan"))
	size, exit := int64(len(payload)), 0
	proof := map[string]any{"events": snakeEvents{1, 2, 3, 4}, "metadata_sha256": sha}
	data := map[string]any{"size_bytes": size, "sha256": sha, "snakemake": proof}
	cap := map[string]any{"driver": "snakemake", "schema_version": 1, "attempt_id": "test", "inputs_sha256": inputs, "exit": exit, "drained": true, "files": map[string]any{"data.tsv": data}}
	check := func(want bool, driver, plan string) {
		t.Helper()
		raw, err := json.Marshal(cap)
		if err != nil {
			t.Fatal(err)
		}
		write("receipt.json", raw)
		f := FixtureRecording{"test", pack.Digest(raw)}
		got, err := f.ReplayFiles(root, plan, driver)
		if (err == nil) != want || want && string(got["results/data.tsv"]) != string(payload) {
			t.Fatalf("wanted success %v, got %v, %v", want, got, err)
		}
	}
	check(true, "snakemake", inputs)
	check(false, "snakemake", sha)
	check(false, "custom", inputs)
	for _, tc := range []struct {
		obj map[string]any
		key string
		bad any
	}{
		{cap, "exit", 1}, {cap, "exit", nil}, {cap, "drained", false}, {cap, "attempt_id", "other"},
		{proof, "metadata_sha256", ""}, {proof, "events", snakeEvents{2, 1, 3, 4}}, {data, "snakemake", nil},
		{data, "sha256", inputs}, {data, "size_bytes", size + 1}, {data, "size_bytes", 17 << 20},
	} {
		old := tc.obj[tc.key]
		tc.obj[tc.key] = tc.bad
		check(false, "snakemake", inputs)
		tc.obj[tc.key] = old
	}
	cap["driver"] = "custom"
	check(false, "custom", inputs)
	delete(data, "snakemake")
	check(true, "custom", inputs)
	write("files/extra.tsv", payload)
	check(false, "custom", inputs)
}
