package hook

import (
	"bytes"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestHookEvidenceBudget(t *testing.T) {
	dir, root, _, _ := validateFixture(t)
	decl, err := os.ReadFile(filepath.Join(dir, "workflow.yaml"))
	if err != nil {
		t.Fatal(err)
	}
	if err = os.WriteFile(filepath.Join(dir, "workflow.yaml"), bytes.Replace(decl, []byte("glob: counts.tsv"), []byte("glob: '*.tsv'"), 1), 0600); err != nil {
		t.Fatal(err)
	}
	a, err := pack.Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	work, err := safefs.Open(safefs.Work, t.TempDir(), safefs.Options{TemporaryCI: true})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = work.Close() }()
	const size = 16 << 20
	body := bytes.Repeat([]byte("a"), size)
	if err = os.WriteFile(filepath.Join(dir, "0.tsv"), body, 0600); err != nil {
		t.Fatal(err)
	}
	c := Call{Root: root, Verb: "extract", identities: map[string]os.FileInfo{}}
	for i := range 16 {
		id := strconv.Itoa(i)
		c.Sources = append(c.Sources, Source{ID: "table" + id, Path: id + ".tsv", Role: "counts", Size: size})
	}
	c.Sources[0].SHA = pack.Digest(body)
	limit := func(c Call) {
		t.Helper()
		if _, err := sourceView(a, c, work); err == nil || err.Error() != "HOOK_RESOURCE_LIMIT" {
			t.Fatal(err)
		}
	}
	// These fail before opening the second file or populating the view.
	c.Proofs = []byte("[]")
	limit(c)
	c.Proofs = nil
	c.Sources = append(c.Sources, Source{ID: "extra", Path: "extra.tsv", Role: "counts", Size: 1})
	limit(c)
	c.Sources = c.Sources[:1]
	c.Sources[0].Size++
	limit(c)
	c.Sources[0].Size--
	c.Proofs = []byte(strings.Repeat("x", size+1))
	limit(c)
	c.Proofs = nil
	view, err := sourceView(a, c, work)
	if err != nil || len(view) != 1 || view[0].Path != "results/0.tsv" {
		t.Fatal(view, err)
	}
	f, err := work.Read(view[0].Path)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = f.Close() }()
	if stat, err := f.Stat(); err != nil || stat.Size() != size {
		t.Fatal(stat, err)
	}
	if err = os.WriteFile(filepath.Join(dir, "0.tsv"), append(body, 0), 0600); err != nil {
		t.Fatal(err)
	}
	if _, err = readEvidence(root, c.Sources[0], nil, ""); err == nil {
		t.Fatal("unreported byte beyond limit")
	}
}
