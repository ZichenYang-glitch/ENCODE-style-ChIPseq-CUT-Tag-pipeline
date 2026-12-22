package run

import (
	"encoding/json"
	"errors"
	"io"
	"os"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

type atomicProbe struct {
	Volume
	renamed bool
	short   bool
}

func (w *atomicProbe) Write(_ string, src io.Reader, replace bool) error {
	if replace {
		return os.ErrInvalid
	}
	if w.short {
		return nil
	}
	_, err := io.Copy(io.Discard, src)
	w.renamed = err == nil
	return err
}

func TestCopyMemberChecksBeforeRename(t *testing.T) {
	for _, tc := range []struct {
		body  string
		short bool
		want  error
	}{
		{"abc", false, nil}, {"abcd", false, errIntegrity}, {"ab", false, errIntegrity},
		{"aBc", false, errIntegrity}, {"abc", true, io.ErrUnexpectedEOF},
	} {
		s := bundle.Source{Content: strings.NewReader(tc.body), Expected: bundle.File{Size: 3, SHA256: pack.Digest([]byte("abc"))}}
		w := &atomicProbe{short: tc.short}
		if err := copyMember(w, "dst", s); !errors.Is(err, tc.want) || w.renamed != (tc.want == nil) {
			t.Fatalf("%+v: %v renamed=%t", tc, err, w.renamed)
		}
	}
}

type projectionFiles struct{ Volume }

func (projectionFiles) Read(name string) (*os.File, error) { return os.Open(name) }

func TestG1Projection(t *testing.T) {
	const src = "../../cmd/helixweave/testdata/g1"
	var h pack.BundleHandoff
	raw, err := os.ReadFile(src + "/bundle.json")
	if err != nil || json.Unmarshal(raw, &h) != nil {
		t.Fatal("invalid G1 fixture", err)
	}
	manifest, err := os.ReadFile(src + "/manifest.json")
	if err != nil {
		t.Fatal(err)
	}
	p := Publication{Run: h.Run, Attempt: h.Attempt, ID: h.Generation, Digest: pack.Digest(manifest)}
	g, err := readProjection(projectionFiles{}, src, p)
	want := Metric{ID: "fragments", Source: "counts", Value: "17", Unit: "count"}
	if err != nil || len(g.Metrics) != 1 || g.Metrics[0] != want || len(g.Artifacts) != 1 ||
		g.Artifacts[0].ID != want.Source || g.Artifacts[0].Path != "data/counts.tsv" {
		t.Fatal(g, err)
	}
}
