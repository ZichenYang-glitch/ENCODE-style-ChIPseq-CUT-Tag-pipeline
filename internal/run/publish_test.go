package run

import (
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
