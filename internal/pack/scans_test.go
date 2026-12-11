package pack

import (
	"encoding/json"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
	"os"
	"path/filepath"
	"testing"
	"time"
)

func TestScanConfirmation(t *testing.T) {
	dir := t.TempDir()
	root, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = root.Close() }()
	for _, name := range []string{"tumour_R1.fastq", "tumour_R2.fastq"} {
		if e = os.WriteFile(filepath.Join(dir, name), []byte("fixture"), 0600); e != nil {
			t.Fatal(e)
		}
	}
	a := &AST{}
	a.decl.Engine.Sheet = sheet{Columns: []string{"sample", "fastq_1", "fastq_2"}, Paths: []string{"fastq_1", "fastq_2"}}
	s := Scanner{Roots: map[string]*safefs.Root{"input": root}}
	v, e := s.Scan(t.Context(), a, "user", "draft", "contract", 1, "input", "", "")
	if e != nil {
		t.Fatal(e)
	}
	sha := v["proposal_digest"].(string)
	proposal := v["pairing_proposal"].(object)
	id := proposal["proposal_id"].(string)
	if proposal["proposal_digest"] != sha || len(proposal) != 11 || v["scan_id"] != proposal["scan_id"] {
		t.Fatal("invalid proposal")
	}
	delete(proposal, "proposal_digest")
	raw, e := json.Marshal(proposal)
	if e != nil {
		t.Fatal(e)
	}
	raw, e = jcs.Transform(raw)
	if e != nil || Digest(raw) != sha {
		t.Fatal("seal mismatch", e)
	}
	confirm := func(user, draft, digest string, rev int64) error {
		pair, bindings, e := s.Confirm(t.Context(), user, draft, "contract", id, digest, rev)
		if e == nil {
			if len(pair.Entries) != 1 || len(bindings) != 2 {
				t.Fatal("missing pair")
			}
			for _, b := range bindings {
				if b.SHA != Digest([]byte("fixture")) {
					t.Fatal(b)
				}
			}
		}
		return e
	}
	if e = confirm("user", "draft", sha, 1); e != nil {
		t.Fatal(e)
	}
	for _, err := range []error{confirm("other", "draft", sha, 1), confirm("user", "other", sha, 1), confirm("user", "draft", sha, 2), confirm("user", "draft", "invalid", 1)} {
		if err == nil {
			t.Fatal("accepted mismatched confirmation")
		}
	}
	if e = os.WriteFile(filepath.Join(dir, "tumour_R1.fastq"), []byte("changed-size"), 0600); e != nil {
		t.Fatal(e)
	}
	if confirm("user", "draft", sha, 1) == nil {
		t.Fatal("accepted changed file")
	}
	s.scans[id].expires = time.Now().Add(-time.Minute)
	if confirm("user", "draft", sha, 1) == nil {
		t.Fatal("accepted expired proposal")
	}
}
