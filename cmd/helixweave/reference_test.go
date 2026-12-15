package main

import (
	"bytes"
	"compress/gzip"
	"encoding/json"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

func referenceCLI(t *testing.T, dir, root string, args ...string) json.RawMessage {
	t.Helper()
	var out bytes.Buffer
	cmd := []string{"pack", "reference", dir, "--reference-root", root, "--json"}
	if code := run(append(cmd, args...), &out); code != 0 || strings.Contains(out.String(), root) {
		t.Fatal(code, out.String())
	}
	return out.Bytes()
}

func TestPackReferenceSite(t *testing.T) {
	const fixtures = bulkDir + "/fixtures"
	root, site := t.TempDir(), t.TempDir()
	for _, file := range []string{"synthetic.fa", "synthetic.gtf"} {
		writeFixture(t, root, file, readFixture(t, fixtures, file))
	}
	var cases []fixtureCase
	requireOK(t, decodeManifest([]byte(readFixture(t, fixtures, "conformance.json")), &cases))
	lock := pack.Digest([]byte(readFixture(t, bulkDir, "pack.lock.json")))
	path := filepath.Join(site, "site.json")
	for i, style := range []string{"gencode", "ensembl"} {
		want := cases[i].Reference
		// Reverse the file arguments. The fixture independently fixes member
		// order, metadata placement, byte counts, file and closure digests.
		raw := referenceCLI(t, bulkDir, root, "--name", "fixture", "--version", want.Version,
			"--assembly", "synthetic", "--file", "gtf=synthetic.gtf", "--file", "fasta=synthetic.fa",
			"--metadata", "annotation_style="+style)
		writeFixture(t, site, "site.json", record{
			"PackDir": bulkDir, "PackLockSHA256": lock, "Volumes": record{"reference_root": root},
			"Reference": raw, "ReferenceRevisions": []string{want.Version},
		})
		var d deployment
		requireOK(t, loadConfig(path, &d))
		if !reflect.DeepEqual(d.Reference, want) {
			t.Fatalf("generated reference differs from fixture %d: %s", i, raw)
		}
		r := catalogCLI(t, path, "", "import", bulkDir, "--lock-sha256", lock, "--check-reference", want.Version)
		if r.Written || r.Checked != want.Version || !slices.Equal(r.Candidates, []pack.ReferenceCandidate{{Name: want.Name, Revision: want.Version}}) {
			t.Fatal(r)
		}
	}
	// A preparation must not confer trust on a later same-size replacement.
	writeFixture(t, root, "synthetic.fa", strings.Repeat("x", len(readFixture(t, root, "synthetic.fa"))))
	catalogCLI(t, path, "REFERENCE_INVALID", "import", bulkDir, "--lock-sha256", lock, "--check-reference", cases[1].Reference.Version)
}

func TestPackReferenceSingleFile(t *testing.T) {
	p := referenceCounter(t, "fixture-count", false)
	root := t.TempDir()
	requireOK(t, os.Mkdir(filepath.Join(root, "one"), 0700))
	want := namedSequenceRef(t, root, "v1", "one/file = 1")
	raw := referenceCLI(t, p.PackDir, root, "--name", want.Name, "--version", "v1", "--assembly", "synthetic", "--file", "sequence=one/file = 1")
	var got pack.Reference
	requireOK(t, decodeManifest(raw, &got))
	if !reflect.DeepEqual(&got, want) {
		t.Fatal(string(raw))
	}
}

func TestPackReferenceText(t *testing.T) {
	root := t.TempDir()
	data := strings.Repeat("marker\n", 10000)
	var buf bytes.Buffer
	w, err := gzip.NewWriterLevel(&buf, gzip.NoCompression)
	requireOK(t, err)
	_, err = w.Write([]byte(data))
	requireOK(t, err)
	requireOK(t, w.Close())
	writeFixture(t, root, "one.fa.gz", buf.String())
	writeFixture(t, root, "two.gtf", data)
	raw := referenceCLI(t, bulkDir, root, "--name", "test", "--version", "v1", "--assembly", "test",
		"--file", "fasta=one.fa.gz", "--file", "gtf=two.gtf", "--metadata", "annotation_style=ensembl")
	var ref pack.Reference
	requireOK(t, decodeManifest(raw, &ref))
	for i, content := range [][]byte{buf.Bytes(), []byte(data)} {
		if m := ref.Members[i]; m.Size != int64(len(content)) || m.SHA != pack.Digest(content) {
			t.Fatalf("expected digest of the exact file bytes, got %+v", m)
		}
	}
}

func TestPackReferenceErrors(t *testing.T) {
	root := t.TempDir()
	writeFixture(t, root, "private", "marker")
	writeFixture(t, root, "bad.gz", "marker")
	writeFixture(t, root, "binary", "\x00data")
	requireOK(t, os.Symlink("private", filepath.Join(root, "link")))
	requireOK(t, os.Link(filepath.Join(root, "private"), filepath.Join(root, "alias")))
	base := []string{"pack", "reference", bulkDir, "--reference-root", root, "--name", "fixture", "--version", "v1", "--assembly", "test", "--file", "fasta=private"}
	const meta = "annotation_style=ensembl"
	for _, tc := range []struct {
		want string
		args []string
	}{
		{"gtf", nil},
		{"assembly", []string{"--assembly", "other"}},
		{"annotation_style", []string{"--file", "gtf=missing"}},
		{"ensembl", []string{"--file", "gtf=missing", "--metadata", "annotation_style=unknown"}},
		{"metadata", []string{"--file", "gtf=missing", "--metadata", meta, "--metadata", "extra=bad"}},
		{"metadata", []string{"--metadata", meta, "--metadata", meta}},
		{"file", []string{"--file", "fasta=other"}},
		{"slots", []string{"--file", "gtf=missing", "--file", "extra=other"}},
		{"gtf", []string{"--file", "gtf=../private", "--metadata", meta}},
		{"gtf", []string{"--file", "gtf=" + filepath.Join(root, "private"), "--metadata", meta}},
		{"gtf", []string{"--file", "gtf=missing", "--metadata", meta}},
		{"gtf", []string{"--file", "gtf=link", "--metadata", meta}},
		{"compressed", []string{"--file", "gtf=bad.gz", "--metadata", meta}},
		{"MIME", []string{"--file", "gtf=binary", "--metadata", meta}},
		{"aliased", []string{"--file", "gtf=private", "--metadata", meta}},
		{"aliased", []string{"--file", "gtf=alias", "--metadata", meta}},
	} {
		var out bytes.Buffer
		code := run(slices.Concat(base, tc.args), &out)
		var result struct{ Error string }
		requireOK(t, json.Unmarshal(out.Bytes(), &result))
		if code == 0 || !strings.Contains(result.Error, tc.want) || strings.Contains(out.String(), "private") || strings.Contains(out.String(), root) || strings.Contains(out.String(), "closure_sha256") {
			t.Fatal(tc.args, code, out.String())
		}
	}
}
