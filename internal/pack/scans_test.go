package pack

import (
	"context"
	"encoding/json"
	"fmt"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"testing/synctest"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/gowebpki/jcs"
)

func pairedScan(t *testing.T) (string, *Scanner, *AST) {
	t.Helper()
	dir := t.TempDir()
	root, e := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if e != nil {
		t.Fatal(e)
	}
	t.Cleanup(func() { _ = root.Close() })
	for _, name := range []string{"tumour_R1.fastq", "tumour_R2.fastq"} {
		if e = os.WriteFile(filepath.Join(dir, name), []byte("fixture"), 0600); e != nil {
			t.Fatal(e)
		}
	}
	a := &AST{}
	a.decl.Engine.Sheet = sheet{Columns: []string{"sample", "fastq_1", "fastq_2"}, Paths: []string{"fastq_1", "fastq_2"}}
	s := Scanner{Roots: map[string]*safefs.Root{"input": root}}
	return dir, &s, a
}

func TestScanConfirmation(t *testing.T) {
	dir, s, a := pairedScan(t)
	v, e := s.Scan(t.Context(), a, "user", "draft", "contract", 1, "input", "", "", nil)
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

func compileGenericFilePack(t *testing.T, extraDecl, sampleSchema string) *AST {
	t.Helper()
	dir, r := fixture(t)
	decl := strings.NewReplacer(
		"expose_columns: [sample, fragments]", "expose_columns: [sample, input_file]",
		"path_columns: []", "path_columns: [input_file]"+extraDecl,
	).Replace(fixtureText(t, dir, "workflow.yaml"))
	put(t, dir, "workflow.yaml", []byte(decl))
	put(t, dir, "upstream/sample.json", []byte(sampleSchema))
	a, err := Compile(r)
	if err != nil {
		t.Fatal(err)
	}
	return a
}

func TestGenericPathColumnDeclarations(t *testing.T) {
	baseSchema := `{"$schema":"` + draft + `","type":"object","additionalProperties":false,"required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"file-path","exists":true,"pattern":"\\.tsv$"}}}`
	a := compileGenericFilePack(t, "", baseSchema)
	if !slices.Equal(a.PathColumns(), []string{"input_file"}) || !a.Controlled() || a.hasReadPaths() {
		t.Fatalf("unexpected path metadata: cols=%v controlled=%v", a.PathColumns(), a.Controlled())
	}
	if strings.Contains(string(a.Projection()), "fastq_1") {
		t.Fatalf("projection fabricated fastq_1: %s", a.Projection())
	}
	// Plain string without format:file-path and mapped sample_id -> sample also compile.
	plain := `{"$schema":"` + draft + `","type":"object","additionalProperties":false,"required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string"}}}`
	mapped := compileGenericFilePack(t, "\n    column_map: {sample_id: sample}", plain)
	if !slices.Equal(mapped.PathColumns(), []string{"input_file"}) {
		t.Fatal(mapped.PathColumns())
	}

	// Reject invalid path column declarations.
	dir, r := fixture(t)
	baseDecl := fixtureText(t, dir, "workflow.yaml")
	for name, tc := range map[string]struct{ expose, paths, schema string }{
		"multi-generic": {
			"[sample, file_a, file_b]", "[file_a, file_b]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","file_a","file_b"],"properties":{"sample":{"type":"string"},"file_a":{"type":"string","format":"file-path"},"file_b":{"type":"string","format":"file-path"}}}`,
		},
		"mixed-fastq-generic": {
			"[sample, fastq_1, input_file]", "[fastq_1, input_file]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","fastq_1","input_file"],"properties":{"sample":{"type":"string"},"fastq_1":{"type":"string","format":"file-path"},"input_file":{"type":"string","format":"file-path"}}}`,
		},
		"fastq2-only": {
			"[sample, fastq_2]", "[fastq_2]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","fastq_2"],"properties":{"sample":{"type":"string"},"fastq_2":{"type":"string","format":"file-path"}}}`,
		},
		"sample-as-path": {
			"[sample, fragments]", "[sample]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","fragments"],"properties":{"sample":{"type":"string","format":"file-path"},"fragments":{"type":"integer"}}}`,
		},
		"non-string-path": {
			"[sample, input_file]", "[input_file]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"integer"}}}`,
		},
		"directory-path": {
			"[sample, input_file]", "[input_file]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"directory-path"}}}`,
		},
		"mime-path": {
			"[sample, input_file]", "[input_file]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"file-path","mimetype":"text/plain"}}}`,
		},
		"unbound-file-format": {
			"[sample, input_file]", "[]",
			`{"$schema":"` + draft + `","type":"object","required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"file-path"}}}`,
		},
		"missing-sample-column": {
			"[input_file]", "[input_file]",
			`{"$schema":"` + draft + `","type":"object","required":["input_file"],"properties":{"input_file":{"type":"string","format":"file-path"}}}`,
		},
	} {
		t.Run(name, func(t *testing.T) {
			decl := strings.NewReplacer(
				"expose_columns: [sample, fragments]", "expose_columns: "+tc.expose,
				"path_columns: []", "path_columns: "+tc.paths,
			).Replace(baseDecl)
			put(t, dir, "workflow.yaml", []byte(decl))
			put(t, dir, "upstream/sample.json", []byte(tc.schema))
			if _, err := Compile(r); err == nil {
				t.Fatalf("compiled invalid declaration %s", name)
			}
		})
	}
}

func TestGenericFileScanAndAdmission(t *testing.T) {
	schema := `{"$schema":"` + draft + `","type":"object","additionalProperties":false,"required":["sample","input_file"],"properties":{"sample":{"type":"string"},"input_file":{"type":"string","format":"file-path","pattern":"\\.tsv(\\.gz)?$"}}}`
	a := compileGenericFilePack(t, "", schema)

	intakeDir := t.TempDir()
	outside := filepath.Join(t.TempDir(), "secret.tsv")
	put(t, filepath.Dir(outside), "secret.tsv", []byte("secret\n"))
	put(t, intakeDir, "a.tsv", []byte("col\n1\n"))
	put(t, intakeDir, "sample_R1.tsv", []byte("col\n2\n"))
	put(t, intakeDir, "b.tsv.gz", []byte("gz-fixture"))
	put(t, intakeDir, "notes.txt", []byte("ignored by pattern"))
	if err := os.Symlink(outside, filepath.Join(intakeDir, "escape.tsv")); err != nil {
		t.Fatal(err)
	}
	root, err := safefs.Open(safefs.Reference, intakeDir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = root.Close() }()

	scanner := &Scanner{Roots: map[string]*safefs.Root{"intake": root}}
	if _, err := scanner.Scan(t.Context(), a, "user", "draft", "contract", 1, "intake", "../outside", "", nil); err == nil {
		t.Fatal("accepted path traversal prefix")
	}
	res, err := scanner.Scan(t.Context(), a, "user", "draft", "contract", 1, "intake", "", "", nil)
	if err != nil {
		t.Fatal(err)
	}
	files := res["files"].([]object)
	for _, f := range files {
		if f["display_path"] == "escape.tsv" {
			t.Fatal("symlink exposed by scan")
		}
	}
	proposal := res["pairing_proposal"].(object)
	entries := proposal["entries"].([]any)
	if len(proposal["issues"].([]any)) != 0 || len(entries) != 3 {
		t.Fatalf("unexpected generic proposal: %+v", proposal)
	}
	gotSamples := map[string]string{}
	for _, raw := range entries {
		cells := raw.(object)["cells"].(object)
		if _, hasFastq := cells["fastq_1"]; hasFastq {
			t.Fatalf("generic scan emitted fastq_1: %+v", cells)
		}
		if _, hasLayout := cells["layout"]; hasLayout {
			t.Fatalf("generic scan emitted layout: %+v", cells)
		}
		gotSamples[cells["sample"].(string)] = cells["input_file"].(string)
	}
	// sample_R1.tsv must keep "sample_R1" instead of applying read-end parsing.
	for _, want := range []string{"a", "b", "sample_R1"} {
		if gotSamples[want] == "" {
			t.Fatalf("missing sample %s in %+v", want, gotSamples)
		}
	}

	// Confirm, check IntakeRow projection and AST.Confirm, then Admit -> native sample sheet.
	id := proposal["proposal_id"].(string)
	sha := res["proposal_digest"].(string)
	pair, bindings, err := scanner.Confirm(t.Context(), "user", "draft", "contract", id, sha, 1)
	if err != nil || len(pair.Entries) != 3 || len(bindings) != 3 {
		t.Fatalf("confirm failed: %v %+v %+v", err, pair, bindings)
	}
	rows := []WorkbenchRow{}
	intakeRows := []Row{}
	intakeBindings := []Binding{}
	admitted := map[string]AdmittedFile{}
	for i, entry := range pair.Entries {
		ref := entry.Cells["input_file"]
		b := bindings[ref]
		if b.Column != "input_file" {
			t.Fatalf("binding column = %q, want input_file", b.Column)
		}
		wr := WorkbenchRow{ID: "row-" + string(rune('1'+i)), Cells: entry.Cells}
		rows = append(rows, wr)
		ir := wr.IntakeRow()
		if ir.R1 != nil || ir.R2 != nil || ir.Fields["input_file"] != ref {
			t.Fatalf("IntakeRow remapped generic file to read slot: %+v", ir)
		}
		intakeRows = append(intakeRows, ir)
		refCopy, rootCopy, pathCopy, shaCopy := ref, b.Root, b.Path, b.SHA
		sizeCopy := b.Size
		intakeBindings = append(intakeBindings, Binding{
			ID: ref, Kind: "local", Scope: "project", SourceFile: &refCopy,
			Root: &rootCopy, Path: &pathCopy, Size: &sizeCopy, SHA: &shaCopy,
			Checksum: Checksum{Status: "unavailable"},
		})
		admitted[ref] = AdmittedFile{Root: root, RootID: b.Root, Path: b.Path, SHA256: b.SHA, Size: b.Size}
	}
	intakeDoc := IntakeDraftV1{
		Kind: "IntakeDraft", Version: "1.0", ID: "draft", Revision: 1, Pack: a.ID(),
		Source:   object{"type": "scan", "snapshot_sha256": sha},
		Bindings: intakeBindings, Rows: intakeRows, Issues: []DraftIssue{},
	}
	rawIntake, err := json.Marshal(intakeDoc)
	if err != nil {
		t.Fatal(err)
	}
	if err := a.Confirm(rawIntake, 1, admitted); err != nil {
		t.Fatalf("AST.Confirm rejected valid generic IntakeDraft: %v", err)
	}
	// Reject generic IntakeDraft if it masquerades via r1_binding_id.
	badIntake := intakeDoc
	badRows := slices.Clone(intakeRows)
	badRef := pair.Entries[0].Cells["input_file"]
	badRows[0].R1 = &badRef
	badIntake.Rows = badRows
	rawBad, _ := json.Marshal(badIntake)
	if err := a.Confirm(rawBad, 1, admitted); err == nil {
		t.Fatal("AST.Confirm accepted generic file masquerading as r1_binding_id")
	}

	inputs, err := a.WorkbenchInputs(object{}, object{}, rows)
	if err != nil {
		t.Fatal(err)
	}
	conf, err := a.Admit(InputSources{Scanner: scanner}, inputs, bindings)
	if err != nil {
		t.Fatalf("Admit failed: %v", err)
	}
	wantSheet := "sample\tinput_file\na\ta.tsv\nb\tb.tsv.gz\nsample_R1\tsample_R1.tsv\n"
	if string(conf.Sheet) != wantSheet || len(conf.Files) != 3 {
		t.Fatalf("sheet = %q, files = %d, want %q", conf.Sheet, len(conf.Files), wantSheet)
	}

	// Reject unconfirmed raw path, swapped owner, wrong column, empty file, and post-confirm file change.
	rawPathInputs := object{"config": object{}, "options": object{}, "samples": []any{object{"sample": "a", "input_file": "a.tsv"}}}
	if _, err := a.Admit(InputSources{Scanner: scanner}, rawPathInputs, nil); err == nil {
		t.Fatal("Admit accepted unconfirmed raw path")
	}
	emptyInputs := object{"config": object{}, "options": object{}, "samples": []any{object{"sample": "a", "input_file": ""}}}
	if _, err := a.Admit(InputSources{Scanner: scanner}, emptyInputs, nil); err == nil {
		t.Fatal("Admit accepted empty input_file")
	}
	wrongColBindings := map[string]ScanBinding{}
	for k, v := range bindings {
		v.Column = "fastq_1"
		wrongColBindings[k] = v
	}
	if _, err := a.Admit(InputSources{Scanner: scanner}, inputs, wrongColBindings); err == nil {
		t.Fatal("Admit accepted fastq_1 binding for input_file")
	}
	put(t, intakeDir, "a.tsv", []byte("col\n9\n"))
	if _, err := a.Admit(InputSources{Scanner: scanner}, inputs, bindings); err == nil {
		t.Fatal("Admit accepted equal-length modified file")
	}
	put(t, intakeDir, "a.tsv", []byte("col\n999\n"))
	if _, _, err := scanner.Confirm(t.Context(), "user", "draft", "contract", id, sha, 1); err == nil {
		t.Fatal("Confirm accepted modified file")
	}
	scanner.scans[id].expires = time.Now().Add(-time.Minute)
	if _, _, err := scanner.Confirm(t.Context(), "user", "draft", "contract", id, sha, 1); err == nil {
		t.Fatal("Confirm accepted expired proposal")
	}

	// Same-name conflicts (nested duplicate & cross-extension) and invalid sample names fail closed.
	conflictDir := t.TempDir()
	put(t, conflictDir, "a.tsv", []byte("1\n"))
	if err := os.MkdirAll(filepath.Join(conflictDir, "sub"), 0700); err != nil {
		t.Fatal(err)
	}
	put(t, filepath.Join(conflictDir, "sub"), "a.tsv", []byte("2\n"))
	conflictRoot, err := safefs.Open(safefs.Reference, conflictDir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = conflictRoot.Close() }()
	cs := &Scanner{Roots: map[string]*safefs.Root{"conflict": conflictRoot}}
	cres, err := cs.Scan(t.Context(), a, "user", "draft", "contract", 1, "conflict", "", "", nil)
	if err != nil {
		t.Fatal(err)
	}
	cp := cres["pairing_proposal"].(object)
	cIssues := cp["issues"].([]any)
	if len(cp["entries"].([]any)) != 0 || len(cIssues) != 1 || cIssues[0].(object)["code"] != "AMBIGUOUS_SAMPLE_FILE" {
		t.Fatalf("expected AMBIGUOUS_SAMPLE_FILE blocking proposal, got %+v", cp)
	}
	if conflict := cIssues[0].(object); conflict["path"] != "sub/a.tsv" || conflict["hint"] != "a.tsv" {
		t.Fatal("ambiguous files must identify both affected paths", conflict)
	}
	if _, _, err := cs.Confirm(t.Context(), "user", "draft", "contract", cp["proposal_id"].(string), cres["proposal_digest"].(string), 1); err == nil {
		t.Fatal("Confirm accepted ambiguous same-name files")
	}

	// Invalid sample ID & empty matching directory fail closed.
	badDir := t.TempDir()
	put(t, badDir, "bad!name.tsv", []byte("1\n"))
	badRoot, err := safefs.Open(safefs.Reference, badDir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = badRoot.Close() }()
	bs := &Scanner{Roots: map[string]*safefs.Root{"bad": badRoot}}
	bres, err := bs.Scan(t.Context(), a, "user", "draft", "contract", 1, "bad", "", "", nil)
	if err != nil {
		t.Fatal(err)
	}
	bp := bres["pairing_proposal"].(object)
	if len(bp["issues"].([]any)) != 1 || bp["issues"].([]any)[0].(object)["code"] != "INVALID_SAMPLE_ID" {
		t.Fatalf("expected INVALID_SAMPLE_ID, got %+v", bp)
	}

	emptyDir := t.TempDir()
	put(t, emptyDir, "notes.txt", []byte("non-matching"))
	emptyRoot, err := safefs.Open(safefs.Reference, emptyDir, safefs.Options{})
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = emptyRoot.Close() }()
	es := &Scanner{Roots: map[string]*safefs.Root{"empty": emptyRoot}}
	eres, err := es.Scan(t.Context(), a, "user", "draft", "contract", 1, "empty", "", "", nil)
	if err != nil {
		t.Fatal(err)
	}
	ep := eres["pairing_proposal"].(object)
	if len(ep["issues"].([]any)) != 1 || ep["issues"].([]any)[0].(object)["code"] != "NO_COMPATIBLE_FILES" {
		t.Fatalf("expected NO_COMPATIBLE_FILES, got %+v", ep)
	}
}

type slowConfirmation struct {
	context.Context
}

func (c slowConfirmation) Err() error {
	time.Sleep(2 * time.Second)
	return c.Context.Err()
}

func acceptGroupPage(object) (bool, error) { return true, nil }

func TestConfirmChecksExpiryAtAdmission(t *testing.T) {
	synctest.Test(t, func(t *testing.T) {
		_, s, a := pairedScan(t)
		v, err := s.Scan(t.Context(), a, "u", "d", "c", 1, "input", "", "", acceptGroupPage)
		if err != nil {
			t.Fatal(err)
		}
		id := v["pairing_proposal"].(object)["proposal_id"].(string)
		digest := v["proposal_digest"].(string)
		time.Sleep(299 * time.Second)
		_, files, err := s.Confirm(slowConfirmation{t.Context()}, "u", "d", "c", id, digest, 1)
		if err != nil || len(files) != 2 {
			t.Fatal("in-flight confirmation expired", err)
		}
		if _, _, err = s.Confirm(t.Context(), "u", "d", "c", id, digest, 1); err == nil {
			t.Fatal("expired confirmation accepted")
		}
	})
}

func TestGroupPagesKeepPairsTogether(t *testing.T) {
	dir, s, a := pairedScan(t)
	for i := 0; i < 100; i++ {
		put(t, dir, fmt.Sprintf("a%03d.txt", i), nil)
		for n := 1; n <= 2; n++ {
			put(t, dir, fmt.Sprintf("s%03d_R%d.fq", i, n), []byte("fixture"))
		}
	}
	scan := func(cursor string, fits GroupPageFit) (object, error) {
		return s.Scan(t.Context(), a, "u", "d", "c", 1, "input", "", cursor, fits)
	}
	// Force shrinking both on the first request and when resuming a cursor.
	fits := func(page object) (bool, error) { return len(page["files"].([]object)) <= 50, nil }
	v, err := scan("", fits)
	if err != nil {
		t.Fatal(err)
	}
	id := v["pairing_page"].(object)["proposal_id"].(string)
	digest := v["proposal_digest"].(string)
	seen := map[string]bool{}
	for {
		part := v["pairing_page"].(object)
		entries := part["entries"].([]object)
		files := v["files"].([]object)
		if len(entries) == 0 || len(entries) > 25 || len(files) != len(entries)*2 {
			t.Fatal("unexpected page size", len(entries), len(files))
		}
		if v["pairing_proposal"] != nil || v["proposal_digest"] != digest || part["proposal_digest"] != digest || part["proposal_id"] != id {
			t.Fatal("invalid page")
		}
		for i, entry := range entries {
			for n := 0; n < 2; n++ {
				col := fmt.Sprintf("fastq_%d", n+1)
				ref := entry["cells"].(map[string]string)[col]
				if ref != files[2*i+n]["file_ref"] || seen[ref] {
					t.Fatal("split pair or duplicate file")
				}
				seen[ref] = true
			}
		}
		cursor, _ := v["next_cursor"].(string)
		if cursor == "" {
			break
		}
		if _, err = scan(cursor, nil); err == nil {
			t.Fatal("cursor switched views")
		}
		v, err = scan(cursor, fits)
		if err != nil {
			t.Fatal(err)
		}
	}
	pair, files, err := s.Confirm(t.Context(), "u", "d", "c", id, digest, 1)
	if err != nil || len(pair.Entries) != 101 || len(files) != 202 || len(seen) != len(files) {
		t.Fatal(len(pair.Entries), len(files), len(seen), err)
	}
	for ref := range files {
		if !seen[ref] {
			t.Fatal("confirmed a file missing from the pages")
		}
	}
}

func TestGroupPageRejections(t *testing.T) {
	dir, s, a := pairedScan(t)
	scan := func(cursor string, fits GroupPageFit) (object, error) {
		return s.Scan(t.Context(), a, "u", "d", "c", 1, "input", "", cursor, fits)
	}
	if _, err := scan("", func(object) (bool, error) { return false, nil }); err != ErrScanTooLarge || len(s.scans) != 0 {
		t.Fatal("oversized single group was published", err)
	}

	// One entry followed by a duplicate-read diagnostic on a page of its own.
	put(t, dir, "tumour_R1.fq", nil)
	fits := func(page object) (bool, error) { return page["pairing_proposal"] == nil, nil }
	first, err := scan("", fits)
	if err != nil {
		t.Fatal(err)
	}
	cursor := first["next_cursor"].(string)
	id := first["pairing_page"].(object)["proposal_id"].(string)
	last, err := scan(cursor, fits)
	if err != nil {
		t.Fatal(err)
	}
	issues := last["pairing_page"].(object)["issues"].([]object)
	if last["complete"] != true || len(issues) != 1 || issues[0]["code"] != "AMBIGUOUS_READ_PAIR" || last["proposal_digest"] != first["proposal_digest"] {
		t.Fatal("missing conflict on final page")
	}
	if _, _, err := s.Confirm(t.Context(), "u", "d", "c", id, first["proposal_digest"].(string), 1); err == nil {
		t.Fatal("confirmed despite a late conflict")
	}
	s.scans[id].expires = time.Now().Add(-time.Minute)
	if _, err := scan(cursor, fits); err == nil {
		t.Fatal("accepted expired cursor")
	}
}
