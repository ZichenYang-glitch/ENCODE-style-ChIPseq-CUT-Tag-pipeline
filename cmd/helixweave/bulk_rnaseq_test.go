package main

import (
	"bytes"
	"database/sql"
	"encoding/json"
	"fmt"
	"io/fs"
	"maps"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const bulkDir = "../../packs/bulk-rnaseq"

func TestBulkRNASeqCompile(t *testing.T) {
	const upstream = "../../src/encode_pipeline/contracts/nfcore_rnaseq"
	var provenance struct {
		Commit, Release string
		Files           []struct {
			Path, SHA256 string
			Vendored     string `json:"vendored_as"`
		}
	}
	requireOK(t, json.Unmarshal([]byte(readFixture(t, upstream, "provenance.json")), &provenance))
	if len(provenance.Files) != 3 || provenance.Release != "3.26.0" || provenance.Commit != "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4" {
		t.Fatal("unexpected upstream revision")
	}
	for _, f := range provenance.Files {
		src := readFixture(t, bulkDir, "upstream/"+f.Path)
		if src != readFixture(t, upstream, f.Vendored) || pack.Digest([]byte(src)) != f.SHA256 {
			t.Fatalf("source drift in %s", f.Path)
		}
	}

	root, err := openReference(bulkDir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Compile(root)
	requireOK(t, err)
	if a.Upstream() != "nf-core/rnaseq" || a.Revision() != provenance.Commit || a.Entrypoint() != "main.nf" || !a.Tables() || len(a.Processes()) != 6 {
		t.Fatal("unexpected upstream identity or missing table checks")
	}

	generated := []string{"pack.lock.json", "workbench.schema.json"}
	// Include directory entries and inode changes, even for identical bytes.
	state := func(t *testing.T, dir string) map[string]string {
		t.Helper()
		files := map[string]string{}
		requireOK(t, fs.WalkDir(os.DirFS(dir), ".", func(name string, d fs.DirEntry, err error) error {
			if err != nil {
				return err
			}
			info, err := d.Info()
			if err == nil {
				files[name] = pack.FileStamp(info)
			}
			return err
		}))
		return files
	}
	for _, initial := range []string{"empty", "installed"} {
		t.Run(initial, func(t *testing.T) {
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir)))
			if initial == "empty" {
				for _, name := range generated {
					requireOK(t, os.Remove(filepath.Join(dir, name)))
				}
			}
			for _, tc := range []struct{ file, from, to string }{
				{"workflow.yaml", "skip_bbsplit: true", "skip_bbsplit: 'true'"},
				{"workflow.yaml", "skip_bbsplit: true", "skip_bbsplit: true\n    gencode: false"},
				{"workflow.yaml", "expose: [min_trimmed_reads,", "expose: [gencode, min_trimmed_reads,"},
				{"workflow.yaml", "slot: gtf", "slot: missing"},
				{"workflow.yaml", "false_value: ensembl", "false_value: gencode"},
				{"workflow.yaml", "param: gencode", "param: fasta"},
				{"workflow.yaml", "param: gencode", "param: input"},
				{"upstream/nextflow_schema.json", `["star_salmon",`, `["unavailable",`},
				{"upstream/assets/schema_input.json", `"file-path"`, `"unbound"`},
				{"dictionary.json", `"quantity": "tin_mean"`, `"quantity": "different"`},
			} {
				raw := readFixture(t, dir, tc.file)
				bad := strings.Replace(raw, tc.from, tc.to, 1)
				if raw == bad {
					t.Fatal("missing mutation", tc.file)
				}
				writeFixture(t, dir, tc.file, bad)
				before := state(t, dir)
				compilePack(t, dir, false)
				compilePack(t, dir, false, "--write")
				if !maps.Equal(before, state(t, dir)) {
					t.Fatal("failed compile changed directory", tc.file)
				}
				writeFixture(t, dir, tc.file, raw)
			}
			before := state(t, dir)
			preview := compilePack(t, dir, true)
			if !maps.Equal(before, state(t, dir)) {
				t.Fatal("preview changed directory")
			}
			for range 2 {
				if compilePack(t, dir, true, "--write") != preview {
					t.Fatal("write and preview disagree")
				}
				for _, name := range generated {
					if readFixture(t, dir, name) != readFixture(t, bulkDir, name) {
						t.Fatalf("generated %s differs", name)
					}
				}
			}
		})
	}
	var out bytes.Buffer
	if run([]string{"pack", "conformance", bulkDir, "--inputs-only", "--json"}, &out) != 0 {
		t.Fatal(out.String())
	}
	var report suiteReport
	requireOK(t, json.Unmarshal(out.Bytes(), &report))
	names := []string{"locked-compile", "seven-rows", "one-pair", "mate-reused", "mate-missing"}
	if !report.OK || report.Pack != "bulk-rnaseq" || report.Contract != pack.Digest(a.Projection()) || len(report.Cases) != len(names) {
		t.Fatal(out.String())
	}
	for i, c := range report.Cases {
		if c.ID != names[i] || c.Status != "pass" || len(c.Issues) != 0 {
			t.Fatal(out.String())
		}
	}
}

func bulkOutputPlan(t *testing.T, dir string) (*pack.AST, bundle.OutputPlan, []fixtureOutput, []string) {
	t.Helper()
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Load(root, pack.Digest([]byte(readFixture(t, dir, "pack.lock.json"))))
	requireOK(t, err)
	fr, err := openReference(dir + "/fixtures")
	requireOK(t, err)
	defer func() { _ = fr.Close() }()
	var cases []fixtureCase
	requireOK(t, readFixtureJSON(fr, "conformance.json", &cases))
	c := cases[0]
	confirmed, err := a.AdmitFixture(fr, c.Reference, c.References, c.Inputs, c.EngineParams)
	requireOK(t, err)
	doc, err := a.PlanDocument(confirmed.Inputs, confirmed.References, nil)
	requireOK(t, err)
	plan, err := bundle.Plan(a.ResultContract(), doc)
	requireOK(t, err)
	// Use the fixture inventory and distinct sample labels independently
	// of the compiled members. Two pairs of lanes share execution names.
	var pub fixturePublication
	requireOK(t, readFixtureJSON(fr, "publication.json", &pub))
	var names []string
	for _, out := range pub.Engine.Outputs {
		names = append(names, out.Output)
	}
	return a, plan, pub.Engine.Outputs, names
}

func TestBulkRNASeqOutputPaths(t *testing.T) {
	dir := t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir)))
	const fixed = "salmon.merged.tx2gene.tsv"
	original := readFixture(t, dir, "workflow.yaml")
	// Check both declaration orders with the actual Pack roles.
	start := strings.Index(original, "    - role: tx2gene")
	quant := strings.Index(original, "    - role: salmon_quant_transcript")
	end := strings.Index(original, "    - role: tin_summary")
	if start < 0 || quant <= start || end <= quant {
		t.Fatal("missing quantification declarations")
	}
	reordered := original[:start] + original[quant:end] + original[start:quant] + original[end:]
	for _, decl := range []string{reordered, original} {
		for _, name := range []string{"xalmon.merged.tx2gene.tsv", "s000001", "s000001/quant.sf", "s000001/quant.genes.sf", fixed} {
			writeFixture(t, dir, "workflow.yaml", strings.ReplaceAll(decl, fixed, name))
			conflict := strings.HasPrefix(name, "s000001")
			out := compilePack(t, dir, !conflict, "--write")
			if conflict && !strings.Contains(out, "overlapping output rules") {
				t.Fatalf("expected a path conflict for %s, got %s", name, out)
			}
		}
	}

	a, plan, _, names := bulkOutputPlan(t, dir)
	members, err := plan.Select(names)
	requireOK(t, err)
	if want := 28 + len(bulkTranscripts(a)); len(members) != want {
		t.Fatalf("expected %d distinct members, got %d", want, len(members))
	}
	for i, id := range "ABCDE" {
		for suffix, role := range map[string]string{"quant.sf": "salmon_quant_transcript", "quant.genes.sf": "salmon_quant_gene"} {
			name := fmt.Sprintf("star_salmon/s%06d/%s", i+1, suffix)
			if !slices.ContainsFunc(members, func(m bundle.Member) bool {
				return m.Path == name && m.Role == role && m.Kind == "sample" && m.Owner == string(id)
			}) {
				t.Fatalf("missing %s for owner %c", name, id)
			}
			without := slices.DeleteFunc(slices.Clone(names), func(path string) bool { return path == name })
			if _, err := plan.Select(without); err == nil {
				t.Fatalf("accepted missing %s", name)
			}
		}
	}
	if !slices.ContainsFunc(members, func(m bundle.Member) bool {
		return m.Path == "star_salmon/"+fixed && m.Role == "tx2gene" && m.Kind == "run" && m.Owner == ""
	}) {
		t.Fatal("missing shared tx2gene")
	}
}

// Conformance checks the captured bytes against the goldens. Feed those
// goldens into the publication reader to also inspect the per-table verdicts,
// including the diagnostic that cannot enter a published generation.
func TestBulkRNASeqMatrixMembership(t *testing.T) {
	a, plan, outputs, names := bulkOutputPlan(t, bulkDir)
	checkBulkMatrices(t, a, plan, outputs, names)
	if len(bulkTranscripts(a)) == 0 {
		t.Run("staged-transcripts", testStagedBulkTranscripts)
	}
}

func checkBulkMatrices(t *testing.T, a *pack.AST, plan bundle.OutputPlan, outputs []fixtureOutput, names []string) {
	t.Helper()
	transcripts := bulkTranscripts(a)
	sources, err := lifecycle.ExpectedSources(plan, names)
	requireOK(t, err)
	if len(sources) != 28+len(transcripts) || len(sources) != len(outputs) {
		t.Fatal("unexpected Bulk inventory", len(sources), len(outputs))
	}
	dir := t.TempDir()
	root, err := openReference(dir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	write := func(i int, body string) {
		t.Helper()
		s := &sources[i]
		writeFixture(t, dir, s.Path, body)
		s.Size, s.SHA = int64(len(body)), pack.Digest([]byte(body))
	}
	const role = "salmon_gene_counts"
	counts := -1
	for i, output := range outputs {
		if output.ArtifactID != sources[i].ID || output.Role != sources[i].Role || output.Output != sources[i].Path {
			t.Fatal("unexpected source order", output)
		}
		if output.Role == role {
			counts = i
		}
		requireOK(t, os.MkdirAll(filepath.Join(dir, filepath.Dir(output.Output)), 0700))
		write(i, readFixture(t, bulkDir+"/fixtures", output.Golden))
	}
	if counts < 0 {
		t.Fatal("missing gene counts")
	}
	observe := func() (lifecycle.Observation, error) {
		raw, err := json.Marshal(sources)
		requireOK(t, err)
		call := hook.Call{Root: root, Sources: sources, Receipt: pack.Digest(raw)}
		return lifecycle.Observe(t.Context(), a, hook.Site{}, call, plan, lifecycle.Publication{Run: "fixture", Attempt: "attempt"}, nil)
	}
	obs, err := observe()
	requireOK(t, err)
	if len(obs.Artifacts) != len(outputs) || len(obs.Proofs.Proofs) != len(outputs) || obs.Proofs.Tables == nil || len(obs.Metrics) != 20 {
		t.Fatal("incomplete synthetic observation")
	}
	// A is below the threshold but has a column. C is exactly at the
	// threshold. Only the missing B has sufficient evidence for exclusion.
	excluded := []bundle.Exclusion{{Sample: "B", Evidence: []string{"star_mapping", "star_counts.s000002"}}}
	want := map[string][2]string{
		role:                               {"estimated_count", "none"},
		"salmon_gene_counts_scaled":        {"estimated_count", "scaledTPM"},
		"salmon_gene_counts_length_scaled": {"estimated_count", "lengthScaledTPM"},
		"salmon_gene_lengths":              {"bp", "none"},
		"salmon_gene_tpm":                  {"tpm", "none"},
	}
	original := []string{"E", "D", "C", "A"}
	checkMembership := func(o lifecycle.Observation, published, unknown []string) {
		t.Helper()
		seen := map[string]bool{}
		for _, m := range o.Membership {
			columns, missing, mapping := original, []string{}, excluded
			if tx, ok := transcripts[m.Role]; ok {
				columns, mapping = tx.published, tx.excluded
			} else if _, ok := want[m.Role]; !ok {
				t.Fatal("unexpected matrix", m.Role)
			} else if m.Role == role {
				columns, missing = published, unknown
				raw, err := json.Marshal(m)
				requireOK(t, err)
				t.Logf("matrix_membership %s", raw)
			}
			if seen[m.Role] || m.ID == nil || *m.ID != m.Role ||
				!slices.Equal(m.Published, columns) || !slices.Equal(m.Unknown, missing) ||
				!reflect.DeepEqual(m.Mapping, mapping) || len(m.Trim) != 0 {
				t.Fatal(m)
			}
			seen[m.Role] = true
		}
		// The reader stops at the first unpublishable matrix.
		if !seen[role] || len(unknown) == 0 && len(seen) != len(want)+len(transcripts) {
			t.Fatal(o.Membership)
		}
	}
	checkMembership(obs, original, nil)
	remaining := maps.Clone(want)
	for _, item := range obs.Artifacts {
		if tx, ok := transcripts[item.Role]; ok {
			checkBulkTranscript(t, tx, item)
		}
		units, ok := remaining[item.Role]
		if !ok {
			continue
		}
		if item.Role == role {
			t.Logf("details %s", item.Details)
		}
		var details struct {
			Annotations []string            `json:"annotation_columns"`
			Columns     []map[string]string `json:"sample_columns"`
		}
		requireOK(t, json.Unmarshal(item.Details, &details))
		if item.Entity != "gene" || item.Unit != units[0] || item.Scaling != units[1] ||
			!slices.Equal(details.Annotations, []string{"gene_id", "gene_name"}) ||
			!reflect.DeepEqual(details.Columns, []map[string]string{
				{"column": "s000005", "sample_id": "E"}, {"column": "s000004", "sample_id": "D"},
				{"column": "s000003", "sample_id": "C"}, {"column": "s000001", "sample_id": "A"},
			}) {
			t.Fatal(item.Role, item.Unit, item.Scaling, details)
		}
		delete(remaining, item.Role)
	}
	if len(remaining) > 0 {
		t.Fatal("missing matrices", remaining)
	}
	if len(transcripts) != 0 {
		checkBulkTranscriptEdits(t, outputs, write, observe)
	}

	write(counts, "gene_id\tgene_name\ts000001\ts000005\ts000004\ts000003\nG1\tMarker\t5.75\t7.75\t6.75\t4.75\n")
	reordered, err := observe()
	requireOK(t, err)
	checkMembership(reordered, []string{"A", "E", "D", "C"}, nil)

	write(counts, "gene_id\tgene_name\ts000005\ts000004\ts000001\nG1\tMarker\t7.75\t6.75\t5.75\n")
	rejected, err := observe()
	if err == nil || rejected.Phase != "qc" || len(rejected.Membership) == 0 {
		t.Fatal("expected unexplained absence", err, rejected.Membership)
	}
	checkMembership(rejected, []string{"E", "D", "A"}, []string{"C"})
}

// Mount the authenticated intake routes on a loopback listener with the real
// store and a fresh scan registry. No site, executor or engine is installed.
func bulkIntake(t *testing.T, database *safefs.Root, dir string, fixture fixtureCase, first bool) (*pack.AST, pack.InputSources, func(string, string, record, ...int) record, func()) {
	t.Helper()
	root, err := openReference(bulkDir)
	requireOK(t, err)
	defer func() { _ = root.Close() }()
	a, err := pack.Load(root, pack.Digest([]byte(readFixture(t, bulkDir, "pack.lock.json"))))
	requireOK(t, err)
	files, err := openReference(dir)
	requireOK(t, err)
	t.Cleanup(func() { _ = files.Close() })
	sources, err := a.Register(files, fixture.Reference, fixture.References)
	requireOK(t, err)
	sources.Scanner = &pack.Scanner{Roots: map[string]*safefs.Root{"fixture": files}}
	sources.Engine = fixture.EngineParams

	ctx := t.Context()
	store, err := openStore(ctx, database)
	requireOK(t, err)
	store.ProjectDraft = a.ProjectStoredDraft
	api := httptest.NewUnstartedServer(nil)
	closeAPI := sync.OnceFunc(func() {
		api.Close()
		requireOK(t, store.Close())
	})
	t.Cleanup(closeAPI)
	if first {
		requireOK(t, store.PutUser(ctx, "u", "tester", "unused", "owner"))
	}
	for _, ref := range sources.References {
		requireOK(t, store.InstallReference(ctx, ref.Name, ref.Version, ref.ClosureSHA256))
	}
	now := time.Now()
	session, err := auth.NewSession("u", now, now.Add(time.Hour))
	requireOK(t, err)
	requireOK(t, store.PutSession(ctx, session.Record))
	token, err := auth.NewToken("u", auth.Read|auth.Draft, now, now.Add(time.Hour))
	requireOK(t, err)
	requireOK(t, store.PutSession(ctx, token.Record))
	origin := "http://" + api.Listener.Addr().String()
	api.Config.Handler, err = httpapi.New(httpapi.Config{Store: store, Workflow: a, Origin: origin, InputSources: sources})
	requireOK(t, err)
	api.Start()
	t.Setenv("HELIXWEAVE_URL", origin)
	t.Setenv("HELIXWEAVE_TOKEN", token.Value)
	request := func(method, path string, body record, status ...int) record {
		t.Helper()
		var data []byte
		var err error
		if body != nil {
			data, err = json.Marshal(body)
			requireOK(t, err)
		}
		req, err := http.NewRequestWithContext(ctx, method, api.URL+"/api/v1/"+path, bytes.NewReader(data))
		requireOK(t, err)
		req.Header.Set("Content-Type", "application/json")
		req.Header.Set("Origin", origin)
		req.Header.Set("X-CSRF-Token", session.CSRF)
		for _, c := range (auth.Validator{}).Cookies(session) {
			req.AddCookie(c)
		}
		resp, err := api.Client().Do(req)
		requireOK(t, err)
		defer func() { _ = resp.Body.Close() }()
		var out record
		requireOK(t, json.NewDecoder(resp.Body).Decode(&out))
		want := http.StatusOK
		if len(status) != 0 {
			want = status[0]
		}
		if resp.StatusCode != want {
			t.Fatalf("%s %s: HTTP %d (%v)", method, path, resp.StatusCode, out["code"])
		}
		return out
	}
	return a, sources, request, closeAPI
}

func TestBulkRNASeqConfirmation(t *testing.T) {
	dir, dbdir := t.TempDir(), t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir+"/fixtures")))
	var cases []fixtureCase
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "conformance.json")), &cases))
	good := cases[0]
	good.References = []*pack.Reference{good.Reference, cases[1].Reference}
	good.Reference = nil
	inputs := good.Inputs.(record)
	want := inputs["samples"].([]any)
	if good.ID != "seven-rows" || len(want) != 7 {
		t.Fatal("expected the seven-row control")
	}
	database, err := safefs.Open(safefs.Database, dbdir, safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	defer func() { _ = database.Close() }()
	_, _, request, stop := bulkIntake(t, database, dir, good, true)
	wf := request("GET", "workflows/bulk-rnaseq", nil)["workflow"].(record)
	if wf["tier"] != float64(1) || wf["qualification_tier"] != "standard" || wf["engine"] != "nextflow" || len(wf["hooks"].([]any)) != 0 || wf["ready"] != false {
		t.Fatal("expected a standard zero-hook Pack without a deployment")
	}

	const base = "workflows/bulk-rnaseq/"
	d := request("GET", base+"intake-draft", nil)
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	// A single scan of the parent directory would make repeated mates
	// ambiguous. Confirm one proposal per lane in the original sheet order.
	var commands []record
	for _, v := range want {
		row := v.(record)
		scan := request("POST", "intake-scans", record{"root_id": "fixture", "prefix": "reads/" + row["lane_id"].(string)})
		p := scan["pairing_proposal"].(record)
		if len(p["issues"].([]any)) != 0 || len(p["entries"].([]any)) != 1 {
			t.Fatalf("invalid proposal for %s", row["lane_id"])
		}
		commands = append(commands, record{"type": "apply_pairing", "pairing_proposal_id": p["proposal_id"], "proposal_digest": p["proposal_digest"]})
	}
	put["commands"] = commands
	d = request("PUT", base+"intake-draft", put)
	rows := d["sample_rows"].([]any)
	if len(rows) != len(want) {
		t.Fatal("lane lost")
	}
	samples := make([]any, len(rows))
	for i, v := range rows {
		cells := v.(record)["cells"].(record)
		for _, key := range []string{"library_id", "lane_id", "reference_id", "strandedness"} {
			cells[key] = want[i].(record)[key]
		}
		samples[i] = cells
	}
	put = editing(d)
	put["config"], put["sample_rows"] = inputs["config"], rows
	d = request("PUT", base+"intake-draft", put)
	if d["revision"] != float64(2) || d["pairing_confirmation"] == nil || !pack.EqualJSON(rows, d["sample_rows"]) {
		t.Fatal("metadata edit lost pairing")
	}
	checkBulkIntake(t, dir, d, want)
	req := editing(d)
	req["mode"], req["config"], req["samples"] = "issue_snapshot", d["config"], samples
	web := request("POST", base+"validate", req)
	if web["valid"] != true || web["snapshot_id"] == nil || web["samplesheet_sha256"] != good.SheetSHA {
		t.Fatal("unexpected confirmation", web["issues"])
	}
	stop()

	a, sources, request, stop := bulkIntake(t, database, dir, good, false)
	defer stop()
	cli := func(args ...string) record {
		t.Helper()
		var b bytes.Buffer
		if code := run(append(args, "--json"), &b); code != 0 {
			t.Fatalf("CLI %s failed (%d)", args[0], code)
		}
		var result record
		requireOK(t, json.Unmarshal(b.Bytes(), &result))
		return result
	}
	again := cli("draft", "get", a.ID())
	if !pack.EqualJSON(d, again) {
		t.Fatal("draft changed after reopening SQLite")
	}
	writeFixture(t, dir, "request.json", req)
	signed := cli("validate", a.ID(), "--file", filepath.Join(dir, "request.json"), "--issue-snapshot", "--if-revision", "2", "--contract-sha256", d["contract_sha256"].(string))
	if signed["valid"] != true || signed["snapshot_id"] == web["snapshot_id"] ||
		signed["snapshot_sha256"] != web["snapshot_sha256"] || signed["samplesheet_sha256"] != good.SheetSHA {
		t.Fatal("CLI and browser API confirmed different inputs")
	}
	db := serviceDB(t, dbdir)
	defer func() { _ = db.Close() }()
	checkBulkSnapshot(t, db, a, sources, d, web, inputs, dir)
	checkBulkSnapshot(t, db, a, sources, d, signed, inputs, dir)
	t.Logf("7 rows, 5 owners, 11 files, revision 2, HTTP and CLI snapshot %s, CSV %s", signed["snapshot_sha256"], good.SheetSHA)

	reject := func(name, code string, mutate func([]record, record)) {
		t.Helper()
		bad := maps.Clone(req)
		config := maps.Clone(req["config"].(record))
		copyRows := make([]record, len(samples))
		for i, v := range samples {
			copyRows[i] = maps.Clone(v.(record))
		}
		mutate(copyRows, config)
		bad["samples"], bad["config"] = copyRows, config
		res := request("POST", base+"validate", bad)
		if res["valid"] != false || res["snapshot_id"] != nil || res["snapshot_sha256"] != nil ||
			res["samplesheet_sha256"] != nil || res["issues"].([]any)[0].(record)["code"] != code {
			t.Fatalf("%s: unexpected validation result (%v)", name, res["issues"])
		}
		t.Logf("%s rejected (%s)", name, code)
	}
	const pairing = "PAIRING_CONFIRMATION_REQUIRED"
	reject("owner relabel", pairing, func(r []record, _ record) { r[2]["sample_id"] = "X" })
	reject("owner swap", pairing, func(r []record, _ record) { r[0]["fastq_1"], r[2]["fastq_1"] = r[2]["fastq_1"], r[0]["fastq_1"] })
	reject("lane swap", pairing, func(r []record, _ record) { r[0]["fastq_2"], r[1]["fastq_2"] = r[1]["fastq_2"], r[0]["fastq_2"] })
	reject("mate swap", pairing, func(r []record, _ record) { r[0]["fastq_1"], r[0]["fastq_2"] = r[0]["fastq_2"], r[0]["fastq_1"] })
	reject("lane conflict", "INVALID_INPUTS", func(r []record, _ record) { r[1]["strandedness"] = "forward" })
	reject("mixed revisions", "SINGLE_REFERENCE_REQUIRED", func(r []record, _ record) { r[2]["reference_id"] = cases[1].Reference.Version })
	reject("foreign reference", "INVALID_INPUTS", func(r []record, _ record) { r[2]["reference_id"] = "other" })
	for key, value := range (record{"min_trimmed_reads": 0, "min_mapped_reads": 101, "skip_bbsplit": false, "gencode": true, "input": "fake.csv", "gtf": "synthetic.gtf"}) {
		reject(key, "INVALID_INPUTS", func(_ []record, c record) { c[key] = value })
	}
	mate := want[0].(record)["fastq_2"].(string)
	missing := filepath.Join(dir, mate)
	requireOK(t, os.Rename(missing, missing+".away"))
	reject("removed mate", "INVALID_INPUTS", func([]record, record) {})
	other := readFixture(t, dir, want[1].(record)["fastq_2"].(string))
	if original := readFixture(t, dir, mate+".away"); original == other || len(original) != len(other) {
		t.Fatal("expected distinct equal-sized mates")
	}
	writeFixture(t, dir, mate, other)
	reject("replaced mate", "INVALID_INPUTS", func([]record, record) {})
	var signedCount, runs, attempts int
	requireOK(t, db.QueryRow("SELECT (SELECT count(*) FROM input_snapshots WHERE kind='snapshot'), (SELECT count(*) FROM runs), (SELECT count(*) FROM run_attempts)").Scan(&signedCount, &runs, &attempts))
	if signedCount != 2 || runs != 0 || attempts != 0 || !pack.EqualJSON(d, cli("draft", "get", a.ID())) {
		t.Fatal("unexpected snapshot, Run or Attempt")
	}
}

func checkBulkIntake(t *testing.T, dir string, d record, want []any) {
	t.Helper()
	raw, err := json.Marshal(d["intake"])
	requireOK(t, err)
	intake, err := pack.ParseIntake(raw)
	requireOK(t, err)
	if len(intake.Rows) != len(want) || len(intake.Bindings) != 11 || intake.Source["type"] != "scan" || intake.Revision != 2 {
		t.Fatal("incomplete intake")
	}
	byID := map[string]pack.Binding{}
	for _, b := range intake.Bindings {
		byID[b.ID] = b
	}
	for i, row := range intake.Rows {
		expected := want[i].(record)
		edit := d["sample_rows"].([]any)[i].(record)
		if edit["row_id"] != row.ID || row.Sample == nil || row.Library == nil || row.Lane == nil || row.Layout == nil || row.Reference == nil ||
			*row.Sample != expected["sample_id"] || *row.Library != expected["library_id"] || *row.Lane != expected["lane_id"] ||
			*row.Layout != expected["layout"] || *row.Reference != expected["reference_id"] || row.Fields["strandedness"] != expected["strandedness"] {
			t.Fatalf("row %d lost identity", i+1)
		}
		for j, id := range []*string{row.R1, row.R2} {
			col := fmt.Sprintf("fastq_%d", j+1)
			path := expected[col].(string)
			cell := edit["cells"].(record)[col]
			if path == "" {
				if id != nil || cell != "" || j != 1 || *row.Layout != "SE" {
					t.Fatalf("unexpected mate at row %d", i+1)
				}
				continue
			}
			if id == nil || *id != cell || !strings.HasPrefix(*id, "file-") {
				t.Fatalf("missing handle at row %d %s", i+1, col)
			}
			b := byID[*id]
			payload := []byte(readFixture(t, dir, path))
			if b.Kind != "local" || b.Root == nil || b.Path == nil || b.Size == nil || b.SHA == nil ||
				*b.Root != "fixture" || *b.Path != path || *b.Size != int64(len(payload)) || *b.SHA != pack.Digest(payload) {
				t.Fatalf("wrong file at row %d %s", i+1, col)
			}
			delete(byID, *id)
		}
	}
	if len(byID) != 0 {
		t.Fatal("unclaimed files")
	}
}

func checkBulkSnapshot(t *testing.T, db *sql.DB, a *pack.AST, sources pack.InputSources, d, response, expected record, dir string) {
	t.Helper()
	var payload []byte
	requireOK(t, db.QueryRow("SELECT canonical_payload FROM input_snapshots WHERE kind='snapshot' AND snapshot_id=?", response["snapshot_id"]).Scan(&payload))
	var snapshot struct {
		Version    int    `json:"schema_version"`
		Draft      string `json:"source_draft_id"`
		Revision   int    `json:"source_draft_revision"`
		Source     string `json:"source_draft_sha256"`
		Contract   string `json:"contract_sha256"`
		Digest     string `json:"admission_sha256"`
		Inputs     record
		Bindings   map[string]pack.ScanBinding
		References json.RawMessage
	}
	requireOK(t, json.Unmarshal(payload, &snapshot))
	if pack.Digest(payload) != response["snapshot_sha256"] || snapshot.Version != 2 || snapshot.Draft != d["draft_id"] ||
		snapshot.Revision != 2 || snapshot.Source != d["intake"].(record)["source"].(record)["snapshot_sha256"] ||
		snapshot.Contract != pack.Digest(a.Projection()) || len(snapshot.Bindings) != 11 {
		t.Fatal("wrong snapshot provenance")
	}
	for i, v := range snapshot.Inputs["samples"].([]any) {
		row := v.(record)
		if !pack.EqualJSON(row, d["sample_rows"].([]any)[i].(record)["cells"]) {
			t.Fatalf("snapshot changed row %d", i+1)
		}
		for _, k := range a.PathColumns() {
			if id := row[k].(string); id != "" {
				b := snapshot.Bindings[id]
				if b.Owner != row["sample_id"] || b.Column != k || b.Path != expected["samples"].([]any)[i].(record)[k] {
					t.Fatalf("misbound row %d %s", i+1, k)
				}
			}
		}
	}
	c, err := a.Admit(sources, snapshot.Inputs, snapshot.Bindings)
	requireOK(t, err)
	if c.Digest != snapshot.Digest || !bytes.Equal(c.References, snapshot.References) || !a.SameInputs(c.Inputs, expected) {
		t.Fatal("confirmed inputs changed on replay")
	}
	layout := pack.PlanFiles{SampleSheet: "plan/samples.csv", Parameters: "plan/params.json"}
	files, _, err := a.RenderPlan(layout, c.Inputs, c.Slots, sources.Engine)
	requireOK(t, err)
	csv := files[layout.SampleSheet]
	if !bytes.Equal(csv, c.Sheet) || pack.Digest(csv) != response["samplesheet_sha256"] || string(csv) != readFixture(t, dir, "samples.csv") {
		t.Fatal("sample sheet differs from the approved CSV")
	}
	var params record
	requireOK(t, json.Unmarshal(files[layout.Parameters], &params))
	if params["aligner"] != "star_salmon" || params["skip_bbsplit"] != true || params["input"] != layout.SampleSheet ||
		params["outdir"] != "results" || params["fasta"] != "synthetic.fa" || params["gtf"] != "synthetic.gtf" || params["gencode"] != true ||
		params["min_trimmed_reads"] != expected["config"].(record)["min_trimmed_reads"] || params["min_mapped_reads"] != expected["config"].(record)["min_mapped_reads"] {
		t.Fatal("unexpected parameters")
	}
}

// The same two files and the same draft handles must support both settings.
// Only the admitted revision supplies the annotation style.
func TestBulkRNASeqReferenceSwitch(t *testing.T) {
	const base = "workflows/bulk-rnaseq/"
	dir, dbdir := t.TempDir(), t.TempDir()
	requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir+"/fixtures")))
	var cases []fixtureCase
	requireOK(t, json.Unmarshal([]byte(readFixture(t, dir, "conformance.json")), &cases))
	on, off := cases[0].Reference, cases[1].Reference
	if on.Version == off.Version || on.ClosureSHA256 == off.ClosureSHA256 {
		t.Fatal("annotation change did not have a distinct identity")
	}
	database, err := safefs.Open(safefs.Database, dbdir, safefs.Options{TemporaryCI: true})
	requireOK(t, err)
	defer func() { _ = database.Close() }()
	registry := fixtureCase{References: []*pack.Reference{on, off}, EngineParams: cases[1].EngineParams}
	_, _, request, stop := bulkIntake(t, database, dir, registry, true)
	profiles := request("GET", base+"reference-profiles", nil)["profiles"].([]any)
	advertised := map[string]any{}
	for _, v := range profiles {
		row := v.(record)
		advertised[row["reference_profile_revision_id"].(string)] = row["manifest_sha256"]
	}
	if len(profiles) != 2 || advertised[on.Version] != on.ClosureSHA256 || advertised[off.Version] != off.ClosureSHA256 {
		t.Fatal("wrong advertised reference identities")
	}
	d := request("GET", base+"intake-draft", nil)
	pair := request("POST", "intake-scans", record{"root_id": "fixture", "prefix": "reads/L01"})["pairing_proposal"].(record)
	put := editing(d)
	put["sample_rows"] = d["sample_rows"]
	put["commands"] = []record{{"type": "apply_pairing", "pairing_proposal_id": pair["proposal_id"], "proposal_digest": pair["proposal_digest"]}}
	d = request("PUT", base+"intake-draft", put)
	layout := cases[0].PlanFiles
	var first record
	draftID := d["draft_id"]
	var a *pack.AST
	var sources pack.InputSources
	var plan map[string][]byte
	for _, ref := range []*pack.Reference{off, on} {
		want := ref == on
		row := d["sample_rows"].([]any)[0].(record)
		cells := maps.Clone(row["cells"].(record))
		cells["library_id"], cells["lane_id"], cells["strandedness"], cells["reference_id"] = "libA", "L01", "auto", ref.Version
		put = editing(d)
		put["sample_rows"] = []record{{"row_id": row["row_id"], "cells": cells}}
		for _, section := range []string{"config", "options"} {
			for key, value := range (record{"gencode": want, "GEN-CODE": !want, "annotation_style": "gencode"}) {
				bad := maps.Clone(put)
				bad[section] = record{key: value}
				request("PUT", base+"intake-draft", bad, http.StatusUnprocessableEntity)
			}
		}
		if !pack.EqualJSON(d, request("GET", base+"intake-draft", nil)) {
			t.Fatal("override changed draft")
		}
		d = request("PUT", base+"intake-draft", put)
		body := editing(d)
		body["mode"], body["samples"] = "issue_snapshot", []record{cells}
		for _, section := range []string{"config", "options"} {
			bad := maps.Clone(body)
			bad[section] = record{"gencode": !want}
			if r := request("POST", base+"validate", bad); r["valid"] != false || r["snapshot_id"] != nil {
				t.Fatalf("signed %s override", section)
			}
		}
		web := request("POST", base+"validate", body)
		if web["valid"] != true || web["snapshot_id"] == nil || web["samplesheet_sha256"] != cases[1].SheetSHA {
			t.Fatal("confirmation failed", web["issues"])
		}
		stop()
		registry.References[0], registry.References[1] = registry.References[1], registry.References[0]
		a, sources, request, stop = bulkIntake(t, database, dir, registry, false)
		if !pack.EqualJSON(d, request("GET", base+"intake-draft", nil)) {
			t.Fatal("changed draft after reopening")
		}
		writeFixture(t, dir, "confirm.json", body)
		var out bytes.Buffer
		if run([]string{"validate", a.ID(), "--file", filepath.Join(dir, "confirm.json"), "--issue-snapshot", "--if-revision", fmt.Sprint(d["revision"]), "--contract-sha256", d["contract_sha256"].(string), "--json"}, &out) != 0 {
			t.Fatal(out.String())
		}
		var cli record
		requireOK(t, json.Unmarshal(out.Bytes(), &cli))
		if cli["valid"] != true || cli["snapshot_id"] == web["snapshot_id"] || cli["snapshot_sha256"] != web["snapshot_sha256"] || cli["samplesheet_sha256"] != web["samplesheet_sha256"] {
			t.Fatal("CLI did not reproduce HTTP confirmation")
		}
		db := serviceDB(t, dbdir)
		replay := func(receipt record, selected *pack.Reference, flag bool, previous map[string][]byte) map[string][]byte {
			t.Helper()
			return replayBulkReference(t, db, a, sources, layout, receipt, selected, flag, previous)
		}
		one, two := replay(web, ref, want, plan), replay(cli, ref, want, plan)
		if !maps.EqualFunc(one, two, bytes.Equal) {
			t.Fatal("replays differ")
		}
		expected := 2
		if first == nil {
			first, plan = web, one
		} else {
			expected = 4
			if first["snapshot_sha256"] == web["snapshot_sha256"] || draftID != d["draft_id"] ||
				!maps.EqualFunc(replay(first, off, false, nil), plan, bytes.Equal) {
				t.Fatal("changed reference reused or rewrote prior snapshot")
			}
		}
		var count int
		requireOK(t, db.QueryRow("SELECT count(*) FROM input_snapshots WHERE kind='snapshot'").Scan(&count))
		requireOK(t, db.Close())
		if count != expected {
			t.Fatal("unexpected snapshot count", count)
		}
		t.Logf("revision %v reference %s closure %s gencode=%t HTTP/CLI snapshot %s plan %s", d["revision"], ref.Version, ref.ClosureSHA256, want, web["snapshot_sha256"], pack.Digest(one[layout.Parameters]))
	}
	stop()
	db, err := openStore(t.Context(), database)
	requireOK(t, err)
	defer func() { _ = db.Close() }()
	if db.InstallReference(t.Context(), off.Name, off.Version, on.ClosureSHA256) == nil {
		t.Fatal("reused prior revision for changed metadata")
	}
}

func replayBulkReference(t *testing.T, db *sql.DB, a *pack.AST, sources pack.InputSources, layout pack.PlanFiles, receipt record, selected *pack.Reference, flag bool, plan map[string][]byte) map[string][]byte {
	t.Helper()
	var raw []byte
	requireOK(t, db.QueryRow("SELECT canonical_payload FROM input_snapshots WHERE snapshot_id=?", receipt["snapshot_id"]).Scan(&raw))
	var env struct {
		Inputs     record
		Bindings   map[string]pack.ScanBinding
		References json.RawMessage
		Admission  string `json:"admission_sha256"`
	}
	requireOK(t, json.Unmarshal(raw, &env))
	var refs []struct {
		pack.Reference
		Flags record `json:"derived_params"`
	}
	requireOK(t, json.Unmarshal(env.References, &refs))
	if pack.Digest(raw) != receipt["snapshot_sha256"] || len(refs) != 1 || refs[0].Version != selected.Version ||
		refs[0].ClosureSHA256 != selected.ClosureSHA256 || refs[0].Flags["gencode"] != flag ||
		refs[0].Members[1].Metadata["annotation_style"] != selected.Members[1].Metadata["annotation_style"] {
		t.Fatal("missing or changed snapshot evidence")
	}
	c, err := a.Admit(sources, env.Inputs, env.Bindings)
	requireOK(t, err)
	if c.Digest != env.Admission || !bytes.Equal(c.References, env.References) {
		t.Fatal("admission drift")
	}
	files, _, err := a.RenderPlan(layout, c.Inputs, c.Slots, sources.Engine)
	requireOK(t, err)
	var params record
	requireOK(t, json.Unmarshal(files[layout.Parameters], &params))
	if params["gencode"] != flag || len(params) != 24 || params["gtf"] != "synthetic.gtf" || params["fasta"] != "synthetic.fa" ||
		pack.Digest(files[layout.SampleSheet]) != receipt["samplesheet_sha256"] {
		t.Fatal("wrong plan")
	}
	if plan != nil && a.CheckPlanFiles(layout, c.Inputs, c.Slots, sources.Engine, plan) == nil {
		t.Fatal("accepted old plan for new reference")
	}
	return files
}

// The inventory describes the pinned upstream version, not an implicit set of
// new write permissions. Compare it with the actual native groups and enums.
func TestBulkParameterCatalog(t *testing.T) {
	var result struct {
		Catalog []struct {
			Name, Group, Status string
			Hidden              bool
			Choices             []string
		} `json:"parameter_catalog"`
	}
	requireOK(t, json.Unmarshal([]byte(compilePack(t, bulkDir, true)), &result))
	native := record{}
	requireOK(t, json.Unmarshal([]byte(readFixture(t, bulkDir, "upstream/nextflow_schema.json")), &native))
	groups := native["$defs"].(record)
	pos, hidden := 0, 0
	totals := map[string]int{}
	for _, raw := range native["allOf"].([]any) {
		g := groups[strings.TrimPrefix(raw.(record)["$ref"].(string), "#/$defs/")].(record)
		props := g["properties"].(record)
		for _, name := range slices.Sorted(maps.Keys(props)) {
			if pos >= len(result.Catalog) {
				t.Fatalf("missing %s", name)
			}
			row := result.Catalog[pos]
			p := props[name].(record)
			if row.Name != name || row.Group != g["title"] || row.Hidden != (p["hidden"] == true) {
				t.Fatalf("wrong inventory entry %s: %+v", name, row)
			}
			if row.Hidden {
				hidden++
			}
			if values, ok := p["enum"].([]any); ok {
				if len(values) != len(row.Choices) {
					t.Fatal(name, "lost enum members")
				}
				for i, choice := range row.Choices {
					if choice != values[i] {
						t.Fatal(name, "altered enum member", i)
					}
				}
			}
			totals[row.Status]++
			pos++
		}
	}
	want := map[string]int{"editable": 2, "fixed": 17, "managed": 11, "reference": 3, "unmapped": 100}
	if len(groups) != 11 || pos != len(result.Catalog) || hidden != 22 || !maps.Equal(totals, want) {
		t.Fatal("unexpected upstream parameter coverage", pos, hidden, totals)
	}
}
