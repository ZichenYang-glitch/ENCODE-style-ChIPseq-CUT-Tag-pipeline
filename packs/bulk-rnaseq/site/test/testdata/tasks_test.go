// Loaded only by site/test/check_tasks.py via go test -overlay.
package runner

import (
	"bytes"
	"encoding/json"
	"errors"
	"io/fs"
	"os"
	"path/filepath"
	"slices"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const (
	prep        = "NFCORE_RNASEQ:PREPARE_GENOME:"
	rna         = "NFCORE_RNASEQ:RNASEQ:"
	filter      = rna + "FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:"
	strand      = filter + "FASTQ_SUBSAMPLE_FQ_SALMON:"
	bamQuant    = rna + "QUANTIFY_BAM_SALMON:SALMON_QUANT"
	pseudoQuant = rna + "QUANTIFY_PSEUDO_ALIGNMENT:SALMON_QUANT"
)

type bulkCandidate struct {
	Preview map[string]any
	Engine  struct{ Processes pack.ProcessInventory }
	Calls   map[string]struct {
		Profiles      []string
		Module, Scope string
		Tag           *string
		Max           int     `json:"max_per_owner"`
		Family        *string `json:"result_family"`
	}
}

func bulkTasks(t *testing.T) bulkCandidate {
	t.Helper()
	data, err := os.ReadFile(filepath.Join(os.Getenv("BULK_TASK_FIXTURE"), "tasks.json"))
	traceOK(t, err)
	var c bulkCandidate
	traceOK(t, json.Unmarshal(data, &c))
	return c
}

func TestBulkTaggedAuxiliary(t *testing.T) {
	c := bulkTasks(t)
	cases := []struct{ process, scope, tag, observed string }{
		{prep + "CUSTOM_CATADDITIONALFASTA", "run", "genome_transcriptome", "genome_transcriptome"},
		{filter + "BBMAP_BBSPLIT", "sample", "execution_token", "s000001"},
	}
	// Compile only the two counterexamples in a private copy. Keep the
	// candidate and both original controls unchanged.
	file := filepath.Join(os.Getenv("BULK_TASK_FIXTURE"), "tagged", "workflow.yaml")
	data, err := os.ReadFile(file)
	traceOK(t, err)
	for _, tc := range cases {
		tag := tc.tag
		if tc.scope == "sample" {
			tag = "{sample}"
		}
		key := `"` + tc.process + `": `
		data = bytes.Replace(data, []byte(key+`"image_only"`), []byte(key+`{"auxiliary_tag":"`+tag+`"}`), 1)
	}
	traceOK(t, os.WriteFile(file, data, 0600))
	tagged, _ := compileBulkFixture(t, "tagged", c.Preview)
	for _, tc := range cases {
		t.Run(tc.process, func(t *testing.T) {
			call := c.Calls[tc.process]
			if c.Engine.Processes[tc.process] != "image_only" || call.Tag == nil || *call.Tag != tc.tag || call.Scope != tc.scope || call.Family != nil {
				t.Fatal("missing or elevated selector")
			}
			// Counterfactual only: changing the mode still cannot preserve this tag.
			p := TracePlan{Processes: pack.ProcessInventory{tc.process: "auxiliary"}}
			row := TaskEvidence{Process: tc.process, Tag: tc.observed, Status: "COMPLETED"}
			if _, err := p.assign([]TaskEvidence{row}, true); !errors.Is(err, fs.ErrInvalid) {
				t.Fatal("unexpectedly represented tagged auxiliary")
			}
			row.Tag = "-"
			_, err := p.assign([]TaskEvidence{row}, true)
			traceOK(t, err)

			row.Tag = tc.observed
			rows := []TaskEvidence{row}
			rules, err := tagged.assign(rows, false)
			traceOK(t, err)
			owner := ""
			if tc.scope == "sample" {
				owner = "A"
			}
			if rows[0].Tag != tc.observed || rows[0].Sample != owner || len(rules[0]) != 0 {
				t.Fatal("lost tag, misattributed sample or claimed output")
			}
			t.Logf("tag %q rejected by legacy auxiliary, preserved by explicit control", tc.observed)
		})
	}
}

func compileBulkFixture(t *testing.T, name string, preview map[string]any) (TracePlan, string) {
	t.Helper()
	root := os.Getenv("BULK_TASK_FIXTURE")
	open := func(path string) *safefs.Root {
		r, err := safefs.Open(safefs.Reference, path, safefs.Options{})
		traceOK(t, err)
		t.Cleanup(func() { r.Close() })
		return r
	}
	a, err := pack.Compile(open(filepath.Join(root, name)))
	traceOK(t, err)
	if a.ID() != "bulk-rnaseq-test" || a.Version() != "1.0.0-alpha.4.test.1.replay" {
		t.Fatal("unexpected replay pack")
	}
	files := map[string]string{
		"additional_fasta": "a.fa", "bbsplit_fasta_list": "list.csv", "fasta": "f.fa", "gff": "f.gff",
		"gtf": "f.gtf", "hisat2_index": "h.idx", "salmon_index": "s.idx", "transcript_fasta": "t.fa",
	}
	for slot, path := range files {
		traceOK(t, os.WriteFile(filepath.Join(root, path), []byte(slot), 0600))
	}
	markers := open(root)
	ref, err := a.PrepareReference(markers, "fixture", "ref2", "synthetic", files, map[string]string{"annotation_style": "gencode"})
	traceOK(t, err)
	var inputs any
	data, err := os.ReadFile(filepath.Join(root, "inputs.json"))
	traceOK(t, err)
	traceOK(t, json.Unmarshal(data, &inputs))
	engine := map[string]any{"input": "plan/samples.csv", "outdir": "results"}
	f, err := a.AdmitFixture(markers, ref, nil, inputs, engine)
	traceOK(t, err)
	params, err := a.Parameters(f.Inputs, f.Slots, engine)
	traceOK(t, err)
	for key, value := range preview {
		if params[key] != value {
			t.Fatal("preview differs from admitted parameter", key)
		}
	}
	doc, err := a.PlanDocument(f.Inputs, f.References, nil)
	traceOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	traceOK(t, err)
	if len(p.Owners) != 2 || len(p.Rows) != 3 || p.ProcessesSHA == "" {
		t.Fatal("wrong frozen input plan")
	}
	plan := TracePlan{Processes: p.Processes, AuxiliaryTags: p.AuxiliaryTags, AuxiliaryOwners: p.AuxiliaryOwners}
	for _, r := range p.Tasks {
		plan.Rules = append(plan.Rules, TraceRule{Process: r.Process, Tag: r.Tag, Role: r.Role, Pattern: r.Pattern, Kind: r.Scope.Kind, Owner: r.Scope.ID, Cardinality: r.Cardinality})
	}
	return plan, a.LockDigest()
}

func TestBulkTaskCandidate(t *testing.T) {
	c := bulkTasks(t)
	review, lock := compileBulkFixture(t, "review", c.Preview)
	control, other := compileBulkFixture(t, "control", c.Preview)
	if lock == other || len(c.Preview) != 5 || len(c.Engine.Processes) != 13 || len(c.Calls) != 14 || c.Calls[prep+"BBMAP_BBSPLIT"].Tag != nil {
		t.Fatal("invalid declaration identity or scope")
	}
	if c.Calls[bamQuant].Family == nil || c.Calls[pseudoQuant].Family != nil || c.Calls[strand+"SALMON_QUANT"].Family != nil ||
		control.Processes[bamQuant] != "output" || review.Processes[strand+"SALMON_INDEX"] != "" {
		t.Fatal("mixed result families")
	}
	shared := []string{strand + "FQ_SUBSAMPLE", strand + "SALMON_QUANT", bamQuant,
		rna + "QUANTIFY_BAM_SALMON:QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:CUSTOM_TX2GENE",
		rna + "QUANTIFY_BAM_SALMON:QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:TXIMETA_TXIMPORT"}
	for name, call := range c.Calls {
		test := name != strand+"SALMON_INDEX"
		production := !test || slices.Contains(shared, name)
		if slices.Contains(call.Profiles, "test") != test || slices.Contains(call.Profiles, "production") != production ||
			call.Max != 1 || test != (review.Processes[name] == "image_only") {
			t.Fatal("wrong test projection", name)
		}
		if call.Module == "TXIMETA_TXIMPORT" && (call.Scope != "run" || call.Tag == nil || *call.Tag != "all_samples") {
			t.Fatal("lost merge tag", name)
		}
	}
	// Matching is strict even on an interrupted attempt. No status can
	// convert a pending selector or an unknown row into an admitted task.
	good := TaskEvidence{Process: bamQuant, Tag: "s000001", Status: "COMPLETED", Hash: "0123456789abcdef0123456789abcdef", Image: pack.Digest([]byte("fixture")), Attempt: 1}
	for name, mode := range c.Engine.Processes {
		if mode != "image_only" || review.Processes[name] != mode {
			t.Fatal(name)
		}
		for _, status := range []string{"COMPLETED", "FAILED", "CACHED"} {
			bad := good
			bad.Process, bad.Status = name, status
			if call := c.Calls[name]; call.Scope == "run" {
				bad.Tag = "-"
				if call.Tag != nil {
					bad.Tag = *call.Tag
				}
			}
			if status == "FAILED" {
				bad.Exit = 1
			}
			if _, err := review.assign([]TaskEvidence{bad}, false); !errors.Is(err, fs.ErrInvalid) {
				t.Fatal(name, status)
			}
		}
	}
	rows := []TaskEvidence{good, good}
	rows[0].Tag = "s000002"
	rows[0].Hash = "abcdefab0123456789abcdef01234567"
	matched, err := control.assign(rows, false)
	traceOK(t, err)
	if rows[0].Sample != "B" || rows[1].Sample != "A" || len(matched[1]) != 2 {
		t.Fatal("wrong sample or role count")
	}
	rows[1].Files = map[string]Member{
		"star_salmon/s000001/quant.sf":       {Role: "salmon_quant_transcript", SHA: pack.Digest([]byte("t")), Size: 1},
		"star_salmon/s000001/quant.genes.sf": {Role: "salmon_quant_gene", SHA: pack.Digest([]byte("g")), Size: 1},
	}
	if !rows[1].matchesFiles(matched[1], map[string]bool{}) || rows[1].matchesFiles(matched[0], map[string]bool{}) {
		t.Fatal("wrong per-sample file attribution")
	}
	// Try each wrong selector alone; a duplicate-key rejection could mask
	// an erroneous suffix match if the good row were always present.
	for _, bad := range [][]TaskEvidence{
		{good, good}, {{Process: bamQuant, Tag: "A"}}, {{Process: bamQuant, Tag: "s000003"}},
		{{Process: "SALMON_QUANT", Tag: good.Tag}}, {{Process: pseudoQuant, Tag: good.Tag}},
		{{Process: strand + "SALMON_QUANT", Tag: good.Tag}}, {good, {Process: "UNKNOWN", Tag: "-"}},
	} {
		if _, err := control.assign(bad, false); !errors.Is(err, fs.ErrInvalid) {
			t.Fatal("accepted misattribution", bad)
		}
	}

	parent := TraceReport{Intent: LaunchIntent{Attempt: "first"}, Tasks: []TaskEvidence{rows[1]}}
	traceOK(t, parent.bindProducers(TraceReport{}))
	hit := rows[1]
	hit.Status = "CACHED"
	for _, change := range []string{"none", "process", "tag", "owner", "hash", "image", "attempt", "files"} {
		row := hit
		switch change {
		case "process":
			row.Process = pseudoQuant
		case "tag":
			row.Tag = "s000002"
		case "owner":
			row.Sample = "B"
		case "hash":
			row.Hash = "0123456789abcdef0123456789abcde0"
		case "image":
			row.Image = pack.Digest([]byte("other"))
		case "attempt":
			row.Attempt++
		case "files":
			row.Files = nil
		}
		next := TraceReport{Intent: LaunchIntent{Attempt: "second"}, Tasks: []TaskEvidence{row}}
		err := next.bindProducers(parent)
		if change == "none" {
			traceOK(t, err)
			if next.Tasks[0].Origin != "first" || len(next.Reused) != 1 {
				t.Fatal("lost producer")
			}
		} else if !errors.Is(err, fs.ErrInvalid) {
			t.Fatal("accepted wrong cache identity", change)
		}
	}
	// Hold all other reuse inputs fixed, including the image and work hash.
	var l bundle.TraceLock
	task := bundle.Task{ProcessImage: bundle.ProcessImage{Process: bamQuant, Image: hit.Image}, Tag: hit.Tag, Hash: hit.Hash}
	key := l.ReuseKey(task, nil)
	task.Process = pseudoQuant
	if key == "" || key == l.ReuseKey(task, nil) {
		t.Fatal("reuse key crossed workflows")
	}
	t.Log("compiled test delta and isolated BAM control, two owners, one synthetic reuse")
}
