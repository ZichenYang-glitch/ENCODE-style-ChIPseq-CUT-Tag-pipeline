// Loaded into internal/runner only by the offline Pack test's go -overlay.
package runner

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io/fs"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestBulkProductionReview(t *testing.T) {
	dir := os.Getenv("PRODUCTION_REVIEW_FIXTURE")
	read := func(name string) []byte {
		t.Helper()
		raw, err := os.ReadFile(filepath.Join(dir, name))
		traceOK(t, err)
		return raw
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	traceOK(t, err)
	defer root.Close()
	a, err := pack.Load(root, pack.Digest(read("pack.lock.json")))
	traceOK(t, err)
	var table struct {
		Processes map[string]struct {
			Coordinate string `json:"image_coordinate"`
		}
	}
	traceOK(t, json.Unmarshal(read("production-images.json"), &table))
	names := map[string]bool{}
	images := map[string]TaskImage{}
	for process, row := range table.Processes {
		names[process] = true
		images[process] = TaskImage{SHA256: pack.Digest([]byte(row.Coordinate))}
	}
	outputs := map[string]bool{
		"CUSTOM_TX2GENE": true, "RSEQC_TIN": true, "SALMON_QUANT": true,
		"STAR_ALIGN": true, "MULTIQC": true, "TXIMETA_TXIMPORT": true,
	}
	approved := a.Processes()
	if len(names) != 56 || names["BBMAP_BBSPLIT"] || !names["FASTQC"] || !maps.Equal(approved, names) {
		t.Fatal("wrong production scope")
	}

	for _, backend := range []string{"docker", "apptainer"} {
		t.Run(backend, func(t *testing.T) {
			// A cancelled context reaches the Docker inspect boundary without
			// spawning the client. SIF stand-ins are inert coordinate strings.
			ctx, cancel := context.WithCancel(t.Context())
			cancel()
			site := Site{Engine: "nextflow", Version: "25.10.2", Runtime: backend, TaskImages: maps.Clone(images)}
			temp := t.TempDir()
			for name, ref := range site.TaskImages {
				ref.Image = "example.invalid/review@sha256:" + ref.SHA256
				if backend == "apptainer" {
					ref.Image = filepath.Join(temp, ref.SHA256+".sif")
					traceOK(t, os.WriteFile(ref.Image, []byte(table.Processes[name].Coordinate), 0600))
				}
				site.TaskImages[name] = ref
			}
			var admission ImageAdmission
			if err := admission.CheckTasks(ctx, site, approved); backend == "docker" && !errors.Is(err, context.Canceled) || backend == "apptainer" && err != nil {
				t.Fatal("image-field check not reached", err)
			}
			// Cancellation stops at the first inspect in an unordered map.
			// Check every Docker selector in isolation as well.
			if backend == "docker" {
				for name, ref := range site.TaskImages {
					row := site
					row.TaskImages = map[string]TaskImage{name: ref}
					if !errors.Is(row.CheckImages(ctx, map[string]bool{name: approved[name]}), context.Canceled) {
						t.Fatal("inspect boundary not reached", name)
					}
				}
				t.Log("56 selectors reach the cancelled Docker inspect boundary, no client launched")
			} else {
				if len(admission.sifs) != 34 {
					t.Fatal("wrong number of measured SIF stand-ins", len(admission.sifs))
				}
				t.Log("56 selectors verified against 34 coordinate-text SIF stand-ins")
			}
			for _, change := range []string{"outputs-only", "missing", "extra", "case", "test", "digest"} {
				bad := site
				bad.TaskImages = maps.Clone(site.TaskImages)
				switch change {
				case "outputs-only":
					maps.DeleteFunc(bad.TaskImages, func(name string, _ TaskImage) bool { return !outputs[name] })
				case "missing":
					delete(bad.TaskImages, "FASTQC")
				case "extra":
					bad.TaskImages["UNLISTED"] = bad.TaskImages["FASTQC"]
				case "case":
					bad.TaskImages["fastqc"] = bad.TaskImages["FASTQC"]
					delete(bad.TaskImages, "FASTQC")
				case "test":
					bad.TaskImages["BBMAP_BBSPLIT"] = bad.TaskImages["FASTQC"]
					delete(bad.TaskImages, "FASTQC")
				case "digest":
					// Every row must fail before inspect, regardless of map order.
					for name, ref := range bad.TaskImages {
						ref.SHA256 = pack.Digest([]byte("wrong"))
						bad.TaskImages[name] = ref
					}
				}
				if err := bad.CheckImages(ctx, approved); !errors.Is(err, fs.ErrInvalid) {
					t.Fatal("did not reject", change, err)
				}
			}
			t.Log("rejected 6 outputs only, missing, extra, same-size rename, test substitution and wrong digest")
		})
	}

	// S2f counterexample. The same process without a handoff cannot
	// represent even one tagged sample, or two untagged rows.
	proposed := TracePlan{Processes: pack.ProcessInventory{"FASTQC": "auxiliary"}}
	one := TaskEvidence{Process: "FASTQC", Tag: "-"}
	if _, err := proposed.assign([]TaskEvidence{one}, true); err != nil {
		t.Fatal(err)
	}
	for _, rows := range [][]TaskEvidence{
		{{Process: "FASTQC", Tag: "s000001"}},
		{{Process: "FASTQC", Tag: "s000001"}, {Process: "FASTQC", Tag: "s000002"}},
		{one, one},
	} {
		if _, err := proposed.assign(rows, true); !errors.Is(err, fs.ErrInvalid) {
			t.Fatal("unsupported ownership")
		}
	}

	fr, err := safefs.Open(safefs.Reference, os.Getenv("BULK_REVIEW_INPUTS"), safefs.Options{})
	traceOK(t, err)
	defer fr.Close()
	data, err := pack.Read(fr, "conformance.json", 1<<20)
	traceOK(t, err)
	var fixtures []struct {
		Inputs    any
		Reference *pack.Reference
		Engine    map[string]any `json:"engine_params"`
	}
	traceOK(t, json.Unmarshal(data, &fixtures))
	f := fixtures[0]
	admitted, err := a.AdmitFixture(fr, f.Reference, nil, f.Inputs, f.Engine)
	traceOK(t, err)
	doc, err := a.PlanDocument(admitted.Inputs, admitted.References, nil)
	traceOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	traceOK(t, err)
	if len(p.Processes) != len(names) {
		t.Fatal("incomplete dictionary")
	}
	plan := TracePlan{Processes: p.Processes}
	for name := range names {
		if outputs[name] {
			if p.Processes[name] != "output" {
				t.Fatal("missing output selector", name)
			}
			continue
		}
		if p.Processes[name] != "image_only" {
			t.Fatal("unexpected task rights", name)
		}
		// Even a partial attempt must reject a row before binding producers.
		for _, task := range []TaskEvidence{
			{Process: name, Tag: "-", Status: "COMPLETED"},
			{Process: name, Tag: "s000001", Status: "COMPLETED"},
			{Process: name, Tag: "unknown", Status: "COMPLETED"},
			{Process: name, Tag: "-", Status: "FAILED", Exit: 1},
			{Process: name, Tag: "-", Status: "CACHED", Origin: "prior"},
		} {
			if _, err := plan.assign([]TaskEvidence{task}, false); !errors.Is(err, fs.ErrInvalid) {
				t.Fatal("accepted image-only task", name, task.Tag, task.Status)
			}
		}
	}
	t.Log("50 image-only names each reject untagged, sample-tagged, unknown-tagged, failed and cached tasks")
	keys := map[[2]string]bool{}
	var paths []string
	for _, rule := range p.Tasks {
		keys[[2]string{rule.Process, rule.Tag}] = true
		paths = append(paths, rule.Pattern)
	}
	if len(p.Rows) != 7 || len(p.Owners) != 5 || len(keys) != 18 || len(paths) != 31 || !keys[[2]string{"SALMON_QUANT", "s000001"}] || !keys[[2]string{"MULTIQC", "-"}] {
		t.Fatal("unexpected synthetic output plan")
	}
	if _, err := p.Select(paths); err != nil {
		t.Fatal(err)
	}
	for i := range paths {
		if _, err := p.Select(slices.Delete(slices.Clone(paths), i, i+1)); err == nil {
			t.Fatal("missing required output", paths[i])
		}
	}
	t.Log("7 rows, 5 owners, 18 planned task keys, 31 required outputs, 31 omissions rejected")
}

func TestBulkOrdinaryExecution(t *testing.T) {
	t.Run("previous", func(t *testing.T) { ordinary(t, false) })
	t.Run("salmon", func(t *testing.T) { ordinary(t, true) })
}

func ordinary(t *testing.T, salmon bool) {
	dir := os.Getenv("BULK_EXECUTION_FIXTURE")
	version, rules, files := "1.0.0-alpha.4.execution.3.images.1", 36, 32
	if salmon {
		dir = os.Getenv("BULK_SALMON_FIXTURE")
		version, rules, files = "1.0.0-alpha.4.execution.4.images.1", 44, 40
	}
	rawLock, err := os.ReadFile(filepath.Join(dir, "pack.lock.json"))
	traceOK(t, err)
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	traceOK(t, err)
	defer root.Close()
	a, err := pack.Load(root, pack.Digest(rawLock))
	traceOK(t, err)
	if a.ID() != "bulk-rnaseq" || a.Version() != version || a.ReviewOnly() || a.Tables() != salmon || a.Delivery() != salmon || len(a.TaskCoordinates()) != 55 {
		t.Fatalf("unexpected ordinary Bulk Pack: id=%s version=%s review=%v tables=%v", a.ID(), a.Version(), a.ReviewOnly(), a.Tables())
	}

	// Synthetic 2-sample PE inputs + 2-file rnaseq-reference-v1.
	resDir := t.TempDir()
	for _, f := range []string{"genome.fa", "genes.gtf", "A_1.fq.gz", "A_2.fq.gz", "B_1.fq.gz", "B_2.fq.gz"} {
		traceOK(t, os.WriteFile(filepath.Join(resDir, f), []byte("synthetic "+f), 0600))
	}
	resRoot, err := safefs.Open(safefs.Reference, resDir, safefs.Options{})
	traceOK(t, err)
	defer resRoot.Close()
	ref, err := a.PrepareReference(resRoot, "synth", "ref2", "synth",
		map[string]string{"fasta": "genome.fa", "gtf": "genes.gtf"},
		map[string]string{"annotation_style": "gencode"})
	traceOK(t, err)
	inputs := map[string]any{
		"config": map[string]any{"min_trimmed_reads": 10000, "min_mapped_reads": 5},
		"samples": []any{
			map[string]any{"sample_id": "A", "library_id": "L1", "lane_id": "1", "layout": "PE", "reference_id": "ref2", "strandedness": "auto", "fastq_1": "A_1.fq.gz", "fastq_2": "A_2.fq.gz"},
			map[string]any{"sample_id": "B", "library_id": "L2", "lane_id": "1", "layout": "PE", "reference_id": "ref2", "strandedness": "reverse", "fastq_1": "B_1.fq.gz", "fastq_2": "B_2.fq.gz"},
		},
		"options": map[string]any{},
	}
	engine := map[string]any{"input": "plan/samples.csv", "outdir": "results"}
	layout := pack.PlanFiles{SampleSheet: "plan/samples.csv", Parameters: "plan/params.json"}
	admitted, err := a.AdmitFixture(resRoot, ref, nil, inputs, engine)
	traceOK(t, err)
	rendered, _, err := a.RenderPlan(layout, admitted.Inputs, admitted.Slots, engine)
	traceOK(t, err)
	var params map[string]any
	traceOK(t, json.Unmarshal(rendered["plan/params.json"], &params))
	if params["gencode"] != true || params["skip_bbsplit"] != true || params["skip_pseudo_alignment"] != true || params["aligner"] != "star_salmon" || !strings.Contains(params["rseqc_modules"].(string), "tin") {
		t.Fatalf("unexpected rendered params: %+v", params)
	}
	if params["pipelines_testdata_base_path"] != "." || len(params) != 25 || params["validate_params"] != nil {
		t.Fatalf("ordinary Bulk params must add only the local testdata base: %+v", params)
	}
	if err := a.CheckPlanFiles(layout, admitted.Inputs, admitted.Slots, engine, rendered); err != nil {
		t.Fatalf("unchanged plan failed replay: %v", err)
	}
	extraEngine := maps.Clone(engine)
	extraEngine["pipelines_testdata_base_path"] = "plan"
	if _, _, err := a.RenderPlan(layout, admitted.Inputs, admitted.Slots, extraEngine); err == nil || !strings.Contains(err.Error(), "unexpected engine key") {
		t.Fatalf("EngineParams accepted pipelines_testdata_base_path: %v", err)
	}
	changed := maps.Clone(params)
	changed["pipelines_testdata_base_path"] = "plan"
	changedRaw, err := json.Marshal(changed)
	traceOK(t, err)
	changedFiles := maps.Clone(rendered)
	changedFiles["plan/params.json"] = changedRaw
	if a.CheckPlanFiles(layout, admitted.Inputs, admitted.Slots, engine, changedFiles) == nil {
		t.Fatal("replay accepted a replaced locked testdata directory")
	}
	var legacyOutputs map[string]bool
	if legacyDir := os.Getenv("BULK_EXECUTION_LEGACY"); legacyDir != "" && !salmon {
		rawLegacyLock, err := os.ReadFile(filepath.Join(legacyDir, "pack.lock.json"))
		traceOK(t, err)
		legacyRoot, err := safefs.Open(safefs.Reference, legacyDir, safefs.Options{})
		traceOK(t, err)
		defer legacyRoot.Close()
		legacy, err := pack.Load(legacyRoot, pack.Digest(rawLegacyLock))
		traceOK(t, err)
		if legacy.Version() != "1.0.0-alpha.4.execution.2.images.1" || !bytes.Equal(legacy.ResultContract(), a.ResultContract()) ||
			!maps.Equal(legacy.TaskCoordinates(), a.TaskCoordinates()) || !maps.Equal(legacy.OutputProcesses(), a.OutputProcesses()) {
			t.Fatal("legacy execution pack changed contract, mapping or output processes")
		}
		legacyOutputs = legacy.OutputProcesses()
		oldAdmitted, err := legacy.AdmitFixture(resRoot, ref, nil, inputs, engine)
		traceOK(t, err)
		oldRendered, _, err := legacy.RenderPlan(layout, oldAdmitted.Inputs, oldAdmitted.Slots, engine)
		traceOK(t, err)
		var oldParams map[string]any
		traceOK(t, json.Unmarshal(oldRendered["plan/params.json"], &oldParams))
		if len(oldParams) != 24 || oldParams["pipelines_testdata_base_path"] != nil {
			t.Fatalf("unexpected legacy params: %+v", oldParams)
		}
		want := maps.Clone(oldParams)
		want["pipelines_testdata_base_path"] = "."
		if !pack.EqualJSON(params, want) || !bytes.Equal(rendered["plan/samples.csv"], oldRendered["plan/samples.csv"]) {
			t.Fatal("new execution pack changed inputs beyond the locked testdata directory")
		}
	}
	doc, err := a.PlanDocument(admitted.Inputs, admitted.References, nil)
	traceOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	traceOK(t, err)
	if len(p.Owners) != 2 || len(p.InternalImages) != 55 || len(p.Tasks) != rules || len(p.AuxiliaryTags)+len(p.AuxiliaryOwners) != 0 {
		t.Fatalf("unexpected execution plan: owners=%d images=%d rules=%d", len(p.Owners), len(p.InternalImages), len(p.Tasks))
	}
	plan := TracePlan{Source: a.GitSource(), Processes: p.Processes, InternalImages: p.InternalImages}
	for _, r := range p.Tasks {
		plan.Rules = append(plan.Rules, TraceRule{Process: r.Process, Tag: r.Tag, Role: r.Role, Pattern: r.Pattern, Kind: r.Scope.Kind, Owner: r.Scope.ID, Cardinality: r.Cardinality, PublishedDirectory: r.PublishedDirectory})
	}

	rawProfile, err := os.ReadFile(os.Getenv("BULK_EXECUTION_PROFILE"))
	traceOK(t, err)
	src, err := filepath.Abs("../../packs/bulk-rnaseq")
	traceOK(t, err)
	rawTemplate, err := os.ReadFile(filepath.Join(src, "site/nextflow.json"))
	traceOK(t, err)
	var site Site
	traceOK(t, json.Unmarshal(rawTemplate, &site))
	traceOK(t, json.Unmarshal(rawProfile, &site))
	site.Runtime = "docker"
	if site.Engine != "nextflow" || site.Version != "25.10.2" || !site.IncludeNextflowConfig || site.NextflowProfile != "" {
		t.Fatalf("unexpected ordinary Bulk site profile: %+v", site)
	}
	driverConfig := site.nextflowConfig(a.OutputProcesses())
	if !bytes.HasPrefix(driverConfig, []byte("includeConfig \"${projectDir}/nextflow.config\"\n")) ||
		!bytes.Contains(driverConfig, []byte("docker.enabled=true\n")) ||
		bytes.Contains(driverConfig, []byte("apptainer.enabled=true")) ||
		bytes.Contains(driverConfig, []byte("pipelines_testdata_base_path")) ||
		bytes.Contains(driverConfig, []byte("validate_params")) {
		t.Fatalf("unexpected ordinary Docker driver config: %s", driverConfig)
	}
	if legacyOutputs != nil && !bytes.Equal(driverConfig, site.nextflowConfig(legacyOutputs)) {
		t.Fatal("driver config changed between legacy and new execution packs")
	}
	d, intent, work := setup(t, "nextflow", "docker")
	d.Site.TaskImages = site.TaskImages

	const (
		prep   = "NFCORE_RNASEQ:PREPARE_GENOME:"
		rna    = "NFCORE_RNASEQ:RNASEQ:"
		filter = rna + "FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:"
		star   = rna + "ALIGN_STAR:STAR_ALIGN"
		mark   = rna + "BAM_MARKDUPLICATES_PICARD:"
		qc     = rna + "BAM_QC_RNASEQ:"
		bam    = rna + "QUANTIFY_BAM_SALMON:"
	)
	var trace bytes.Buffer
	fmt.Fprintln(&trace, strings.ReplaceAll(traceFields, ",", "\t"))
	link := func(process, tag string) string {
		return filepath.Join(work, "runs/run/attempts/a1/outputs", process, fmt.Sprintf("%x", tag))
	}
	id := 0
	emitWithImage := func(process, tag, img string, suffixes ...string) {
		id++
		hash := pack.Digest(fmt.Appendf(nil, "%d/%s/%s", id, process, tag))[:32]
		wdir := "runs/run/cache/work/" + hash[:2] + "/" + hash[2:]
		fmt.Fprintf(&trace, "%d\t%s/%s\t100\t%s\t%s\tmarker\tCOMPLETED\t0\t100\t110\t121\t21\t8\t12.5\t1000\t1000\t0\t0\t0\t0\t%s\t1\t%s\n",
			id, hash[:2], hash[2:8], process, tag, img, filepath.Join(work, wdir))
		for _, suffix := range suffixes {
			file := tag + suffix
			if strings.HasPrefix(suffix, "salmon.merged.") {
				file = suffix
			}
			body := process + "/" + file
			if suffix == ".summary.txt" {
				body = "Bam_file\tTIN(mean)\tTIN(median)\tTIN(stdev)\n" + tag + ".markdup.sorted.bam\t72.125\t74.50\t8.25\n"
			}
			putTrace(t, d.Work, wdir+"/"+file, body)
			if suffix == "/quant.sf" {
				file = tag
			}
			tr := link(process, tag)
			traceOK(t, os.MkdirAll(tr, 0700))
			traceOK(t, os.Symlink(filepath.Join(work, wdir, file), filepath.Join(tr, file)))
		}
	}
	emit := func(process, tag string, suffixes ...string) {
		emitWithImage(process, tag, site.TaskImages[process].Image, suffixes...)
	}

	for _, tag := range []string{"s000002", "s000001"} {
		emit(star, tag, ".Log.final.out", ".SJ.out.tab")
		emit(mark+"PICARD_MARKDUPLICATES", tag, ".markdup.sorted.bam")
		emit(mark+"SAMTOOLS_INDEX", tag, ".markdup.sorted.bam.bai")
		emit(mark+"BAM_STATS_SAMTOOLS:SAMTOOLS_FLAGSTAT", tag, ".markdup.sorted.bam.flagstat")
		emit(mark+"BAM_STATS_SAMTOOLS:SAMTOOLS_IDXSTATS", tag, ".markdup.sorted.bam.idxstats")
		emit(qc+"SUBREAD_FEATURECOUNTS", tag, ".featureCounts.tsv.summary")
		emit(qc+"BAM_RSEQC:RSEQC_BAMSTAT", tag, ".bam_stat.txt")
		emit(qc+"BAM_RSEQC:RSEQC_INFEREXPERIMENT", tag, ".infer_experiment.txt")
		emit(qc+"BAM_RSEQC:RSEQC_READDISTRIBUTION", tag, ".read_distribution.txt")
		emit(qc+"BAM_RSEQC:RSEQC_TIN", tag, ".summary.txt")
		emit(rna+"BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_COMBINED:UCSC_BEDGRAPHTOBIGWIG", tag, ".bigWig")
		emit(filter+"FASTQ_FASTQC_UMITOOLS_TRIMGALORE:FASTQC", tag, "_raw_1_fastqc.html", "_raw_1_fastqc.zip", "_raw_2_fastqc.html", "_raw_2_fastqc.zip")
	}
	// Internal steps: MAKE_TRANSCRIPTS_FASTA, SALMON_INDEX, repeated sample-tagged
	// SALMON_QUANT, TXIMETA_TXIMPORT (all_samples), empty tag, and a newly added
	// unnamed internal process sharing an admitted image.
	emit(prep+"MAKE_TRANSCRIPTS_FASTA", "genome.fa")
	emit(filter+"FASTQ_SUBSAMPLE_FQ_SALMON:SALMON_INDEX", "transcripts.fa")
	const merge = bam + "QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:"
	if salmon {
		emit(bam+"SALMON_QUANT", "s000002", "/quant.sf")
		emit(bam+"SALMON_QUANT", "s000001", "/quant.sf")
		emit(merge+"CUSTOM_TX2GENE", "null", "salmon.merged.tx2gene.tsv")
		emit(merge+"TXIMETA_TXIMPORT", "all_samples", "salmon.merged.transcript_counts.tsv", "salmon.merged.transcript_tpm.tsv", "salmon.merged.transcript_lengths.tsv", "salmon.merged.gene_counts.tsv", "salmon.merged.gene_tpm.tsv")
	} else {
		emit(bam+"SALMON_QUANT", "s000001")
		emit(bam+"SALMON_QUANT", "s000001")
		emit(merge+"CUSTOM_TX2GENE", "")
		emit(merge+"TXIMETA_TXIMPORT", "all_samples")
	}
	emit(rna+"MULTIQC_RNASEQ:MULTIQC", "multiqc_report")
	emitWithImage(rna+"RENAMED_INTERNAL_HELPER", "s000001", site.TaskImages[prep+"GUNZIP_FASTA"].Image)

	rows, err := parseTrace(filepath.Join(work, "runs/run"), site.TaskImages, trace.Bytes(), pack.Digest(trace.Bytes()), true, false, plan.InternalImages...)
	traceOK(t, err)
	report := TraceReport{Intent: intent, Tasks: rows}
	traceOK(t, d.bindOutputs(&report, plan, nil))
	traceOK(t, report.bindProducers(TraceReport{}))
	sources := report.Sources()
	// 12 required + 4 PE raw FastQC = 16 files per sample -> 32 total.
	if len(sources) != files || sources["s000001.summary.txt"].Process != qc+"BAM_RSEQC:RSEQC_TIN" {
		t.Fatalf("unexpected delivery inventory: count=%d tin=%+v", len(sources), sources["s000001.summary.txt"])
	}
	for _, row := range rows {
		if plan.Processes[row.Process] == "output" {
			wantOwner := map[string]string{"s000001": "A", "s000002": "B"}[row.Tag]
			if row.Sample != wantOwner || len(row.Files) == 0 {
				t.Fatalf("wrong output attribution: %+v", row)
			}
		} else if !row.internal || row.Sample != "" || row.Tag != "-" || len(row.Files) != 0 {
			t.Fatalf("internal step leaked attribution: %+v", row)
		}
	}

	// Unapproved image on an internal step must fail parseTrace.
	unapproved := bytes.Replace(trace.Bytes(), []byte(site.TaskImages[prep+"GUNZIP_FASTA"].Image), []byte("example.invalid/unapproved@sha256:"+strings.Repeat("0", 64)), 1)
	if _, err := parseTrace(filepath.Join(work, "runs/run"), site.TaskImages, unapproved, pack.Digest(unapproved), true, false, plan.InternalImages...); err == nil {
		t.Fatal("accepted unapproved internal image")
	}
	// Wrong alias, extra tag, duplicate output task, missing file and cross-sample link must fail.
	alias := slices.Clone(rows)
	alias[0].Process = "STAR_ALIGN"
	if _, err := plan.assign(alias, true); err == nil {
		t.Fatal("accepted bare alias STAR_ALIGN")
	}
	badTag := rows[0]
	badTag.Tag = "s000003"
	if _, err := plan.assign([]TaskEvidence{badTag}, false); err == nil {
		t.Fatal("accepted extra sample tag on delivery process")
	}
	if _, err := plan.assign([]TaskEvidence{rows[0], rows[0]}, false); err == nil {
		t.Fatal("accepted duplicate delivery task")
	}
	if salmon {
		dirLink := filepath.Join(link(bam+"SALMON_QUANT", "s000002"), "s000002")
		target, err := os.Readlink(dirLink)
		traceOK(t, err)
		traceOK(t, os.Remove(dirLink))
		other := filepath.Dir(filepath.Join(work, sources["s000001/quant.sf"].Member))
		traceOK(t, os.Symlink(other, dirLink))
		if d.bindOutputs(&report, plan, nil) == nil {
			t.Fatal("accepted cross-sample directory")
		}
		traceOK(t, os.Remove(dirLink))
		traceOK(t, os.Symlink(target, dirLink))
		traceOK(t, d.bindOutputs(&report, plan, nil))
		member := filepath.Join(target, "quant.sf")
		traceOK(t, os.Rename(member, member+".original"))
		traceOK(t, os.Symlink(member+".original", member))
		if d.bindOutputs(&report, plan, nil) == nil {
			t.Fatal("accepted symlink member")
		}
		traceOK(t, os.Remove(member))
		traceOK(t, os.Rename(member+".original", member))
		traceOK(t, d.bindOutputs(&report, plan, nil))
	}
	tinLink := filepath.Join(link(qc+"BAM_RSEQC:RSEQC_TIN", "s000002"), "s000002.summary.txt")
	traceOK(t, os.Remove(tinLink))
	if d.bindOutputs(&report, plan, nil) == nil {
		t.Fatal("accepted missing TIN summary")
	}
	traceOK(t, os.Symlink(filepath.Join(work, sources["s000001.summary.txt"].Member), tinLink))
	if d.bindOutputs(&report, plan, nil) == nil {
		t.Fatal("accepted cross-sample TIN summary link")
	}
	// Directory symlink cannot witness SALMON_QUANT quant.sf.
	putTrace(t, d.Work, "task/s000001/quant.sf", "marker")
	traceOK(t, d.Work.EnsureDir("dirlink"))
	traceOK(t, os.Symlink(filepath.Join(work, "task/s000001"), filepath.Join(work, "dirlink/s000001")))
	if d.witness("dirlink", "s000001/quant.sf", filepath.Join(work, "task")) == nil {
		t.Fatal("accepted directory symlink for SALMON_QUANT")
	}
	t.Logf("ordinary Bulk execution: 2 samples, 55 internal images, %d files, attribution errors rejected", files)
}
