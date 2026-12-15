# QC Interpretation Guide

QC is descriptive. Under the run's [analysis root](output-contract.md#analysis-namespace-boundary),
use [sample counts and FRiP](#peak-quality) for MACS3, check the
[control used](#which-control-was-used) for each call and read
[IDR](#chip-seq-narrow-idr) by experiment. **Hold optional
[SEACR results](#seacr-peak-calling)** pending independent verification.

## FastQC / Trim Galore

**Outputs:**
`results/<sample>/01_qc/fastqc/raw/<sample>.raw.R{1,2}_fastqc.{html,zip}`,
conditional
`results/<sample>/01_qc/fastqc/trimmed/<sample>.trimmed.R{1,2}_fastqc.{html,zip}`,
and `*_trimming_report.txt`

FastQC reports per-base quality, GC content, adapter contamination, k-mer
over-representation, and sequence duplication levels. Trim Galore reports
record adapter trimming and quality filtering statistics.

The raw stage always scans the real input FASTQ. The trimmed stage scans the
real Trim Galore output only when `trim: true`; when trimming is disabled, the
workflow does not rescan the alignment-input symlink. Paired-end samples retain
separate R1 and R2 rows, while single-end samples have R1 only. FASTQ-based
control samples follow the same rules. An external control BAM is unsupported.

There is deliberately no filtered FastQC section. Filtering in this workflow
operates on BAM alignments (MAPQ/flags, duplicate policy, and optional
blacklist handling) and does not create a filtered FASTQ. MultiQC therefore
uses separate **Samtools (aligned, pre-filter)** and **Samtools (final
alignment)** sections to show the relevant before/after alignment counts.

**Interpretation:**
- **Per-base quality:** trailing bases with Q < 20-25 are expected and handled
  by Trim Galore. Persistent low quality in the first 10-15 bp may indicate
  library construction issues.
- **Adapter content:** after trimming, adapter content should be negligible
  (< 1%). Elevated adapter content post-trimming suggests incomplete adapter
  removal.
- **GC content:** ChIP-seq libraries typically show a narrow GC distribution
  centered around 40-50%. Broad or bimodal distributions may indicate
  contamination or PCR bias.
- **Sequence duplication:** high duplication levels are expected for ChIP-seq,
  particularly for TFs with sharp binding. This is normal — the duplicate
  metrics module provides more quantitative assessment.

## Alignment Metrics

**Outputs:** Bowtie2 log, `*.flagstat.txt`, `*.final.flagstat.txt`, `*.idxstats.txt`

**Interpretation:**
- **Overall alignment rate:** TF ChIP-seq: 60-90% is typical for human/mouse.
  Histone marks often exceed 80%. CUT&Tag typically exceeds 80%. Rates below
  50% warrant investigation of reference genome mismatch, contamination, or
  low library quality.
- **MAPQ filtering:** the pipeline filters to MAPQ >= 30 by default
  (configurable via `mapq`). In MultiQC, the pre-filter Samtools instance shows
  the initial sorted-BAM flagstat and idxstats; the final instance shows
  post-filter and assay-specific duplicate-handling counts.
- **idxstats:** per-chromosome mapping. Expect uniform coverage across
  chromosomes proportional to chromosome size. Spikes in mitochondrial DNA
  (chrM) or unplaced contigs may occur and are generally not problematic for
  peak calling.
- **PE concordance:** for PE libraries, check the "properly paired" rate in
  flagstat. Concordant pairing uses the assay-resolved Bowtie2 maximum
  fragment length (`tool_parameters.bowtie2.max_insert`: 2000 bp for
  ChIP-seq and ATAC-seq, 700 bp for CUT&Tag, 500 bp for MNase-seq under
  `auto`, or an explicit positive integer override). Low properly-paired
  rates (< 50%) suggest insert size issues or structural variation.

## Duplicate and Library Complexity

**Outputs:** `*.dup_metrics.txt`, `*.library_complexity.tsv`, `*.nrf_pbc.tsv`,
`*.preseq.txt`

### Duplicate metrics (Picard MarkDuplicates)

Recorded for all treatment samples. The pipeline may use samtools or Picard
for duplicate marking, depending on the runtime environment configured.

**Key fields in `library_complexity.tsv`:**
- `percent_duplication`: fraction of reads marked as duplicates. TF ChIP-seq:
  10-50% is common. Histone ChIP-seq: often < 20%. CUT&Tag: typically
  < 20%. High duplication (> 80%) may indicate over-amplification or
  insufficient starting material.
- `estimated_library_size`: estimated unique molecules. Compare with sequencing
  depth — if library size is much smaller than total reads, the library is
  saturated and additional sequencing would yield few new fragments.

### NRF / PBC (library complexity from read positions)

The input is the coordinate-sorted, MAPQ-filtered BAM before duplicate handling
(`{sample}.mapq{mapq}.bam`), regardless of `remove_dup=yes/no/auto`.
Existing MAPQ and flag filters apply; the default filter retains records marked
as duplicates. This input is not the optional blacklist-filtered copy.
SE keys use reference, position and strand; PE keys use the fragment span from
proper-pair first mates, with the existing position/strand fallback when needed.

**Key fields in `nrf_pbc.tsv`:**
- **NRF** (Non-Redundant Fraction): distinct fragment keys divided by total
  observed fragments under the SE/PE conventions above. Higher is better.
  ENCODE guidelines: NRF > 0.8 is good; < 0.5 indicates poor complexity.
- **PBC1** (PCR Bottleneck Coefficient 1): N1 / N_distinct, where N1 = number
  of fragment keys observed exactly once. Closer to 1 is better. PBC1 > 0.8 is
  good; < 0.5 needs attention.
- **PBC2** (PCR Bottleneck Coefficient 2): N1 / N2, where N2 = number of
  fragment keys observed exactly twice. PBC2 > 1 is the ENCODE-recommended
  threshold for TF ChIP-seq.

Zero denominators produce `NA`, including PBC2 when no key occurs exactly twice;
an empty input yields `NA` for all three ratios. A library with no repeated keys
can legitimately yield NRF=1, PBC1=1, PBC2=NA. Deduplicated input often loses the
frequency information these metrics need, but does not invariably yield those
values: the script's keys differ from samtools/Picard duplicate keys, including
their treatment of clipping. These definitions are unchanged.

### Preseq (library complexity extrapolation)

Predicts the number of unique molecules expected at deeper sequencing depths.
The extrapolation curve shows whether additional sequencing would yield
diminishing returns.

This opt-in module consumes the same filtered BAM before duplicate handling.
The validated sample layout selects `-P` for PE; SE does not receive `-P`.
Production uses preseq's default extrapolation parameters, without quick mode
(`-Q`). Insufficient frequency information can make preseq fail to extrapolate;
the task preserves its nonzero exit status rather than emitting a substitute
curve. FRiP, peak calling, signal tracks, and duplicate-metrics-based
`library_complexity` retain their existing inputs.

**Interpretation:**
- A curve that plateaus quickly suggests the library is near saturation.
- A curve that continues to rise indicates additional sequencing would yield
  new unique fragments.
- Complements NRF/PBC: NRF/PBC describe current complexity; preseq predicts
  future yield.

## Peak Quality

**Outputs:** `*.peak_counts.tsv`, `*.frip.tsv`, `*_peaks.narrowPeak` or
`*_peaks.broadPeak`

### Peak Count

In `*.peak_counts.tsv`, `peaks` counts original sample MACS3 peaks before
peak-level blacklist filtering. `blacklist_filtered_peaks` counts the filtered
file when available. The analysis BAM may already exclude blacklisted templates.

| Blacklist mode | Example original / filtered | v2 `raw_peak_count` | v2 `delivered_peak_count` and `peak_count` | Peaks used for FRiP |
| --- | --- | ---: | ---: | --- |
| `analysis` | 15,000 / 12,000 | 15,000 | 12,000 | Filtered |
| `copies` | 15,000 / 12,000 | 15,000 | 15,000 | Original |
| `off` | 15,000 / NA | 15,000 | 15,000 | Original |

In the **sample and project summaries**, `peaks` and `blacklist_filtered_peaks`
are paths. Check the actual file at the selected path. These counts describe
one treatment sample. They cannot tell you how many IDR peaks were delivered.

### FRiP (Fraction of Reads in Peaks)

[`calc_frip.py`](../scripts/calc_frip.py) divides the number of **alignment
records** overlapping one or more sample peaks by all records in the
[selected analysis BAM](../workflow/rules/qc.smk) (`<sample>.analysis.bam`).
It counts each record once without further shifting, extension or flag filters.
One overlapping mate in a two-record BAM gives 1/2. No hits give 0/2 =
`0.000000`. An empty BAM gives 0/0 = `NA` (undefined). Either `qc.frip` or
`qc.summary` requires `*.frip.tsv` for peak-assay treatments. A missing required
row or file is an error. With both off, check whether FRiP was measured.

**Hold unverified FRiP summaries.** A misplaced component can give a
plausible FRiP under the wrong sample name. Match the single `*.frip.tsv`
row's `sample`, `bam` and `peaks` to the run and its v2 `sample`, `analysis_bam`
and `peaks`. Check `reads_in_peaks / total_reads` to six decimals. Reject
conflicts and treat unresolved attribution as unknown. Compare like assays,
targets, filters and counting units. This local fraction has no ENCODE quality
grade. Do not transfer ChIP-seq cutoffs to CUT&Tag.

### Which control was used?

In `*.qc_summary.tsv`, `use_control` records a switch and `control_type` records
the binding. With the switch off, references are ignored. With it on, an
entirely unbound group can run without warning (`control_type=none`, no
`-c`). Replicate validation rejects partial binding within a treatment group.
For `control_type=control_sample`, match the referenced FASTQ row to the
actual `macs3 callpeak -c` input in the run record or log. A complete
`callpeak` command without a control argument confirms no control was used.

| Result | Control input when bound |
| --- | --- |
| Sample MACS3 | Referenced control's analysis BAM |
| MACS3 calls for consensus, true IDR and self pseudoreplicates | Matched `biorep<N>.control.final.bam` from that biological replicate's references |
| Pooled MACS3 and pooled pseudoreplicates | `<exp>.pooled.control.final.bam` from all treatment references, counting a shared control once |
| FE and ppois tracks | Background from the corresponding sample or pooled MACS3 call |
| FRiP, IDR and consensus calculations | Use the source peak calls without another control BAM |
| CPM coverage and numeric SEACR | No separate control input. SEACR does not use IgG |

Control preprocessing and a `control_lambda` track alone cannot establish
control use. If the actual input cannot be established, record **unknown**.
Reject conclusions from mismatched genome, reference index or PE/SE layout
even if the call completed. Native `reference_mode: legacy` can accept genome
or layout mismatches that `strict` rejects. The Python adapter enforces strict
matching with nonempty reference resources.

### MACS3 Signal Tracks

**Outputs:** `*.FE.bdg` (fold-enrichment), `*.ppois.bdg` (Poisson p-value);
`*.FE.bw`, `*.ppois.bw` when `genome_resources.<genome>.chrom_sizes` is configured

These tracks are selected for eligible peak-assay treatment samples when
`qc.signal_tracks=true`; pooled targets also require replicate analysis.
FE tracks show enrichment over local background. Ppois tracks show the
statistical significance of enrichment. The `.bdg` files are bedGraph;
existing `signal_track_fe_bw` / `signal_track_ppois_bw` rules convert them to
BigWig using `bedGraphToBigWig` when a valid, nonempty `chrom_sizes` resource is
configured. Corresponding pooled rules apply to eligible replicate experiments.
Without that resource, default targets request bedGraph only. This is existing
functionality, not a planned conversion.

These MACS3 tracks consume its treatment-pileup and control-lambda bedGraphs
([`qc.smk`](../workflow/rules/qc.smk)), produced from the peak-calling inputs.
They do not consume the blacklist-filtered QC copies. The separate default CPM
coverage track uses `<sample>.analysis.bam` via `bamcoverage` in
[`common.smk`](../workflow/rules/common.smk); the normalization option is
configurable. Neither branch globally replaces its signal input with the
blacklist-filtered BAM. File generation alone does not establish platform
listing/download or complete MultiQC HTML visibility.

## Cross-Correlation (phantompeakqualtools)

This QC remains opt-in (`qc.cross_correlation: false`). Its input is the
canonical analysis BAM: one R1 per complete valid PE template (`analysis_r1`)
or valid SE primary alignments (`analysis_se`). It follows the run's duplicate
and blacklist choices; marked duplicates are retained when the analysis policy
retains them. There is no additional deduplication or 50 bp clipping. These
inputs differ from ENCODE's clipped, pre-deduplication input, so NSC/RSC are
local diagnostics and are not directly comparable or certification results.

`qc.cross_correlation_target_type` is `auto`, `tf`, or `histone` (run-wide).
Auto recognizes the existing histone target classes; other ChIP targets remain
unknown. Narrow/broad mode does not classify target type. Explicit types apply
to ChIP only; ATAC/CUT&Tag/MNase always receive diagnostic interpretation.
The exclusion window starts at -500. Its upper bound is max(read_length+10,50)
for TF and max(read_length+10,100) for histone or diagnostic inputs.

The read-length estimate matches pinned run_spp.R: median reference span of
the first 500 tagAlign records, rounded to even at half-integers. The recorded
length distribution and variable-length flag cover **all** emitted tags,
including changes after record 500. Variable-length input is diagnostic only.

The required per-treatment `*.cross_correlation_qc.tsv` has an exact version 2
header. It records paired candidate lengths/scores, input stage, target type,
length/window and three distinct interpretations:

- `execution_status`: reported, no_data, missing, parse_failed, tool_failed,
  or not_applicable. An empty valid BAM yields no_data and NA measurements;
  a missing/unreadable BAM is an execution error, not an empty library.
- `interpretation_status`: includes phantom_selected, unknown_target,
  non_chip_diagnostic, variable_read_length, missing_values, or local numeric
  hints ok/low_nsc/low_rsc/low_nsc_low_rsc.
- `threshold_hint`: local_pass/local_fail only for fixed-length known-type
  ChIP with complete finite values and no selected phantom; otherwise
  not_evaluated. Local hints use NSC >=1.05 and RSC >=0.8 and do not certify
  biological quality.

NSC = primary_correlation / min_correlation. RSC =
(primary_correlation - min_correlation) /
(phantom_correlation - min_correlation). Finite negative RSC is preserved;
zero-denominator and non-finite results remain NA. A low value alone does not
establish biological failure. The phantom check combines selected/tied
candidate positions near the actual phantom and read-length neighborhood
with their scores, allowing for SPP's printed precision. RSC near one alone
is insufficient to label a phantom.

Raw `*.cc.qc` and `*.cc.plot.pdf` are optional SPP side artifacts, absent for
no-data input. The required detail, tagAlign and metadata are tracked by
Snakemake. The project summary and MultiQC Cross-correlation QC table consume
the same detail as sample summary/adapter QC. Optional measurements are not
fabricated as zero. Historical scalar parser CLI output remains supported;
new detail consumers reject unknown versions and malformed headers/values.

## Picard CollectMultipleMetrics

**Outputs:** `*alignment_summary_metrics`, `*insert_size_metrics`,
`*quality_distribution_metrics`, `*insert_size_histogram.pdf`

Requires `genome_resources.<genome>.reference_fasta` with matching `.fai` and
`.dict`. Uses `VALIDATION_STRINGENCY=LENIENT` because filtered PE BAMs may
contain mate-field validation warnings.

**Key metrics:**
- **Alignment summary:** total reads, PF (pass-filter) reads, and alignment
  rate. Cross-reference with Bowtie2 alignment log.
- **Insert size metrics:** median, mean, and standard deviation of library
  insert sizes. PE libraries should show a unimodal distribution. Bimodal
  distributions may indicate adapter dimers, large deletions, or structural
  variation.
- **Quality distribution:** per-base quality score profile by cycle. Useful
  for identifying systematic quality degradation.

## TSS Enrichment-Style Profile

**Outputs:** `*.tss_matrix.gz`, `*.tss_profile.tsv`, `*.tss_profile.pdf`,
and `results/reference/<genome>.tss.bed`

When `qc.tss_enrichment: true`, the workflow derives transcription start sites
from `genome_resources.<genome>.gtf`, computes a deepTools matrix over
`-3000/+3000 bp` around each TSS using the CPM BigWig, and writes a profile
plot and tabular profile.

**Interpretation:**
- A clear signal peak around TSSs is expected for open-chromatin assays
  (ATAC-seq) and some promoter-associated histone marks.
- TF and broad histone ChIP-seq targets may not show a strong aggregate TSS
  enrichment profile; absence of a TSS peak is not automatically a QC failure.
- The GTF, FASTA, and Bowtie2 index must be from the same assembly. Annotation
  mismatch can flatten or shift the profile.

### Fragment-occupancy TSS profile

**Outputs:** `*.fragment.tss_matrix.gz`, `*.fragment.tss_profile.tsv`,
`*.fragment.tss_profile.pdf`

When `tss_fragment_profile: true`, the workflow computes the same
`-3000/+3000 bp` TSS matrix from the **fragment-level CPM BigWig** for eligible
ATAC/CUT&Tag samples. This is labeled fragment occupancy and is **not** an
ENCODE TSS enrichment score; it does not use the ENCODE local-background
normalization or pass/fail thresholds. The default `qc.tss_enrichment` profile
and read-level `.CPM.bw` are unchanged. MNase and unknown CUT&Tag targets (under
`fragment_cpm: auto`) are not eligible.

## CUT&Tag-Specific QC

### Fragment-Size Distribution

**Output:** `*.cuttag_fragment_size.tsv`

The v2 table starts with `schema_version` and preserves the v1 columns. It
consumes the canonical analysis BAM, so the distribution follows the resolved
duplicate/organelle/blacklist policy. Each complete valid PE template is
counted once with `abs(TLEN)`; negative TLEN is legal. Zero TLEN, orphan,
cross-contig, and inconsistent templates are counted in separate invalid
columns and never enter a 0 bp biological bin. The `upstream_*` columns report
templates/alignments removed while creating the analysis view; they are not
mixed with invalid templates found in the final input.

CUT&Tag uses Tn5 transposase which fragments DNA at nucleosome-adjacent sites.
Fragment-size distributions reflect the underlying chromatin structure:

- **Nucleosome-free regions (sub-200 bp):** enrichment of fragments < 200 bp
  suggests TF or other DNA-binding protein targets.
- **Mono-nucleosome (~200-300 bp):** typical for histone modification targets.
- **Multi-nucleosome (> 400 bp):** longer fragments indicate higher-order
  chromatin domains.
- Sub-150 bp enrichment is a hallmark of successful CUT&Tag.

### SEACR Peak Calling

**Output:** `<sample>/04_peaks_seacr/<sample>/<sample>.seacr.<mode>.bed`

**On hold for PE CUT&Tag.** Do not use optional [SEACR 1.3](../workflow/envs/seacr.lock)
`stringent` or `relaxed` sample peaks, per-replicate peaks, or derived consensus calls and
support summaries for conclusions. The numeric input uses no IgG and does
not report a measured FDR. Assess independent MACS3 results and the input
bedGraph separately.

In isolated checks of the pinned script, [block construction](https://github.com/FredHutch/SEACR/blob/v1.3/SEACR_1.3.sh#L101-L103)
kept only the middle two of four separated intervals without a header.
[Merging](https://github.com/FredHutch/SEACR/blob/v1.3/SEACR_1.3.sh#L165-L171)
could drop a lone block. An empty result can therefore reflect lost signal.
The numeric `relaxed` threshold may also compare segment counts with integrated
signal. The effect on real samples is unknown.

Before lifting the hold, record the corrected version and changed expectations.
Independently check first, last and single blocks against hand-counted cases,
verify threshold units in both modes and recheck sample, replicate and consensus
outputs. Reproducing historical results alone cannot establish equivalence.

## MNase-Specific QC

**Output:** `*.mnase_qc_summary.tsv` (v2)

The summary keeps the v1 sub/mono/di read counts and adds analysis-stage
counts. Read counts come from the sub/mono/di BAMs via `samtools view -c` and
are not divided by two; fragment counts come from complete valid PE templates
in the canonical analysis BAM. `analysis_total_templates` is
`analysis_valid_templates + analysis_invalid_templates`; invalid templates are
also split into zero-TLEN, orphan, cross-contig, and inconsistent categories.

Configured windows are inclusive. They may overlap, in which case each window
still reports its own fragment count, while `analysis_classified_templates`
counts each valid template once against the union and
`analysis_unclassified_templates` is the remaining valid templates.
`analysis_fraction_classified` is classified divided by valid templates and is
NA when there are no valid templates. `window_overlap` records whether the
configured windows overlap. A missing or malformed analysis BAM reports
`analysis_status: parse_failed` with NA counts rather than zero.

## General Analysis-Template Counts

**Output:** `*.analysis_template_metrics.tsv` (v2)

Every sample gets an assay-independent template count from the canonical
analysis BAM. One complete valid PE template contributes one count; legal
negative TLEN is preserved as `abs(TLEN)`, while zero TLEN, orphan,
cross-contig, and inconsistent templates are counted in separate invalid
categories. The component is independent of CUT&Tag fragment QC, so ChIP-seq,
ATAC-seq, and CUT&Tag with `qc.cuttag_fragment_size: false` still record
general valid/invalid counts.

SE samples are explicitly `not_applicable` with NA counts; a missing or
malformed BAM is `parse_failed`, never zero. A conserved table with zero valid
templates is `no_valid_templates` and reports the legitimate zero. The
`analysis_policy` schema version 2 records `analysis_template_status` and the
`analysis_template_metrics` input stage. Policy version 1 records remain
readable. The fixed sample v2 summary uses the general counts for
`analysis_valid_fragments` and `analysis_invalid_templates` when the
fragment-specific component is absent; fragment-only reason and upstream fields
remain NA in that case.

## Replicate-Level Outputs

**Outputs:** `experiments/<exp>/` with pooled BAMs, pooled peaks, optional
signal tracks and `01_qc/<exp>.pooled_qc_summary.tsv`

When `replicate_analysis: true` and the sample sheet defines experiments with >= 2
biological replicates:

- **Pooled BAM:** all treatment biorep BAMs merged. Deeper effective coverage
  for peak calling.
- **Pooled peaks:** MACS3 calls on combined signal. Pooling provides no
  independent replicate support. Consensus counts each treatment biological
  replicate once after merging technical replicates.
- **Pooled QC summary:** histone target classification, peak-mode
  compatibility check, signal track status.

### ChIP-seq narrow IDR

Read `experiments/<exp>/06_idr/final/reproducibility_summary.tsv` for QC
**before final blacklist filtering**. Then check both final files. In the
[worked example](idr-contract.md#final-peak-sets), IDR passes with Nt = 3
and Np = 2. After filtering, `conservative.narrowPeak` contains **1** peak
and `optimal.narrowPeak` exists with **0** peaks. A missing file has an
unknown count. An experiment without IDR has no IDR grade.

## Availability and defaults

Cross-correlation, preseq, Picard metrics and TSS enrichment are
[opt-in](configuration.md#qc-block). MultiQC and IDR have separate gates.
PE insert-size metrics and `*.insert_size_histogram.pdf` require
`qc.picard_metrics=true` and the Picard reference.

MultiQC 1.35 groups custom tables by the first column. For project QC,
CUT&Tag fragment sizes and MNase QC, the HTML and MultiQC exports include
only files starting with `sample`. Older reports can collapse v2 rows under
the schema version `2`, even overwriting a real sample named `2`. Check the
original TSV's `sample` column for v2 and mixed inputs.

- For peak assays, match `multiqc/project_qc_summary.tsv` to
  `<sample>/01_qc/<sample>.qc_summary.tsv`.
- For CUT&Tag fragments, read `<sample>/01_qc/<sample>.cuttag_fragment_size.tsv`.
- For MNase, read `<sample>/01_qc/<sample>.mnase_qc_summary.tsv`.

MultiQC produces no HTML when these v2 tables are the only inputs.
Missing v2 fields in a historical row remain unknown.

Each treatment sample also records `analysis_policy.json` with the resolved
duplicate policy, PE insert bound, organelle mode/status and matched contigs,
blacklist mode/application, QC input stages, and stage counts. The
`mito_fraction.tsv` diagnostic uses the pre-duplicate MAPQ BAM; it reports
`unresolved_contigs` or `no_mapped_reads` with NA values when the fraction is
undefined. Neither record exposes absolute workspace paths or environment
values. The v2 sample summary is the user-facing view of the same policy, and
the platform extracts both the v2 metrics and the policy stage counts.

## Practical Checklists

### ChIP-seq QC Checklist

1. **Alignment rate** > 60% for human/mouse.
2. **FRiP** checked against the matching BAM, peak set and comparable replicates.
3. **NSC/RSC** interpreted with the local [cross-correlation hints](#cross-correlation-phantompeakqualtools).
4. **NRF** > 0.5; **PBC1** > 0.5; **PBC2** > 1.
5. **Peak count** within expected range for the target (1,000-100,000 for TF).
6. **Fragment length** estimate consistent with library insert size.
7. **Insert size distribution** unimodal (PE libraries).
8. **Cross-contamination:** idxstats shows expected chromosomal distribution.
9. **Preseq** curve does not plateau immediately (library not saturated).
10. **Adapters** removed (FastQC + Trim Galore).

### CUT&Tag QC Checklist

1. **Alignment rate** > 80%.
2. **Fragment size** enrichment below 200 bp (sub-nucleosomal).
3. **FRiP** checked against the matching CUT&Tag MACS3 peaks.
4. **SEACR peaks and consensus** excluded from conclusions while [on hold](#seacr-peak-calling).
5. **Cross-correlation:** interpret cautiously — CUT&Tag strand distributions
   differ from ChIP-seq. Low NSC may not indicate poor quality.
6. **Duplication rate** — CUT&Tag libraries do go through PCR amplification
   after Tn5 tagging, so duplicates can occur; at the same time,
   same-coordinate fragments can be independent molecules at high-affinity
   sites. Interpret the rate together with NRF/PBC instead of assuming
   duplicates must be near zero.
7. **NRF/PBC** still informative but thresholds are less strict than ChIP-seq.
8. **MultiQC** shows expected per-base quality and adapter content.

### ATAC-seq QC Checklist

1. **Alignment rate** high and chromosome distribution expected.
2. **Insert size** shows nucleosome-free and nucleosomal periodicity when PE
   data are available.
3. **TSS profile** has a clear enrichment peak when `qc.tss_enrichment: true`.
4. **FRiP** and peak counts are consistent across biological replicates.
5. **Preseq/NRF/PBC** suggest the library is not exhausted.
6. **Peak mode** is `narrow`; broad ATAC peak calling is not supported.

## Known Caveats

- **All thresholds are context-dependent.** Antibody quality, cell type,
  sequencing depth, and biological system affect every metric. Use thresholds
  as guidelines, not gates.
- **CUT&Tag cross-correlation** is less canonical than ChIP-seq. The
  Tn5-based transposition mechanism produces different strand distributions.
  Low NSC values are common for CUT&Tag even in high-quality libraries.
- **Histone marks** (broad domains) and **TFs** (sharp peaks) behave
  differently. Peak coverage affects FRiP. Cross-correlation profiles can
  also differ. The pooled QC summary flags potential peak-mode mismatches.
- **No hard-fail thresholds.** The pipeline does not abort on low QC metrics.
  Review the QC summary tables and MultiQC report to make informed judgments.
- **FE/ppois bedGraph and BigWig tracks** are generated. BigWig conversion
  requires configuring `genome_resources.<genome>.chrom_sizes`. When
  `chrom_sizes` is empty, only bedGraph files are produced. Visualize
  bedGraph files directly in IGV or convert with UCSC `bedGraphToBigWig`.
- **Reference genome** must match the alignment index. Mismatched genomes
  produce systematically low alignment and meaningless QC values.
