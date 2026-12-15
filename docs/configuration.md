# Configuration Reference

`config/config.yaml` controls workflow behavior, resource paths, and feature
gating. This page is the maintained configuration reference; the
[scientific quick start](quickstart.md) provides the shortest setup path.

## Core keys

| Key | Default | Accepted | Effect |
| :--- | :--- | :--- | :--- |
| `samples` | `"config/samples.tsv"` | path | Path to the sample sheet. |
| `outdir` | `"results"` | path | Output root directory. |
| `threads` | `8` | positive integer | Threads per job. |
| `mapq` | `30` | integer >= 0 | Minimum MAPQ for samtools filtering. |
| `binsize` | `10` | positive integer | Bin size in bp for bamCoverage BigWig. |
| `duplicate_analysis` | `"auto"` | `"auto"`, `"exclude"`, `"retain"` | Duplicate policy for the analysis BAM. See below. |
| `trim` | `true` | boolean | Enable Trim Galore adapter/quality trimming and trimmed-read FastQC. Raw-input FastQC always runs. |
| `extend_reads` | `"auto"` | `"auto"`, `"yes"`, `"no"` | Extend SE reads to fragment size. |
| `use_control` | `false` | boolean | Enable control sample resolution. |
| `multiqc` | `true` | boolean | Enable MultiQC report aggregation. |

### Duplicate policy (`duplicate_analysis`)

The workflow has one analysis path. `analysis_profile` and `remove_dup` are
rejected; a config that still contains either key does not run. Historical
result directories remain readable and are not relabeled.

The duplicate policy is decided per sample at the analysis BAM. Picard
MarkDuplicates always marks duplicates in `final.bam` and writes metrics.
It does not remove them. If Picard is missing, duplicate handling fails.
`samtools markdup` is not a fallback. `tool_parameters.picard_markduplicates.extra_args`
cannot set `REMOVE_DUPLICATES` or `REMOVE_SEQUENCING_DUPLICATES`. Picard 3.4.0
accepts either switch as `NAME=value` or as `-NAME` / `--NAME` with a separate
value. Admission also rejects a unique abbreviation of either name, which this
Picard build does not execute, and rejects `--NAME=value`.
An explicit `false` is still a conflict: the workflow owns both switches, and
argument order does not decide the policy. Optical distance, duplicate scoring,
and other marking options stay available.

Every MACS3 call (per-sample, pooled, consensus, and IDR-ready) renders
`--keep-dup all`, so peak callers consume the chosen molecule set without a
second coordinate collapse.

| `duplicate_analysis` | Behavior |
| :--- | :--- |
| `"auto"` (default) | Resolve per sample by assay: CUT&Tag retains duplicates, including broad peaks. ChIP-seq, ATAC-seq, and MNase-seq exclude them, including broad ChIP-seq. Peak mode does not change this choice. |
| `"exclude"` | Drop marked duplicates from every sample's analysis BAM. |
| `"retain"` | Keep marked duplicates in every sample's analysis BAM. |

An explicit `exclude` or `retain` applies to the whole run, not to one assay.
The startup summary and `<outdir>/.helixweave/effective_config.json` record
the per-sample resolution (`resolved_duplicate_analysis`). The analysis BAM
then applies that choice, together with the organelle policy and an optional
blacklist filter. Downstream peak calling, coverage, FRiP, and MNase products
read the analysis BAM.

A legacy `--keep-dup` in `tool_parameters.macs3.extra_args` or
`tool_parameters.idr_macs3.extra_args` is migrated: a synonymous
`--keep-dup all` is normalized away (the workflow renders the flag
itself); any other value is rejected with migration guidance rather than
being decided by argument order. Argparse abbreviations that the pinned
MACS3 accepts (`--keep-d`, `--k`, and the `--keep-dup=all` equals form)
are treated as the same flag. Only the managed tokens' original text is
removed — every other argument keeps its original quoting and shell
expansions byte-for-byte (e.g. `--tempdir "$TMPDIR"` still expands).

## Genome resources

```yaml
genome_resources:
  hg38:
    effective_genome_size: 2913022398
    chrom_sizes: "/data/genomes/hg38/hg38.chrom.sizes"    # optional
    blacklist: "/data/genomes/hg38/hg38.blacklist.bed"    # optional
    gtf: ""        # required when qc.tss_enrichment: true
    reference_fasta: ""   # optional
```

- **`effective_genome_size`**: Either a MACS3 shortcut (`hs` = 2913022398,
  `mm` = 2652783500)
  or a positive integer. Used for MACS3 peak calling and bamCoverage normalization.
- **`chrom_sizes`**: Two-column file (chr, size). Required for FE/ppois
  BigWig conversion. When non-empty and `qc.signal_tracks: true`, FE/ppois
  bedGraph tracks are also converted to BigWig format. When empty, only
  bedGraph signal tracks are produced. See the BigWig section below.
- **`blacklist`**: BED file of problematic regions. Required when
  `blacklist_mode: analysis` (default) or `blacklist_mode: copies` (or
  `qc.blacklist_filter: true`). When `blacklist_mode: off`, this path is
  optional and unused.
- **`gtf`**: Annotation file required when `qc.tss_enrichment: true`; used to
  derive transcription start sites for deepTools TSS profile QC.
- **`reference_fasta`**: Required when `qc.picard_metrics: true`; must have a
  matching `.fai` and `.dict`.

All optional paths, if non-empty, must exist on disk. The `genome` column in
`config/samples.tsv` must match a key in this block.
For preparation commands and mm39/GRCm39 examples, see
[docs/reference-resources.md](reference-resources.md).

## `use_control`

**Default:** `false`

When `false`, `control_sample` and `control_bam` are ignored. Rows with
`role: control` are not scheduled as active outputs; MACS3 runs treatment
samples without a control (`-c` omitted). If the sample sheet still contains a
control row or control reference, validation emits a `use_control=False`
warning; it does not change behavior.

When `true`, only treatments with a `control_sample` binding supply a control
to MACS3. A whole group can still run without one. Control rows are preprocessed
but skip peak calling. External `control_bam` and control-reference cycles are
rejected. Check [control use per result](qc-interpretation.md#which-control-was-used).

## `multiqc`

**Default:** `true`

When `true`, MultiQC writes `multiqc/multiqc_report.html` under the
[analysis root](output-contract.md#analysis-namespace-boundary). For v2 project
QC, CUT&Tag fragment sizes and MNase QC, read the
[original TSVs](qc-interpretation.md#availability-and-defaults) by `sample`.

FastQC is reported in native `FastQC (raw input)` and, when `trim: true`,
`FastQC (trimmed reads)` sections. PE samples keep R1/R2 identities and SE
samples have R1 only. `trim: false` does not rescan the alignment-input
symlink. No filtered FastQC section is created because filtering produces BAM,
not FASTQ; native `Samtools (aligned, pre-filter)` and `Samtools (final
alignment)` sections report that transition instead. These behaviors require
no additional configuration keys.

MultiQC runs in `workflow/envs/multiqc.yml` when Snakemake is invoked with
`--use-conda`, keeping reporting dependencies out of the core runtime.

## QC block

```yaml
qc:
  frip: true
  library_complexity: true
  nrf_pbc: true
  signal_tracks: true
  summary: true
  cuttag_fragment_size: true
  cross_correlation: false       # opt-in
  preseq_complexity: false       # opt-in
  picard_metrics: false          # opt-in
  tss_enrichment: false          # opt-in; requires GTF
```

| Switch | Default | Effect |
| :--- | :--- | :--- |
| `blacklist_filter` | not set | Legacy alias for `blacklist_mode`; prefer the canonical top-level key. When `blacklist_mode` is omitted, `true` maps to `copies` and `false` maps to `off`. The alias is not injected by the default config or authoring form. If specified alongside `blacklist_mode`, conflicting settings (such as `blacklist_mode: analysis` with `qc.blacklist_filter: true`) raise a validation error. |
| `frip` | `true` | Compute read-record FRiP for peak-assay treatment samples using the canonical analysis BAM. |
| `library_complexity` | `true` | Parse duplicate metrics. Picard fields are reported when Picard is available; otherwise fallback fields are emitted as `NA`. |
| `nrf_pbc` | `true` | Compute NRF and PBC1/PBC2 from the MAPQ-filtered, duplicate-containing BAM (`{sample}.mapq{mapq}.bam`), before duplicate handling. |
| `signal_tracks` | `true` | Produce MACS3 FE (fold-enrichment) and ppois (Poisson p-value) bedGraph tracks for eligible peak-assay treatment samples and pooled replicate experiments. FE/ppois BigWig conversion is available when `genome_resources.<genome>.chrom_sizes` is also configured. |
| `summary` | `true` | Emit per-sample and project QC summaries for peak-assay treatments. See `multiqc/project_qc_summary.tsv` under the analysis root. MNase has a separate summary. |
| `cuttag_fragment_size` | `true` | Compute CUT&Tag fragment-size statistics for active samples with assay=cuttag. |
| `cross_correlation` | `false` | Run phantompeakqualtools cross-correlation QC per treatment sample. Produces NSC/RSC metrics (`.cc.qc`) and a cross-correlation plot (`.cc.plot.pdf`). When enabled, also generates a project-level summary at `results/multiqc/cross_correlation_summary.tsv` and makes it available to the custom section when MultiQC is enabled. See [docs/qc-interpretation.md](qc-interpretation.md) for interpretation guidance. |
| `preseq_complexity` | `false` | Run preseq on the same MAPQ-filtered, duplicate-containing BAM per treatment sample. Uses `lc_extrap -B -P` for PE and `lc_extrap -B` for SE, producing `.preseq.txt` when extrapolation succeeds. |
| `picard_metrics` | `false` | Run Picard CollectMultipleMetrics per treatment sample. Produces alignment summary, insert size, and quality distribution metrics. Requires `genome_resources.<genome>.reference_fasta` with a matching samtools FASTA index (`.fai`) and Picard sequence dictionary (`.dict`) next to the FASTA (e.g. `GRCm39.dict` for `GRCm39.fa`). Uses `VALIDATION_STRINGENCY=LENIENT` because real PE BAMs after MAPQ/flag filtering can trigger mate-field validation warnings (e.g. `INVALID_FLAG_MATE_UNMAPPED`) that would fail the default STRICT mode.
| `tss_enrichment` | `false` | Run deepTools TSS profile QC per treatment sample. Requires `genome_resources.<genome>.gtf`. Produces `results/reference/<genome>.tss.bed`, `<sample>.tss_matrix.gz`, `<sample>.tss_profile.tsv`, and `<sample>.tss_profile.pdf`. |

These 11 defaults come from [`config/qc.py`](../src/encode_pipeline/config/qc.py):
seven are `true` and four are `false`. Heavier optional modules
(`cross_correlation`, `preseq_complexity`, `picard_metrics`,
`tss_enrichment`) default to `false`. Set individual switches explicitly for
production runs. Default target selection also depends on assay, role and resources;
for example, a peak summary pulls its component metrics even if their individual
switches are false. Explicitly requesting a rule output is distinct from default
target selection.

Blacklist handling is not a global replacement of BAMs, peaks or signal tracks.
In [`qc.smk`](../workflow/rules/qc.smk), when `blacklist_mode: copies` is selected, `_has_blacklist_qc` requires both the
switch and a sample in `BLACKLIST_SAMPLES` (treatment samples with a nonempty
blacklist genome resource) to produce side-car filtered BAM copies (`<sample>.blacklist_filtered.bam`) and filtered peak directories.
In `blacklist_mode: analysis`, filtering applies to the analysis BAM and again
to final peaks. [IDR QC](idr-contract.md#final-peak-sets) precedes that last filter.
`_peak_counts_inputs` requests raw peaks and optional filtered peaks, never the filtered BAM.

### Effective blacklist mode decision table

The workflow, manifest CLI, and artifact extractor use one resolver. The
default template and authoring form emit only the canonical key; the legacy
alias is accepted when a user explicitly supplies it.

| Input | Effective mode | Output namespace | Resource requirement | Main analysis / copies |
| :--- | :--- | :--- | :--- | :--- |
| no canonical, no alias | `analysis` | `<outdir>/analysis_filtered` | non-empty blacklist for every active genome | analysis chain filtered; no sidecar copies |
| `blacklist_mode: analysis` | `analysis` | `<outdir>/analysis_filtered` | required | analysis chain filtered; no sidecar copies |
| `blacklist_mode: copies` | `copies` | `<outdir>` | required | main analysis not blacklist-filtered; sidecar BAM/peak copies |
| `blacklist_mode: off` | `off` | `<outdir>` | unused | no blacklist filtering |
| no canonical, alias `true` | `copies` | `<outdir>` | required | as `copies` |
| no canonical, alias `false` | `off` | `<outdir>` | unused | as `off` |
| `analysis` + alias `false` | `analysis` | `<outdir>/analysis_filtered` | required | canonical key wins |
| `analysis` + alias `true`, `copies` + alias `false`, `off` + alias `true` | invalid | — | — | reject with a configuration error |

`analysis_outdir` is an internal derived namespace, not a user-required key.
`use_control: false` excludes control rows from active policy/identity
resolution; controls referenced by multiple treatments are resolved by their
effective organelle mode, not by assay name alone.

### Canonical analysis BAM and blacklist filtering

The single analysis path uses a canonical analysis BAM (`<sample>.analysis.bam`)
as the uniform input for downstream consumers (peak calling, signal tracks, FRiP, TSS,
SEACR, IDR, consensus).

```yaml
blacklist_mode: analysis   # "analysis" (default), "copies", or "off"
organelle_mode: auto       # "auto" (default), "exclude", "keep", or "report"
genome_resources:
  hg38:
    effective_genome_size: "hs"
    blacklist: "config/blacklist/hg38-blacklist.v2.bed"
```

- When `blacklist_mode: analysis` (the default for both profiles):
  A valid, non-empty blacklist BED matching the reference assembly is required for each active sample genome.
  The analysis BAM is prepared by enforcing proper PE template closure, applying the duplicate and organelle
  policy, and filtering out templates overlapping blacklist intervals. Downstream analyses (MACS3, SEACR,
  BigWig, FRiP, cross-correlation, TSS, MNase, IDR, consensus) consume `<sample>.analysis.bam`.
  Single-sample and pooled peaks undergo peak-level blacklist filtering before final QC and promotion.
  Per-template blacklist drops are tracked in `05_qc/<sample>.blacklist_dropped.tsv`, and stage metrics
  are recorded in `<sample>.blacklist_dropped.stage_metrics.json`.
- When `blacklist_mode: copies`:
  The canonical analysis BAM is prepared with duplicate/organelle/template filtering but without blacklist filtering.
  Additional copies of blacklist-filtered BAMs and peaks (`<sample>.blacklist_filtered.bam`, `*_blacklist_filtered/`)
  are produced alongside canonical outputs for side-by-side QC evaluation.
- When `blacklist_mode: off`:
  Blacklist filtering is disabled; unconfigured or unused blacklist resources are not required or validated.

Default CPM coverage uses `<sample>.analysis.bam` with the run's resolved
duplicate and blacklist policies in
[`common.smk`](../workflow/rules/common.smk); MACS3 FE/ppois tracks use MACS3
pileup/background bedGraphs, not the optional blacklist copies. See
[QC interpretation](qc-interpretation.md#frip-fraction-of-reads-in-peaks) for
counting and signal-consumer details. A workspace TSV does not by itself prove
platform listing/download or complete MultiQC HTML visibility.

MultiQC and reproducibility have separate defaults in
[`validator.py`](../src/encode_pipeline/config/validator.py) and
[`reproducibility.py`](../src/encode_pipeline/config/reproducibility.py):
`multiqc=true`, `replicate_analysis=true`, `chipseq_idr=false`, and
`reproducibility.enabled=false`. The consensus child default (`true`) does not
bypass its parent or replicate/assay eligibility. See the
[reproducibility policy](reproducibility-policy.md#5-config-reference).

## Platform reference binding v2

Platform reference profiles may use `encode-reference-binding-v2`. In addition
to the v1 content hashes, v2 requires a `reference_fai` descriptor and verifies
that FASTA headers/lengths, `.fai`, `chrom_sizes`, GTF contigs, blacklist
contigs, and an optional `reference_dict` agree. It also accepts
`organelle_chroms` and `canonical_chroms`; every listed contig must exist in the
FASTA. Symbolic effective genome sizes are constrained to matching assembly
families (`hs` for GRCh/hg, `mm` for GRCm/mm); numeric sizes remain explicit.

`organelle_chroms` is injected into `genome_resources.<assembly>` for the
workflow. Binding v1 remains accepted and keeps its existing identity. The
binding identity includes the v2 contract and metadata and remains path-free.
FAI verification now checks contig names, lengths, offsets, line bases, and
line widths against the same hash-verified FASTA byte stream, so random-access
usability is part of v2 admission without a second unverified file read.
Bowtie2 index contents remain hash-bound without internal contig parsing.

## Fragment-level CPM tracks

```yaml
fragment_cpm: auto       # off | auto | on; auto is the default
```

`fragment_cpm` adds an additive `.fragment.CPM.bw` track without changing the
existing `.CPM.bw` path or read-level semantics. In `auto` mode, tracks are
emitted for ATAC, MNase, and CUT&Tag targets classified as histone
(broad-like, narrow-like, or context-dependent). CUT&Tag targets the classifier
cannot recognize are skipped; explicit `on` also emits them. ChIP-seq remains
read-level in this release.

Non-MNase tracks live at
`results/<sample>/03_bigwig/<sample>.fragment.CPM.bw`; MNase mono-nucleosome
tracks live at
`results/<sample>/04_signal/<sample>.mono.fragment.CPM.bw`. In the
`analysis_filtered` branch the same paths are rooted under
`results/analysis_filtered/`.

PE tracks use `bamCoverage --extendReads --samFlagInclude 64`, counting one
first-mate fragment per pair; SE tracks use `--extendReads` without the flag.
MNase dyad tracks keep their existing `--MNase --binSize 1` behavior.

## Fragment-occupancy TSS profile

```yaml
fragment_cpm: auto
tss_fragment_profile: true
```

The opt-in fragment TSS profile uses the fragment CPM BigWig and requires a
GTF for every eligible ATAC/CUT&Tag sample. It writes
`05_qc/tss/<sample>.fragment.tss_matrix.gz`, `.fragment.tss_profile.tsv`, and
`.fragment.tss_profile.pdf`. This is a descriptive fragment-occupancy profile,
not an ENCODE TSS enrichment score; the default `qc.tss_enrichment` profile is
unchanged. MNase is not eligible for this profile.

## MNase-seq fragment ranges and caller surface

```yaml
mnase:
  fragments:
    sub: [1, 139]          # alignmentSieve min/max for sub-nucleosome BAM
    mono: [140, 200]       # alignmentSieve min/max for mono-nucleosome BAM
    di: [300, 400]         # alignmentSieve min/max for di-nucleosome BAM
  dyad_range: [130, 200]   # bamCoverage --MNase min/max fragment length
  callers:
    danpos3: false         # reserved; setting true raises validation error
    inps: false            # reserved; setting true raises validation error
    sem: false             # reserved; setting true raises validation error
```

The `mnase` block is optional. If absent, `fragments.mono` defaults to `[140, 200]`.
The legacy key `mono_range` is still accepted but `fragments.mono` takes precedence.
Only relevant for samples with `assay: mnase`. The dyad BigWig uses `bamCoverage
--MNase` with `dyad_range` defaulting to `[130, 200]`.

## Replicate and IDR features

```yaml
replicate_analysis: true        # replicate-aware pooled BAMs and peaks (default on)
chipseq_idr: false        # ChIP-seq narrow IDR (requires replicate_analysis: true)

idr:
  seed: 42
  threshold: 0.05    # passed directly to --idr-threshold
  rank: "p.value"    # ranking measure: p.value or signal.value
```

- **`replicate_analysis`** (default `true`): Enables technical replicate merging,
  biological-replicate BAMs, pooled treatment/control BAMs, pooled MACS3 peak
  calls, and pooled signal tracks. Applies to experiments with 2+ biological
  replicates.
- **`chipseq_idr`** (default `false`) enables ChIP-seq narrow IDR. Requires
  `replicate_analysis: true`, `chipseq` assay, `narrow` peak_mode, and exactly 2
  treatment biological replicates per experiment.
- **`idr.*`** sets the threshold and input ranking for enabled IDR modes.
- IDR rules use `workflow/envs/idr.yml` when Snakemake is run with
  `--use-conda`, keeping IDR's older Python dependency constraints out of the
  core environment.

For a fresh mixed 2/3 run set `reproducibility.mixed_replicate_policy:
per_group_fallback` with reproducibility, consensus and the appropriate narrow IDR
method enabled. The two-replicate experiment uses IDR. The three-replicate
experiment publishes its own consensus final. See the [configuration example and
output rules](reproducibility-policy.md#same-run-with-two--and-three-replicate-groups).

### ChIP-seq narrow IDR (`chipseq_idr`) gating summary

| Condition | Required |
| :--- | :--- |
| `replicate_analysis: true` | Always required for IDR |
| `assay` | `chipseq` only |
| `peak_mode` | `narrow` only |
| Biological replicates | Exactly 2 treatment bioreps per experiment |

This ChIP-seq narrow IDR path does not support CUT&Tag or 3+ replicate IDR. The separate
`reproducibility` block provides opt-in CUT&Tag narrow IDR and the maintained
consensus policies described in the
[reproducibility policy](reproducibility-policy.md).

## CUT&Tag SEACR

**[Peaks and consensus are on hold](qc-interpretation.md#seacr-peak-calling).**
The numeric SEACR call uses no IgG, even when MACS3 uses a control.

```yaml
cuttag:
  seacr:
    enabled: false
```

- **`cuttag.seacr.enabled`** (default `false`): When `true`, runs SEACR peak
  calling alongside MACS3 for PE CUT&Tag treatments. See
  `<sample>/04_peaks_seacr/` under the analysis root. If no sample is
  eligible, the workflow emits a warning and produces no SEACR output.
- Only affects samples with `assay: cuttag`. ChIP-seq and ATAC-seq samples
  ignore this setting.
- SEACR rules use `workflow/envs/seacr.yml` when Snakemake is run with
  `--use-conda`, keeping SEACR's R runtime out of the core environment.

## Tool parameters

Optional `tool_parameters` blocks tune individual tool behavior. Absent keys
use built-in defaults.

```yaml
tool_parameters:
  bowtie2:
    max_insert: "auto" # auto | positive integer -> PE -X N
  macs3:
    qvalue: 0.01
  idr_macs3:
    pvalue: 0.1        # relaxed threshold for IDR-ready peak calls
  bamcoverage:
    normalize_using: "CPM"
```

| Block | Key | Default | Effect |
| :--- | :--- | :--- | :--- |
| `bowtie2` | `max_insert` | `"auto"` | Paired-end Bowtie2 maximum fragment length (`-X`). `"auto"` resolves per PE sample by assay (`chipseq: 2000`, `atac: 2000`, `cuttag: 700`, `mnase: 500`); a positive integer overrides `"auto"` for all PE samples in the run. Validated for SE runs, not emitted on the SE command line, and recorded as `"not_applicable"` in `resolved_max_insert`. |
| `macs3` | `qvalue` | `0.01` | MACS3 q-value cutoff for peak calling. Must be a finite probability in (0, 1]. |
| `macs3` | `broad_cutoff` | `0.1` | MACS3 broad-peak q-value cutoff. Must be a finite probability in (0, 1]. |
| `idr_macs3` | `pvalue` | `0.1` | Relaxed p-value for IDR-ready per-biorep peak calls. Only used when `chipseq_idr: true`. Must be a finite probability in (0, 1]. |
| `bamcoverage` | `normalize_using` | `"CPM"` | deepTools bamCoverage normalization method. |
| any block | `extra_args` | `""` | Additional CLI arguments passed through to the tool. Use sparingly. |

### Bowtie2 paired-end insert limit (`tool_parameters.bowtie2.max_insert`)

In `auto` mode, `rule bowtie2_align` resolves `-X` per PE sample by assay
(`chipseq=2000`, `atac=2000`, `cuttag=700`, `mnase=500`) for both treatment
and control rows.
An explicit positive integer in `tool_parameters.bowtie2.max_insert`
overrides `auto` for every PE sample in the run. SE samples never emit `-X`
and are recorded as `"not_applicable"` in `resolved_max_insert` inside
`<outdir>/.helixweave/effective_config.json`.

A legacy `-X` or `--maxins` in `tool_parameters.bowtie2.extra_args` (including
attached `-X<N>`, `--maxins=<N>`, and unambiguous `getopt_long` prefixes
`--max`, `--maxi`, `--maxin`) is migrated into `tool_parameters.bowtie2.max_insert`
when `max_insert` is omitted or `"auto"`, or stripped when it matches an
explicit `max_insert` integer; conflicting values, bundled short flags such
as `-qX700`, `-X=<N>` (rejected by Bowtie2), or non-positive values are
rejected with migration guidance rather than being decided by argument order.
Unrelated tokens in `extra_args` — including arguments consumed by other
Bowtie2 options such as `--rg-id '-X500'` or `--rg-id '-I5000'` — keep their
original shell quoting and runtime variable expansions byte-for-byte. If
`extra_args` also passes a standalone `-I` or `--minins`, validation enforces
that the minimum insert length is a non-negative integer no larger than the
effective maximum insert length for every PE sample in the run. Note that
`max_insert` configures Bowtie2's `-X` paired-end alignment bound rather than a
post-alignment TLEN filter: when individual read length exceeds `-X` (e.g.
150 bp reads with `-X 100`), Bowtie2 can still mark templates up to the read
length as concordant pairs (`0x2`).

## Strict input validation

`scripts/validate_samples.py --strict-inputs` enables optional file-existence
checks for FASTQ paths and Bowtie2 index prefixes. This is off by default so
placeholder-path dry-run profiles continue to work.

| Mode | FASTQ | Bowtie2 index | Use case |
| :--- | :--- | :--- | :--- |
| Default (non-strict) | Not checked | Not checked | Dry-runs, smoke profiles, placeholder paths |
| `--strict-inputs` | Must exist | Complete `.bt2` or `.bt2l` set must exist | Pre-run validation, release checks |

When `--strict-inputs` is active:
- `fastq_1` must exist as a regular file.
- PE `fastq_2` must exist as a regular file.
- The full Bowtie2 index set (6 files) must exist at the configured prefix,
  in either standard `.bt2` or large-index `.bt2l` format.
- A clear error message lists the first missing file.

This flag does NOT re-validate `genome_resources` paths — those are already
checked regardless of strict mode. An external `control_bam` is not an
accepted input.

## Defaults and key dependencies

| Key / block | Default | Takes effect when |
| :--- | :--- | :--- |
| `use_control` | `false` | Always; enables control resolution when `true` |
| `multiqc` | `true` | Always; enables MultiQC aggregation when `true` |
| `qc.*` | legacy QC `true`; heavier optional QC `false` | Always; individual switches gate each metric |
| `replicate_analysis` | `true` | Always; enables pooled outputs for multi-biorep experiments |
| `chipseq_idr` | `false` | `replicate_analysis: true` + chipseq + narrow + exactly 2 bioreps |
| `idr.*` | listed above | Only when `chipseq_idr: true` |
| `cuttag.seacr.enabled` | `false` | Always; affects CUT&Tag samples only |
| `qc.tss_enrichment` | `false` | Requires `genome_resources.<genome>.gtf` |
| `tool_parameters.*` | tool defaults | Always; absent keys use built-in tool defaults |

## Run identity and effective configuration

Every run records a versioned identity marker at
`<outdir>/.helixweave/analysis_identity.json` before any scientific task
executes. The marker carries marker schema version 3 and the internal
`scientific_policy_revision` (7). It does not store `analysis_profile`.
The identity is a hash of the merged, validated configuration plus the parsed
sample sheet. It
covers every validated (effective) config value — including the `mnase`,
`cuttag`/SEACR, `qc`, `idr`/`reproducibility`, genome-resource, duplicate,
organelle, blacklist, and tool-parameter blocks — with only these explicitly
excluded scheduling/location keys: `outdir`, `threads`, and the `samples`
path (the parsed sample content is hashed instead).
`scientific_policy_revision` is an internal workflow identity; it cannot be
set by user configuration. Path-valued inputs (FASTQ, Bowtie2 index prefix,
external control BAM, and genome-resource file paths) enter the identity
through their canonical absolute locations, so the same relative string in a
different working directory cannot alias a different actual input; the same
actual input referenced through equivalent path forms stays equivalent.

| Outdir / marker state | Behavior |
| :--- | :--- |
| New directory, or only scheduler metadata (`.snakemake`, `.helixweave`) | The marker is created, then scientific tasks run |
| Marker matches policy revision and identity, and the effective-config record recomputes to that identity | The same run may continue |
| Scientific outputs present but no marker | Refused; choose a fresh outdir (existing content is kept) |
| Outdated marker, a marker that still stores `analysis_profile`, another policy revision, or a different identity | Refused; choose a fresh outdir |
| Marker or record corrupted, not a regular file, or a symlink; `.helixweave` a symlink or not a directory | Refused; never auto-repaired or overwritten |
| Marker valid but `effective_config.json` missing, unreadable, missing required fields, or inconsistent with the run identity | Refused; the run does not continue without an intact, truthful configuration record |

The record stores scientific input paths in the canonical form resolved at
creation time, so resuming from a different working directory with
equivalent absolute paths of the same actual inputs stays valid, while a
different actual resource is refused. The record is validated beyond file
integrity: it must carry marker schema 3 with no `analysis_profile`, the
policy revision, the identity, and a `config` block
whose canonical form recomputes to the recorded identity, so a bare
identity string or a tampered inner configuration is refused like any other
mismatch. Nothing is auto-repaired from current parameters.

The marker and the effective-config record form one metadata boundary: each
is written to an exclusively created temporary regular file inside the
verified metadata directory and atomically replaced into place, record
first, so a valid marker never publishes without its record and neither
symlinked parents nor pre-placed temporary symlinks can redirect the write.

Dry-runs perform the same checks (a dry-run reports a mismatch) but never
create the marker or any run record.

### CLI overrides and the effective configuration record

Snakemake `--config KEY=VALUE` overrides are merged with `--configfile` before
validation, so an override goes through the same validator, the run identity,
and the effective configuration record. The merged value must be legal for the
active profile; conflicting or internal keys are rejected.

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml \
  --config mapq=20
```

At startup the workflow prints a short, path-free summary of the effective
configuration (profile, policy revision, mapq/trim/binsize, duplicate,
organelle, and blacklist modes, sample assay counts). An actual run also
saves the merged, normalized configuration to
`<outdir>/.helixweave/effective_config.json`. A dry-run prints the summary but
writes nothing into the run directory.

Overrides that change scientific identity require a fresh outdir — they are
not applied on top of an existing run directory. The standalone
`validate --config FILE` command validates only that file; it does not
validate `--config` values injected later. To check an overridden run, use
the workflow's own merged-config validation and dry-run.

### SCI-6 cross-correlation settings

Cross-correlation remains opt-in. `qc.cross_correlation_target_type` defaults
to `auto`; `tf`/`histone` are run-wide ChIP overrides. Auto leaves unrecognized
ChIP targets unknown, and non-ChIP assays remain diagnostic regardless of the
requested type. Authoring schema 3.2.0 exposes the enum. YAML config
versions 1.0.0 and 2.0.0 use the same analysis path. For direct Snakemake,
`--config 'qc={"cross_correlation":true,"cross_correlation_target_type":"tf"}'`
uses the same validator as configuration files; unchanged sibling settings
are preserved by the workflow merge. Platform runs use validated snapshots,
with no arbitrary command injection.

Scientific policy revision 7 isolates this single analysis path from earlier
runs, including revision 6 cross-correlation output: use a fresh outdir. The
required detail records the resolved window and
analysis_r1/analysis_se stage; raw SPP QC/PDF are optional for no-data samples.
See [QC interpretation](qc-interpretation.md#cross-correlation-phantompeakqualtools).
