# Assay Policy

This document defines the current behavioral contract for each supported
assay. It describes implemented behavior, not aspirational features.

## ChIP-seq

**Allowed peak modes:** `narrow`, `broad`

### MACS3 parameters

| Peak mode | Arguments |
| :--- | :--- |
| `narrow` | `-f <fmt> -g <genome> -q <qvalue>` (model-based) |
| `broad` | `-f <fmt> -g <genome> -q <qvalue> --broad --broad-cutoff <cutoff>` |

- `--format` (`-f`): `BAMPE` for PE layout, `BAM` for SE.
- `--gsize` (`-g`): resolved from `genome_resources.<genome>.effective_genome_size` (MACS3 shortcut `hs`/`mm` or explicit integer).
- `--qvalue` (`-q`): from `tool_parameters.macs3.qvalue`, default `0.01`.
- `--broad-cutoff`: from `tool_parameters.macs3.broad_cutoff`, default `0.1`.
- Sample control (`-c`) uses the analysis BAM of a bound `control_sample` when `use_control: true`. Unbound samples run without a control.

### Duplicate policy

ChIP-seq **excludes** duplicates under `duplicate_analysis: auto`, in broad
peak mode too — the narrow/broad mode no longer proxies the decision. An
explicit `duplicate_analysis: exclude/retain` overrides the assay default
for the whole run. `remove_dup` is rejected. The BAM layer
executes the policy and every MACS3 call renders `--keep-dup all`. See the
CUT&Tag section for the full per-assay matrix.

### Paired-end alignment insert limit (Bowtie2 `-X`)

Under `tool_parameters.bowtie2.max_insert: auto` (default), PE ChIP-seq
samples align with `-X 2000` (2000 bp) so longer sonicated chromatin
fragments remain eligible for concordant pairing (`0x2`) and downstream
`-f BAMPE` peak calling. SE ChIP-seq samples do not render `-X` and record
`not_applicable` in `resolved_max_insert`. An explicit positive integer in
`tool_parameters.bowtie2.max_insert` overrides `auto` for all PE samples in
the run.

### Read extension (bamCoverage)

| `extend_reads` | PE | SE |
| :--- | :--- | :--- |
| `auto` | No extension (fragments from pairs) | MACS3 predicted fragment size, fallback 200 bp (warning emitted to stderr when fallback used) |
| `yes` | `--extendReads` (pair inference) | Same as `auto` |
| `no` | No extension | No extension |
| `<int>` | `--extendReads <int>` | `--extendReads <int>` |

### Controls

Supported via `use_control: true` with `control_sample` (a FASTQ control row). External `control_bam` is rejected. Control samples go through full preprocessing but skip peak calling.

### Reproducibility

The `chipseq_idr` path supports ChIP-seq narrow IDR with exactly two
treatment biological replicates. The separate `reproducibility` block provides
replicate consensus and experimental opt-in broad IDR under the maintained
[reproducibility policy](reproducibility-policy.md). See the
[ChIP-seq narrow IDR contract](idr-contract.md) for `chipseq_idr` details.

---

## CUT&Tag

**Allowed peak modes:** `narrow`, `broad`

### MACS3 parameters

| Peak mode | Layout | Arguments |
| :--- | :--- | :--- |
| `narrow` | SE (`-f BAM`) | `-f <fmt> -g <genome> -q <qvalue> --nomodel --shift -100 --extsize 200` |
| `narrow` | PE (`-f BAMPE`) | `-f <fmt> -g <genome> -q <qvalue>` (no shift/extension flags) |
| `broad` | SE / PE | `-f <fmt> -g <genome> -q <qvalue> --broad --broad-cutoff <cutoff>` |

The narrow-peak mode applies the Tn5-aware parameters (`--nomodel --shift -100 --extsize 200`) to SE data only. This is a deliberate decision, not an accident: under `-f BAMPE`, MACS3 neutralizes `--shift` to 0 (`MACS3/Utilities/OptValidator.py`, `# neutralize SHIFT`) and, when `--nomodel` is given, ignores `--extsize` and uses the real pair distance instead (`MACS3/Commands/callpeak_cmd.py`, `options.d = options.tsize`). PE calls therefore omit the flags rather than pass silently inert ones. Broad mode does not apply the Tn5 shift (per ENCODE CUT&Tag guidelines).

### Duplicate policy

CUT&Tag **retains** duplicates under `duplicate_analysis: auto` (the assay
default matrix; same-coordinate fragments can be independent molecules, so
coordinates alone cannot prove PCR copies — this retain default is a
candidate pending the SCI-7 real-library data freeze). ChIP-seq, ATAC-seq,
and MNase-seq exclude. The narrow/broad peak mode no longer proxies the
decision — legacy broad ChIP-seq also excludes. An explicit
`duplicate_analysis: exclude/retain` overrides the assay default for the
whole run. `remove_dup` is rejected. The BAM layer executes the
policy and every MACS3 call renders `--keep-dup all`. Resolution lives in
`get_duplicate_policy` (`workflow/rules/metadata.smk`).

### Paired-end alignment insert limit (Bowtie2 `-X`)

| Assay | `max_insert: auto` (PE `-X`) | SE |
| :--- | :--- | :--- |
| `chipseq` | `2000` | Not emitted (`not_applicable`) |
| `atac` | `2000` | Not emitted (`not_applicable`) |
| `cuttag` | `700` | Not emitted (`not_applicable`) |
| `mnase` | `500` | PE-only |

Under `tool_parameters.bowtie2.max_insert: auto`, PE CUT&Tag samples align
with `-X 700` (700 bp), covering sub-nucleosomal, mono-, di-, and
tri-nucleosomal tethered Tn5 fragments without opening a 2000 bp window.
Resolution lives in `get_max_insert` (`workflow/rules/metadata.smk`) and
applies to treatment and control samples on the single analysis path. Because `max_insert` sets Bowtie2's `-X` paired-end
alignment parameter (rather than a post-alignment TLEN filter), when the
individual read length exceeds `-X` (for example 150 bp reads with `-X 100`),
Bowtie2 can still align templates up to the read length as concordant pairs
(`0x2`).

### Read extension (bamCoverage)

Identical to ChIP-seq. The policy delegate (`get_extend_reads_cuttag`) calls `get_extend_reads_chipseq` directly.

### SEACR sidecar

Gated by `cuttag.seacr.enabled: true`. Applies only to CUT&Tag PE treatment samples.
Find the bedGraph and peak BED under `<sample>/04_peaks_seacr/` in the analysis root.
MACS3 peaks remain the canonical peak set. Both numeric SEACR modes omit IgG.
[SEACR peaks and consensus are on hold](qc-interpretation.md#seacr-peak-calling).

### Fragment-size QC

Enabled by default (`qc.cuttag_fragment_size: true`). Applies only to samples with `assay: cuttag`. Produces `results/<sample>/01_qc/<sample>.cuttag_fragment_size.tsv`.

### Reproducibility

Replicate consensus is available when `reproducibility` is enabled. MACS3
narrow IDR is a supported opt-in for exactly two biological replicates; broad
IDR is experimental and opt-in. SEACR remains consensus-only. See the
[reproducibility policy](reproducibility-policy.md) for eligibility and final
output selection.

---

## ATAC-seq

**Allowed peak modes:** `narrow` only (`broad` raises a validation error).

### MACS3 parameters

SE (`-f BAM`):

`-f <fmt> -g <genome> -q <qvalue> --nomodel --shift -100 --extsize 200`

PE (`-f BAMPE`):

`-f <fmt> -g <genome> -q <qvalue>` (no shift/extension flags)

Tn5-aware shift/extension matching common ATAC-seq practice applies to SE data only. This is a deliberate decision, not an accident: under `-f BAMPE`, MACS3 neutralizes `--shift` to 0 (`MACS3/Utilities/OptValidator.py`, `# neutralize SHIFT`) and, with `--nomodel`, ignores `--extsize` and uses the real pair distance instead (`MACS3/Commands/callpeak_cmd.py`, `options.d = options.tsize`), so PE calls omit the flags rather than pass silently inert ones.

### Duplicate policy

ATAC-seq **excludes** duplicates under `duplicate_analysis: auto` (no
broad-peak exception — broad ATAC is not supported). An explicit
`duplicate_analysis: exclude/retain` overrides the assay default for the
whole run. `remove_dup` is rejected.

### Paired-end alignment insert limit (Bowtie2 `-X`)

PE ATAC-seq samples align with `-X 2000` under `tool_parameters.bowtie2.max_insert: auto`
so nucleosome-free and multi-nucleosomal ATAC fragments up to 2000 bp are
retained as proper pairs. SE ATAC-seq samples do not render `-X`.

### Read extension (bamCoverage)

| `extend_reads` | PE | SE |
| :--- | :--- | :--- |
| `auto` | No extension (fragments from pairs) | `--extendReads 200` |
| `yes` | `--extendReads` (pair inference) | `--extendReads 200` |
| `no` | No extension | No extension |
| `<int>` | `--extendReads <int>` | `--extendReads <int>` |

### Reproducibility and current limits

Replicate consensus and opt-in narrow IDR are implemented under the
[`reproducibility` policy](reproducibility-policy.md).

- ATAC-specific footprinting
- Nucleosome positioning
- Broad peak mode

---

## Cross-Cutting Behaviors

### Controls

- `use_control: true` enables control resolution. When `false`, `control_sample` and `control_bam` are ignored; if present, validation emits a warning (no behavior change).
- Active control rows skip peak calling. Verify [which control was used](qc-interpretation.md#which-control-was-used) for each call.
- External `control_bam` is rejected when `use_control: true`. `use_control: false` ignores a leftover reference.

### Replicate model

- `replicate_analysis: true` (default) enables replicate-aware outputs.
- Technical replicates (`technical_replicate`) are merged into biological-replicate BAMs.
- Pooled outputs only for experiments with >=2 unique `biological_replicate` values.
- Pooled controls are produced when a multi-biorep treatment experiment has controls referenced.

### Signal tracks

- `qc.signal_tracks: true` produces MACS3 FE and ppois bedGraph files per treatment sample.
- Pooled FE/ppois bedGraph is produced for multi-biorep experiments.
- FE/ppois BigWig conversion is gated on `genome_resources.<genome>.chrom_sizes` being non-empty.
- CPM BigWig (`bamCoverage`) is always produced for all active samples.

### Summary and manifest

- Per-sample `qc_summary.tsv` is assembled by `scripts/assemble_qc_summary.py`
  using the v2 contract (`schema_version` first, then the complete v1 column
  order and analysis-stage fields). Historical v1 files remain readable.
- Project-level `project_qc_summary.tsv` is aggregated by `scripts/aggregate_qc_summary.py`;
  an all-v1 input set produces a v1 file, while any v2 input produces the v2 header.
- Per-sample `analysis_policy.json` records the resolved duplicate, insert,
  organelle, and blacklist policy plus QC input stages and stage counts.
- `result_manifest.tsv` records core output existence with a 10-column TSV, using `validate_samples` for DAG-consistent gating.
- MNase samples do not produce `qc_summary.tsv` (no peaks); instead they produce the v2 `mnase_qc_summary.tsv` with separate read and template counts.

---

## MNase-seq

**Allowed peak modes:** `nucleosome` only

### PE-only

MNase-seq requires paired-end layout. SE MNase samples raise a validation error.

### No MACS3 peak calling

MNase samples skip the MACS3 peak calling path entirely. No `04_peaks/`,
MACS3 FE/ppois bedGraph, or MACS3 FE/ppois BigWig outputs are produced.
MNase does produce dyad (`bamCoverage --MNase`) and mono occupancy BigWigs
under `04_signal/`.

### Duplicate policy

MNase-seq **excludes** duplicates under `duplicate_analysis: auto` (MNase is
PE-only; no broad-peak exception). An explicit
`duplicate_analysis: exclude/retain` overrides the assay default for the
whole run. `remove_dup` is rejected.

### Paired-end alignment insert limit (Bowtie2 `-X`)

MNase-seq aligns with `-X 500` under `tool_parameters.bowtie2.max_insert: auto`
(configurable via `tool_parameters.bowtie2.max_insert`). This is the
Bowtie2 paired-end alignment search ceiling; it does not alter the
downstream `mnase.fragments` (`sub` `[1, 139]`, `mono` `[140, 200]`,
`di` `[300, 400]`) or `mnase.dyad_range` (`[130, 200]`) stratification
windows.

### Read extension (bamCoverage)

PE mode: no read extension. Fragment pairs are the biological unit for MNase-seq.

### Nucleosome-centric outputs

| Output | Rule | Tool | Input |
| :--- | :--- | :--- | :--- |
| `03_fragments/<s>.sub.bam` | `mnase_split_sub` | `alignmentSieve` | `analysis.bam` |
| `03_fragments/<s>.mono.bam` | `mnase_split_mono` | `alignmentSieve` | `analysis.bam` |
| `03_fragments/<s>.di.bam` | `mnase_split_di` | `alignmentSieve` | `analysis.bam` |
| `04_signal/<s>.dyad.CPM.bw` | `mnase_dyad_bigwig` | `bamCoverage --MNase --binSize 1` | `analysis.bam` |
| `04_signal/<s>.mono.CPM.bw` | `mnase_mono_bigwig` | `bamCoverage` | `mono.bam` |

Fragment ranges default to sub [1,139], mono [140,200], di [300,400].
Configurable via `mnase.fragments` in `config/config.yaml`. The legacy
`mnase.mono_range` key is still accepted but `fragments.mono` takes precedence.

Explicit dyad range for `bamCoverage --MNase` is controlled by
`mnase.dyad_range` (default [130, 200]). This may differ from
`fragments.mono` — e.g. a wider dyad capture window is common.

`tool_parameters.bamcoverage.extra_args` must NOT set `--MNase`,
`--minFragmentLength`, or `--maxFragmentLength` when running MNase dyad
BigWig rules; these flags are workflow-managed.

Per-sample QC summary (`01_qc/<s>.mnase_qc_summary.tsv`) records fragment
stratification metadata, read counts, and caller configuration status.

### Pooled outputs

For MNase experiments with >=2 biological replicates, pooled outputs are produced:
`<e>.pooled.mono.bam`, `<e>.pooled.dyad.CPM.bw`, `<e>.pooled.mono.CPM.bw`.

Pooled BAMs reuse the existing `replicate_analysis` replicate merge logic
(assay-agnostic).

### Controls

Supported for preprocessing (control samples produce `final.bam` and CPM BigWig).
MNase downstream rules do not use controls for differential analysis.

### IDR

Not supported.

### Config

```yaml
mnase:
  fragments:
    sub: [1, 139]
    mono: [140, 200]
    di: [300, 400]
  dyad_range: [130, 200]
  callers:
    danpos3: false
    inps: false
    sem: false
```

The `mnase` block is optional. If absent, all defaults apply.
`fragments.mono` takes precedence over top-level `mono_range`.
`dyad_range` defaults to `[130, 200]` (deepTools `--MNase` default).
`callers` surface is reserved; setting any caller to `true` raises a
validation error because caller execution is not implemented.

### Not implemented

- DANPOS3 nucleosome calling
- iNPS high-resolution nucleosome detection
- SEM nucleosome subtype analysis
- Rotational periodicity QC
- NFR/TSS MNase-specific QC profiles
- Pooled sub-nucleosome and di-nucleosome BAM outputs
