# Output Contract

The tables list possible native ENCODE artifacts. Look up each **Inventory ID**
as `id` in the [artifact inventory](../src/encode_pipeline/artifacts/artifact-inventory.yaml).
Check its `assay_gate`, `config_gate` and the [gating conditions](#gating-conditions)
against the sample sheet and run [configuration](configuration.md) to decide
which files to expect. The tables describe file production. Optional
[SEACR peaks and consensus](qc-interpretation.md#seacr-peak-calling) remain
on hold even when the file is present.

With `qc.summary` enabled and at least one treatment sample, the workflow
writes `multiqc/result_manifest.tsv` under the [analysis root](#analysis-namespace-boundary).
Match the inventory's `manifest_output_type` to the [TSV](#manifest-field-schema)
`output_type`. Only treatment samples have rows keyed by `sample_id`.
Experiment rows use `experiment_id`. Project rows leave both IDs empty.
Check each row's `path` and `status` against the delivered files. For controls,
check the paths of the [workflow targets](../workflow/rules/targets.smk)
scheduled for this run.

- `qc_summary` → `qc_summary`. A `present` row confirms that the sample summary
  existed when the manifest was written. Check its input files separately.
- `frip` → `null`. A null mapping means this ID has no separate manifest row.
  Peak-centric treatment samples still need the FRiP file when
  `qc.frip: true` or `qc.summary: true`.
  With `blacklist_mode: analysis`, check `results/analysis_filtered/S/01_qc/S.frip.tsv`
  for sample `S`. A copy under `results/S/` cannot fill that gap.
- Replace `<N>` in the type and path with the sample sheet's `biological_replicate`.
  For replicate 1, follow `biorep_final_bam` → `biorep<N>_final_bam` → `biorep1_final_bam`
  and `biorep_final_bai` → `biorep<N>_final_bai` → `biorep1_final_bai`.
  With `replicate_analysis` enabled, an experiment with two or more treatment
  biological replicates gets both rows per replicate. A single biological
  replicate gets them only if it has multiple technical replicates.

## Current Output Types

### Single-sample outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `final_bam` | bowtie2+samtools | (common.smk) | `results/<sample>/02_align/<sample>.final.bam` | stable |
| `final_bai` | samtools index | (common.smk) | `results/<sample>/02_align/<sample>.final.bam.bai` | stable |
| `cpm_bigwig` | bamCoverage CPM | (common.smk) | `results/<sample>/03_bigwig/<sample>.CPM.bw` | stable |
| `macs3_peak` | macs3 callpeak | (peaks.smk) | `results/<sample>/04_peaks/<sample>/` | stable |
| `macs3_fe_bdg` | macs3 bdgcmp FE | signal_track_fe | `results/<sample>/03_signal/<sample>.FE.bdg` | stable |
| `macs3_ppois_bdg` | macs3 bdgcmp ppois | signal_track_ppois | `results/<sample>/03_signal/<sample>.ppois.bdg` | stable |
| `macs3_fe_bw` | bedGraphToBigWig | signal_track_fe_bw | `results/<sample>/03_signal/<sample>.FE.bw` | implemented |
| `macs3_ppois_bw` | bedGraphToBigWig | signal_track_ppois_bw | `results/<sample>/03_signal/<sample>.ppois.bw` | implemented |
| `peak_counts` | wc -l | peak_counts | `results/<sample>/01_qc/<sample>.peak_counts.tsv` | stable |
| `frip` | calc_frip.py | frip | `results/<sample>/01_qc/<sample>.frip.tsv` | stable |
| `library_complexity` | parse_dup_metrics.py | library_complexity | `results/<sample>/01_qc/<sample>.library_complexity.tsv` | stable |
| `nrf_pbc` | calc_nrf_pbc.py | nrf_pbc | `results/<sample>/01_qc/<sample>.nrf_pbc.tsv` | stable |
| `qc_summary` | assemble_qc_summary | qc_summary | `results/<sample>/01_qc/<sample>.qc_summary.tsv` | implemented |
| `cross_correlation` | phantompeakqualtools | cross_correlation | `results/<sample>/05_qc/cross_correlation/<sample>.cc.qc` | optional tool side artifact |
| `cross_correlation_plot` | phantompeakqualtools | cross_correlation | `results/<sample>/05_qc/cross_correlation/<sample>.cc.plot.pdf` | optional tool side artifact |
| `cross_correlation_metadata` | make_cross_correlation_tagalign.py | cross_correlation | `results/<sample>/05_qc/cross_correlation/<sample>.cross_correlation_metadata.json` | versioned input diagnostics |
| `cross_correlation_qc` | write_cross_correlation_qc.py | cross_correlation | `results/<sample>/05_qc/cross_correlation/<sample>.cross_correlation_qc.tsv` | versioned detail, required when enabled |
| `preseq` | preseq lc_extrap | preseq_complexity | `results/<sample>/05_qc/preseq/<sample>.preseq.txt` | stable |
| `picard_alignment` | Picard CollectMultipleMetrics | picard_collect_multiple_metrics | `results/<sample>/05_qc/picard/<sample>.alignment_summary_metrics` | stable |
| `picard_insert_size` | Picard CollectMultipleMetrics | picard_collect_multiple_metrics | `results/<sample>/05_qc/picard/<sample>.insert_size_metrics` | stable |
| `picard_quality` | Picard CollectMultipleMetrics | picard_collect_multiple_metrics | `results/<sample>/05_qc/picard/<sample>.quality_distribution_metrics` | stable |
| `tss_matrix` | computeMatrix | tss_enrichment_profile | `results/<sample>/05_qc/tss/<sample>.tss_matrix.gz` | stable |
| `tss_profile_tsv` | plotProfile | tss_enrichment_profile | `results/<sample>/05_qc/tss/<sample>.tss_profile.tsv` | stable |
| `tss_profile_pdf` | plotProfile | tss_enrichment_profile | `results/<sample>/05_qc/tss/<sample>.tss_profile.pdf` | stable |
| `cuttag_fragment_size` | calc_cuttag_fragment_size.py | cuttag_fragment_size | `results/<sample>/01_qc/<sample>.cuttag_fragment_size.tsv` | stable |
| `seacr_bedgraph` | bedtools genomecov | seacr_bedgraph | `results/<sample>/04_peaks_seacr/<sample>.bedgraph` | stable |
| `seacr_peaks` | SEACR_1.3.sh | seacr_call | `results/<sample>/04_peaks_seacr/<sample>/<sample>.seacr.<mode>.bed` | stable |
| `blacklist_filtered_bam` | bedtools intersect | blacklist_filter_bam | `results/<sample>/02_align/<sample>.blacklist_filtered.bam` | stable |
| `pipeline_done` | touch | (common.smk) | `results/<sample>/logs/<sample>.pipeline.done` | stable |
| `analysis_bam` | samtools | prepare_analysis_bam | `results/<sample>/02_align/<sample>.analysis.bam` | implemented |
| `analysis_bai` | samtools index | prepare_analysis_bam | `results/<sample>/02_align/<sample>.analysis.bam.bai` | implemented |
| `analysis_filtered_bai` | samtools index | prepare_analysis_bam | `results/analysis_filtered/<sample>/02_align/<sample>.analysis.bam.bai` | implemented |
| `mito_fraction` | calc_organelle_metrics.py | mito_fraction | `results/<sample>/05_qc/<sample>.mito_fraction.tsv` | implemented |
| `analysis_filtered_mito_fraction` | calc_organelle_metrics.py | mito_fraction | `results/analysis_filtered/<sample>/05_qc/<sample>.mito_fraction.tsv` | implemented |
| `blacklist_stage_metrics` | filter_blacklist_templates.py | prepare_analysis_bam | `results/<sample>/05_qc/<sample>.blacklist_dropped.stage_metrics.json` | implemented |
| `analysis_filtered_blacklist_stage_metrics` | filter_blacklist_templates.py | prepare_analysis_bam | `results/analysis_filtered/<sample>/05_qc/<sample>.blacklist_dropped.stage_metrics.json` | implemented |
| `analysis_policy` | write_analysis_policy.py | analysis_policy | `results/<sample>/05_qc/<sample>.analysis_policy.json` | implemented |
| `analysis_template_metrics` | calc_analysis_template_metrics.py | analysis_template_metrics | `results/<sample>/05_qc/<sample>.analysis_template_metrics.tsv` | implemented |
| `analysis_filtered_cuttag_fragment_size` | calc_cuttag_fragment_size.py | cuttag_fragment_size | `results/analysis_filtered/<sample>/01_qc/<sample>.cuttag_fragment_size.tsv` | implemented |
| `analysis_filtered_bam` | samtools + filter_blacklist_templates.py | prepare_analysis_bam | `results/analysis_filtered/<sample>/02_align/<sample>.analysis.bam` | implemented |
| `blacklist_dropped` | filter_blacklist_templates.py | prepare_analysis_bam | `results/<sample>/05_qc/<sample>.blacklist_dropped.tsv` | implemented |
| `analysis_filtered_blacklist_dropped` | filter_blacklist_templates.py | prepare_analysis_bam | `results/analysis_filtered/<sample>/05_qc/<sample>.blacklist_dropped.tsv` | implemented |
| `fragment_cpm_bigwig` | bamCoverage --extendReads | fragment_cpm | `results/<sample>/03_bigwig/<sample>.fragment.CPM.bw` | implemented |
| `analysis_filtered_fragment_cpm_bigwig` | bamCoverage --extendReads | fragment_cpm | `results/analysis_filtered/<sample>/03_bigwig/<sample>.fragment.CPM.bw` | implemented |
| `analysis_filtered_cpm_bigwig` | bamCoverage | bamcoverage | `results/analysis_filtered/<sample>/03_bigwig/<sample>.CPM.bw` | implemented |
| `analysis_filtered_peaks` | bedtools intersect | blacklist_filter_peaks | `results/analysis_filtered/<sample>/04_peaks/<sample>_blacklist_filtered/` | implemented |
| `tss_fragment_matrix` | computeMatrix reference-point | tss_fragment_profile | `results/<sample>/05_qc/tss/<sample>.fragment.tss_matrix.gz` | implemented |
| `tss_fragment_profile_tsv` | plotProfile | tss_fragment_profile | `results/<sample>/05_qc/tss/<sample>.fragment.tss_profile.tsv` | implemented |
| `tss_fragment_profile_pdf` | plotProfile | tss_fragment_profile | `results/<sample>/05_qc/tss/<sample>.fragment.tss_profile.pdf` | implemented |
| `analysis_filtered_tss_fragment_matrix` | computeMatrix reference-point | tss_fragment_profile | `results/analysis_filtered/<sample>/05_qc/tss/<sample>.fragment.tss_matrix.gz` | implemented |
| `analysis_filtered_tss_fragment_profile_tsv` | plotProfile | tss_fragment_profile | `results/analysis_filtered/<sample>/05_qc/tss/<sample>.fragment.tss_profile.tsv` | implemented |
| `analysis_filtered_tss_fragment_profile_pdf` | plotProfile | tss_fragment_profile | `results/analysis_filtered/<sample>/05_qc/tss/<sample>.fragment.tss_profile.pdf` | implemented |
| `mnase_fragment_cpm_bigwig` | bamCoverage --extendReads | mnase_fragment_cpm | `results/<sample>/04_signal/<sample>.mono.fragment.CPM.bw` | implemented |
| `analysis_filtered_mnase_fragment_cpm_bigwig` | bamCoverage --extendReads | mnase_fragment_cpm | `results/analysis_filtered/<sample>/04_signal/<sample>.mono.fragment.CPM.bw` | implemented |

Picard samples use `picard_collect_multiple_metrics` for PE and
`picard_collect_multiple_metrics_se` for SE. Insert-size metrics/PDF are
PE-only; SE does not declare them. `qc.picard_metrics` also requires
`reference_fasta`, its `.fai`, and a Picard `.dict`.

### MNase-seq single-sample outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `mnase_sub_bam` | alignmentSieve | mnase_split_sub | `results/<sample>/03_fragments/<sample>.sub.bam` | stable |
| `mnase_sub_bai` | samtools index | mnase_split_sub | `results/<sample>/03_fragments/<sample>.sub.bam.bai` | stable |
| `mnase_mono_bam` | alignmentSieve | mnase_split_mono | `results/<sample>/03_fragments/<sample>.mono.bam` | stable |
| `mnase_mono_bai` | samtools index | mnase_split_mono | `results/<sample>/03_fragments/<sample>.mono.bam.bai` | stable |
| `mnase_di_bam` | alignmentSieve | mnase_split_di | `results/<sample>/03_fragments/<sample>.di.bam` | stable |
| `mnase_di_bai` | samtools index | mnase_split_di | `results/<sample>/03_fragments/<sample>.di.bam.bai` | stable |
| `mnase_dyad_bigwig` | bamCoverage --MNase --binSize 1 | mnase_dyad_bigwig | `results/<sample>/04_signal/<sample>.dyad.CPM.bw` | stable |
| `mnase_mono_bigwig` | bamCoverage | mnase_mono_bigwig | `results/<sample>/04_signal/<sample>.mono.CPM.bw` | stable |
| `mnase_qc_summary` | mnase_qc_summary.py | mnase_qc_summary | `results/<sample>/01_qc/<sample>.mnase_qc_summary.tsv` | stable |

### MNase-seq experiment-level (pooled) outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `pooled_mnase_mono_bam` | alignmentSieve | mnase_pooled_mono | `results/experiments/<exp>/03_fragments/<exp>.pooled.mono.bam` | stable |
| `pooled_mnase_mono_bai` | samtools index | mnase_pooled_mono | `results/experiments/<exp>/03_fragments/<exp>.pooled.mono.bam.bai` | stable |
| `pooled_mnase_dyad_bigwig` | bamCoverage --MNase --binSize 1 | mnase_pooled_dyad_bigwig | `results/experiments/<exp>/04_signal/<exp>.pooled.dyad.CPM.bw` | stable |
| `pooled_mnase_mono_bigwig` | bamCoverage | mnase_pooled_mono_bigwig | `results/experiments/<exp>/04_signal/<exp>.pooled.mono.CPM.bw` | stable |

### Experiment-level (pooled) outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `pooled_final_bam` | samtools merge | (replicates.smk) | `results/experiments/<exp>/02_align/<exp>.pooled.final.bam` | stable |
| `pooled_final_bai` | samtools index | (replicates.smk) | `results/experiments/<exp>/02_align/<exp>.pooled.final.bam.bai` | stable |
| `biorep_final_bam` | samtools merge / symlink | (replicates.smk) | `results/experiments/<exp>/02_align/biorep<N>.final.bam` | stable |
| `biorep_final_bai` | samtools index | (replicates.smk) | `results/experiments/<exp>/02_align/biorep<N>.final.bam.bai` | stable |
| `pooled_macs3_peak` | macs3 callpeak | (replicates.smk) | `results/experiments/<exp>/04_peaks/pooled/<exp>_pooled_peaks/` | stable |
| `pooled_filtered_peak` | bedtools intersect | blacklist_filter_pooled_peaks | `results/analysis_filtered/experiments/<exp>/04_peaks/pooled/<exp>_pooled_peaks_blacklist_filtered/<exp>_pooled_peaks.blacklist_filtered.<suffix>` | implemented |
| `pooled_fe_bdg` | macs3 bdgcmp FE | pooled_signal_track_fe | `results/experiments/<exp>/03_signal/<exp>.pooled.FE.bdg` | stable |
| `pooled_ppois_bdg` | macs3 bdgcmp ppois | pooled_signal_track_ppois | `results/experiments/<exp>/03_signal/<exp>.pooled.ppois.bdg` | stable |
| `pooled_fe_bw` | bedGraphToBigWig | pooled_signal_track_fe_bw | `results/experiments/<exp>/03_signal/<exp>.pooled.FE.bw` | implemented |
| `pooled_ppois_bw` | bedGraphToBigWig | pooled_signal_track_ppois_bw | `results/experiments/<exp>/03_signal/<exp>.pooled.ppois.bw` | implemented |
| `pooled_qc_summary` | pooled_qc_summary.py | pooled_experiment_qc_summary | `results/experiments/<exp>/01_qc/<exp>.pooled_qc_summary.tsv` | stable |

### ChIP-seq narrow IDR (`chipseq_idr`) outputs per experiment

The [IDR summary](idr-contract.md#final-peak-sets) grades thresholded sets
before the final blacklist filter. Check each final file for the delivered count.

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `idr_true_replicate_raw` | idr | idr_true_replicates | `results/experiments/<exp>/06_idr/true_replicates/idr.txt` | stable |
| `idr_true_replicate_thresh` | idr | idr_true_replicates | `results/experiments/<exp>/06_idr/true_replicates/idr.thresholded.narrowPeak` | stable |
| `idr_self_raw` | idr | idr_self_pseudoreps | `results/experiments/<exp>/06_idr/self_pseudoreplicates/biorep<N>.idr.txt` | stable |
| `idr_pooled_raw` | idr | idr_pooled_pseudoreps | `results/experiments/<exp>/06_idr/pooled_pseudoreplicates/idr.txt` | stable |
| `idr_conservative` | idr filter | chipseq_idr_summary | `results/experiments/<exp>/06_idr/final/conservative.narrowPeak` | stable |
| `idr_optimal` | idr filter | chipseq_idr_summary | `results/experiments/<exp>/06_idr/final/optimal.narrowPeak` | stable |
| `idr_reproducibility_summary` | (script) | chipseq_idr_summary | `results/experiments/<exp>/06_idr/final/reproducibility_summary.tsv` | stable |

### Reproducibility outputs (per experiment)

#### Consensus outputs (catalog/report)

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `chipseq_macs3_narrow_consensus_peak` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.chipseq.macs3.narrow.consensus.narrowPeak` | implemented |
| `chipseq_macs3_narrow_consensus_summary` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.chipseq.macs3.narrow.consensus.summary.tsv` | implemented |
| `chipseq_macs3_broad_consensus_peak` | compute_consensus.py | consensus_compute_broad | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.chipseq.macs3.broad.consensus.broadPeak` | implemented |
| `chipseq_macs3_broad_consensus_summary` | compute_consensus.py | consensus_compute_broad | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.chipseq.macs3.broad.consensus.summary.tsv` | implemented |
| `cuttag_macs3_narrow_consensus_peak` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.macs3.narrow.consensus.narrowPeak` | implemented |
| `cuttag_macs3_narrow_consensus_summary` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.macs3.narrow.consensus.summary.tsv` | implemented |
| `cuttag_macs3_broad_consensus_peak` | compute_consensus.py | consensus_compute_broad | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.macs3.broad.consensus.broadPeak` | implemented |
| `cuttag_macs3_broad_consensus_summary` | compute_consensus.py | consensus_compute_broad | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.macs3.broad.consensus.summary.tsv` | implemented |
| `atac_macs3_narrow_consensus_peak` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.atac.macs3.narrow.consensus.narrowPeak` | implemented |
| `atac_macs3_narrow_consensus_summary` | compute_consensus.py | consensus_compute_narrow | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.atac.macs3.narrow.consensus.summary.tsv` | implemented |
| `cuttag_seacr_consensus_peak` | compute_consensus.py | consensus_compute_seacr | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.seacr.<mode>.consensus.bed` | implemented |
| `cuttag_seacr_consensus_summary` | compute_consensus.py | consensus_compute_seacr | `results/experiments/<exp>/06_reproducibility/consensus/<exp>.cuttag.seacr.<mode>.consensus.summary.tsv` | implemented |

#### IDR final outputs (primary replicate-validated)

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `cuttag_macs3_narrow_idr_final_peak` | idr_reproducibility_summary.py | idr_summary_cuttag_narrow | `results/experiments/<exp>/06_reproducibility/final/<exp>.cuttag.macs3.narrow.replicate_validated.idr.narrowPeak` | implemented |
| `atac_macs3_narrow_idr_final_peak` | idr_reproducibility_summary.py | idr_summary_atac_narrow | `results/experiments/<exp>/06_reproducibility/final/<exp>.atac.macs3.narrow.replicate_validated.idr.narrowPeak` | implemented |
| `chipseq_macs3_broad_idr_final_peak` | idr_reproducibility_summary.py | idr_summary_chipseq_broad | `results/experiments/<exp>/06_reproducibility/final/<exp>.chipseq.macs3.broad.replicate_validated.idr.broadPeak` | implemented |
| `cuttag_macs3_broad_idr_final_peak` | idr_reproducibility_summary.py | idr_summary_cuttag_broad | `results/experiments/<exp>/06_reproducibility/final/<exp>.cuttag.macs3.broad.replicate_validated.idr.broadPeak` | implemented |

#### Primary consensus finals by experiment and caller

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `chipseq_macs3_broad_consensus_final_peak` | cp | consensus_final | `results/experiments/<exp>/06_reproducibility/final/<exp>.chipseq.macs3.broad.replicate_validated.consensus.broadPeak` | implemented |
| `chipseq_macs3_narrow_consensus_final_peak` | cp | consensus_final | `results/experiments/<exp>/06_reproducibility/final/<exp>.chipseq.macs3.narrow.replicate_validated.consensus.narrowPeak` | implemented |
| `atac_macs3_narrow_consensus_final_peak` | cp | consensus_final | `results/experiments/<exp>/06_reproducibility/final/<exp>.atac.macs3.narrow.replicate_validated.consensus.narrowPeak` | implemented |
| `cuttag_macs3_narrow_consensus_final_peak` | cp | consensus_final | `results/experiments/<exp>/06_reproducibility/final/<exp>.cuttag.macs3.narrow.replicate_validated.consensus.narrowPeak` | implemented |
| `cuttag_macs3_broad_consensus_final_peak` | cp | consensus_final | `results/experiments/<exp>/06_reproducibility/final/<exp>.cuttag.macs3.broad.replicate_validated.consensus.broadPeak` | implemented |
| `cuttag_seacr_consensus_final_peak` | cp | consensus_final_seacr | `results/experiments/<exp>/06_reproducibility/final/<exp>.cuttag.seacr.<mode>.replicate_validated.consensus.bed` | implemented |

#### IDR QC summaries

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `atac_macs3_narrow_idr_summary` | idr_reproducibility_summary.py | idr_summary_atac_narrow | `results/experiments/<exp>/06_reproducibility/final/reproducibility_summary.tsv` | implemented |
| `cuttag_macs3_narrow_idr_summary` | idr_reproducibility_summary.py | idr_summary_cuttag_narrow | `results/experiments/<exp>/06_reproducibility/final/reproducibility_summary.tsv` | implemented |
| `chipseq_macs3_broad_idr_summary` | idr_reproducibility_summary.py | idr_summary_chipseq_broad | `results/experiments/<exp>/06_reproducibility/final/reproducibility_summary.tsv` | implemented |
| `cuttag_macs3_broad_idr_summary` | idr_reproducibility_summary.py | idr_summary_cuttag_broad | `results/experiments/<exp>/06_reproducibility/final/reproducibility_summary.tsv` | implemented |

### Project-level outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `multiqc_report` | MultiQC | (report.smk) | `results/multiqc/multiqc_report.html` | stable |
| `project_qc_summary` | aggregate_qc_summary | project_qc_summary | `results/multiqc/project_qc_summary.tsv` | implemented |
| `analysis_filtered_project_qc_summary` | aggregate_qc_summary | project_qc_summary | `results/analysis_filtered/multiqc/project_qc_summary.tsv` | implemented |
| `result_manifest` | make_manifest.py | result_manifest | `results/multiqc/result_manifest.tsv` | implemented |
| `cross_correlation_summary` | summarize_cross_correlation.py | cross_correlation_summary | `results/multiqc/cross_correlation_summary.tsv` | stable |

### Reference outputs

| Inventory ID | method | rule | path | status |
| :--- | :--- | :--- | :--- | :--- |
| `tss_bed` | gtf_to_tss_bed.py | tss_bed_from_gtf | `results/reference/<genome>.tss.bed` | stable |

## Analysis Namespace Boundary

The templates use `results/` for the configured `outdir`. With
`blacklist_mode: analysis`, the analysis root is `results/analysis_filtered/`.
With `copies` or `off`, it is `results/`. Raw files such as `final.bam` stay
under `outdir` in all modes.

In filtered runs, `qc_summary` keeps its type and moves to the filtered root.
The analysis BAM has its own filtered type, `analysis_filtered_bam`.

With `use_control: true`, the workflow schedules CPM tracks for treatment
sample `S` and its control sample `C`. In a filtered run, look for `S` under
`cpm_bigwig`. The inventory ID `analysis_filtered_cpm_bigwig` has no separate
type. Check `results/analysis_filtered/C/03_bigwig/C.CPM.bw` directly.
The absence of a row for `C` is expected.

## QC Contract (v2)

`qc_summary` and `mnase_qc_summary` are version 2 writers. Their first column
is `schema_version`, followed by the complete version 1 column order, then the
new analysis-stage fields. `cuttag_fragment_size` and `mito_fraction` use the
same version-first layout. The adapter reads exact v1 and exact v2 headers; it
does not accept arbitrary extra columns, duplicate columns, unknown versions,
undefined status values, or loose numeric types. Historical v1 artifacts are
not rewritten or recomputed.

The `analysis_policy` JSON records the resolved duplicate policy, PE insert
bound, organelle mode/status/matched contigs, blacklist mode/application,
scientific input stage for each QC product, stage counts, and the QC schema
versions. It contains no absolute workspace paths, environment values, or
contract in the filtered namespace.

`analysis_template_metrics` is the assay-independent PE template-count
component. It is written as a versioned v2 TSV for every sample from the
canonical analysis BAM; SE is explicitly `not_applicable` with NA counts, and a
missing or malformed BAM is `parse_failed` rather than a fabricated zero. The
component is authoritative for the general valid/invalid template counts in
`analysis_policy` schema version 2, which adds `analysis_template_status` and
`input_stages.analysis_template_metrics`. Policy version 1 records remain
readable. Both namespaces keep the canonical output type; the analysis-filtered
branch is expressed by the path and `analysis_branch` metadata.

`cuttag_fragment_size` counts each complete valid PE template once using
`abs(TLEN)` and consumes the canonical analysis BAM. Zero TLEN, orphan,
cross-contig, and inconsistent templates are counted as invalid and never
enter a biological length bin. Duplicate handling follows the upstream
resolved policy; the script does not remove 0x400 records by itself.

`mnase_qc_summary` reports read counts from the sub/mono/di BAMs separately
from fragment counts classified from the canonical analysis BAM. Window
counts may overlap; `analysis_unclassified_templates` is computed against the
union of configured windows. `mito_fraction` consumes the pre-duplicate MAPQ
BAM and reports `unresolved_contigs`/`no_mapped_reads` with NA values rather
than fabricating zero.

When every input to `project_qc_summary` is v1, aggregation preserves the v1
header. If any input is v2, the project summary uses the v2 header and pads v1
rows with NA for fields that version did not define. `pooled_qc_summary`
keeps its existing fixed columns; `pooled_peak_count` is the delivered peak
count.

## Manifest Field Schema

[`scripts/make_manifest.py`](../scripts/make_manifest.py) records file
existence at manifest generation time. The inventory tables' `status` column
describes workflow support. Use the TSV's `status` for the run.

```tsv
sample_id	experiment_id	assay	target	genome	output_type	method	path	status	qc_flag
```

| Field | Type | Description |
| :--- | :--- | :--- |
| `sample_id` | string | Treatment sample identifier (empty for per-experiment and project-level rows) |
| `experiment_id` | string | Experiment grouping key (empty for per-sample and project-level rows) |
| `assay` | string | `chipseq`, `cuttag`, `atac`, or `mnase` |
| `target` | string | Antibody or target name from sample sheet |
| `genome` | string | Genome assembly label from sample sheet |
| `output_type` | string | The inventory's `manifest_output_type` with any `<N>` replaced by the biological replicate number |
| `method` | string | Tool or rule name (e.g., `macs3_bdgcmp+bedGraphToBigWig`) |
| `path` | string | Path under the configured output root, which can be relative or absolute. Empty for `not_applicable`. |
| `status` | string | `present`, `missing`, `not_applicable` |
| `qc_flag` | string | Always `NA`; automatic QC threshold conclusions are not implemented. |

## Gating Conditions

| Inventory ID | Gated by |
| :--- | :--- |
| `macs3_fe_bdg`, `macs3_ppois_bdg` | `qc.signal_tracks: true` |
| `macs3_fe_bw`, `macs3_ppois_bw` | `qc.signal_tracks: true` + non-empty `genome_resources.<genome>.chrom_sizes` |
| `pooled_fe_bdg`, `pooled_ppois_bdg` | `replicate_analysis: true` + `qc.signal_tracks: true` + multi-biorep experiment |
| `pooled_fe_bw`, `pooled_ppois_bw` | `replicate_analysis: true` + `qc.signal_tracks: true` + multi-biorep experiment + `chrom_sizes` |
| `blacklist_filtered_bam` | `qc.blacklist_filter: true` + non-empty `genome_resources.<genome>.blacklist` |
| `cross_correlation` | `qc.cross_correlation: true` |
| `preseq` | `qc.preseq_complexity: true` |
| `picard_*` | `qc.picard_metrics: true` + `genome_resources.<genome>.reference_fasta` |
| `tss_matrix`, `tss_profile_*` | `qc.tss_enrichment: true` + peak-centric treatment sample + `genome_resources.<genome>.gtf`. Check the files directly. They have no separate manifest rows. |
| `tss_fragment_*`, `analysis_filtered_tss_fragment_*` | Top-level `tss_fragment_profile: true` + ATAC or CUT&Tag treatment sample with [fragment CPM](configuration.md#fragment-level-cpm-tracks) + GTF. Filtered paths retain the `tss_fragment_*` manifest types. |
| `tss_bed` | Either TSS profile requires this reference once per participating genome. Check `reference/<genome>.tss.bed` under the analysis root directly. |
| `cuttag_fragment_size` | `qc.cuttag_fragment_size: true` + `assay: cuttag` |
| `analysis_bam`, `analysis_bai` | canonical analysis view for active samples |
| `mito_fraction`, `blacklist_dropped`, `blacklist_stage_metrics` | active samples |
| `analysis_policy` | treatment samples; analysis-filtered variant under `blacklist_mode: analysis` |
| `mnase_qc_summary` | `assay: mnase` |
| `qc_summary` | `qc.summary: true` + peak-centric treatment sample |
| `seacr_*` | `cuttag.seacr.enabled: true` + `assay: cuttag` + `layout: PE` |
| `pooled_mnase_*` | `replicate_analysis: true` + `>=2 MNase treatment bioreps` |
| `idr_*` | `chipseq_idr: true` + `chipseq` + `narrow` + exactly 2 treatment bioreps |
| `*_consensus_peak`, `*_consensus_summary` | `reproducibility.enabled: true` + `reproducibility.consensus.enabled: true` + `replicate_analysis: true` + ≥2 treatment bioreps + assay/peak_mode match |
| `*_idr_final_peak`, `*_idr_summary` | `reproducibility.enabled: true` + `replicate_analysis: true` + respective IDR config flag + assay/peak_mode match + exactly 2 treatment bioreps |
| MACS3 `*_consensus_final_peak` | Consensus is enabled and supplies the primary final for this experiment. The assay, peak mode and reproducibility policy determine eligibility. |
| `chipseq_macs3_narrow_consensus_final_peak`, `atac_macs3_narrow_consensus_final_peak` | A three-biological-replicate narrow-peak group in a run with explicit `per_group_fallback` and the corresponding IDR method enabled. All three contribute to the consensus. |
| Routed MACS3 `*_consensus_peak` and `*_consensus_summary` | With a minimum of three, a two-replicate IDR group skips the auxiliary consensus. The effective configuration records the reason. |
| `cuttag_seacr_*` | PE CUT&Tag with SEACR enabled retains a separate consensus BED under its own caller. Each such group must meet the configured support threshold. |
| `multiqc_report` | `multiqc: true` |

In WashU, column 5 of a consensus peak is 1000 times the fraction of distinct
biological replicates supporting that interval, rounded to the nearest integer.
For three biological replicates, support from two gives 667 and support from all
three gives 1000. Column 5 of an IDR final records the scaled IDR value. The
run's `idr.rank` setting selects the input field used to rank peaks before IDR.
[IDR output format](https://github.com/nboley/idr#output-file-format)

## Known Assumptions

- **Pooled FE/ppois BigWig genome resolution:** the first treatment sample's genome is used for `chrom_sizes` lookup in pooled experiments. Mixed-genome pooled experiments are not currently rejected. If a pooled experiment contains samples with different genomes, the BigWig conversion may use the wrong chromosome sizes.
- **MACS3 bdgcmp sorting:** MACS3 `bdgcmp` produces coordinate-sorted bedGraph in practice, but the BigWig rules defensively re-sort via `LC_ALL=C sort -k1,1 -k2,2n` before calling `bedGraphToBigWig`.
- **chrom_sizes path validation:** when `genome_resources.<genome>.chrom_sizes` is non-empty, `validate_samples.py` checks that the file exists. An empty string means "no BigWig for this genome" — this is not a validation error.

### SCI-6 cross-correlation delivery

`cross_correlation_qc` retains one canonical manifest type; `blacklist_mode=analysis`
places it beneath `results/analysis_filtered/`, with `analysis_branch` metadata.
The detail TSV (exact version 2 header) is the scheduled per-treatment output,
including `no_data` with NA metrics when the analysis BAM has no usable tags.
The raw `.cc.qc` and PDF are optional SPP side artifacts, present only when SPP
produces them; direct raw/PDF targets are no longer scheduled. They are not
replaced by fake files. Deleting the required detail triggers recomputation.
The tagAlign and metadata JSON are tracked outputs. Metadata schema version 1
is registered for platform download, including the full length distribution
and first-500 estimate method; its manifest type is cross_correlation_metadata. Sample and
project summaries consume the detail, not a second interpretation of raw SPP.
The old seven-column scalar parser CLI remains available for historical files.
When a sample summary is assembled from a v1 detail row, it uses `reported`
if both NSC and RSC are present and `missing_values` if either is `NA`.
Each available measurement is preserved. The numeric QC API omits each
unavailable metric and still returns other valid metrics for the sample.
