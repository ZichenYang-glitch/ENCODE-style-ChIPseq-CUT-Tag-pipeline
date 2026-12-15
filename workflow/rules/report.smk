# report.smk — Final aggregation and sentinel rules
# ==================================================
import os
import shlex

# ---------------------------------------------------------------------------
# Pipeline done sentinel — treatment samples only
# ---------------------------------------------------------------------------

def _is_not_mnase(wildcards):
    """Return True when the sample does NOT use assay=mnase."""
    return SAMPLE_MAP[wildcards.sample]["assay"] != "mnase"


def _is_mnase(wildcards):
    """Return True when the sample uses assay=mnase."""
    return SAMPLE_MAP[wildcards.sample]["assay"] == "mnase"


rule pipeline_done:
    output:
        done = f"{OUTDIR}/{{sample}}/logs/{{sample}}.pipeline.done",
    input:
        bw       = f"{OUTDIR}/{{sample}}/03_bigwig/{{sample}}.CPM.bw",
        peaks    = lambda wc: (
            f"{OUTDIR}/{wc.sample}/04_peaks/{wc.sample}"
            if _is_not_mnase(wc) else []
        ),
        fastqc   = f"{RAW_OUTDIR}/{{sample}}/logs/{{sample}}.fastqc.done",
        fastqc_reports = _fastqc_report_targets,
        trim     = f"{RAW_OUTDIR}/{{sample}}/logs/{{sample}}.trim.done",
        bai      = f"{RAW_OUTDIR}/{{sample}}/02_align/{{sample}}.sorted.bam.bai",
        flagstat = f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.flagstat.txt",
        final_fs = f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.final.flagstat.txt",
        idxstats = f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.idxstats.txt",
        dup_met  = f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.dup_metrics.txt",
        lib_cmplx  = (
            f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.library_complexity.tsv"
            if (QC_CONFIG.get("library_complexity", True)
                or QC_CONFIG.get("summary", True)) else []
        ),
        nrf_pbc_out  = (
            f"{RAW_OUTDIR}/{{sample}}/01_qc/{{sample}}.nrf_pbc.tsv"
            if (QC_CONFIG.get("nrf_pbc", True)
                or QC_CONFIG.get("summary", True)) else []
        ),
        signal_fe  = lambda wc: (
            f"{OUTDIR}/{wc.sample}/03_signal/{wc.sample}.FE.bdg"
            if QC_CONFIG.get("signal_tracks", True) and _is_not_mnase(wc)
            else []
        ),
        signal_ppois  = lambda wc: (
            f"{OUTDIR}/{wc.sample}/03_signal/{wc.sample}.ppois.bdg"
            if QC_CONFIG.get("signal_tracks", True) and _is_not_mnase(wc)
            else []
        ),
        qc_summ  = lambda wc: (
            f"{OUTDIR}/{wc.sample}/01_qc/{wc.sample}.qc_summary.tsv"
            if QC_CONFIG.get("summary", True) and _is_not_mnase(wc)
            else []
        ),
        mnase_mono_bam = lambda wc: (
            mnase_fragment_bam(wc.sample, "mono") if _is_mnase(wc) else []
        ),
        mnase_mono_bai = lambda wc: (
            mnase_fragment_bai(wc.sample, "mono") if _is_mnase(wc) else []
        ),
        mnase_dyad_bw = lambda wc: (
            mnase_signal_bw(wc.sample, "dyad") if _is_mnase(wc) else []
        ),
        mnase_mono_bw = lambda wc: (
            mnase_signal_bw(wc.sample, "mono") if _is_mnase(wc) else []
        ),
        mnase_sub_bam = lambda wc: (
            mnase_fragment_bam(wc.sample, "sub") if _is_mnase(wc) else []
        ),
        mnase_sub_bai = lambda wc: (
            mnase_fragment_bai(wc.sample, "sub") if _is_mnase(wc) else []
        ),
        mnase_di_bam = lambda wc: (
            mnase_fragment_bam(wc.sample, "di") if _is_mnase(wc) else []
        ),
        mnase_di_bai = lambda wc: (
            mnase_fragment_bai(wc.sample, "di") if _is_mnase(wc) else []
        ),
        mnase_qc_summ = lambda wc: (
            mnase_qc_summary_tsv(wc.sample) if _is_mnase(wc) else []
        ),
        analysis_policy = f"{OUTDIR}/{{sample}}/05_qc/{{sample}}.analysis_policy.json",
        cross_corr = (
            f"{OUTDIR}/{{sample}}/05_qc/cross_correlation/{{sample}}.cross_correlation_qc.tsv"
            if QC_CONFIG.get("cross_correlation", False) else []
        ),
        preseq = (
            f"{RAW_OUTDIR}/{{sample}}/05_qc/preseq/{{sample}}.preseq.txt"
            if QC_CONFIG.get("preseq_complexity", False) else []
        ),
        picard_alignment = (
            f"{RAW_OUTDIR}/{{sample}}/05_qc/picard/{{sample}}.alignment_summary_metrics"
            if QC_CONFIG.get("picard_metrics", False) else []
        ),
        tss_profile = lambda wc: (
            f"{OUTDIR}/{wc.sample}/05_qc/tss/{wc.sample}.tss_profile.tsv"
            if QC_CONFIG.get("tss_enrichment", False) and _is_not_mnase(wc)
            else []
        ),
        tss_fragment_profile = lambda wc: (
            [
                tss_fragment_matrix(wc.sample),
                tss_fragment_profile_tsv(wc.sample),
                tss_fragment_profile_pdf(wc.sample),
            ]
            if TSS_FRAGMENT_ENABLED and wc.sample in TSS_FRAGMENT_SAMPLE_IDS
            else []
        ),
    shell:
        "set -e -o pipefail; touch {output.done}"


# ---------------------------------------------------------------------------
# MultiQC aggregation
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Stage 14: project-level cross-correlation summary
# ---------------------------------------------------------------------------

CROSS_CORR_ENABLED = QC_CONFIG.get("cross_correlation", False)

rule cross_correlation_summary:
    output:
        f"{OUTDIR}/multiqc/cross_correlation_summary.tsv",
    input:
        lambda wc: [
            f"{OUTDIR}/{sid}/05_qc/cross_correlation/"
            f"{sid}.cross_correlation_qc.tsv"
            for sid in TREATMENT_SAMPLE_IDS
        ],
    params:
        script = f"{workflow.basedir}/../scripts/summarize_cross_correlation.py",
    conda:
        "../envs/python.yml",
    shell:
        """
        set -e -o pipefail
        mkdir -p "$(dirname {output:q})"
        python3 {params.script:q} \
            --input {input:q} \
            --output {output:q}
        """


if MULTIQC:

    rule multiqc:
        input:
            # Treatment samples: pipeline.done ensures all QC + peaks + bigWig
            # are complete before MultiQC runs.
            [f"{OUTDIR}/{sid}/logs/{sid}.pipeline.done"
             for sid in TREATMENT_SAMPLE_IDS],
            # Control samples: no pipeline.done. Pull every QC artifact
            # explicitly so MultiQC does not run before side-branch QC exists.
            # Only active when use_control is true.
            [f"{OUTDIR}/{sid}/03_bigwig/{sid}.CPM.bw"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            [f"{RAW_OUTDIR}/{sid}/logs/{sid}.fastqc.done"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            # Concrete reports close incremental rebuilds even when an older
            # aggregate sentinel or pipeline.done already exists.
            _fastqc_reports_for_samples(ACTIVE_SAMPLE_IDS),
            [f"{RAW_OUTDIR}/{sid}/01_qc/{sid}.flagstat.txt"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            [f"{RAW_OUTDIR}/{sid}/01_qc/{sid}.final.flagstat.txt"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            [f"{RAW_OUTDIR}/{sid}/01_qc/{sid}.idxstats.txt"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            [f"{RAW_OUTDIR}/{sid}/01_qc/{sid}.dup_metrics.txt"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            [f"{RAW_OUTDIR}/{sid}/logs/{sid}.trim.done"
             for sid in CONTROL_SAMPLE_IDS] if USE_CONTROL else [],
            # Stage 14: cross-correlation summary (project-level)
            [f"{OUTDIR}/multiqc/cross_correlation_summary.tsv"]
            if CROSS_CORR_ENABLED and TREATMENT_SAMPLE_IDS else [],
            # Project-level peak QC summary: declare as an explicit DAG input so
            # MultiQC runs strictly after project_qc_summary and never reads a
            # stale file. Gated on PEAK_SAMPLE_IDS just like _single_sample_qc_targets.
            project_qc_summary=(
                [f"{OUTDIR}/multiqc/project_qc_summary.tsv"]
                if QC_CONFIG.get("summary", True) and PEAK_SAMPLE_IDS
                else []
            ),
        output:
            f"{OUTDIR}/multiqc/multiqc_report.html",
        log:
            f"{OUTDIR}/logs/multiqc.log",
        params:
            logdir      = f"{OUTDIR}/logs",
            multiqc_dir = f"{OUTDIR}/multiqc",
            search_paths = list(
                dict.fromkeys(
                    [f"{RAW_OUTDIR}/{sid}" for sid in ACTIVE_SAMPLE_IDS]
                    + [f"{OUTDIR}/{sid}" for sid in ACTIVE_SAMPLE_IDS]
                    + (
                        [f"{OUTDIR}/multiqc/cross_correlation_summary.tsv"]
                        if CROSS_CORR_ENABLED and TREATMENT_SAMPLE_IDS else []
                    )
                )
            ),
            overview_script = f"{workflow.basedir}/../scripts/prepare_multiqc_overview.py",
            multiqc_config = os.path.join(workflow.basedir, "multiqc_config.yaml"),
            title       = f"--title {shlex.quote(v)}" if (v := _tool_param("multiqc", "title", "")) else "",
            extra       = _tool_param("multiqc", "extra_args", ""),
        conda:
            "../envs/multiqc.yml",
        shell:
            """
            set -e -o pipefail
            command -v multiqc >/dev/null 2>&1 || {{
                echo "ERROR: multiqc not found. Install it or set multiqc: false in config.yaml." >&2
                exit 1
            }}
            mkdir -p {params.logdir:q} {params.multiqc_dir:q}
            OVERVIEW_DIR=""
            cleanup() {{
                if [[ -n "$OVERVIEW_DIR" && -d "$OVERVIEW_DIR" ]]; then
                    rm -rf "$OVERVIEW_DIR"
                fi
            }}
            trap cleanup EXIT
            OVERVIEW_PATHS=()
            OVERVIEW_CL_ARGS=()
            PROJECT_QC={input.project_qc_summary:q}
            if [[ -n "$PROJECT_QC" ]]; then
                OVERVIEW_DIR="$(mktemp -d {params.multiqc_dir:q}/.multiqc_overview.XXXXXX)"
                OVERVIEW_TSV="$OVERVIEW_DIR/project_qc_overview.tsv"
                python3 {params.overview_script:q} \
                    --input "$PROJECT_QC" \
                    --output "$OVERVIEW_TSV"
                if [[ -s "$OVERVIEW_TSV" ]]; then
                    OVERVIEW_PATHS=("$OVERVIEW_TSV")
                    OVERVIEW_CL_ARGS=(--cl-config "skip_generalstats: true")
                fi
            fi
            multiqc ${{OVERVIEW_PATHS[@]+"${{OVERVIEW_PATHS[@]}}"}} {params.search_paths:q} \
                --config {params.multiqc_config:q} \
                ${{OVERVIEW_CL_ARGS[@]+"${{OVERVIEW_CL_ARGS[@]}}"}} \
                -o {params.multiqc_dir:q} \
                --filename multiqc_report.html \
                --force \
                {params.title} {params.extra} 2>&1 | tee {log:q}
            """


# ---------------------------------------------------------------------------
# Stage 25: Result manifest
# ---------------------------------------------------------------------------

rule result_manifest:
    output:
        f"{OUTDIR}/multiqc/result_manifest.tsv"
    input:
        _manifest_dependency_targets()
    params:
        script = f"{workflow.basedir}/../scripts/make_manifest.py",
        config_json = _MANIFEST_CONFIG_JSON
    conda:
        "../envs/python.yml"
    shell:
        """
        set -e -o pipefail
        mkdir -p "$(dirname {output:q})"
        python3 {params.script:q} \\
            --config-json {params.config_json:q} \\
            --output {output:q}
        """
