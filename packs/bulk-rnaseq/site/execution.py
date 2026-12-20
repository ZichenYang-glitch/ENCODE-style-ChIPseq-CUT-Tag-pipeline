"""Ordinary Bulk RNA-seq (rnaseq-reference-v1) execution declaration for nf-core/rnaseq 3.26.0."""
import hashlib
import json
import re

SUFFIX = "execution.4"
LEGACY_SUFFIXES = ("execution.3", "execution.2")
MATRICES = ("transcript_counts", "transcript_tpm", "transcript_lengths", "gene_counts", "gene_tpm")


def dictionary(pack):
    # Reuse column definitions, without enabling synthetic output roles.
    doc = json.loads((pack / "site/execution-dictionary.json").read_bytes())
    doc["version"] = doc["version"].removesuffix("execution.2") + SUFFIX
    formats = json.loads((pack / "dictionary.json").read_bytes())["formats"]
    for profile in ("mapping", "transcripts", *MATRICES):
        doc["formats"][profile] = formats[profile]
    doc["formats"]["mapping"]["columns"].append(dict(name="gene_name", type="string", unit="id"))
    return json.dumps(doc, ensure_ascii=False, indent=2) + "\n"


PREP = "NFCORE_RNASEQ:PREPARE_GENOME:"
RNA = "NFCORE_RNASEQ:RNASEQ:"
FILTER = RNA + "FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:"
ALIGN = RNA + "ALIGN_STAR:"
MARK = RNA + "BAM_MARKDUPLICATES_PICARD:"
QC = RNA + "BAM_QC_RNASEQ:"
BAM = RNA + "QUANTIFY_BAM_SALMON:"
MERGE = "QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:"

# Audited module excluded from the legacy 56-process inventory because that
# inventory assumed a platform-supplied transcript_fasta. Under rnaseq-reference-v1
# (fasta + gtf only) and default gffread_transcript_fasta=false, PREPARE_GENOME
# invokes RSEM_PREPAREREFERENCE as MAKE_TRANSCRIPTS_FASTA.
EXTRA = {
    "RSEM_PREPAREREFERENCE": {
        "image_coordinate": "community.wave.seqera.io/library/rsem_star:5acb4e8c03239c32",
        "source_file": "modules/nf-core/rsem/preparereference/main.nf",
        "source_file_sha256": "34d4e58cd468cff3d74643b06ba71ac2ffb05b42ac12d4f545bddbc806f3e39f",
    },
}

REQUIRED_FIELDS = (
    ("    aligner", "star_salmon"),
    ("    skip_bbsplit", "true"),
    ("    skip_alignment", "false"),
    ("    skip_pseudo_alignment", "true"),
    ("    skip_quantification_merge", "false"),
    ("    skip_trimming", "false"),
    ("    trimmer", "trimgalore"),
    ("    with_umi", "false"),
    ("    remove_ribo_rna", "false"),
    ("    bam_csi_index", "false"),
    ("    skip_stringtie", "true"),
    ("    skip_qc", "false"),
    ("    skip_multiqc", "false"),
    ("    skip_rseqc", "false"),
    ("  contract", "rnaseq-reference-v1"),
)


def inputs(pack_dir):
    raw = (pack_dir / "workflow.yaml").read_text(encoding="utf-8")
    header, marker, _ = raw.partition("\noutputs:\n")
    if not marker:
        raise SystemExit("请恢复随包的 workflow.yaml。")
    for key, expected in REQUIRED_FIELDS:
        values = re.findall(rf'^{key}: "?([\w.,/+-]+)"?$', header, re.MULTILINE)
        if values != [expected]:
            raise SystemExit("请使用普通 Bulk 声明，不能混用其他配置。")
    rseqc = re.findall(r'^    rseqc_modules: "?([^"\n]+)"?$', header, re.MULTILINE)
    if len(rseqc) != 1 or "tin" not in [item.strip() for item in rseqc[0].split(",")]:
        raise SystemExit("请恢复随包的普通 Bulk rseqc_modules 声明。")
    lines = header.splitlines()
    while lines and (not lines[-1].strip() or lines[-1].lstrip().startswith("#")):
        lines.pop()
    return "\n".join(lines) + "\n"


def declare(text, inventory, *, extra=None, lock_testdata=True, salmon=True):
    modules = {row["process"]: row for row in inventory} | (EXTRA if extra is None else extra)
    entries, coordinates, roles = [], {}, []

    # ADR-10 / S2i: keep explicit per-process site image bindings while restricting
    # delivery ownership strictly to proven task-relative individual files.
    def task(name, module=None, *, outputs=None, optional=False):
        if name in coordinates:
            raise ValueError("duplicate execution image key")
        source = modules[module or name.split(":")[-1]]
        entries.append(dict(source, process=name))
        coordinates[name] = source["image_coordinate"]
        for role, suffix in (outputs or {}).items():
            roles.append(dict(role=role, process=name, glob="{sample}" + suffix,
                              scope="sample", cardinality="optional" if optional else "one",
                              format_profile="tin" if role == "tin_summary" else "source_bytes"))

    # PREPARE_GENOME with rnaseq-reference-v1 (fasta + gtf only, skip_bbsplit=true,
    # remove_ribo_rna=false, aligner=star_salmon, skip_pseudo_alignment=true).
    for slot in ("FASTA", "GTF"):
        task(PREP + "GUNZIP_" + slot, "GUNZIP")
    task(PREP + "MAKE_TRANSCRIPTS_FASTA", "RSEM_PREPAREREFERENCE")
    for name in ("CUSTOM_GTFFILTER", "EAUTILS_GTF2BED", "SAMTOOLS_FAIDX", "STAR_GENOMEGENERATE"):
        task(PREP + name)

    # FASTQ preprocessing and auto-strandedness inference (no BBSplit, no rRNA removal,
    # so FASTQC_FILTERED does not execute; SALMON_INDEX is reachable when strandedness=auto).
    task(FILTER + "CAT_FASTQ")
    for step in ("FQ_LINT", "FQ_LINT_AFTER_TRIMMING"):
        task(FILTER + step, "FQ_LINT")
    trim = FILTER + "FASTQ_FASTQC_UMITOOLS_TRIMGALORE:"
    task(trim + "TRIMGALORE")
    raw_fastqc = {f"fastqc_raw{mate}_{ext}": f"_raw{mate}_fastqc.{ext}"
                  for mate in ("", "_1", "_2") for ext in ("html", "zip")}
    task(trim + "FASTQC", "FASTQC", outputs=raw_fastqc, optional=True)
    for name in ("SALMON_INDEX", "FQ_SUBSAMPLE", "SALMON_QUANT"):
        task(FILTER + "FASTQ_SUBSAMPLE_FQ_SALMON:" + name)

    # STAR alignment and pre-dedup sorting/stats.
    task(ALIGN + "STAR_ALIGN", outputs={"star_log_final": ".Log.final.out", "star_junctions": ".SJ.out.tab"})
    sort = ALIGN + "BAM_SORT_STATS_SAMTOOLS:"
    task(sort + "SAMTOOLS_SORT")
    task(sort + "SAMTOOLS_INDEX")
    task(MARK + "PICARD_MARKDUPLICATES", outputs={"markdup_bam": ".markdup.sorted.bam"})
    task(MARK + "SAMTOOLS_INDEX", outputs={"markdup_index": ".markdup.sorted.bam.bai"})
    for kind in ("flagstat", "idxstats", "stats"):
        call = "BAM_STATS_SAMTOOLS:SAMTOOLS_" + kind.upper()
        task(sort + call)
        files = {"markdup_" + kind: ".markdup.sorted.bam." + kind} if kind != "stats" else None
        task(MARK + call, outputs=files)

    # Only the BAM branch produces the quantification used by this merge.
    task(BAM + "SALMON_QUANT")
    task(BAM + MERGE + "CUSTOM_TX2GENE")
    task(BAM + MERGE + "TXIMETA_TXIMPORT")
    for name in ("SE_GENE_UNIFIED", "SE_TRANSCRIPT_UNIFIED"):
        task(BAM + MERGE + name, "SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT")
    task(RNA + "DESEQ2_QC_BAM_SALMON", "DESEQ2_QC")

    # Post-alignment QC (skip_stringtie=true, skip_preseq=true by default, rseqc includes tin).
    task(QC + "SAMTOOLS_SORT_QUALIMAP", "SAMTOOLS_SORT")
    for name in ("DUPRADAR", "QUALIMAP_RNASEQ", "CUSTOM_MULTIQCCUSTOMBIOTYPE"):
        task(QC + name)
    task(QC + "SUBREAD_FEATURECOUNTS", outputs={"biotype_summary": ".featureCounts.tsv.summary"})
    rseqc_outputs = {
        "bam_stat": ".bam_stat.txt",
        "infer_experiment": ".infer_experiment.txt",
        "read_distribution": ".read_distribution.txt",
        "tin": ".summary.txt",
    }
    for name in ("bam_stat", "infer_experiment", "read_distribution", "inner_distance",
                 "junction_annotation", "junction_saturation", "read_duplication", "tin"):
        role_name = "tin_summary" if name == "tin" else name
        files = {role_name: rseqc_outputs[name]} if name in rseqc_outputs else None
        task(QC + "BAM_RSEQC:RSEQC_" + name.replace("_", "").upper(), outputs=files)

    # Genome-wide coverage tracks and MultiQC (directory output remains internal).
    for direction, bedgraph in (("FORWARD", "FW"), ("REVERSE", "REV"), ("COMBINED", "COMBINED")):
        task(RNA + "BEDTOOLS_GENOMECOV_" + bedgraph, "BEDTOOLS_GENOMECOV")
        parent = RNA + "BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_" + direction + ":"
        task(parent + "UCSC_BEDCLIP")
        task(parent + "UCSC_BEDGRAPHTOBIGWIG", outputs={"combined_bigwig": ".bigWig"} if direction == "COMBINED" else None)
    task(RNA + "MULTIQC_RNASEQ:MULTIQC")

    if salmon:
        roles.append(dict(role="salmon_quant_transcript", process=BAM + "SALMON_QUANT",
                          glob="{sample}/quant.sf", published_directory="{sample}", scope="sample",
                          cardinality="one", format_profile="transcripts", tx2gene_role="tx2gene",
                          artifact_role="primary_result"))
        roles.append(dict(role="tx2gene", process=BAM + MERGE + "CUSTOM_TX2GENE", run_tag="null",
                          glob="salmon.merged.tx2gene.tsv", scope="run", cardinality="one",
                          format_profile="mapping", artifact_role="evidence"))
        for profile in MATRICES:
            matrix = dict(quant_role="salmon_quant_transcript")
            if profile.startswith("gene_"):
                matrix["sum_by_gene"] = True
            roles.append(dict(role="salmon_" + profile, process=BAM + MERGE + "TXIMETA_TXIMPORT",
                              run_tag="all_samples", glob=f"salmon.merged.{profile}.tsv", scope="run",
                              cardinality="one", format_profile=profile, matrix=matrix, artifact_role="primary_result"))

    raw = json.dumps(entries, sort_keys=True, separators=(",", ":")).encode()
    digest = hashlib.sha256(raw).hexdigest()
    if lock_testdata:
        if text.count("\n  locked_params:\n") != 1 or "pipelines_testdata_base_path" in text:
            raise ValueError("unexpected locked_params declaration")
        text = text.replace("\n  locked_params:\n", '\n  locked_params:\n    pipelines_testdata_base_path: "."\n', 1)
    images = "".join(f"    - {json.dumps(key)}\n" for key in sorted(coordinates))
    text = f"# execution inventory sha256 {digest}\n" + text.replace("\nengine:\n", "\nengine:\n  internal_images:\n" + images)
    text += "outputs:\n  required_anchors: []\n  artifacts:\n"
    text += "".join("    - " + json.dumps(rule) + "\n" for rule in roles)
    text += ("qc:\n  dictionary: dictionary.json\n  sources:\n"
             "    - {role: tin_summary, reader: tsv, selector: rseqc_tin}\n")
    if salmon:
        members = ["salmon_quant_transcript", "tx2gene", *("salmon_" + name for name in MATRICES)]
        missing = ["assay_protocol", "salmon_gene_lengths", "salmon_gene_counts_scaled", "salmon_gene_counts_length_scaled"]
        text += "handoffs:\n"
        for name, required, include in (("salmon-matrices-v1", True, members),
                                        ("rna-complete-v1", False, members + missing)):
            text += "  - " + json.dumps(dict(profile=name, required=required, include_roles=include)) + "\n"
    return text, entries, dict(inventory_sha256=digest, IncludeNextflowConfig=True,
                               task_coordinates=coordinates, qc_status="unknown", review_only=False)
