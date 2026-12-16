"""Pack declarations for the pinned 3.26.0 test profile, loaded by prepare-pack."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREP = "NFCORE_RNASEQ:PREPARE_GENOME:"
RNA = "NFCORE_RNASEQ:RNASEQ:"
FILTER = RNA + "FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:"
ALIGN = RNA + "ALIGN_STAR:"
MARK = RNA + "BAM_MARKDUPLICATES_PICARD:"
QC = RNA + "BAM_QC_RNASEQ:"
BAM = RNA + "QUANTIFY_BAM_SALMON:"
PSEUDO = RNA + "QUANTIFY_PSEUDO_ALIGNMENT:"
MERGE = "QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:"

# Two audited modules absent from the production coordinate inventory.
# These are upstream coordinates, never site-approved image identities.
EXTRA = {
    "BBMAP_BBSPLIT": {
        "image_coordinate": "community.wave.seqera.io/library/bbmap_pigz:07416fe99b090fa9",
        "source_file": "modules/nf-core/bbmap/bbsplit/main.nf",
        "source_file_sha256": "243a4050a67ff29215968e644c4cefb0704abe841d3d9a2e1d8f08c16d9b55a7",
    },
    "CUSTOM_CATADDITIONALFASTA": {
        "image_coordinate": "quay.io/biocontainers/python:3.12",
        "source_file": "modules/nf-core/custom/catadditionalfasta/main.nf",
        "source_file_sha256": "c276a8d213220adb19e259871f9fad643e73248efd285d6dd035b5b495809e37",
    },
}


def inputs():
    header = (HERE / "inputs.yaml").read_bytes()
    if hashlib.sha256(header).hexdigest() != "da1aa9279748f2136ba708b104b2d6bf2a6a1cecd14dd123bbacbe0881f9cd06":
        raise SystemExit("test 输入声明已变化，请复核锁定参数和任务分支。")
    # Retain the seven original values. nextflow.config:85,98 confirm the
    # two additional defaults independently of the five preview values.
    text = "\n".join(line for line in header.decode().splitlines() if not line.lstrip().startswith("#"))
    return text.rstrip().replace("(test input draft)", "(test execution)") + "\n"


def declare(text, inventory):
    modules = {row["process"]: row for row in inventory} | EXTRA
    entries, processes, pending, roles = [], {}, {}, []

    def task(name, module=None, *, tag="{sample}", outputs=None, optional=False, unknown=None):
        if name in processes:
            raise ValueError("duplicate test call")
        source = modules[module or name.split(":")[-1]]
        entries.append(dict(source, process=name))
        if unknown:
            processes[name] = "image_only"
            pending[name] = unknown
        elif outputs:
            processes[name] = "output"
            for role, suffix in outputs.items():
                roles.append(dict(role=role, process=name, glob="{sample}" + suffix,
                                  scope="sample", cardinality="optional" if optional else "one",
                                  format_profile="source_bytes"))
        else:
            processes[name] = {"auxiliary_tag": tag} if tag else "auxiliary"

    # PREPARE_GENOME takes the GTF branch. It gets an explicit Salmon index,
    # no STAR index, and no contaminant screening or rRNA removal request.
    for slot in ("FASTA", "GTF", "ADDITIONAL_FASTA", "TRANSCRIPT_FASTA"):
        task(PREP + "GUNZIP_" + slot, "GUNZIP", unknown="archive")
    task(PREP + "UNTAR_SALMON_INDEX", "UNTAR", unknown="archive")
    task(PREP + "CUSTOM_GTFFILTER", unknown="gtf.baseName.filtered")
    task(PREP + "CUSTOM_CATADDITIONALFASTA", tag="genome_transcriptome")
    task(PREP + "EAUTILS_GTF2BED", unknown="gtf.baseName")
    for name in ("PREPROCESS_TRANSCRIPTS_FASTA_GENCODE", "SAMTOOLS_FAIDX", "STAR_GENOMEGENERATE"):
        task(PREP + name, unknown="fasta")
    task(PREP + "BBMAP_BBSPLIT", unknown="empty_meta")

    # Only tasks actually observed are recorded for auxiliary calls.
    task(FILTER + "CAT_FASTQ")
    for step in ("FQ_LINT", "FQ_LINT_AFTER_TRIMMING", "FQ_LINT_AFTER_BBSPLIT"):
        task(FILTER + step, "FQ_LINT")
    trim = FILTER + "FASTQ_FASTQC_UMITOOLS_TRIMGALORE:"
    task(trim + "TRIMGALORE")
    task(FILTER + "BBMAP_BBSPLIT")
    # SE and PE have distinct names. Collect only exact observed members.
    # v1.8 cannot require the layout-specific set or infer a QC measurement.
    for stage, call in (("raw", trim + "FASTQC"), ("filtered", FILTER + "FASTQC_FILTERED")):
        files = {f"fastqc_{stage}{mate}_{ext}": f"_{stage}{mate}_fastqc.{ext}"
                 for mate in ("", "_1", "_2") for ext in ("html", "zip")}
        task(call, "FASTQC", outputs=files, optional=True)
    for name in ("FQ_SUBSAMPLE", "SALMON_QUANT"):
        task(FILTER + "FASTQ_SUBSAMPLE_FQ_SALMON:" + name)

    # The runner witnesses task-relative names, not upstream publishDir paths.
    task(ALIGN + "STAR_ALIGN", outputs={"star_log_final": ".Log.final.out", "star_junctions": ".SJ.out.tab"})
    sort = ALIGN + "BAM_SORT_STATS_SAMTOOLS:"
    task(sort + "SAMTOOLS_SORT")
    task(sort + "SAMTOOLS_INDEX")
    task(MARK + "PICARD_MARKDUPLICATES", outputs={"markdup_bam": ".markdup.sorted.bam"})
    task(MARK + "SAMTOOLS_INDEX", outputs={"markdup_index": ".markdup.sorted.bam.bai"})
    # Keep final statistics distinct from the pre-marking task with the same module.
    for kind in ("flagstat", "idxstats", "stats"):
        call = "BAM_STATS_SAMTOOLS:SAMTOOLS_" + kind.upper()
        task(sort + call)
        files = {"markdup_" + kind: ".markdup.sorted.bam." + kind} if kind != "stats" else None
        task(MARK + call, outputs=files)

    # A directory publication cannot witness its children in this runner.
    # Do not accept a BAM quantification with its two files silently discarded.
    task(BAM + "SALMON_QUANT", unknown="directory_output={sample}/quant.sf,{sample}/quant.genes.sf")
    task(PSEUDO + "SALMON_QUANT")
    for parent in (BAM, PSEUDO):
        task(parent + MERGE + "CUSTOM_TX2GENE", unknown="empty_meta")
        task(parent + MERGE + "TXIMETA_TXIMPORT", unknown="run_output_tag=all_samples")
        for name in ("SE_GENE_UNIFIED", "SE_TRANSCRIPT_UNIFIED"):
            task(parent + MERGE + name, "SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT", tag="all_samples")
    for suffix in ("BAM_SALMON", "PSEUDO"):
        task(RNA + "DESEQ2_QC_" + suffix, "DESEQ2_QC", tag=None)

    task(RNA + "STRINGTIE_STRINGTIE")
    task(QC + "SAMTOOLS_SORT_QUALIMAP", "SAMTOOLS_SORT")
    for name in ("DUPRADAR", "QUALIMAP_RNASEQ", "CUSTOM_MULTIQCCUSTOMBIOTYPE"):
        task(QC + name)
    task(QC + "SUBREAD_FEATURECOUNTS", outputs={"biotype_summary": ".featureCounts.tsv.summary"})
    for name in ("bam_stat", "infer_experiment", "read_distribution", "inner_distance",
                 "junction_annotation", "junction_saturation", "read_duplication"):
        files = {name: "." + name + ".txt"} if name in ("bam_stat", "infer_experiment", "read_distribution") else None
        task(QC + "BAM_RSEQC:RSEQC_" + name.replace("_", "").upper(), outputs=files)
    for direction, bedgraph in (("FORWARD", "FW"), ("REVERSE", "REV"), ("COMBINED", "COMBINED")):
        task(RNA + "BEDTOOLS_GENOMECOV_" + bedgraph, "BEDTOOLS_GENOMECOV")
        parent = RNA + "BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_" + direction + ":"
        task(parent + "UCSC_BEDCLIP")
        task(parent + "UCSC_BEDGRAPHTOBIGWIG", outputs={"combined_bigwig": ".bigWig"} if direction == "COMBINED" else None)
    task(RNA + "MULTIQC_RNASEQ:MULTIQC", tag="multiqc_report")

    raw = json.dumps(entries, sort_keys=True, separators=(",", ":")).encode()
    digest = hashlib.sha256(raw).hexdigest()
    lines = ["engine:", "  processes:"]
    for name, mode in processes.items():
        lines.append(f"    {json.dumps(name)}: {json.dumps(mode)}")
    text = f"# test inventory sha256 {digest}\n" + text.replace("\nengine:\n", "\n" + "\n".join(lines) + "\n")
    text += "outputs:\n  required_anchors: []\n  artifacts:\n"
    text += "".join("    - " + json.dumps(rule) + "\n" for rule in roles)
    text += "qc:\n  dictionary: dictionary.json\n  sources: []\n"
    return text, entries, dict(inventory_sha256=digest, IncludeNextflowConfig=True, NextflowProfile="test",
                               task_coordinates={e["process"]: e["image_coordinate"] for e in entries},
                               image_only=pending, qc_status="unknown")
