"""Pack declarations for the pinned 3.26.0 test profile, loaded by prepare-pack."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUFFIX = "execution.2"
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
    entries, coordinates, roles = [], {}, []

    # Keep the existing site image bindings. Only file rules define producers.
    def task(name, module=None, *, outputs=None, optional=False):
        if name in coordinates:
            raise ValueError("duplicate test image key")
        source = modules[module or name.split(":")[-1]]
        entries.append(dict(source, process=name))
        coordinates[name] = source["image_coordinate"]
        for role, suffix in (outputs or {}).items():
            roles.append(dict(role=role, process=name, glob="{sample}" + suffix,
                              scope="sample", cardinality="optional" if optional else "one",
                              format_profile="source_bytes"))

    # PREPARE_GENOME takes the GTF branch. It gets an explicit Salmon index,
    # no STAR index, and no contaminant screening or rRNA removal request.
    for slot in ("FASTA", "GTF", "ADDITIONAL_FASTA", "TRANSCRIPT_FASTA"):
        task(PREP + "GUNZIP_" + slot, "GUNZIP")
    task(PREP + "UNTAR_SALMON_INDEX", "UNTAR")
    for name in ("CUSTOM_GTFFILTER", "CUSTOM_CATADDITIONALFASTA", "EAUTILS_GTF2BED",
                 "PREPROCESS_TRANSCRIPTS_FASTA_GENCODE", "SAMTOOLS_FAIDX", "STAR_GENOMEGENERATE", "BBMAP_BBSPLIT"):
        task(PREP + name)

    task(FILTER + "CAT_FASTQ")
    for step in ("FQ_LINT", "FQ_LINT_AFTER_TRIMMING", "FQ_LINT_AFTER_BBSPLIT"):
        task(FILTER + step, "FQ_LINT")
    trim = FILTER + "FASTQ_FASTQC_UMITOOLS_TRIMGALORE:"
    task(trim + "TRIMGALORE")
    task(FILTER + "BBMAP_BBSPLIT")
    # SE and PE have distinct names. Collect only exact observed members.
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

    # No directory members or matrices are declared for delivery.
    task(BAM + "SALMON_QUANT")
    task(PSEUDO + "SALMON_QUANT")
    for parent in (BAM, PSEUDO):
        task(parent + MERGE + "CUSTOM_TX2GENE")
        task(parent + MERGE + "TXIMETA_TXIMPORT")
        for name in ("SE_GENE_UNIFIED", "SE_TRANSCRIPT_UNIFIED"):
            task(parent + MERGE + name, "SUMMARIZEDEXPERIMENT_SUMMARIZEDEXPERIMENT")
    for suffix in ("BAM_SALMON", "PSEUDO"):
        task(RNA + "DESEQ2_QC_" + suffix, "DESEQ2_QC")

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
    task(RNA + "MULTIQC_RNASEQ:MULTIQC")

    raw = json.dumps(entries, sort_keys=True, separators=(",", ":")).encode()
    digest = hashlib.sha256(raw).hexdigest()
    images = "".join(f"    - {json.dumps(key)}\n" for key in sorted(coordinates))
    text = f"# test inventory sha256 {digest}\n" + text.replace("\nengine:\n", "\nengine:\n  internal_images:\n" + images)
    text += "outputs:\n  required_anchors: []\n  artifacts:\n"
    text += "".join("    - " + json.dumps(rule) + "\n" for rule in roles)
    text += "qc:\n  dictionary: dictionary.json\n  sources: []\n"
    return text, entries, dict(inventory_sha256=digest, IncludeNextflowConfig=True, NextflowProfile="test",
                               task_coordinates=coordinates, qc_status="unknown")
