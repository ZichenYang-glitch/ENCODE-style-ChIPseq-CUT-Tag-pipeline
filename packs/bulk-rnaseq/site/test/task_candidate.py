"""Emit a partial, non-executable test task declaration from the source tree."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONTRACTS = HERE.parents[3] / "src/encode_pipeline/contracts/nfcore_rnaseq"
REVISION = "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4"
PREP = "NFCORE_RNASEQ:PREPARE_GENOME:"
RNA = "NFCORE_RNASEQ:RNASEQ:"
FILTER = RNA + "FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:"
STRAND = FILTER + "FASTQ_SUBSAMPLE_FQ_SALMON:"
BAM = RNA + "QUANTIFY_BAM_SALMON:"
PSEUDO = RNA + "QUANTIFY_PSEUDO_ALIGNMENT:"
MERGE = "QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:"
SHARED = ("test", "production")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def pinned(path, expected):
    data = path.read_bytes()
    if digest(data) != expected:
        raise SystemExit(f"Review the changed source before generating tasks: {path.name}")
    return data


def declarations():
    # A call is a potential selector, never a row inferred from an image.
    calls = {}

    def add(selector, module, when, profiles=("test",), scope="sample",
            tag="execution_token", family=None):
        if selector in calls:
            raise ValueError("duplicate selector")
        calls[selector] = dict(module=module, profiles=profiles, when=when, scope=scope,
                               tag=tag, max_per_owner=1, result_family=family)

    add(PREP + "CUSTOM_CATADDITIONALFASTA", "CUSTOM_CATADDITIONALFASTA",
        "fasta && additional_fasta", scope="run", tag="genome_transcriptome")
    # Empty meta does not prove that Nextflow printed a dash.
    add(PREP + "BBMAP_BBSPLIT", "BBMAP_BBSPLIT",
        "!skip_bbsplit && fasta && !bbsplit_index && bbsplit_fasta_list", scope="run", tag=None)
    add(FILTER + "BBMAP_BBSPLIT", "BBMAP_BBSPLIT", "!skip_bbsplit && fasta && filtered_reads")
    add(FILTER + "FQ_LINT_AFTER_BBSPLIT", "FQ_LINT", "bbsplit.primary_fastq && !skip_linting")
    add(FILTER + "FASTQC_FILTERED", "FASTQC",
        "filtered_reads && ((!skip_bbsplit && fasta) || remove_ribo_rna) && !skip_qc && !skip_fastqc",
        family="fastqc_html_zip")
    add(STRAND + "SALMON_INDEX", "SALMON_INDEX",
        "auto_strand && !salmon_index && (skip_pseudo_alignment || pseudo_aligner != salmon)",
        profiles=("production",), scope="run", tag=None)
    add(STRAND + "FQ_SUBSAMPLE", "FQ_SUBSAMPLE", "auto_strand", SHARED)
    add(STRAND + "SALMON_QUANT", "SALMON_QUANT", "auto_strand && subsample", SHARED)

    # The two workflow aliases call the same modules. The result dictionary
    # covers star_salmon only. Never give pseudo-alignment its roles by suffix.
    for prefix, profiles, gate in (
        (BAM, SHARED, "aligner == star_salmon && transcriptome_bam"),
        (PSEUDO, ("test",), "!skip_pseudo_alignment && pseudo_aligner == salmon && filtered_fastq"),
    ):
        add(prefix + "SALMON_QUANT", "SALMON_QUANT", gate, profiles,
            family="salmon_sample_quantification" if prefix == BAM else None)
        add(prefix + MERGE + "CUSTOM_TX2GENE", "CUSTOM_TX2GENE",
            "first(quant_results) && gtf", profiles, scope="run", tag=None)
        add(prefix + MERGE + "TXIMETA_TXIMPORT", "TXIMETA_TXIMPORT",
            "quant_results && tx2gene && !skip_quantification_merge", profiles,
            scope="run", tag="all_samples",
            family="salmon_merged_expression_matrices" if prefix == BAM else None)
    return calls


def generate():
    inputs = pinned(HERE / "inputs.yaml",
                    "da1aa9279748f2136ba708b104b2d6bf2a6a1cecd14dd123bbacbe0881f9cd06")
    manifest = json.loads(pinned(CONTRACTS / "source-manifest-3.26.0.json",
                                 "dc75d105ad26b381197268ef67c44da3107b694e788a3c693237924a86ead774"))
    audit = json.loads(pinned(CONTRACTS / "container-process-audit-3.26.0.json",
                              "606c5c7613e82f589103aafe26c5b5edb101fb98ba4c9dc8843a8599fd76ae7d"))
    results = json.loads(pinned(CONTRACTS / "results-contract-3.26.0.json",
                                "a099f495de027a385580cf14e2316b7e96ea6d67b971af02f3180cbf751e859f"))
    files = {row["path"]: row["sha256"] for row in manifest["files"]}
    if (any(doc["commit"] != REVISION for doc in (manifest, audit, results["upstream"]))
            or audit["source_tree_sha256"] != manifest["tree_sha256"]
            or results["upstream"]["route"] != "star_salmon"):
        raise ValueError("inconsistent source evidence")

    calls = declarations()
    audited = {row["process"]: row for row in audit["processes"]}
    modules = {}
    for name in {call["module"] for call in calls.values()}:
        entry = audited[name]
        if files[entry["source_file"]] != entry["source_file_sha256"]:
            raise ValueError("module differs from source manifest")
        modules[name] = dict(source_file=entry["source_file"], sha256=entry["source_file_sha256"],
                             tag_source="transcript_fasta" if name == "SALMON_INDEX" else "meta.id",
                             production_audit=entry["disposition"])
    families = {call["result_family"] for call in calls.values()} - {None}
    sources = ["main.nf", "nextflow.config", "conf/test.config", "workflows/rnaseq/main.nf",
               "subworkflows/local/prepare_genome/main.nf"]
    for path in ("assets/schema_input.json", "nextflow_schema.json"):
        pinned(HERE.parents[1] / "upstream" / path, files[path])
        sources.append(path)
    sources.extend(f"subworkflows/nf-core/{name}/main.nf" for name in (
        "fastq_qc_trim_filter_setstrandedness", "fastq_subsample_fq_salmon",
        "quantify_pseudo_alignment", "quant_tximport_summarizedexperiment"))
    sources.extend(f"conf/modules/{name}.config" for name in (
        "prepare_genome", "bbsplit", "qc_trim_filter", "quantify_bam_salmon", "quantify_pseudo_alignment"))

    candidate = {
        "pack_id": "bulk-rnaseq-test", "profile": "test", "release": "3.26.0", "commit": REVISION,
        "ready": False, "complete": False, "inputs_sha256": digest(inputs),
        "preview_summary_sha256": "e16deb69c8bc4763e13f5ed38d0320eddfa95bf2dca12649006c63b172224093",
        "preview": {  # IRENE-270 review/summary.json selected.test, submittedCount=0
            "skip_bbsplit": False, "skip_pseudo_alignment": False, "pseudo_aligner": "salmon",
            "with_umi": False, "umitools_bc_pattern": "NNNN",
        },
        "sources": {name: files[name] for name in sources},
        "modules": modules, "calls": calls,
        "result_families": {name: results["artifact_family_output_types"][name] for name in families},
        "engine": {"processes": {key: "image_only" for key, rule in calls.items()
                                 if "test" in rule["profiles"]}},
    }
    raw = json.dumps(candidate, sort_keys=True, separators=(",", ":")).encode()
    return {"candidate": candidate, "candidate_sha256": digest(raw)}


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(generate(), sort_keys=True, indent=2))
