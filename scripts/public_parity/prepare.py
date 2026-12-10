"""Build identical offline inputs and private reference bindings for both arms."""

import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess

from .compare import Invalid
from .manifest import checksum, stage


def dump(path, value):
    path.write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def sheet(path, rows, delimiter):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(
            out, fieldnames=fields, delimiter=delimiter, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def sample_rows(case, cache):
    return [
        {
            k: str(cache / v) if k in {"fastq_1", "fastq_2"} and v else v
            for k, v in row.items()
        }
        for row in case["samples"]
    ]


def official_profile(case, cache):
    from encode_pipeline.adapters.bulk_rnaseq.adapter import BulkRnaSeqWorkflowAdapter
    from encode_pipeline.platform.adapters import WorkflowInputs

    roles = {a["role"]: a for a in case["inputs"]}
    profile, fasta, gtf = (stage(roles[k], cache) for k in ("profile", "fasta", "gtf"))
    if checksum(profile) != case["parameters"]["test_config_sha256"]:
        raise Invalid("official test.config checksum mismatch")
    config = {
        "standard": {
            "reference": {
                "reference_id": "nfcore-test",
                "fasta": str(fasta),
                "gtf": str(gtf),
                "fasta_sha256": checksum(fasta),
                "gtf_sha256": checksum(gtf),
            }
        }
    }
    inputs = WorkflowInputs(config=config, samples=sample_rows(case, cache), options={})
    result = BulkRnaSeqWorkflowAdapter().validate(inputs)
    if result.is_failure:
        raise Invalid(
            "official sample sheet admission: "
            + ",".join(i.code for i in result.issues)
        )
    actual = result.value["nfcore_params"]["skip_bbsplit"]
    if actual != case["parameters"]["skip_bbsplit"]:
        raise Invalid(
            f"official test profile skip_bbsplit=false, adapter skip_bbsplit={str(actual).lower()}"
        )
    # A future adapter must also admit the full set of profile-owned paths.
    raise Invalid("official test profile bindings require qualification")


def run_tool(argv):
    subprocess.run(argv, check=True, stdout=subprocess.DEVNULL)


def descriptor(path):
    return {"path": str(path), "sha256": checksum(path)}


def prepare(case, cache, work, manifest):
    if case["parameters"].get("profile") == "test":
        official_profile(case, cache)
    assets = {a["name"]: stage(a, cache) for a in case["inputs"]}
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    refs = {}
    for a in case["inputs"]:
        if a["role"] in {"fasta", "gtf"}:
            src = assets[a["name"]]
            dest = work / src.stem
            with gzip.open(src, "rb") as inp, dest.open("xb") as out:
                shutil.copyfileobj(inp, out, 1024 * 1024)
            refs[a["role"]] = dest
        elif a["role"] == "blacklist":
            refs["blacklist"] = assets[a["name"]]
    rows = sample_rows(case, cache)
    cores = case["resources"]["cpus"]
    native = work / "native"
    (native / "config").mkdir(parents=True)
    fasta, gtf = refs["fasta"], refs["gtf"]
    if case["workflow"] == "bulk-rnaseq":
        transcript = work / "transcripts.fa"
        image = manifest["bulk_images"]["GFFREAD"]
        run_tool(
            [
                os.environ.get("ENCODE_PIPELINE_MANAGED_DOCKER_EXECUTABLE", "docker"),
                "--host",
                "unix://"
                + os.environ.get(
                    "ENCODE_PIPELINE_MANAGED_DOCKER_SOCKET", "/var/run/docker.sock"
                ),
                "run",
                "--rm",
                "--pull=never",
                "--network=none",
                "--user",
                f"{os.getuid()}:{os.getgid()}",
                "-v",
                f"{work}:{work}",
                "--entrypoint",
                "gffread",
                image,
                "-w",
                transcript,
                "-g",
                fasta,
                gtf,
            ]
        )
        reference = {
            "reference_id": "GRCh38-v47",
            "annotation_style": "gencode",
            "fasta": str(fasta),
            "gtf": str(gtf),
            "fasta_sha256": checksum(fasta),
            "gtf_sha256": checksum(gtf),
        }
        binding = {
            "schema_version": "bulk-rnaseq-reference-binding-v1",
            "reference": reference,
            "transcriptome": {
                **{
                    k: reference[k]
                    for k in ("reference_id", "fasta_sha256", "gtf_sha256")
                },
                "transcript_fasta": str(transcript),
                "transcript_fasta_sha256": checksum(transcript),
            },
        }
        config = {"standard": {}}
        options = {}
        sheet(
            native / "config/samplesheet.csv",
            [
                {
                    **{
                        k: row.get(k, "")
                        for k in ("sample", "fastq_1", "fastq_2", "strandedness")
                    },
                    "seq_platform": "ILLUMINA",
                }
                for row in rows
            ],
            ",",
        )
        dump(
            native / "config/references.json",
            dict(fasta=str(fasta), gtf=str(gtf), transcript_fasta=str(transcript)),
        )
    else:
        prefix = work / "GRCh38"
        run_tool(["bowtie2-build", "--threads", str(cores), fasta, prefix])
        run_tool(["samtools", "faidx", fasta])
        sizes = work / "chrom.sizes"
        sizes.write_text(
            "".join(
                "\t".join(line.split("\t")[:2]) + "\n"
                for line in Path(str(fasta) + ".fai").read_text().splitlines()
            )
        )
        resources = {
            "reference_fasta": fasta,
            "gtf": gtf,
            "blacklist": refs["blacklist"],
            "chrom_sizes": sizes,
        }
        binding = {
            "schema_version": "encode-reference-binding-v1",
            "assembly": "hg38",
            "effective_genome_size": 2913022398,
            "genome_resources": {k: descriptor(p) for k, p in resources.items()},
            "bowtie2_index": {
                "prefix": str(prefix),
                "files": {
                    p.name[len(prefix.name) :]: checksum(p)
                    for p in work.glob("GRCh38.*.bt2*")
                },
            },
        }
        config = case["parameters"]
        native_config = {
            **config,
            "genome_resources": {
                "hg38": {
                    "effective_genome_size": 2913022398,
                    **{k: str(v) for k, v in resources.items()},
                }
            },
        }
        dump(native / "config/config.yaml", native_config)
        sheet(
            native / "config/samples.tsv",
            [{**r, "genome": "hg38", "bowtie2_index": str(prefix)} for r in rows],
            "\t",
        )
        options = {"cores": cores}
    dump(work / "config.json", config)
    dump(work / "samples.json", rows)
    dump(work / "options.json", options)
    dump(
        work / "reference.json",
        {
            "schema_version": "helixweave-reference-profiles-v1",
            "profiles": {"public-parity": {"bindings": {case["workflow"]: binding}}},
        },
    )
