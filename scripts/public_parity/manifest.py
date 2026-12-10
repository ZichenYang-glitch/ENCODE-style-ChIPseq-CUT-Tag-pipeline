"""Release registration and checksum-verified input staging."""

import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import re
import shutil
import tempfile
from urllib.error import URLError
from urllib.request import urlopen

from .compare import Invalid

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = Path(__file__).with_name("manifest.v1.json")
CASES = ("ENCSR000DRZ", "GSE52778", "nfcore-test")
THRESHOLDS = {
    "jaccard_min": 0.999,
    "coverage_min": 0.999,
    "frip_relative_max": 1e-6,
    "mapped_difference_max": 0,
    "multiqc_relative_max": 1e-4,
    "counts_relative_max": 1e-4,
    "counts_absolute_max": 0.01,
    "near_zero_max": 1,
    "integer_difference_max": 0,
}


def checksum(path, algorithm="sha256"):
    with path.open("rb") as stream:
        if algorithm == "git_blob_sha1":
            h = hashlib.sha1(f"blob {path.stat().st_size}\0".encode())
            while block := stream.read(1024 * 1024):
                h.update(block)
        else:
            h = hashlib.file_digest(stream, algorithm)
    return h.hexdigest()


def registration():
    data = json.loads(MANIFEST.read_text())
    if (
        data["schema_version"] != 1
        or data["thresholds"] != THRESHOLDS
        or set(data["datasets"]) != set(CASES)
    ):
        raise Invalid("invalid release registration")
    if (
        not re.fullmatch(r"[0-9a-f]{40}", data["workflow_baseline"])
        or set(data["chromosomes"])
        != {"chr" + str(i) for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
        or not data["comparison"]
        or not data["locks"]
        or not data["bulk_images"]
    ):
        raise Invalid("missing runtime identity")
    for path, expected in data["locks"].items():
        if checksum(ROOT / path) != expected:
            raise Invalid("runtime lock mismatch")
    for name, case in data["datasets"].items():
        validate_case(name, case)
    return data


def validate_case(name, case):
    resources = case["resources"]
    if (
        type(resources["cpus"]) is not int
        or resources["cpus"] <= 0
        or not re.fullmatch(r"[1-9]\d*\.GB", resources["memory"])
        or not re.fullmatch(r"[1-9]\d*\.h", resources["time"])
    ):
        raise Invalid("invalid resource limits")
    assets = {}
    for asset in case["inputs"]:
        filename = asset["name"]
        hashes = [k for k in ("md5", "sha256", "git_blob_sha1") if k in asset]
        if (
            not re.fullmatch(r"[\w.-]+", filename)
            or filename in {".", ".."}
            or filename in assets
            or len(hashes) != 1
            or not re.fullmatch(
                "[a-f0-9]{%d}"
                % {"md5": 32, "sha256": 64, "git_blob_sha1": 40}[hashes[0]],
                asset[hashes[0]],
            )
            or not asset["url"].startswith(("https://", "repo:config/blacklist/"))
        ):
            raise Invalid("invalid input lock")
        assets[filename] = asset["role"]
    required = {"fasta", "gtf", "fastq"}
    if name == "ENCSR000DRZ":
        required.add("blacklist")
        p = case["parameters"]
        if not all(
            p[k] is True
            for k in ("replicate_analysis", "chipseq_idr", "use_control", "multiqc")
        ):
            raise Invalid("required ChIP-seq stages disabled")
    else:
        p = case["parameters"]
        if (
            p["aligner"] != "star_salmon"
            or p["execution_mode"] != "standard-v1"
            or case["source_commit"] != "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4"
        ):
            raise Invalid("registered default STAR+Salmon route required")
    if not required.issubset(assets.values()) or not case["samples"]:
        raise Invalid("missing required inputs")
    reads = []
    for row in case["samples"]:
        if not row["sample"] or row["layout"] not in {"SE", "PE"}:
            raise Invalid("invalid sample")
        reads.append(row["fastq_1"])
        if row["layout"] == "PE":
            reads.append(row["fastq_2"])
    if sorted(reads) != sorted(k for k, v in assets.items() if v == "fastq"):
        raise Invalid("sample sheet and input lock disagree")


def stage(asset, cache):
    target = cache / asset["name"]
    algorithm = next(k for k in ("md5", "sha256", "git_blob_sha1") if k in asset)
    if asset["url"].startswith("repo:"):
        target = ROOT / asset["url"].removeprefix("repo:")
    if target.exists():
        if checksum(target, algorithm) != asset[algorithm]:
            raise Invalid(f"checksum mismatch {target.name}")
        return target
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=cache, delete=False) as out:
        tmp = Path(out.name)
        try:
            with urlopen(asset["url"], timeout=45) as response:
                shutil.copyfileobj(response, out, 1024 * 1024)
            out.flush()
            if checksum(tmp, algorithm) != asset[algorithm]:
                raise Invalid(f"checksum mismatch {target.name}")
            tmp.replace(target)
        except (OSError, URLError, HTTPException) as exc:
            reason = getattr(exc, "reason", exc)
            raise Invalid(
                f"download failed {target.name} ({type(reason).__name__})"
            ) from None
        finally:
            tmp.unlink(missing_ok=True)
    return target
