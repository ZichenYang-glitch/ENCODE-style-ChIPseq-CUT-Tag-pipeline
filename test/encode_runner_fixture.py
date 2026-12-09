"""A relocatable Snakemake prefix with the Conda records from an explicit lock."""

import json
from pathlib import Path

from encode_pipeline.deployment.native_contracts import parse_encode_explicit_lock


def write_runner_prefix(prefix: Path, lock: bytes) -> Path:
    executable = prefix / "bin/snakemake"
    executable.parent.mkdir(parents=True)
    executable.write_text("#!/bin/sh\nexit 1\n")
    executable.chmod(0o755)
    records = prefix / "conda-meta"
    records.mkdir()
    for package in parse_encode_explicit_lock(lock):
        stem = package.filename.removesuffix(".conda").removesuffix(".tar.bz2")
        name, version, build = stem.rsplit("-", 2)
        (records / f"{stem}.json").write_text(
            json.dumps(
                dict(
                    name=name,
                    version=version,
                    build=build,
                    fn=package.filename,
                    md5=package.md5,
                )
            )
        )
    return executable
