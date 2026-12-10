"""A relocatable Snakemake prefix with the Conda records from an explicit lock."""

import json
from pathlib import Path

from urllib.parse import urlsplit


def write_runner_prefix(prefix: Path, lock: bytes) -> Path:
    executable = prefix / "bin/snakemake"
    executable.parent.mkdir(parents=True)
    executable.write_text("#!/bin/sh\nexit 1\n")
    executable.chmod(0o755)
    records = prefix / "conda-meta"
    records.mkdir()
    for line in lock.decode("ascii").splitlines():
        if not line.startswith("https://"):
            continue
        coordinate = urlsplit(line)
        filename = Path(coordinate.path).name
        stem = filename.removesuffix(".conda").removesuffix(".tar.bz2")
        name, version, build = stem.rsplit("-", 2)
        (records / f"{stem}.json").write_text(
            json.dumps(
                dict(
                    name=name,
                    version=version,
                    build=build,
                    fn=filename,
                    md5=coordinate.fragment,
                )
            )
        )
    return executable
