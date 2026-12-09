"""Version and Conda coordinates of the selected ENCODE workflow and runner."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from functools import lru_cache
import hashlib
from importlib.resources import files
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess

from encode_pipeline.adapters.encode_execution import EncodeExecutionBinding


@dataclass(frozen=True)
class EncodeBuildCoordinates:
    upstream_release: str
    upstream_commit: str | None
    engine_version: str
    conda_lock_id: str


def _workflow_version(root: Path) -> str:
    # The deployment archive includes the versioned scientific source package.
    # Read its literal declaration without importing the selected runtime into the API.
    source = (root / "src/encode_pipeline/__init__.py").read_text(encoding="utf-8")
    (version,) = re.findall(
        r"""^__version__\s*=\s*["']([0-9A-Za-z][0-9A-Za-z._+-]{0,127})["']\s*$""",
        source,
        re.MULTILINE,
    )
    return version


def _checkout_commit(root: Path) -> str | None:
    if not (root / ".git").exists():
        return None
    # Require the selected root's Git metadata. An enclosing checkout or GIT_DIR
    # from the service process must never supply a different workflow's commit.
    commit = subprocess.run(
        ["git", "--git-dir", str(root / ".git"), "rev-parse", "--verify", "HEAD"],
        cwd=root,
        env={"PATH": os.defpath},
        capture_output=True,
        check=True,
        timeout=5,
        text=True,
    ).stdout.strip()
    if not re.fullmatch(r"[a-f0-9]{40}|[a-f0-9]{64}", commit):
        raise ValueError("invalid workflow commit")
    return commit


@lru_cache(maxsize=512)
def _conda_record(path: Path, inode: int, ctime_ns: int) -> tuple[str, str, str]:
    # Conda records can include large file lists. Retain only their coordinates
    # and re-read a replaced or edited record on the next capture.
    record = json.loads(path.read_bytes())
    name, version, build = record["name"], record["version"], record["build"]
    archive, md5 = record["fn"], record["md5"]
    stem = f"{name}-{version}-{build}"
    if (
        not isinstance(version, str)
        or not version.strip()
        or stem != path.stem
        or archive not in {f"{stem}.conda", f"{stem}.tar.bz2"}
        or not re.fullmatch("[0-9a-f]{32}", md5)
    ):
        raise ValueError("invalid Conda package record")
    return name, version, f"{archive}#{md5}"


def _runner_packages(meta: Path) -> tuple[str, set[str]]:
    archives = set()
    engines = []
    for path in meta.glob("*.json"):
        stat = path.stat()
        name, version, archive = _conda_record(path, stat.st_ino, stat.st_ctime_ns)
        archives.add(archive)
        if name == "snakemake-minimal":
            engines.append(version)
    (engine_version,) = engines
    return engine_version, archives


def _archives(urls: Iterable[str]) -> set[str]:
    # File URLs in materialized offline prefixes and the upstream channel URLs
    # represent the same pinned packages by archive filename and native MD5.
    return {url.rsplit("/", 1)[-1] for url in urls}


def _recorded_lock_name(meta: Path) -> str | None:
    try:
        history = (meta / "history").read_text(encoding="utf-8")
    except FileNotFoundError:
        return None
    for line in reversed(history.splitlines()):
        if line.startswith("# cmd: "):
            arguments = shlex.split(line.removeprefix("# cmd: "))
            for option, value in zip(arguments, arguments[1:]):
                if option in {"--file", "-f"} and value.endswith(".lock"):
                    return Path(value).name
    return None


def _checkout_lock(root: Path, meta: Path, installed: set[str]) -> str:
    # Standalone workflows such as the packaged demo can use a bundled runner
    # without carrying an environment directory of their own.
    locks = root / "workflow/envs"
    candidates = (
        locks.iterdir()
        if locks.is_dir()
        else files("encode_pipeline.adapters").joinpath("encode_locks").iterdir()
    )
    lock_files = {path.name: path for path in candidates if path.name.endswith(".lock")}
    recorded = _recorded_lock_name(meta)
    # History supplies a filename hint. Only the installed archive coordinates
    # can establish that the prefix still matches the named lock.
    paths = (lock_files[recorded],) if recorded in lock_files else lock_files.values()
    matches = set()
    for path in paths:
        content = path.read_bytes()
        lines = content.decode("utf-8").splitlines()
        if (
            lines.count("@EXPLICIT") == 1
            and _archives(lines[lines.index("@EXPLICIT") + 1 :]) == installed
        ):
            # The deployment package index calls this per-file coordinate lock_sha256.
            matches.add(f"sha256:{hashlib.sha256(content).hexdigest()}")
    (lock_id,) = matches
    return lock_id


def selected_build_coordinates(
    binding: EncodeExecutionBinding,
) -> EncodeBuildCoordinates | None:
    """Identify the same source and executable selected by build_encode_command."""
    root = binding.project_root
    try:
        executable = binding.snakemake_executable or shutil.which("snakemake")
        if executable is None or not (root / "workflow/Snakefile").is_file():
            return None
        executable = Path(executable).resolve(strict=True)
        if not executable.is_file() or not os.access(executable, os.X_OK):
            return None
        meta = executable.parent.parent / "conda-meta"
        engine, installed = _runner_packages(meta)
        release = _workflow_version(root)
        index_path = root / "package-index.json"
        if index_path.exists() or root.parts[-3:] == (
            "payload",
            "contracts",
            "encode-runtime",
        ):
            # The installed bundle is already admitted. Use its existing workflow
            # release and lock coordinates without recalculating its archive identity.
            index = json.loads(index_path.read_bytes())
            revision = index["workflow_build_identity"]
            (runner,) = (
                env
                for env in index["environments"]
                if env["environment_path"] == "workflow/envs/runner.yml"
            )
            lock = runner["lock_sha256"]
            if (
                index["schema_version"] != "helixweave-encode-runtime-package-index-v1"
                or not re.fullmatch(r"sha256-[0-9a-f]{64}", revision)
                or runner["lock_path"] != "workflow/envs/runner.lock"
                or not re.fullmatch(r"[0-9a-f]{64}", lock)
                or _archives(runner["packages"]) != installed
            ):
                return None
            return EncodeBuildCoordinates(
                f"{release}@{revision}", None, engine, f"sha256:{lock}"
            )
        return EncodeBuildCoordinates(
            release,
            _checkout_commit(root),
            engine,
            _checkout_lock(root, meta, installed),
        )
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        AttributeError,
        subprocess.SubprocessError,
    ):
        return None
