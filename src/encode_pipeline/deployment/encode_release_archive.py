"""Capture the ENCODE release archive using its historical sha256-tree-v1 format."""

from __future__ import annotations

from datetime import datetime, timezone
from hashlib import sha256
import os
from pathlib import Path
import re

from encode_pipeline.artifacts.catalog import catalog_resource
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Issue, Result


BUILD_IDENTITY_SCHEME = "sha256-tree-v1"
ENCODE_LOGICAL_ENTRYPOINT = "workflow/Snakefile"
# Archive/digest coordinate retained for existing sha256-tree-v1 identities.
ENCODE_INVENTORY_MANIFEST_PATH = "docs/architecture/artifact-inventory.yaml"
_CACHE_DIRECTORY_NAMES = frozenset({"__pycache__", ".mypy_cache", ".pytest_cache"})
_SCRIPT_REFERENCE = re.compile(rb"(?<![0-9A-Za-z_.-])scripts/([^\x00\s'\"`\\|;&()<>]+)")
_SCRIPT_NAME = re.compile(r"^[0-9A-Za-z][0-9A-Za-z_.-]{0,254}$")
# Scientific scripts import this small shared package directly.  Keep it in
# the runtime closure without pulling the rest of the platform into the
# scientific environment.  The explicit files are the modules the scripts
# import; the tree additionally carries future modules in the same package.
_RUNTIME_SHARED_SOURCE_FILES = (
    "src/encode_pipeline/__init__.py",
    "src/encode_pipeline/qc/__init__.py",
    "src/encode_pipeline/qc/contract.py",
    "src/encode_pipeline/qc/histone.py",
    "src/encode_pipeline/qc/policy.py",
)
_RUNTIME_SHARED_SOURCE_TREES = ("src/encode_pipeline/qc",)
# The Snakefile calls import_checkout_package before configuration.  The
# exported runtime must contain that helper, the project identity file it
# checks, and the scientific modules the Snakefile imports.  API, persistence,
# and service modules stay out of this closure.
_RUNTIME_STARTUP_FILES = (
    "pyproject.toml",
    "src/encode_pipeline/errors.py",
)
_RUNTIME_STARTUP_TREES = (
    "src/encode_pipeline/config",
    "src/encode_pipeline/samples",
)


class EncodeReleaseArchive:
    """Read the controlled source files used by the ENCODE deployment bundle."""

    def __init__(self, registry: WorkflowRegistry, *, project_root: Path) -> None:
        if not project_root.is_absolute():
            raise ValueError("project_root must be absolute")
        self._registry = registry
        self._project_root = project_root

    def capture_release_bundle(self, workflow_id: str) -> Result[WorkflowBuildIdentity]:
        """Identify the exported release archive independently of run admission."""
        try:
            metadata = self._registry.get(workflow_id).metadata
            digest = self._digest_manifest(
                workflow_id=workflow_id,
                adapter_version=metadata.version,
                manifest=self.source_manifest(),
            )
            return Result.success(
                WorkflowBuildIdentity(
                    workflow_id=workflow_id,
                    adapter_version=metadata.version,
                    scheme=BUILD_IDENTITY_SCHEME,
                    logical_entrypoint=ENCODE_LOGICAL_ENTRYPOINT,
                    captured_at=datetime.now(timezone.utc),
                    digest=digest,
                )
            )
        except (KeyError, OSError, ValueError):
            return _source_unavailable()

    def source_manifest(self) -> tuple[tuple[str, bytes], ...]:
        """Capture only the independently switchable ENCODE runtime closure."""
        root = self._project_root
        if not root.is_dir() or root.is_symlink():
            raise ValueError("project root is unavailable")

        entries = {ENCODE_INVENTORY_MANIFEST_PATH: catalog_resource().read_bytes()}
        self._add_tree(entries, root / "workflow", suffixes=None)
        self._add_tree(
            entries,
            root / "profiles" / "default",
            suffixes=None,
        )
        for script_name in self._runtime_scripts(entries):
            self._add_required_file(entries, root / "scripts" / script_name)
        self._add_shared_runtime_package(entries)
        self._add_startup_closure(entries)
        entrypoint = ENCODE_LOGICAL_ENTRYPOINT
        if entrypoint not in entries:
            raise ValueError("workflow entrypoint is missing")
        return tuple(sorted(entries.items()))

    def _add_shared_runtime_package(self, entries: dict[str, bytes]) -> None:
        """Add the exact shared QC package imported by scientific scripts."""
        root = self._project_root
        for logical_path in _RUNTIME_SHARED_SOURCE_TREES:
            self._add_tree(
                entries,
                root.joinpath(*logical_path.split("/")),
                suffixes=None,
            )
        for logical_path in _RUNTIME_SHARED_SOURCE_FILES:
            if logical_path not in entries:
                self._add_required_file(
                    entries, root.joinpath(*logical_path.split("/"))
                )

    def _add_startup_closure(self, entries: dict[str, bytes]) -> None:
        """Add the checkout files required before the first Snakemake rule."""
        root = self._project_root
        for logical_path in _RUNTIME_STARTUP_TREES:
            self._add_tree(
                entries,
                root.joinpath(*logical_path.split("/")),
                suffixes=None,
            )
        for logical_path in _RUNTIME_STARTUP_FILES:
            if logical_path not in entries:
                self._add_required_file(
                    entries, root.joinpath(*logical_path.split("/"))
                )

    def _runtime_scripts(self, entries: dict[str, bytes]) -> tuple[str, ...]:
        """Include referenced scripts and the checkout loader in legacy bundles."""
        names: set[str] = set()
        loader = "source_provenance.py"
        if os.path.lexists(self._project_root / "scripts" / loader):
            names.add(loader)
        for logical_path, content in entries.items():
            if not (
                logical_path.startswith("workflow/")
                or logical_path.startswith("profiles/default/")
            ):
                continue
            # Released Snakefiles assemble the loader path from separate components.
            if loader.encode("ascii") in content:
                names.add(loader)
            for match in _SCRIPT_REFERENCE.finditer(content):
                try:
                    name = match.group(1).decode("ascii")
                except UnicodeDecodeError as exc:
                    raise ValueError("runtime script reference is invalid") from exc
                if _SCRIPT_NAME.fullmatch(name) is None:
                    raise ValueError("runtime script reference is invalid")
                names.add(name)
        return tuple(sorted(names))

    def _add_tree(
        self,
        entries: dict[str, bytes],
        directory: Path,
        *,
        suffixes: frozenset[str] | None,
        recursive: bool = True,
    ) -> None:
        if not directory.is_dir() or directory.is_symlink():
            raise ValueError("required source directory is unavailable")
        added = 0
        candidates = directory.rglob("*") if recursive else directory.iterdir()
        for path in sorted(candidates):
            relative_to_tree = path.relative_to(directory)
            if any(part in _CACHE_DIRECTORY_NAMES for part in relative_to_tree.parts):
                continue
            if path.suffix == ".pyc":
                continue
            if path.is_symlink():
                raise ValueError("controlled source must not contain symlinks")
            if path.is_dir():
                continue
            if not path.is_file():
                raise ValueError("controlled source must contain regular files")
            if (
                suffixes is not None
                and path.name != "Snakefile"
                and path.suffix not in suffixes
            ):
                continue
            self._add_required_file(entries, path)
            added += 1
        if added == 0:
            raise ValueError("required source directory has no controlled files")

    def _add_required_file(self, entries: dict[str, bytes], path: Path) -> None:
        if path.is_symlink() or not path.is_file():
            raise ValueError("required source file is unavailable")
        try:
            logical_path = path.relative_to(self._project_root).as_posix()
        except ValueError as exc:
            raise ValueError("controlled source escaped the project root") from exc
        if logical_path in entries:
            raise ValueError("controlled source path was duplicated")
        entries[logical_path] = path.read_bytes()

    @staticmethod
    def _digest_manifest(
        *,
        workflow_id: str,
        adapter_version: str,
        manifest: tuple[tuple[str, bytes], ...],
    ) -> str:
        digest = sha256()
        for value in (
            b"encode-pipeline-workflow-build",
            BUILD_IDENTITY_SCHEME.encode("utf-8"),
            workflow_id.encode("utf-8"),
            adapter_version.encode("utf-8"),
            b"snakemake",
            ENCODE_LOGICAL_ENTRYPOINT.encode("utf-8"),
        ):
            _update_framed(digest, value)
        for logical_path, contents in manifest:
            _update_framed(digest, logical_path.encode("utf-8"))
            _update_framed(digest, sha256(contents).digest())
        return digest.hexdigest()


def _update_framed(digest, value: bytes) -> None:
    digest.update(len(value).to_bytes(8, byteorder="big", signed=False))
    digest.update(value)


def _source_unavailable() -> Result[WorkflowBuildIdentity]:
    return Result.failure(
        [
            Issue(
                code="WORKFLOW_BUILD_SOURCE_UNAVAILABLE",
                message="Controlled workflow source could not be fingerprinted.",
                severity="error",
                path="workflow",
                source="workflow_build_identity",
            )
        ]
    )
