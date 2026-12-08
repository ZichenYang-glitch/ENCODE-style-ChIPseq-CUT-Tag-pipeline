"""Source-owned, fail-closed admission for Alembic migration execution."""

from __future__ import annotations

import ast
from contextlib import contextmanager
from dataclasses import dataclass
import json
import os
from pathlib import Path
import re
import stat
from typing import Any, Iterator


_M1_BASELINE_REVISION = "20261126_40"
_MAXIMUM_MIGRATION_BYTES = 2 * 1024 * 1024
_MAXIMUM_REVISIONS = 1024
_REVISION = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_REVISION_PATH = re.compile(r"^alembic/versions/[A-Za-z0-9][A-Za-z0-9_.-]*\.py$")
_METADATA_NAMES = (
    "revision",
    "down_revision",
    "branch_labels",
    "depends_on",
)


class MigrationAdmissionError(RuntimeError):
    """A stable, public-safe migration execution rejection."""

    def __init__(self, reason_code: str) -> None:
        self.reason_code = reason_code
        super().__init__(f"migration execution admission failed [{self.reason_code}]")

    def __str__(self) -> str:
        return f"migration execution admission failed [{self.reason_code}]"


@dataclass(frozen=True)
class VerifiedMigrationSource:
    """One exact source file captured before Alembic is importable."""

    path: str
    content: bytes


@dataclass(frozen=True)
class VerifiedMigrationRevision:
    """One exact admitted Alembic revision and its static graph metadata."""

    source: VerifiedMigrationSource
    revision: str
    down_revision: tuple[str, ...]
    branch_labels: tuple[str, ...]
    depends_on: tuple[str, ...]


@dataclass(frozen=True)
class VerifiedMigrationExecutionInventory:
    """Captured regular scripts and their validated static graph."""

    environment: VerifiedMigrationSource
    revisions: tuple[VerifiedMigrationRevision, ...]
    bases: tuple[str, ...]
    heads: tuple[str, ...]

    def graph_bytes(self) -> bytes:
        """Structural contract carried by deployment bundles."""
        return (
            _canonical_json(
                {
                    "scheme": "alembic-revision-graph-v1",
                    "inventory_id": "helixweave-platform-migrations",
                    "revisions": [
                        {
                            "revision": r.revision,
                            "down_revision": r.down_revision,
                            "branch_labels": r.branch_labels,
                            "depends_on": r.depends_on,
                        }
                        for r in sorted(self.revisions, key=lambda r: r.revision)
                    ],
                    "bases": self.bases,
                    "heads": self.heads,
                }
            )
            + b"\n"
        )


class _AdmissionFailure(Exception):
    def __init__(self, reason_code: str) -> None:
        self.reason_code = reason_code
        super().__init__(reason_code)


def verify_migration_execution_inventory(
    *,
    persistence_root: Path | None = None,
) -> VerifiedMigrationExecutionInventory:
    """Capture regular scripts from the installed package and validate their graph."""
    try:
        root = (
            Path(os.path.abspath(__file__)).parent
            if persistence_root is None
            else _require_absolute_path(persistence_root)
        )
        with _open_absolute_directory(root) as root_descriptor:
            environment, revisions = _capture_sources(root_descriptor)
        bases, heads = _validate_graph_entries([vars(r) for r in revisions])
        if not any(item.revision == _M1_BASELINE_REVISION for item in revisions):
            raise _AdmissionFailure("MIGRATION_REVISION_MISSING")
        return VerifiedMigrationExecutionInventory(environment, revisions, bases, heads)
    except MigrationAdmissionError:
        raise
    except _AdmissionFailure as error:
        raise MigrationAdmissionError(error.reason_code) from None
    except (OSError, SyntaxError, TypeError, UnicodeError, ValueError):
        raise MigrationAdmissionError("MIGRATION_EXECUTION_INVENTORY_INVALID") from None


@contextmanager
def admitted_migration_script_location(
    *,
    persistence_root: Path | None = None,
) -> Iterator[tuple[Path, VerifiedMigrationExecutionInventory]]:
    """Supply source filenames and their already captured content to Alembic."""
    root = (
        Path(__file__).absolute().parent
        if persistence_root is None
        else persistence_root
    )
    yield root / "alembic", verify_migration_execution_inventory(persistence_root=root)


def _capture_sources(
    root_descriptor: int,
) -> tuple[VerifiedMigrationSource, tuple[VerifiedMigrationRevision, ...]]:
    alembic_descriptor = _open_directory_at(
        root_descriptor,
        "alembic",
        reason_code="MIGRATION_EXECUTION_INVENTORY_INVALID",
    )
    try:
        environment_content = _read_regular_at(
            alembic_descriptor,
            "env.py",
            maximum_bytes=_MAXIMUM_MIGRATION_BYTES,
            invalid_reason="MIGRATION_EXECUTION_INVENTORY_INVALID",
        )
        environment = VerifiedMigrationSource("alembic/env.py", environment_content)
        compile(environment_content, environment.path, "exec", dont_inherit=True)
        versions_descriptor = _open_directory_at(
            alembic_descriptor,
            "versions",
            reason_code="MIGRATION_EXECUTION_INVENTORY_INVALID",
        )
        try:
            observed_names = _revision_source_names(versions_descriptor)
            revisions: list[VerifiedMigrationRevision] = []
            for name in observed_names:
                path = f"alembic/versions/{name}"
                if _REVISION_PATH.fullmatch(path) is None:
                    raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
                try:
                    content = _read_regular_at(
                        versions_descriptor,
                        name,
                        maximum_bytes=_MAXIMUM_MIGRATION_BYTES,
                        invalid_reason="MIGRATION_REVISION_UNSAFE_TYPE",
                    )
                except FileNotFoundError:
                    raise _AdmissionFailure("MIGRATION_REVISION_MISSING") from None
                source = VerifiedMigrationSource(path, content)
                metadata = _parse_revision_metadata(content)
                revisions.append(
                    VerifiedMigrationRevision(
                        source=source,
                        revision=metadata["revision"],
                        down_revision=metadata["down_revision"],
                        branch_labels=metadata["branch_labels"],
                        depends_on=metadata["depends_on"],
                    )
                )
        finally:
            os.close(versions_descriptor)
    finally:
        os.close(alembic_descriptor)
    return environment, tuple(revisions)


def _validate_graph_entries(
    revisions: list[dict[str, Any]],
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    if not revisions or len(revisions) > _MAXIMUM_REVISIONS:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    by_revision: dict[str, dict[str, Any]] = {}
    for item in revisions:
        revision = item.get("revision")
        if not isinstance(revision, str) or _REVISION.fullmatch(revision) is None:
            raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
        if revision in by_revision:
            raise _AdmissionFailure("MIGRATION_REVISION_DUPLICATE")
        by_revision[revision] = item

    branch_labels: set[str] = set()
    for item in revisions:
        for label in tuple(item.get("branch_labels", ())):
            if label in by_revision or label in branch_labels:
                raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
            branch_labels.add(label)

    referenced_as_parent: set[str] = set()
    for revision, item in by_revision.items():
        down_revision = tuple(item.get("down_revision", ()))
        depends_on = tuple(item.get("depends_on", ()))
        for dependency in (*down_revision, *depends_on):
            if dependency == revision or dependency not in by_revision:
                raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
        referenced_as_parent.update(down_revision)

    dependency_counts: dict[str, int] = {}
    dependents: dict[str, list[str]] = {revision: [] for revision in by_revision}
    for revision, item in by_revision.items():
        dependencies = (
            *tuple(item.get("down_revision", ())),
            *tuple(item.get("depends_on", ())),
        )
        dependency_counts[revision] = len(dependencies)
        for dependency in dependencies:
            dependents[dependency].append(revision)
    ready = sorted(
        revision
        for revision, dependency_count in dependency_counts.items()
        if dependency_count == 0
    )
    visited_count = 0
    while ready:
        revision = ready.pop()
        visited_count += 1
        for dependent in dependents[revision]:
            dependency_counts[dependent] -= 1
            if dependency_counts[dependent] == 0:
                ready.append(dependent)
    if visited_count != len(by_revision):
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")

    bases = tuple(
        sorted(
            revision
            for revision, item in by_revision.items()
            if not tuple(item.get("down_revision", ()))
        )
    )
    heads = tuple(sorted(set(by_revision) - referenced_as_parent))
    if len(bases) != 1 or len(heads) != 1:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")

    reachable: set[str] = set()
    pending = [heads[0]]
    while pending:
        revision = pending.pop()
        if revision in reachable:
            continue
        reachable.add(revision)
        pending.extend(tuple(by_revision[revision].get("down_revision", ())))
    if reachable != set(by_revision):
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    return bases, heads


def _parse_revision_metadata(content: bytes) -> dict[str, object]:
    try:
        source = content.decode("utf-8")
        tree = ast.parse(source, filename="<migration-revision>")
    except (SyntaxError, UnicodeDecodeError) as error:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID") from error
    assignments: dict[str, object] = {}
    for node in tree.body:
        name: str | None = None
        value_node: ast.expr | None = None
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name):
                name = target.id
                value_node = node.value
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            name = node.target.id
            value_node = node.value
        if name not in _METADATA_NAMES:
            continue
        if name in assignments or value_node is None:
            raise _AdmissionFailure("MIGRATION_REVISION_DUPLICATE")
        try:
            assignments[name] = ast.literal_eval(value_node)
        except (SyntaxError, ValueError) as error:
            raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID") from error
    if set(assignments) != set(_METADATA_NAMES):
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    revision = assignments["revision"]
    if not isinstance(revision, str) or _REVISION.fullmatch(revision) is None:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    return {
        "revision": revision,
        "down_revision": _normalize_revision_literal(assignments["down_revision"]),
        "branch_labels": _normalize_revision_literal(assignments["branch_labels"]),
        "depends_on": _normalize_revision_literal(assignments["depends_on"]),
    }


def _normalize_revision_literal(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        values = (value,)
    elif isinstance(value, (tuple, list)):
        values = tuple(value)
    else:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    if (
        any(
            not isinstance(item, str) or _REVISION.fullmatch(item) is None
            for item in values
        )
        or tuple(sorted(set(values))) != values
    ):
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    return values


def _revision_source_names(versions_descriptor: int) -> tuple[str, ...]:
    try:
        names = tuple(
            sorted(
                name
                for name in os.listdir(versions_descriptor)
                if name.endswith(".py") and name != "__init__.py"
            )
        )
    except OSError as error:
        raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID") from error
    if not names or len(names) > _MAXIMUM_REVISIONS:
        raise _AdmissionFailure("MIGRATION_REVISION_GRAPH_INVALID")
    normalized: set[str] = set()
    for name in names:
        if "/" in name or "\\" in name or name.casefold() in normalized:
            raise _AdmissionFailure("MIGRATION_REVISION_DUPLICATE")
        normalized.add(name.casefold())
        try:
            info = os.stat(
                name,
                dir_fd=versions_descriptor,
                follow_symlinks=False,
            )
        except OSError as error:
            raise _AdmissionFailure("MIGRATION_REVISION_UNSAFE_TYPE") from error
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise _AdmissionFailure("MIGRATION_REVISION_UNSAFE_TYPE")
    return names


def _read_regular_at(
    directory_descriptor: int,
    name: str,
    *,
    maximum_bytes: int,
    invalid_reason: str,
) -> bytes:
    if (
        not isinstance(name, str)
        or not name
        or "/" in name
        or "\\" in name
        or name in {".", ".."}
    ):
        raise _AdmissionFailure(invalid_reason)
    flags = os.O_RDONLY | getattr(os, "O_CLOEXEC", 0)
    nofollow = getattr(os, "O_NOFOLLOW", None)
    nonblock = getattr(os, "O_NONBLOCK", None)
    if nofollow is None or nonblock is None:
        raise _AdmissionFailure(invalid_reason)
    flags |= nofollow | nonblock
    try:
        descriptor = os.open(
            name,
            flags,
            dir_fd=directory_descriptor,
        )
    except FileNotFoundError:
        raise
    except OSError as error:
        raise _AdmissionFailure(invalid_reason) from error
    try:
        before = os.fstat(descriptor)
        if (
            not stat.S_ISREG(before.st_mode)
            or before.st_nlink != 1
            or before.st_size <= 0
            or before.st_size > maximum_bytes
        ):
            raise _AdmissionFailure(invalid_reason)
        chunks: list[bytes] = []
        remaining = before.st_size
        while remaining:
            chunk = os.read(descriptor, min(remaining, 1024 * 1024))
            if not chunk:
                raise _AdmissionFailure(invalid_reason)
            chunks.append(chunk)
            remaining -= len(chunk)
        if os.read(descriptor, 1):
            raise _AdmissionFailure(invalid_reason)
        after = os.fstat(descriptor)
        if _file_identity(before) != _file_identity(after):
            raise _AdmissionFailure(invalid_reason)
        return b"".join(chunks)
    finally:
        os.close(descriptor)


@contextmanager
def _open_absolute_directory(path: Path) -> Iterator[int]:
    if not isinstance(path, Path) or not path.is_absolute():
        raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID")
    directory_flags = _directory_flags()
    descriptors: list[int] = []
    try:
        current = os.open("/", directory_flags)
        descriptors.append(current)
        for component in path.parts[1:]:
            descriptor = os.open(
                component,
                directory_flags,
                dir_fd=current,
            )
            descriptors.append(descriptor)
            info = os.fstat(descriptor)
            if not stat.S_ISDIR(info.st_mode):
                raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID")
            current = descriptor
        yield current
    except _AdmissionFailure:
        raise
    except OSError as error:
        raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID") from error
    finally:
        for descriptor in reversed(descriptors):
            try:
                os.close(descriptor)
            except OSError:
                pass


def _open_directory_at(
    directory_descriptor: int,
    name: str,
    *,
    reason_code: str,
) -> int:
    if not isinstance(name, str) or "/" in name or "\\" in name:
        raise _AdmissionFailure(reason_code)
    descriptor: int | None = None
    transferred = False
    try:
        descriptor = os.open(
            name,
            _directory_flags(),
            dir_fd=directory_descriptor,
        )
        if not stat.S_ISDIR(os.fstat(descriptor).st_mode):
            raise _AdmissionFailure(reason_code)
        transferred = True
        return descriptor
    except _AdmissionFailure:
        raise
    except OSError as error:
        raise _AdmissionFailure(reason_code) from error
    finally:
        if descriptor is not None and not transferred:
            try:
                os.close(descriptor)
            except OSError:
                pass


def _directory_flags() -> int:
    nofollow = getattr(os, "O_NOFOLLOW", None)
    directory = getattr(os, "O_DIRECTORY", None)
    if nofollow is None or directory is None:
        raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID")
    return os.O_RDONLY | nofollow | directory | getattr(os, "O_CLOEXEC", 0)


def _file_identity(info: os.stat_result) -> tuple[int, ...]:
    return (
        info.st_dev,
        info.st_ino,
        info.st_mode,
        info.st_nlink,
        info.st_size,
        info.st_mtime_ns,
        info.st_ctime_ns,
    )


def _require_absolute_path(value: object) -> Path:
    if not isinstance(value, Path) or not value.is_absolute():
        raise _AdmissionFailure("MIGRATION_EXECUTION_INVENTORY_INVALID")
    return value


def _canonical_json(value: object) -> bytes:
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
