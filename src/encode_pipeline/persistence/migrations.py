"""Programmatic Alembic entry points for platform database migrations."""

from __future__ import annotations

from collections.abc import Callable, Iterator
import inspect
from pathlib import Path
from types import ModuleType
from typing import Any

from encode_pipeline.persistence.migration_admission import (
    MigrationAdmissionError,
    VerifiedMigrationExecutionInventory,
    VerifiedMigrationSource,
    admitted_migration_script_location,
)


def _admitted_alembic_config(
    database_url: str,
    *,
    script_location: Path,
) -> Any:
    """Build an internal config for an already-admitted script snapshot."""
    if not isinstance(database_url, str) or not database_url.strip():
        raise ValueError("database_url must be a non-empty string")
    if not isinstance(script_location, Path) or not script_location.is_absolute():
        raise ValueError("script_location must be an absolute pathlib.Path")
    from alembic.config import Config

    config = Config()
    config.set_main_option(
        "script_location",
        str(script_location).replace("%", "%%"),
    )
    config.set_main_option("sqlalchemy.url", database_url.strip().replace("%", "%%"))
    return config


def upgrade_database(database_url: str, revision: str = "head") -> None:
    """Upgrade a platform database to the requested revision."""
    with admitted_migration_script_location() as (script_location, inventory):
        config = _admitted_alembic_config(
            database_url,
            script_location=script_location,
        )
        scripts = _validated_script_directory(config, inventory)
        _ensure_database_parent(database_url)
        _run_validated_migrations(config, scripts, revision, scripts._upgrade_revs)


def downgrade_database(database_url: str, revision: str) -> None:
    """Downgrade a platform database to the requested revision."""
    with admitted_migration_script_location() as (script_location, inventory):
        config = _admitted_alembic_config(
            database_url,
            script_location=script_location,
        )
        scripts = _validated_script_directory(config, inventory)
        _ensure_database_parent(database_url)
        _run_validated_migrations(config, scripts, revision, scripts._downgrade_revs)


def _validated_script_directory(
    config: Any,
    inventory: VerifiedMigrationExecutionInventory,
) -> Any:
    """Return the exact Alembic graph validated before database path effects."""
    try:
        from alembic.script import Script, ScriptDirectory

        directory = Path(config.get_main_option("script_location"))

        def load(source: VerifiedMigrationSource) -> ModuleType:
            path = directory.parent / source.path
            module = ModuleType(path.stem)
            module.__file__ = str(path)
            exec(
                compile(source.content, str(path), "exec", dont_inherit=True),
                module.__dict__,
            )
            return module

        class CapturedScriptDirectory(ScriptDirectory):
            def _load_revisions(self):
                for item in inventory.revisions:
                    module = load(item.source)
                    for entry in (module.upgrade, module.downgrade):
                        if (
                            not callable(entry)
                            or inspect.iscoroutinefunction(entry)
                            or inspect.isasyncgenfunction(entry)
                            or inspect.isgeneratorfunction(entry)
                        ):
                            raise ValueError("invalid revision entry point")
                        inspect.signature(entry).bind()
                    yield Script(module, module.revision, module.__file__)

            def run_env(self):
                load(inventory.environment)

        scripts = CapturedScriptDirectory(directory)
        observed_heads = tuple(sorted(scripts.get_heads()))
        observed_bases = tuple(sorted(scripts.get_bases()))
        observed_revisions: dict[
            str,
            tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]],
        ] = {}
        for script in scripts.walk_revisions(base="base", head="heads"):
            module = script.module
            revision = module.revision
            if not isinstance(revision, str) or revision in observed_revisions:
                raise ValueError("ambiguous runtime revision")
            observed_revisions[revision] = (
                _runtime_revision_tuple(module.down_revision),
                _runtime_revision_tuple(module.branch_labels),
                _runtime_revision_tuple(module.depends_on),
            )
        expected_revisions = {
            item.revision: (
                item.down_revision,
                item.branch_labels,
                item.depends_on,
            )
            for item in inventory.revisions
        }
        if (
            observed_heads != inventory.heads
            or observed_bases != inventory.bases
            or observed_revisions != expected_revisions
        ):
            raise ValueError("runtime revision graph differs from inventory")
        return scripts
    except MigrationAdmissionError:
        raise
    except Exception:
        raise MigrationAdmissionError("MIGRATION_REVISION_GRAPH_INVALID") from None


def _run_validated_migrations(
    config: Any, scripts: Any, revision: str, plan: Callable[..., Any]
) -> None:
    """Require the online environment to finish Alembic's requested steps."""
    from alembic.runtime.environment import EnvironmentContext
    from alembic.runtime.migration import MigrationContext
    from sqlalchemy.engine import make_url

    url = make_url(config.get_main_option("sqlalchemy.url"))
    engine = None
    applied_heads = None

    def run_steps(current_heads: tuple[str, ...], context: Any) -> Iterator[Any]:
        nonlocal applied_heads, engine
        if context.as_sql or context.connection.engine.url != url:
            raise MigrationAdmissionError("MIGRATION_EXECUTION_INCOMPLETE")
        yield from plan(revision, current_heads)
        # Alembic resumes this iterator after applying and recording each step.
        applied_heads = set(context.get_current_heads())
        engine = context.connection.engine

    with EnvironmentContext(
        config,
        scripts,
        fn=run_steps,
        destination_rev=revision,
    ):
        scripts.run_env()

    if engine is None or applied_heads is None:
        raise MigrationAdmissionError("MIGRATION_EXECUTION_INCOMPLETE")
    if engine.dialect.name == "sqlite" and (
        url.database in (None, "", ":memory:", "file::memory:")
        or url.query.get("mode") == "memory"
    ):
        return
    with engine.connect() as connection:
        committed_heads = MigrationContext.configure(connection).get_current_heads()
        if set(committed_heads) != applied_heads:
            raise MigrationAdmissionError("MIGRATION_EXECUTION_INCOMPLETE")


def _runtime_revision_tuple(value: object) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        normalized = (value,)
    elif isinstance(value, (tuple, list)):
        normalized = tuple(value)
    else:
        raise ValueError("unsupported runtime revision metadata")
    if (
        any(not isinstance(item, str) or not item for item in normalized)
        or tuple(sorted(set(normalized))) != normalized
    ):
        raise ValueError("invalid runtime revision metadata")
    return normalized


def _ensure_database_parent(database_url: str) -> None:
    """Create a file-backed SQLite parent before Alembic opens its own engine."""
    from encode_pipeline.persistence.database import create_database_engine

    engine = create_database_engine(database_url)
    engine.dispose()
