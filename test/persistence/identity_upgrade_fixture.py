"""Populated and quiesced SQLite fixture shared by upgrade and wheel tests."""

from contextlib import closing
from dataclasses import replace
import sqlite3

from sqlalchemy import text

from encode_pipeline.persistence import (
    SqlAlchemyRunRepository,
    create_database_engine,
    create_session_factory,
)
from encode_pipeline.persistence.migrations import upgrade_database
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.result_generations import (
    ARTIFACT_PATH_IDENTITY_METADATA_KEY,
)
from encode_pipeline.services.artifact_extraction import ArtifactExtractionService
from encode_pipeline.services.runs import RunService
from test_migrations import REV08_INPUTS_DIGEST, _insert_rev08_snapshot
from test_qc_metrics_repository import _artifact, _event, _metric, _run


BASE = "20261126_40"
HEAD = "20261209_41"
CONTENT = b"reads\t10\n"
LEGACY = (
    ("bound", "vsnap_" + "1" * 32, "sha256-tree-v1", "ab" * 32),
    ("unbound", "vsnap_" + "2" * 32, "sha256-bulk-rnaseq-runtime-v1", "cd" * 32),
)


def _read_only(path):
    return closing(sqlite3.connect(f"{path.as_uri()}?mode=ro", uri=True))


def _backup(source, destination):
    with _read_only(source) as original, closing(sqlite3.connect(destination)) as copy:
        original.backup(copy)
    with _read_only(destination) as copy:
        assert copy.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
        assert copy.execute("PRAGMA foreign_key_check").fetchall() == []


def _seed(database, workspaces):
    url = f"sqlite:///{database}"
    upgrade_database(url, BASE)
    engine = create_database_engine(url)
    repository = SqlAlchemyRunRepository(create_session_factory(engine))
    service = RunService(WorkflowRegistry([]), repository=repository)
    try:
        for run_id, snapshot_id, scheme, digest in LEGACY:
            repository.create_run(_run(run_id), _event("status_changed"))
            with engine.begin() as connection:
                _insert_rev08_snapshot(
                    connection,
                    snapshot_id,
                    digest=REV08_INPUTS_DIGEST,
                    consumed_run_id=run_id,
                )
                connection.execute(
                    text(
                        "UPDATE validated_input_snapshots SET build_scheme=:scheme, "
                        "build_digest=:digest WHERE snapshot_id=:snapshot_id"
                    ),
                    dict(snapshot_id=snapshot_id, scheme=scheme, digest=digest),
                )
                connection.execute(
                    text(
                        "INSERT INTO run_workflow_build_identities "
                        "(run_id, workflow_id, adapter_version, scheme, logical_entrypoint, "
                        "digest, captured_at) SELECT consumed_run_id, workflow_id, "
                        "build_adapter_version, build_scheme, build_logical_entrypoint, "
                        "build_digest, build_captured_at FROM validated_input_snapshots "
                        "WHERE snapshot_id=:snapshot_id"
                    ),
                    dict(snapshot_id=snapshot_id),
                )

            artifact = _artifact("summary", run_id=run_id)
            relative = artifact.metadata["relative_path"]
            workspace = workspaces / run_id
            source = workspace / relative
            source.parent.mkdir(parents=True)
            source.write_bytes(CONTENT)
            _, size, revision, path_id = ArtifactExtractionService._safe_regular_file(
                workspace, relative, output_type="qc_summary", content_bound=True
            )
            artifact = replace(
                artifact,
                revision=revision,
                metadata={
                    **artifact.metadata,
                    "size_bytes": size,
                    ARTIFACT_PATH_IDENTITY_METADATA_KEY: path_id,
                },
            )
            metric = _metric(run_id=run_id, source_artifact_id=artifact.artifact_id)
            service.replace_artifacts(run_id, [artifact])
            service.replace_qc_metrics(run_id, [metric], expected_artifacts=[artifact])
            if run_id == "bound":
                bound = artifact, metric, service.get_result_state(run_id)
        # Model a pre-generation index whose original rows survived older migrations.
        with engine.begin() as connection:
            for table in ("run_result_attempts", "run_result_states"):
                connection.execute(text(f"DELETE FROM {table} WHERE run_id='unbound'"))
            connection.execute(
                text(
                    "INSERT INTO run_result_states (run_id, artifact_revision, qc_revision) "
                    "VALUES ('unbound', 0, 0)"
                )
            )
            connection.execute(
                text("UPDATE run_artifacts SET revision=NULL WHERE run_id='unbound'")
            )
        return bound
    finally:
        engine.dispose()


def _upgrade(database):
    upgrade_database(f"sqlite:///{database}")
    with _read_only(database) as db:
        assert db.execute("SELECT version_num FROM alembic_version").fetchone() == (
            HEAD,
        )
        assert db.execute("PRAGMA foreign_key_check").fetchall() == []
        for table, digest in (
            ("validated_input_snapshots", "build_digest"),
            ("run_workflow_build_identities", "digest"),
        ):
            columns = {row[1]: row for row in db.execute(f"PRAGMA table_info({table})")}
            assert "identity_fields" in columns
            assert columns[digest][3] == 0  # nullable
