"""AC-3 rehearsal against a quiesced, populated schema-40 SQLite database."""

from contextlib import closing
from dataclasses import replace
import json
import sqlite3

import anyio.to_thread
import pytest
from sqlalchemy import text

from conftest import _run_in_joined_test_thread, seed_test_authentication
from api.api_test_client import ApiTestClient
from services.test_validated_inputs import FakeAdapter
from test_migrations import REV08_INPUTS_DIGEST, _insert_rev08_snapshot
from test_qc_metrics_repository import NOW, _artifact, _event, _metric, _run

from encode_pipeline.api.main import create_app
from encode_pipeline.persistence import (
    SqlAlchemyRunRepository,
    create_database_engine,
    create_session_factory,
)
from encode_pipeline.persistence.migrations import upgrade_database
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.result_generations import (
    ARTIFACT_PATH_IDENTITY_METADATA_KEY,
)
from encode_pipeline.platform.results import Result
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services.artifact_extraction import ArtifactExtractionService
from encode_pipeline.services.runs import RunService


BASE = "20261126_40"
HEAD = "20261209_41"
CONTENT = b"reads\t10\n"
LEGACY = (
    ("bound", "vsnap_" + "1" * 32, "sha256-tree-v1", "ab" * 32),
    ("unbound", "vsnap_" + "2" * 32, "sha256-bulk-rnaseq-runtime-v1", "cd" * 32),
)
COORDINATES = dict(
    sdk_api_version="1.0",
    authoring_schema_version="1.0.0",
    workspace_schema_version="workspace-v1",
    persistence_capability="structured-v1",
    plugin_name="ac3-fixture",
    upstream_release="2.3",
    engine_version="4.5",
    upstream_commit="1a2b3c4",
    conda_lock_id="lock-7",
    container_digest="sha256:" + "12" * 32,
    runtime_variant="local",
    engine_runtime="python-3.12",
    container_images=["registry.example/ac3@sha256:" + "34" * 32],
)
IDENTITY = WorkflowBuildIdentity(
    workflow_id="workflow-a",
    adapter_version="1.0.0",
    scheme="helixweave-identity-v1",
    logical_entrypoint="workflow/main",
    digest=None,
    captured_at=NOW,
    **COORDINATES,
)


class StructuredAdapter(FakeAdapter):
    def capture_build_identity(self):
        return Result.success(IDENTITY)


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


@pytest.fixture
def stopped_database(tmp_path):
    database = tmp_path / "platform.db"
    bound = _seed(database, tmp_path / "workspaces")
    backup = tmp_path / "pre-upgrade.db"
    with _read_only(database) as db:
        assert db.execute("SELECT version_num FROM alembic_version").fetchone() == (
            BASE,
        )
        before = list(db.iterdump())
    _backup(database, backup)
    backup.chmod(0o444)
    return database, backup, before, bound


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


def test_startup_failure_restores_stopped_database(stopped_database):
    database, backup, before, _ = stopped_database
    _upgrade(database)

    def fail_before_open(url):
        assert url == f"sqlite:///{database}"
        raise OSError("injected persistence startup failure")

    with pytest.raises(OSError, match="injected persistence startup failure"):
        create_app(
            database_url=f"sqlite:///{database}", persistence_opener=fail_before_open
        )
    _backup(backup, database)
    with _read_only(database) as restored:
        # Reopen with the historical SQL schema and compare all tables, indexes,
        # triggers and data, including the previous version and digest constraints.
        assert list(restored.iterdump()) == before
        rows = restored.execute(
            "SELECT r.run_id, s.snapshot_id, b.scheme, b.digest, s.build_scheme, "
            "s.build_digest FROM runs r JOIN validated_input_snapshots s "
            "ON s.consumed_run_id=r.run_id JOIN run_workflow_build_identities b "
            "ON b.run_id=r.run_id ORDER BY r.run_id"
        )
        assert list(rows) == [
            (run_id, snapshot_id, scheme, digest, scheme, digest)
            for run_id, snapshot_id, scheme, digest in LEGACY
        ]


def test_history_and_new_structured_writes(stopped_database, monkeypatch):
    monkeypatch.setattr(anyio.to_thread, "run_sync", _run_in_joined_test_thread)
    database, backup, _, (artifact, metric, state) = stopped_database
    _upgrade(database)
    app = create_app(
        database_url=f"sqlite:///{database}",
        workspace_root=database.parent / "workspaces",
        registry=WorkflowRegistry([StructuredAdapter()]),
    )
    try:
        seed_test_authentication(app)
        service = app.state.run_service
        for run_id, snapshot_id, scheme, digest in LEGACY:
            assert service.get_run(run_id).status == RunStatus.SUCCEEDED
            snapshot = service.get_validated_input_snapshot(snapshot_id)
            assert snapshot.consumed_run_id == run_id
            assert snapshot.payload_digest == REV08_INPUTS_DIGEST
            for identity in (
                snapshot.workflow_build_identity,
                service.get_workflow_build_identity(run_id),
            ):
                assert (identity.scheme, identity.digest) == (scheme, digest)

        assert state.artifact_generation and state.qc_generation
        assert state.qc_artifact_generation == state.artifact_generation
        assert service.get_result_state("bound") == state
        assert service.list_artifacts("bound") == (artifact,)
        assert service.list_qc_metrics("bound") == (metric,)
        with _read_only(backup) as old, _read_only(database) as new:
            for table in ("run_artifacts", "run_qc_metrics", "run_result_states"):
                sql = f"SELECT * FROM {table} ORDER BY run_id"
                previous = old.execute(sql).fetchall()
                assert len(previous) == 2
                assert new.execute(sql).fetchall() == previous
            sql = "SELECT * FROM run_result_attempts ORDER BY attempt_id"
            attempts = old.execute(sql).fetchall()
            assert len(attempts) == 2
            assert new.execute(sql).fetchall() == attempts
        client = ApiTestClient(app)
        params = dict(generation=state.artifact_generation, revision=artifact.revision)

        def download(run_id):
            return client.get(
                f"/api/v1/runs/{run_id}/artifacts/summary/download", params=params
            )

        response = download("bound")
        assert response.status_code == 200, response.text
        assert response.content == CONTENT
        assert service.get_result_state("unbound").artifact_generation is None
        rejected = download("unbound")
        assert rejected.status_code == 409
        assert (
            rejected.json()["issues"][0]["context"]["reason_code"]
            == "ARTIFACT_DOWNLOAD_GENERATION_CHANGED"
        )

        result = app.state.validated_input_service.validate(
            "workflow-a", WorkflowInputs(config={})
        )
        assert result.is_success, result.issues
        snapshot_id = result.value.snapshot_id
        created = app.state.validated_run_creation_service.create_run(
            "workflow-a", snapshot_id
        )
        assert created.created
        run_id = created.record.run_id
        service.transition_run(run_id, RunStatus.VALIDATING)
        service.complete_preflight(run_id, IDENTITY)
        snapshot = service.get_validated_input_snapshot(snapshot_id)
        assert snapshot.consumed_run_id == run_id
        assert snapshot.workflow_build_identity.to_dict() == IDENTITY.to_dict()
        assert (
            service.get_workflow_build_identity(run_id).to_dict() == IDENTITY.to_dict()
        )
        with _read_only(database) as db:
            for sql, key in (
                (
                    "SELECT build_digest, identity_fields FROM validated_input_snapshots WHERE snapshot_id=?",
                    snapshot_id,
                ),
                (
                    "SELECT digest, identity_fields FROM run_workflow_build_identities WHERE run_id=?",
                    run_id,
                ),
            ):
                digest, fields = db.execute(sql, (key,)).fetchone()
                assert digest is None
                assert json.loads(fields) == COORDINATES
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()
