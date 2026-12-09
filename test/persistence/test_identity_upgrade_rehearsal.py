"""AC-3 rehearsal against a quiesced, populated schema-40 SQLite database."""

import json

import anyio.to_thread
import pytest

from conftest import _run_in_joined_test_thread, seed_test_authentication
from api.api_test_client import ApiTestClient
from services.test_validated_inputs import FakeAdapter
from test_migrations import REV08_INPUTS_DIGEST
from test_qc_metrics_repository import NOW
from identity_upgrade_fixture import (
    BASE,
    CONTENT,
    LEGACY,
    _backup,
    _read_only,
    _seed,
    _upgrade,
)

from encode_pipeline.api.main import create_app
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Result
from encode_pipeline.platform.runs import RunStatus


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
