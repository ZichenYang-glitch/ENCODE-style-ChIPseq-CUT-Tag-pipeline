"""Real Redis, API submission, worker process, and tiny Snakemake execution."""

from __future__ import annotations

import asyncio
from dataclasses import replace
import json
import os
from pathlib import Path
import shlex
import shutil
from uuid import uuid4

import pytest
import httpx
from redis import Redis

from encode_pipeline.api.main import create_app
from encode_pipeline.persistence.runtime import open_run_persistence
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services.defaults import (
    create_default_run_service,
    create_default_workflow_registry,
)
from encode_pipeline.workers.rq_queue import RqRunQueue
from encode_pipeline.workers.settings import (
    QUEUE_NAME_ENV,
    REFERENCE_PROFILE_CONFIG_ENV,
    REDIS_URL_ENV,
    WORKSPACE_ROOT_ENV,
    WorkerSettings,
)

from .conftest import (
    runner_wrapper_bin,
    cleanup_reference_profile_fixture,
    reference_neutral_worker_inputs,
    register_enabled_reference_profile,
    worker_settings,
    write_reference_neutral_samples,
)
from .process_helpers import run_burst_worker
from conftest import seed_test_authentication


pytestmark = pytest.mark.platform_real_execution


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
TEST_REDIS_URL_ENV = "ENCODE_PIPELINE_TEST_REDIS_URL"
WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"


def _request(app, method: str, url: str, **kwargs) -> httpx.Response:
    async def send() -> httpx.Response:
        transport = httpx.ASGITransport(app=app)
        tokens = getattr(app.state, "test_auth_tokens", None)
        cookies = None
        if tokens is not None:
            policy = app.state.auth_cookie_policy
            cookies = httpx.Cookies()
            cookies.set(policy.session_cookie.name, tokens[0])
            cookies.set(policy.csrf_cookie.name, tokens[1])
            headers = dict(kwargs.pop("headers", {}) or {})
            headers.setdefault("X-CSRF-Token", tokens[1])
            kwargs["headers"] = headers
        async with httpx.AsyncClient(
            transport=transport,
            base_url="http://testserver",
            follow_redirects=True,
            cookies=cookies,
        ) as client:
            response = await client.request(method, url, **kwargs)
            await response.aread()
            return response

    return asyncio.run(send())


def _cleanup_redis_queue(
    *,
    redis_url: str,
    queue_name: str,
    database_url: str,
    workspace_root: Path,
    run_identity: dict[str, str | None],
) -> None:
    """Remove this test's unique queue and durable job even after assertions fail."""
    job_id: str | None = None
    run_id = run_identity["run_id"]
    if run_id is not None:
        persistence = open_run_persistence(database_url)
        try:
            run_service = create_default_run_service(
                registry=create_default_workflow_registry(),
                repository=persistence.repository,
            )
            assignment = run_service.get_execution_assignment(run_id)
            if assignment is not None:
                job_id = assignment.job_id
        finally:
            persistence.close()

    settings = WorkerSettings(
        database_url=database_url,
        redis_url=redis_url,
        queue_name=queue_name,
        workspace_root=workspace_root,
    )
    connection = Redis.from_url(redis_url)
    run_queue = RqRunQueue(settings, connection=connection)
    try:
        if job_id is not None:
            job = run_queue._queue.fetch_job(job_id)
            if job is not None:
                job.delete()
        run_queue._queue.delete()
    finally:
        connection.close()


def test_api_to_worker_executes_tiny_snakemake_and_persists_lifecycle(
    tmp_path,
    monkeypatch,
    request,
):
    redis_url = os.getenv(TEST_REDIS_URL_ENV)
    if redis_url is None:
        pytest.skip(f"{TEST_REDIS_URL_ENV} is not configured")
    snakemake = shutil.which("snakemake")
    if snakemake is None:
        pytest.skip("snakemake is not available on PATH")

    # This fixture executes only identity/all, with no scientific tool jobs.
    # Isolate profiles at the real CLI boundary in the independent worker;
    # parent-only monkeypatches cannot change its command builder.
    executable_dir = runner_wrapper_bin(tmp_path / "execution-runner")
    isolated_snakemake = executable_dir / "snakemake"
    isolated_snakemake.write_text(
        "#!/bin/sh\nexec "
        + shlex.quote(snakemake)
        + ' --workflow-profile none --profile none "$@"\n',
        encoding="utf-8",
    )
    isolated_snakemake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{executable_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))

    queue_name = f"encode-pipeline-e2e-{uuid4().hex}"
    configured = replace(
        worker_settings(tmp_path, queue_name),
        redis_url=redis_url,
    )
    database_url = configured.database_url
    workspace_root = configured.workspace_root
    reference_profile_config = configured.reference_profile_config
    assert reference_profile_config is not None
    request.addfinalizer(
        lambda: cleanup_reference_profile_fixture(reference_profile_config)
    )
    run_identity: dict[str, str | None] = {"run_id": None}
    request.addfinalizer(
        lambda: _cleanup_redis_queue(
            redis_url=redis_url,
            queue_name=queue_name,
            database_url=database_url,
            workspace_root=workspace_root,
            run_identity=run_identity,
        )
    )
    monkeypatch.setenv("ENCODE_PIPELINE_DATABASE_URL", database_url)
    monkeypatch.setenv(REDIS_URL_ENV, redis_url)
    monkeypatch.setenv(QUEUE_NAME_ENV, queue_name)
    monkeypatch.setenv(
        REFERENCE_PROFILE_CONFIG_ENV,
        str(reference_profile_config),
    )
    monkeypatch.setenv(WORKSPACE_ROOT_ENV, str(workspace_root))

    inputs = reference_neutral_worker_inputs()
    samples_path = write_reference_neutral_samples(tmp_path)

    app = create_app(database_url=database_url, workspace_root=workspace_root)
    seed_test_authentication(app)
    try:
        reference_revision = register_enabled_reference_profile(
            app.state.reference_profile_service
        )
        validation_response = _request(
            app,
            "POST",
            f"/api/v1/workflows/{WORKFLOW_ID}/validate",
            json={
                "config": inputs.config,
                "samples": str(samples_path),
                "options": {},
                "reference_profile_revision_id": reference_revision.revision_id,
            },
        )
        assert validation_response.status_code == 200
        assert validation_response.json()["ok"] is True
        created_response = _request(
            app,
            "POST",
            f"/api/v1/workflows/{WORKFLOW_ID}/runs",
            json={"snapshot_id": validation_response.json()["snapshot"]["snapshot_id"]},
        )
        assert created_response.status_code == 201
        run_id = created_response.json()["run"]["run_id"]
        run_identity["run_id"] = run_id

        preflight_response = _request(
            app,
            "POST",
            f"/api/v1/runs/{run_id}/preflight",
        )
        assert preflight_response.status_code == 202
        assert (
            _request(app, "GET", f"/api/v1/runs/{run_id}").json()["run"]["status"]
            == "planned"
        )

        start_response = _request(
            app,
            "POST",
            f"/api/v1/runs/{run_id}/start",
        )
        assert start_response.status_code == 202
        assert start_response.json()["run"]["status"] == "queued"
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()

    restarted_app = create_app(
        database_url=database_url,
        workspace_root=workspace_root,
    )
    seed_test_authentication(restarted_app)
    try:
        assert restarted_app.state.recovered_run_ids == ()
        restarted = _request(
            restarted_app,
            "GET",
            f"/api/v1/runs/{run_id}",
        )
        assert restarted.json()["run"]["status"] == "queued"
    finally:
        restarted_app.state.run_queue.close()
        restarted_app.state.persistence.close()

    environment = dict(os.environ)
    environment.update(
        {
            "ENCODE_PIPELINE_DATABASE_URL": database_url,
            REDIS_URL_ENV: redis_url,
            QUEUE_NAME_ENV: queue_name,
            REFERENCE_PROFILE_CONFIG_ENV: str(reference_profile_config),
            WORKSPACE_ROOT_ENV: str(workspace_root),
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONPATH": str(REPOSITORY_ROOT / "src"),
        }
    )
    completed = run_burst_worker(
        environment,
        cwd=REPOSITORY_ROOT,
        timeout_seconds=60,
    )
    assert completed.returncode == 0, completed.stderr
    assert "operator-reference-profile" not in completed.stdout
    assert "operator-reference-profile" not in completed.stderr

    persistence = open_run_persistence(database_url)
    try:
        run_service = create_default_run_service(
            registry=create_default_workflow_registry(),
            repository=persistence.repository,
        )
        record = run_service.get_run(run_id)
        assignment = run_service.get_execution_assignment(run_id)
        events = run_service.list_events(run_id, limit=100)
        stdout = run_service.list_logs(run_id, "stdout", limit=100)
        stderr = run_service.list_logs(run_id, "stderr", limit=100)
        qc_metrics = run_service.list_qc_metrics(run_id)
        result_state = run_service.get_result_state(run_id)
    finally:
        persistence.close()

    persisted_output = "\n".join(
        line for chunk in (*stdout, *stderr) for line in chunk.lines
    )
    assert record.status is RunStatus.SUCCEEDED, (
        record.error,
        persisted_output[-4000:],
    )
    assert record.started_at is not None
    assert record.ended_at is not None
    assert assignment is not None
    assert assignment.dispatched_at is not None
    assert assignment.claimed_at is not None
    assert [event.status for event in events if event.event_type == "status_changed"][
        -3:
    ] == [
        RunStatus.QUEUED,
        RunStatus.RUNNING,
        RunStatus.SUCCEEDED,
    ]
    assert "localrule analysis_identity_marker:" in persisted_output
    assert "localrule all:" in persisted_output
    assert "2 of 2 steps (100%) done" in persisted_output
    identity_markers = list(
        workspace_root.glob("**/.helixweave/analysis_identity.json")
    )
    assert len(identity_markers) == 1
    identity = json.loads(identity_markers[0].read_text(encoding="utf-8"))
    assert identity["marker_schema_version"]
    assert isinstance(identity["scientific_policy_revision"], int)
    assert len(identity["identity"]) == 64
    assert qc_metrics == ()
    assert result_state.artifact_revision == 1
    assert result_state.artifact_attempt_id is not None
    assert result_state.artifact_attempt_status == "succeeded"
    assert result_state.artifact_outcome == "succeeded"
    assert result_state.artifact_generation is not None
    assert result_state.qc_revision == 1
    assert result_state.qc_attempt_id is not None
    assert result_state.qc_attempt_id != result_state.artifact_attempt_id
    assert result_state.qc_attempt_status == "succeeded"
    assert result_state.qc_attempt_artifact_generation == (
        result_state.artifact_generation
    )
    assert result_state.qc_artifact_generation == result_state.artifact_generation
    assert result_state.qc_outcome == "succeeded"
    assert result_state.qc_generation is not None
    qc_events = [event for event in events if event.event_type == "qc_metrics_indexed"]
    assert len(qc_events) == 1
    assert qc_events[0].context == {
        "artifact_generation": result_state.artifact_generation,
        "attempt_id": result_state.qc_attempt_id,
        "metric_count": len(qc_metrics),
        "qc_generation": result_state.qc_generation,
    }

    connection = Redis.from_url(redis_url)
    run_queue = RqRunQueue(
        WorkerSettings(
            database_url=database_url,
            redis_url=redis_url,
            queue_name=queue_name,
            workspace_root=workspace_root,
        ),
        connection=connection,
    )
    try:
        job = run_queue._queue.fetch_job(assignment.job_id)
        assert job is not None
        assert job.is_finished
    finally:
        connection.close()
