"""Public CLI contracts against real SDK discovery, SQLite and lifecycle services."""

from datetime import datetime
import json
from pathlib import Path
import signal
from types import SimpleNamespace

import pytest

from encode_pipeline.cli import app, workflow_runtime as runtime
from encode_pipeline.persistence.runtime import open_run_persistence
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services import validated_inputs
from encode_pipeline.workers.runtime import open_worker_runtime


PLUGIN = Path(__file__).resolve().parents[2] / "examples/plugins/fastq_qc_plugin"
PRIVATE = "/srv/private/DO_NOT_DISCLOSE"


@pytest.fixture
def cli(tmp_path, capsys):
    def invoke(command, *args, ok=True):
        rc = app.main([command, "--json", *map(str, args)])
        streams = capsys.readouterr()
        assert not any(
            secret in streams.out + streams.err
            for secret in (str(tmp_path), PRIVATE, "Traceback")
        )
        assert len(streams.out.splitlines()) == 1
        result = json.loads(streams.out)
        assert result["ok"] is ok, result
        assert (rc == 0) is ok
        return result

    return invoke


@pytest.fixture
def deployment(tmp_path, monkeypatch):
    # Discover the out-of-tree example through its distribution declaration.
    # Substitute a fast preflight executable for the pinned scientific runtime.
    info = tmp_path / "helixweave_fastq_qc_example-1.0.0.dist-info"
    info.mkdir()
    info.joinpath("METADATA").write_text(
        "Name: helixweave-fastq-qc-example\nVersion: 1.0.0\n"
    )
    info.joinpath("entry_points.txt").write_text(
        "[helixweave.adapters]\nfastq-qc = fastq_qc_example.adapter:FastqQcAdapter\n"
    )
    monkeypatch.syspath_prepend(str(PLUGIN / "src"))
    monkeypatch.syspath_prepend(str(tmp_path))
    from fastq_qc_example import adapter

    executable = tmp_path / "fastq-qc-example"
    executable.write_text("#!/bin/sh\nexit 0\n")
    executable.chmod(0o755)
    monkeypatch.setattr(
        adapter, "sysconfig", SimpleNamespace(get_path=lambda _: str(tmp_path))
    )
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", "helixweave-fastq-qc-example")
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_EXECUTABLES", str(executable))
    monkeypatch.setenv("ENCODE_PIPELINE_DATABASE_URL", f"sqlite:///{tmp_path}/runs.db")
    monkeypatch.setenv("ENCODE_PIPELINE_WORKSPACE_ROOT", str(tmp_path / "workspaces"))
    open_run_persistence().close()
    config = tmp_path / "config.yaml"
    config.write_text("fastq: |\n  @sample\n  ACGT\n  +\n  IIII\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample_id\nlibrary\n")
    return ["--workflow", "fastq-qc", "--config", config, "--samples", samples]


class RecordingQueue:
    backend = "rq"
    queue_name = "cli-tests"

    def __init__(self):
        self.jobs = []
        self.stops = []

    def enqueue_execution(self, assignment):
        self.jobs.append(assignment)
        return assignment.job_id

    def request_stop(self, assignment):
        self.stops.append(assignment)

    def close(self):
        pass


@pytest.fixture
def queue(monkeypatch):
    queue = RecordingQueue()
    monkeypatch.setattr(runtime, "RqRunQueue", lambda _: queue)

    # Run the same preflight service inline so the synthetic worker clock and
    # process-local SDK fixture remain deterministic. Installed CLI tests also
    # exercise the detached helper and its inherited descriptor.
    def spawn(settings, run_id, fd):
        with open_worker_runtime(settings) as worker:
            runtime.preflight._execute(worker, run_id, fd)
        return SimpleNamespace(poll=lambda: 0, wait=lambda: 0, returncode=0)

    monkeypatch.setattr(runtime.preflight, "_spawn", spawn)
    return queue


def claim(service, assignment):
    service.claim_execution_assignment(
        assignment.run_id,
        job_id=assignment.job_id,
        backend=assignment.backend,
        queue_name=assignment.queue_name,
    )
    service.transition_run(assignment.run_id, RunStatus.RUNNING)


def expire(monkeypatch, snapshot):
    boundary = datetime.fromisoformat(snapshot["expires_at"])
    monkeypatch.setattr(validated_inputs, "_now_utc", lambda _: boundary)


def test_validate_sdk_snapshot_and_validate_only(cli, deployment, tmp_path):
    result = cli("validate", *deployment)
    assert result["snapshot_id"].startswith("vsnap_")
    assert result["workflow_id"] == "fastq-qc"
    with open_worker_runtime() as worker:
        snapshot = worker.run_service.get_validated_input_snapshot(
            result["snapshot_id"]
        )
        assert result["payload_digest"] == snapshot.payload_digest
        assert snapshot.to_workflow_inputs().samples == [{"sample_id": "library"}]

    (tmp_path / "fastq-qc-example").unlink()
    config = tmp_path / "config.json"
    config.write_text(json.dumps(snapshot.to_workflow_inputs().config))
    samples = tmp_path / "samples.json"
    samples.write_text('[{"sample_id":"library"}]')
    options = tmp_path / "options.yaml"
    options.write_text("{}")
    result = cli(
        "validate",
        "--workflow",
        "fastq-qc",
        "--samples",
        samples,
        "--config",
        config,
        "--options",
        options,
    )
    assert result["snapshot_id"] is None
    config.write_text(json.dumps({"private": PRIVATE}))
    assert (
        cli("validate", *deployment[:2], "--config", config, ok=False)["issues"][0][
            "code"
        ]
        == "FASTQ_INPUT_INVALID"
    )
    assert (
        cli("validate", "--workflow", PRIVATE, "--config", config, ok=False)["issues"][
            0
        ]["code"]
        == "WORKFLOW_NOT_FOUND"
    )


@pytest.mark.parametrize(
    ("command", "args", "code"),
    [
        ("validate", ["--unknown", PRIVATE], "CLI_ARGUMENT_INVALID"),
        ("validate", ["--workflow", "x", "--config", PRIVATE], "CLI_INPUT_INVALID"),
        ("run", ["--snapshot", "missing", "--tags", '["secret"]'], "CLI_TAGS_INVALID"),
    ],
)
def test_redacted_input_errors(cli, command, args, code):
    assert cli(command, *args, ok=False)["issues"] == [{"code": code}]


def test_snapshot_refusals(cli, deployment, monkeypatch):
    snapshot = cli("validate", *deployment)

    def refused(snapshot_id):
        return cli("run", "--snapshot", snapshot_id, "--wait", ok=False)["issues"][0][
            "code"
        ]

    assert refused("vsnap_" + "0" * 32) == "VALIDATED_SNAPSHOT_NOT_FOUND"
    from fastq_qc_example.adapter import FastqQcAdapter
    from dataclasses import replace
    from helixweave.sdk import Result

    capture = FastqQcAdapter.capture_build_identity
    monkeypatch.setattr(
        FastqQcAdapter,
        "capture_build_identity",
        lambda adapter: Result.success(
            replace(capture(adapter).value, upstream_release="changed")
        ),
    )
    assert refused(snapshot["snapshot_id"]) == "VALIDATED_SNAPSHOT_STALE"
    expire(monkeypatch, snapshot)
    assert refused(snapshot["snapshot_id"]) == "VALIDATED_SNAPSHOT_EXPIRED"


@pytest.mark.parametrize("resume_status", ["planned", "queued", "running", "succeeded"])
def test_resume_consumed_at_expiry(cli, deployment, queue, monkeypatch, resume_status):
    snapshot = cli("validate", *deployment)
    tags = {"group": "A"}
    args = ["--snapshot", snapshot["snapshot_id"], "--tags", json.dumps(tags)]
    with open_worker_runtime() as worker:
        service = worker.run_service
        if resume_status == "planned":
            record = (
                validated_inputs.ValidatedRunCreationService(
                    run_service=service,
                    build_identity_provider=worker.build_identity_provider,
                )
                .create_run("fastq-qc", snapshot["snapshot_id"], tags=tags)
                .record
            )
            assert worker.preflight_service.preflight(record.run_id).is_success
            run_id = record.run_id
        else:
            queued = cli("run", *args)
            assert queued["status"] == "queued"
            run_id = queued["run_id"]
        if resume_status in {"running", "succeeded"}:
            claim(service, queue.jobs[0])
        if resume_status == "succeeded":
            service.transition_run(run_id, RunStatus.SUCCEEDED)
        expire(monkeypatch, snapshot)

        def worker_tick(_):
            if service.get_run(run_id).status is RunStatus.QUEUED:
                claim(service, queue.jobs[0])
            assert service.get_run(run_id).status is RunStatus.RUNNING
            service.transition_run(run_id, RunStatus.SUCCEEDED)

        monkeypatch.setattr(runtime, "time", SimpleNamespace(sleep=worker_tick))
        result = cli("run", *args, "--wait")
        assert result["run_id"] == run_id and result["status"] == "succeeded"
        assert result["artifacts"] == f"/api/v1/runs/{run_id}/artifacts"
        assert result["qc_summary"] == f"/api/v1/runs/{run_id}/qc-metrics"
        assert "qc_artifact_generation" in result["result_generations"]
        assert cli("run", *args, "--wait") == result
        conflict = cli("run", "--snapshot", snapshot["snapshot_id"], "--wait", ok=False)
        assert conflict["issues"][0]["code"] == "VALIDATED_SNAPSHOT_REPLAY_CONFLICT"
        assert len(queue.jobs) == 1


@pytest.mark.parametrize("sig", [signal.SIGINT, signal.SIGTERM])
def test_wait_for_cancellation_acknowledgement(
    cli, deployment, queue, monkeypatch, sig
):
    snapshot = cli("validate", *deployment)
    handler = signal.getsignal(sig)
    with open_worker_runtime() as worker:
        service = worker.run_service

        def tick(_):
            if not queue.jobs:
                return  # The client polls once after starting local preflight.
            (assignment,) = queue.jobs
            if not queue.stops:
                claim(service, assignment)
                signal.raise_signal(sig)
            else:
                assert service.get_run(assignment.run_id).status is RunStatus.RUNNING
                service.acknowledge_execution_stop(
                    assignment.run_id,
                    job_id=assignment.job_id,
                    backend=assignment.backend,
                    queue_name=assignment.queue_name,
                )

        monkeypatch.setattr(runtime, "time", SimpleNamespace(sleep=tick))
        result = cli("run", "--snapshot", snapshot["snapshot_id"], "--wait", ok=False)
        assert (
            result["status"] == "cancelled"
            and result["issues"][0]["code"] == "RUN_CANCELLED"
        )
        assert len(queue.stops) == 1
        assert signal.getsignal(sig) is handler


@pytest.mark.parametrize(
    ("command", "flag"), [("validate", "--workflow"), ("run", "--snapshot")]
)
def test_help(command, flag, capsys):
    with pytest.raises(SystemExit) as exit:
        app.main([command, "--help"])
    assert exit.value.code == 0
    assert flag in capsys.readouterr().out


@pytest.mark.parametrize(
    ("extension", "content"), [("json", '"private-path"'), ("tsv", "a\ta\n1\t2\n")]
)
def test_reject_malformed_sample_document(
    cli, tmp_path, deployment, extension, content
):
    samples = tmp_path / f"bad.{extension}"
    samples.write_text(content)
    assert (
        cli("validate", *deployment[:-1], samples, ok=False)["issues"][0]["code"]
        == "CLI_INPUT_INVALID"
    )


def test_local_settings_and_safe_runtime_errors(cli, tmp_path, deployment, monkeypatch):
    url = f"sqlite:///{tmp_path}/absent.db"
    result = cli(
        "validate",
        *deployment,
        "--database-url",
        url,
        "--workspace-root",
        tmp_path,
        ok=False,
    )
    assert result["issues"][0]["code"] == "DATABASE_SCHEMA_UNAVAILABLE"

    def broken(*args, **kwargs):
        import sys

        print(PRIVATE)
        print(PRIVATE, file=sys.stderr)
        raise RuntimeError(PRIVATE)

    monkeypatch.setattr(runtime, "open_worker_runtime", broken)
    result = cli("validate", *deployment, ok=False)
    assert result["issues"][0]["code"] == "CLI_RUNTIME_UNAVAILABLE"


def test_resume_abandoned_cli_claim_before_materialization(cli, deployment, queue):
    snapshot = cli("validate", *deployment)
    with open_worker_runtime() as worker:
        record = (
            validated_inputs.ValidatedRunCreationService(
                run_service=worker.run_service,
                build_identity_provider=worker.build_identity_provider,
            )
            .create_run("fastq-qc", snapshot["snapshot_id"])
            .record
        )
        worker.run_service.transition_run(
            record.run_id, RunStatus.VALIDATING, stage="cli_preflight"
        )
    resumed = cli("run", "--snapshot", snapshot["snapshot_id"])
    assert (resumed["run_id"], resumed["status"]) == (record.run_id, "queued")
    assert len(queue.jobs) == 1


def test_lock_excludes_second_launcher_and_retains_cleanup_failure(tmp_path):
    import fcntl
    from encode_pipeline.cli.workflow import InputError
    from encode_pipeline.cli import workflow_preflight as preflight

    path = tmp_path / "lock"
    with path.open("wb") as owner:
        fcntl.flock(owner, fcntl.LOCK_EX)
        assert preflight.launch(None, "test-run", path) is None
        owner.write(b"!")
    with pytest.raises(InputError, match="PREFLIGHT_CLEANUP_UNCONFIRMED"):
        preflight.finish(path)
    assert path.read_bytes() == b"!"
