"""Acceptance from installed distributions, a disposable database and loopback HTTP."""

from decimal import Decimal
from dataclasses import replace
from importlib import metadata
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from encode_pipeline.api.main import create_app
from identity_upgrade_fixture import (
    BASE,
    HEAD,
    CONTENT,
    LEGACY,
    _backup,
    _read_only,
    _seed,
    _upgrade,
)
from legacy_runtime import await_status, http_api, password, queue_runtime


PLUGIN = "helixweave-fastq-qc-example"
WORKFLOW = "workflows/fastq-qc"
INPUTS = (
    (
        "library-a",
        "@a1\nACGT\n+\nIIII\n@a2\nGGCC\n+\n!!!!\n",
        {"reads": 2, "bases": 8, "gc_percent": 75.0, "mean_q": 20.0},
    ),
    (
        "library-b",
        "@b\nAATTT\n+\n?????\n",
        {"reads": 1, "bases": 5, "gc_percent": 0.0, "mean_q": 30.0},
    ),
)


@pytest.fixture
def deployment(tmp_path, monkeypatch):
    database = tmp_path / "runs.db"
    for name, value in {
        "ENCODE_PIPELINE_DATABASE_URL": f"sqlite:///{database}",
        "ENCODE_PIPELINE_WORKSPACE_ROOT": str(tmp_path / "workspaces"),
        "HELIXWEAVE_ALLOWED_ADAPTERS": f"helixweave,{PLUGIN}",
        "HELIXWEAVE_ALLOWED_EXECUTABLES": str(
            Path(sys.prefix) / "bin/fastq-qc-example"
        ),
        "QC_TEST_PROBE_DIR": str(tmp_path),
    }.items():
        monkeypatch.setenv(name, value)
    return database


def snapshot(client, sample, fastq):
    response = client.post(
        f"{WORKFLOW}/validate",
        json={"config": {"fastq": fastq}, "samples": [{"sample_id": sample}]},
    )
    assert response.status_code == 200 and response.json()["ok"], response.text
    snapshot_id = response.json()["snapshot"]["snapshot_id"]
    assert snapshot_id.startswith("vsnap_")
    return snapshot_id


def create_run(client, snapshot_id):
    response = client.post(f"{WORKFLOW}/runs", json={"snapshot_id": snapshot_id})
    assert response.status_code == 201, response.text
    return response.json()["run"]["run_id"]


def plan(client, run_id, expected="planned"):
    response = client.post(f"runs/{run_id}/preflight")
    assert response.status_code == 202, response.text
    await_status(client, run_id, expected)


def start(client, run_id):
    response = client.post(f"runs/{run_id}/start")
    assert response.status_code == 202, response.text
    await_status(client, run_id, "queued")


def test_installed_legacy_host(tmp_path, monkeypatch):
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", "helixweave")
    from encode_pipeline.cli.local_platform import (
        build_parser,
        prepare_runtime,
        run_workflow_doctor,
    )
    from encode_pipeline.services.defaults import create_default_workflow_registry
    from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider

    entries = metadata.distribution("helixweave").entry_points
    assert entries.select(group="console_scripts")["encode-worker"].value == (
        "encode_pipeline.workers.cli:main"
    )
    assert entries.select(group="helixweave.worker_policy")["bundled"].value == (
        "encode_pipeline.adapters.composition:BundledWorkerPolicy"
    )
    names = {str(path) for path in metadata.files("helixweave")}
    assert "encode_pipeline/__main__.py" in names
    assert "encode_pipeline/cli/app.py" in names
    assert "encode_pipeline/cli/admin.py" in names
    assert "encode_pipeline/cli/local_platform.py" in names
    assert "encode_pipeline/cli/results_visibility_fixture.py" in names
    assert "encode_pipeline/cli/profiles/results_visibility/config.yaml" in names
    assert "encode_pipeline/cli/profiles/results_visibility/samples.tsv" in names
    runtime = tmp_path
    args = build_parser().parse_args(
        ["--results-visibility-demo", "--runtime-root", str(runtime)]
    )
    demo, inputs_path = prepare_runtime(args)
    assert not (demo.project_root / "docs").exists()
    registry = create_default_workflow_registry(
        project_root=demo.project_root, environ={}
    )
    checks = run_workflow_doctor(demo.project_root, environ={})
    workflow_id = json.loads(inputs_path.read_text())["workflowId"]
    assert workflow_id in {check.workflow_id for check in checks}
    assert (
        WorkflowBuildIdentityProvider(registry, project_root=demo.project_root)
        .capture(workflow_id)
        .is_success
    )
    monkeypatch.chdir(demo.project_root)
    assert (
        WorkflowBuildIdentityProvider(registry)
        .capture_executable(workflow_id)
        .is_success
    )
    workflows = registry.list_metadata()
    assert [item.workflow_id for item in workflows] == [
        "encode-style-chipseq-cuttag-atac-mnase",
        "bulk-rnaseq",
        "hitrac-preprocess",
    ]
    app = create_app(
        database_url=f"sqlite:///{runtime / 'platform.db'}",
        workspace_root=runtime / "workspaces",
    )
    try:
        assert app.title == "HelixWeave API"
        assert app.version == "0.4.1"
        schema = app.openapi()
        assert schema["info"]["title"] == "HelixWeave API"
        assert schema["info"]["version"] == "0.4.1"
        assert "/api/v1/workflows/" in schema["paths"]
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()


def rehearse_restore(database, workspaces):
    artifact, _, state = _seed(database, workspaces)
    backup = database.with_name("pre-upgrade.db")
    _backup(database, backup)
    backup.chmod(0o444)
    with _read_only(backup) as old:
        assert old.execute("SELECT version_num FROM alembic_version").fetchone() == (
            BASE,
        )
        before = list(old.iterdump())
    _upgrade(database)

    def unavailable(url):
        raise OSError("injected before writer startup")

    with pytest.raises(OSError, match="injected before writer startup"):
        create_app(database_url=f"sqlite:///{database}", persistence_opener=unavailable)
    _backup(backup, database)
    with _read_only(database) as restored:
        assert list(restored.iterdump()) == before
    return backup, {
        "generation": state.artifact_generation,
        "revision": artifact.revision,
    }


def verify_history(client, database, backup, params):
    with _read_only(backup) as old, _read_only(database) as db:
        assert db.execute("SELECT version_num FROM alembic_version").fetchone() == (
            HEAD,
        )
        assert db.execute("PRAGMA foreign_key_check").fetchall() == []
        for table in (
            "run_artifacts",
            "run_qc_metrics",
            "run_result_states",
            "run_result_attempts",
        ):
            query = f"SELECT * FROM {table} WHERE run_id IN ('bound', 'unbound') ORDER BY run_id"
            rows = old.execute(query).fetchall()
            assert rows and db.execute(query).fetchall() == rows
        for run_id, vsnap, scheme, digest in LEGACY:
            assert db.execute(
                "SELECT build_scheme, build_digest FROM validated_input_snapshots WHERE snapshot_id=?",
                (vsnap,),
            ).fetchone() == (scheme, digest)
            assert db.execute(
                "SELECT scheme, digest FROM run_workflow_build_identities WHERE run_id=?",
                (run_id,),
            ).fetchone() == (scheme, digest)
            assert client.get(f"runs/{run_id}").json()["run"]["status"] == "succeeded"
    response = client.get("runs/bound/artifacts/summary/download", params=params)
    assert response.status_code == 200 and response.content == CONTENT, response.text
    response = client.get("runs/unbound/artifacts/summary/download", params=params)
    assert response.status_code == 409
    assert (
        response.json()["issues"][0]["context"]["reason_code"]
        == "ARTIFACT_DOWNLOAD_GENERATION_CHANGED"
    )


def verify_run(client, db, run_id, sample, expected, workspaces):
    artifacts = client.get(f"runs/{run_id}/artifacts").json()
    qc = client.get(f"runs/{run_id}/qc-metrics").json()
    (artifact,) = artifacts["artifacts"]
    artifact_id = artifact["artifact_id"]
    state = db.execute(
        "SELECT artifact_generation, qc_artifact_generation, qc_generation FROM run_result_states WHERE run_id=?",
        (run_id,),
    ).fetchone()
    assert all(state) and state == (
        artifacts["artifact_generation"],
        artifacts["artifact_generation"],
        qc["qc_generation"],
    )
    assert db.execute(
        "SELECT artifact_id, revision FROM run_artifacts WHERE run_id=?", (run_id,)
    ).fetchall() == [(artifact_id, artifact["revision"])]
    assert (
        db.execute(
            "SELECT source_artifact_id FROM run_qc_metrics WHERE run_id=?", (run_id,)
        ).fetchall()
        == [(artifact_id,)] * 4
    )
    assert all(
        row["source_artifact_id"] == artifact_id and row["sample_id"] == sample
        for row in qc["qc_metrics"]
    )
    metrics = {row["metric_key"]: Decimal(row["value"]) for row in qc["qc_metrics"]}
    assert metrics == {
        "reads": expected["reads"],
        "bases": expected["bases"],
        "gc_fraction": Decimal(str(expected["gc_percent"])) / 100,
        "mean_q": Decimal(str(expected["mean_q"])),
    }
    downloaded = client.get(
        f"runs/{run_id}/artifacts/{artifact_id}/download",
        params={"generation": state[0], "revision": artifact["revision"]},
    )
    assert downloaded.status_code == 200, downloaded.text
    assert (
        downloaded.content
        == (workspaces / run_id / "results/fastq_qc.json").read_bytes()
    )
    assert json.loads(downloaded.content) == expected
    print(
        f"{run_id} {sample}: {downloaded.content.decode().strip()} ({len(metrics)} bound QC metrics)"
    )


def test_http_results_on_upgraded_database(deployment, tmp_path):
    workspaces = tmp_path / "workspaces"
    backup, historical_download = rehearse_restore(deployment, workspaces)
    with queue_runtime() as drain, http_api(password(), bootstrap=True) as client:
        schema = client.get(f"{WORKFLOW}/schema").json()["schema"]
        Path(os.environ["QC_TEST_SCHEMA_FILE"]).write_text(
            json.dumps(schema), encoding="utf-8"
        )
        bad = client.post(
            f"{WORKFLOW}/validate",
            json={
                "config": {"fastq": "/private/fixture"},
                "samples": [{"sample_id": "INVALID=value"}],
            },
        )
        assert bad.status_code == 200 and bad.json()["snapshot"] is None
        assert {issue["path"] for issue in bad.json()["issues"]} == {
            "config.fastq",
            "samples[0].sample_id",
        }
        assert all(
            marker not in bad.text
            for marker in (
                "/private/fixture",
                "INVALID=value",
                str(tmp_path),
                "Traceback",
            )
        )
        runs = []
        snapshots = []
        for sample, fastq, expected in INPUTS:
            vsnap = snapshot(client, sample, fastq)
            run_id = create_run(client, vsnap)
            snapshots.append(vsnap)
            runs.append(run_id)
            plan(client, run_id)
            start(client, run_id)
        drain()
        assert len(set(snapshots)) == len(set(runs)) == 2
        identities = []
        digests = []
        with _read_only(deployment) as db:
            for vsnap, run_id, (sample, _, expected) in zip(snapshots, runs, INPUTS):
                await_status(client, run_id, "succeeded")
                verify_run(client, db, run_id, sample, expected, workspaces)
                inputs = db.execute(
                    "SELECT payload_digest_scheme, payload_digest, build_scheme, build_digest, build_adapter_version, build_logical_entrypoint, identity_fields, build_captured_at FROM validated_input_snapshots WHERE snapshot_id=? AND consumed_run_id=?",
                    (vsnap, run_id),
                ).fetchone()
                assert inputs[0] == "sha256-framed-workflow-inputs-v1"
                identity = db.execute(
                    "SELECT scheme, digest, adapter_version, logical_entrypoint, identity_fields, captured_at FROM run_workflow_build_identities WHERE run_id=?",
                    (run_id,),
                ).fetchone()
                assert identity == inputs[2:]
                assert identity[:2] == ("helixweave-identity-v1", None)
                assert json.loads(identity[4])["plugin_name"] == PLUGIN
                digests.append(inputs[1])
                identities.append(identity)
            assert digests[0] != digests[1] and identities[0] == identities[1]
        verify_history(client, deployment, backup, historical_download)
        assert "conflicting_example" not in sys.modules
        assert (
            not (tmp_path / "import").exists() and not (tmp_path / "factory").exists()
        )
        print(
            f"AC-1 {snapshots}, payload_digest={digests}, identical build, NULL build digests"
        )
        print(
            f"AC-3 {BASE} -> {HEAD}; both legacy digests, bound download, unbound 409 and pre-writer restore verified"
        )


def test_each_identity_coordinate_is_checked_at_first_consumption(
    deployment, monkeypatch
):
    from fastq_qc_example.adapter import FastqQcAdapter

    capture = FastqQcAdapter.capture_build_identity
    coordinate = {}

    def observed(self):
        result = capture(self)
        return replace(result, value=replace(result.value, **coordinate))

    monkeypatch.setattr(FastqQcAdapter, "capture_build_identity", observed)
    changes = {
        "sdk_api_version": "1.0.1",
        "authoring_schema_version": "1.0.1",
        "workspace_schema_version": "1.0.1",
        "persistence_capability": "structured-v2",
        "plugin_name": "another-distribution",
        "adapter_version": "1.0.1",
        "upstream_release": "1.0.1",
        "upstream_commit": "76f9d80",
        "engine_version": "3.12.14",
        "conda_lock_id": "python-lock-v2",
        "container_digest": "sha256:" + "aa" * 32,
        "container_images": ("sha256:" + "bb" * 32,),
        "runtime_variant": "container",
        "engine_runtime": "cpython",
    }
    with http_api(password(), bootstrap=True) as client:
        vsnap = snapshot(client, *INPUTS[0][:2])
        for field, changed in changes.items():
            coordinate.clear()
            coordinate[field] = changed
            response = client.post(f"{WORKFLOW}/runs", json={"snapshot_id": vsnap})
            if field in {
                "sdk_api_version",
                "authoring_schema_version",
                "plugin_name",
                "adapter_version",
            }:
                expected = (503, "VALIDATED_SNAPSHOT_BUILD_UNAVAILABLE")
            else:
                expected = (409, "VALIDATED_SNAPSHOT_STALE")
            assert (
                response.status_code,
                response.json()["issues"][0]["code"],
            ) == expected, field
        with _read_only(deployment) as db:
            assert db.execute("SELECT count(*) FROM runs").fetchone() == (0,)
            assert db.execute(
                "SELECT consumed_run_id FROM validated_input_snapshots WHERE snapshot_id=?",
                (vsnap,),
            ).fetchone() == (None,)
        coordinate.clear()
        create_run(client, vsnap)
    print(
        f"AC-2: {len(changes)} individual identity changes refused before consumption; original snapshot still usable"
    )


def test_replacing_the_plugin_wheel_denies_new_authority(deployment, request):
    credentials = password()
    sample, fastq, _ = INPUTS[0]
    with queue_runtime() as drain:
        with http_api(credentials, bootstrap=True) as client:
            snapshots = {
                stage: snapshot(client, sample, fastq)
                for stage in (
                    "consume",
                    "replay",
                    "preflight",
                    "start",
                    "worker",
                    "cancelled",
                )
            }
            runs = {
                stage: create_run(client, vsnap)
                for stage, vsnap in snapshots.items()
                if stage != "consume"
            }
            for stage in ("start", "worker", "cancelled"):
                plan(client, runs[stage])
            for stage in ("worker", "cancelled"):
                start(client, runs[stage])
            client.post(f"runs/{runs['cancelled']}/cancel").raise_for_status()
            await_status(client, runs["cancelled"], "cancelled")
        # Change the installed distribution before composing a new registry.
        request.addfinalizer(
            lambda: subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-m",
                    "pip",
                    "install",
                    "--no-index",
                    "--no-deps",
                    os.environ["QC_TEST_BASE_WHEEL"],
                ],
                check=True,
            )
        )
        subprocess.run(
            [
                sys.executable,
                "-I",
                "-m",
                "pip",
                "install",
                "--no-index",
                "--no-deps",
                os.environ["QC_TEST_UPGRADE_WHEEL"],
            ],
            check=True,
        )
        assert metadata.version(PLUGIN) == "1.0.1"
        with http_api(credentials) as client:
            rejected = client.post(
                f"{WORKFLOW}/runs", json={"snapshot_id": snapshots["consume"]}
            )
            assert (
                rejected.status_code == 409
                and rejected.json()["issues"][0]["code"] == "VALIDATED_SNAPSHOT_STALE"
            ), rejected.text
            replay = client.post(
                f"{WORKFLOW}/runs", json={"snapshot_id": snapshots["replay"]}
            )
            assert (
                replay.status_code == 200
                and replay.json()["run"]["run_id"] == runs["replay"]
            )
            plan(client, runs["preflight"], "failed")
            refused = client.post(f"runs/{runs['start']}/start")
            assert (
                refused.status_code == 409
                and refused.json()["issues"][0]["code"] == "RUN_WORKFLOW_BUILD_CHANGED"
            ), refused.text
            drain()
            await_status(client, runs["worker"], "failed")
            await_status(client, runs["cancelled"], "cancelled")
            for stage, reason in (
                ("preflight", "PREFLIGHT_WORKFLOW_BUILD_CHANGED"),
                ("worker", "RUN_WORKFLOW_BUILD_IDENTITY_MISMATCH"),
            ):
                events = client.get(f"runs/{runs[stage]}/events").json()["events"]
                assert reason in [
                    event["context"].get("reason_code") for event in events
                ]
            with _read_only(deployment) as db:
                assert db.execute(
                    "SELECT consumed_run_id FROM validated_input_snapshots WHERE snapshot_id=?",
                    (snapshots["consume"],),
                ).fetchone() == (None,)
                assert db.execute("SELECT count(*) FROM runs").fetchone() == (5,)
                assert (
                    db.execute(
                        "SELECT claimed_at FROM run_execution_assignments WHERE run_id=?",
                        (runs["start"],),
                    ).fetchone()
                    is None
                )
                for stage in ("worker", "cancelled"):
                    assert db.execute(
                        "SELECT claimed_at FROM run_execution_assignments WHERE run_id=?",
                        (runs[stage],),
                    ).fetchone() == (None,)
            print(
                "AC-2 installed 1.0.0 -> 1.0.1: consume 409, replay same run, preflight failed, start 409/no assignment, worker failed/unclaimed, cancelled preserved"
            )
