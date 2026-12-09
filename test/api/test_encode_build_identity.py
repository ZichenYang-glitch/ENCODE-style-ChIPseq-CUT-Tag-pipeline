"""ENCODE environment provenance through API validation, consumption and worker startup."""

import hashlib
import json
import os
from pathlib import Path

import pytest

from encode_pipeline.deployment.frontend import create_app as create_deployed_app
from encode_pipeline.frontend_assets import load_frontend_asset_directory
from encode_pipeline.persistence import open_run_persistence
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.services.defaults import create_default_command_builder
from encode_pipeline.services.validated_inputs import ValidatedSnapshotStaleError
from encode_pipeline.workers.runtime import open_worker_runtime
from encode_runner_fixture import write_runner_prefix


ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = "encode-style-chipseq-cuttag-atac-mnase"


def test_same_engine_lock_switch_rejects_unconsumed_encode_snapshot(
    tmp_path, monkeypatch, reference_ready_app
):
    app = reference_ready_app
    registry = app.state.registry
    runs = app.state.run_service
    prefixes = {}
    locks = {}
    for name in ("runner", "ci-fast"):
        lock = (ROOT / f"workflow/envs/{name}.lock").read_bytes()
        locks[name] = "sha256:" + hashlib.sha256(lock).hexdigest()
        external = os.environ.get(
            f"TEST_ENCODE_{name.upper().replace('-', '_')}_PREFIX"
        )
        if external:
            prefixes[name] = Path(external).resolve(strict=True)
        else:
            prefixes[name] = tmp_path / name
            write_runner_prefix(prefixes[name], lock)

    # A checkout executes snakemake from PATH. The second capture explicitly
    # selects another executable while the API process and PATH stay the same.
    monkeypatch.setenv(
        "PATH", f"{prefixes['runner']}/bin{os.pathsep}{os.environ['PATH']}"
    )
    inputs = WorkflowInputs(
        config={},
        samples=[
            {
                "sample": "S1",
                "fastq_1": str(tmp_path / "S1.fastq.gz"),
                "layout": "SE",
                "assay": "chipseq",
                "target": "CTCF",
                "peak_mode": "narrow",
            }
        ],
    )
    try:
        result = app.state.validated_input_service.validate(
            WORKFLOW,
            inputs,
            reference_profile_revision_id=app.state.test_reference_profile.revision_id,
        )
        assert result.is_success, result.issues
        snapshot = runs.get_validated_input_snapshot(result.value.snapshot_id)
        original = snapshot.workflow_build_identity
        create_default_command_builder(
            registry,
            project_root=ROOT,
            snakemake_executable=prefixes["ci-fast"] / "bin/snakemake",
            conda_prefix=tmp_path / "conda-envs",
        )
        current = app.state.build_identity_provider.capture_executable(WORKFLOW).value
        assert original.engine_version == current.engine_version == "8.30.0"
        assert original.conda_lock_id == locks["runner"] != locks["ci-fast"]
        assert current.conda_lock_id == locks["ci-fast"]
        first, second = original.structured_fields(), current.structured_fields()
        assert [key for key in first if first[key] != second[key]] == ["conda_lock_id"]
        assert original.adapter_version == current.adapter_version
        assert not original.matches(current)
        creation = app.state.validated_run_creation_service
        with pytest.raises(ValidatedSnapshotStaleError):
            creation.create_run(WORKFLOW, snapshot.snapshot_id)
        assert runs.list_runs() == ()
        assert (
            runs.get_validated_input_snapshot(snapshot.snapshot_id).consumed_run_id
            is None
        )
        create_default_command_builder(registry, project_root=ROOT)
        created = creation.create_run(WORKFLOW, snapshot.snapshot_id)
        assert (
            runs.get_validated_input_snapshot(snapshot.snapshot_id).consumed_run_id
            == created.record.run_id
        )
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()


def test_deployed_api_and_reopened_worker_capture_the_admitted_runtime(
    tmp_path, monkeypatch, frontend_release_dir
):
    deployment = "sha256-" + "c" * 64
    root = (
        tmp_path / "runtimes/encode" / deployment / "payload/contracts/encode-runtime"
    )
    source = root / "src/encode_pipeline/__init__.py"
    source.parent.mkdir(parents=True)
    source.write_text('__version__ = "9.1.2"\n')
    (root / "workflow").mkdir()
    (root / "workflow/Snakefile").touch()
    (root / "profiles/default").mkdir(parents=True)
    (root / "scripts").mkdir()
    runner = tmp_path / "scientific/encode" / deployment / "runner"
    lock = (ROOT / "workflow/envs/runner.lock").read_bytes()
    write_runner_prefix(runner, lock)
    revision = "sha256-" + "d" * 64
    index = {
        "schema_version": "helixweave-encode-runtime-package-index-v1",
        "workflow_build_identity": revision,
        "environments": [
            {
                "environment_path": "workflow/envs/runner.yml",
                "lock_path": "workflow/envs/runner.lock",
                "lock_sha256": hashlib.sha256(lock).hexdigest(),
                "packages": [
                    line
                    for line in lock.decode().splitlines()
                    if line.startswith("https://")
                ],
            }
        ],
    }
    (root / "package-index.json").write_text(json.dumps(index))
    monkeypatch.setenv("HELIXWEAVE_ENCODE_RUNTIME_ROOT", str(root))
    monkeypatch.setenv("HELIXWEAVE_ENCODE_RUNNER_ROOT", str(runner))
    monkeypatch.setenv(
        "HELIXWEAVE_ENCODE_CONDA_PREFIX", str(runner.parent / "conda-envs")
    )
    monkeypatch.setenv("PATH", str(tmp_path / "no-path-runner"))
    database = f"sqlite:///{tmp_path / 'platform.db'}"
    open_run_persistence(database).close()
    assets = load_frontend_asset_directory(frontend_release_dir)
    app = create_deployed_app(
        database_url=database,
        verified_assets=assets,
        api_contract_sha256=assets.manifest.api_contract_sha256,
    )
    try:
        api = app.state.build_identity_provider.capture_executable(WORKFLOW).value
        with open_worker_runtime(app.state.worker_settings) as runtime:
            worker = runtime.build_identity_provider.capture_executable(WORKFLOW).value
        assert api.matches(worker)
        assert api.adapter_version != "9.1.2"
        assert api.upstream_release == f"9.1.2@{revision}"
        assert api.upstream_commit is None
        assert api.engine_version == "8.30.0"
        assert api.conda_lock_id == "sha256:" + hashlib.sha256(lock).hexdigest()
        (root / "package-index.json").unlink()
        assert app.state.build_identity_provider.capture_executable(WORKFLOW).is_failure
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()
