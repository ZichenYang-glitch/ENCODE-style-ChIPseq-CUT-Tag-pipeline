"""ENCODE environment provenance through API validation, consumption and worker startup."""

import hashlib
import os
from pathlib import Path

import pytest

from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.services.defaults import create_default_command_builder
from encode_pipeline.services.validated_inputs import ValidatedSnapshotStaleError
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
