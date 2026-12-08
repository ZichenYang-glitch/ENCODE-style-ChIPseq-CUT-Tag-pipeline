"""Shared runner admission uses the Hi-TrAC runtime lock."""

from __future__ import annotations

import hashlib
from pathlib import Path
import sys


from encode_pipeline.adapters.hitrac_preprocess import deployment, execution
from encode_pipeline.adapters.hitrac_preprocess.adapter import HiTracPreprocessAdapter
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.services.defaults import create_default_process_runner
from encode_pipeline.workers.settings import WorkerSettings


ROOT = Path(__file__).resolve().parents[2]
DEPLOYMENT = "src/encode_pipeline/adapters/hitrac_preprocess/deployment.py"


def _runner(registry, tmp_path):
    settings = WorkerSettings(
        database_url=f"sqlite:///{tmp_path / 'unused.db'}",
        redis_url="redis://unused.invalid/0",
        queue_name="identity-contract",
        workspace_root=tmp_path / "unused-workspaces",
    )
    return create_default_process_runner(registry=registry, settings=settings)


def test_runtime_lock_drift_cannot_change_shared_runner_admission(
    tmp_path, monkeypatch
):
    # Only the expensive scientific runtime verification is replaced. This test
    # isolates the shared execution authority's fixed runtime-policy input.
    monkeypatch.setattr(execution.RuntimeAdmission, "verify", lambda self: None)
    runtime = execution.RuntimeAdmission(
        binding=tmp_path / "unused-binding.json",
        binding_sha256="a" * 64,
        python=Path(sys.executable).absolute(),
        python_sha256=hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest(),
        implementation_version="b" * 64,
    )
    adapter = HiTracPreprocessAdapter(runtime=runtime)
    registry = WorkflowRegistry(adapters=[adapter])
    copied = tmp_path / "implementation"
    lock = copied / "config/hitrac_preprocess/tools.lock.json"
    lock.parent.mkdir(parents=True)
    lock.write_bytes((ROOT / "config/hitrac_preprocess/tools.lock.json").read_bytes())
    monkeypatch.setattr(deployment, "__file__", str(copied / DEPLOYMENT))
    assert _runner(registry, tmp_path)._allowed_executables == (
        "snakemake",
        str(runtime.python),
    )
    lock.write_bytes(lock.read_bytes() + b"\n")
    assert _runner(registry, tmp_path)._allowed_executables == ("snakemake",)
    assert adapter.execution_availability().execution == "not_configured"
