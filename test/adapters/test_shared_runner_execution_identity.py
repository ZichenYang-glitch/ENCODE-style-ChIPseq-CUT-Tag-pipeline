"""Interpreter admission uses the Hi-TrAC runtime lock."""

from __future__ import annotations

import platform
from pathlib import Path
import sys


from encode_pipeline.adapters.hitrac_preprocess import deployment, execution
from encode_pipeline.adapters.hitrac_preprocess.adapter import HiTracPreprocessAdapter

ROOT = Path(__file__).resolve().parents[2]
DEPLOYMENT = "src/encode_pipeline/adapters/hitrac_preprocess/deployment.py"


def test_runtime_lock_drift_cannot_change_interpreter_admission(tmp_path, monkeypatch):
    # Only the expensive scientific runtime verification is replaced. This test
    # isolates the adapter's fixed runtime-policy input.
    monkeypatch.setattr(execution.RuntimeAdmission, "verify", lambda self: None)
    runtime = execution.RuntimeAdmission(
        binding=tmp_path / "unused-binding.json",
        binding_sha256="a" * 64,
        python=Path(sys.executable).absolute(),
        python_version=platform.python_version(),
        conda_lock_id="fixture-lock",
        implementation_version="b" * 64,
    )
    adapter = HiTracPreprocessAdapter(runtime=runtime)
    copied = tmp_path / "implementation"
    lock = copied / "config/hitrac_preprocess/tools.lock.json"
    lock.parent.mkdir(parents=True)
    lock.write_bytes((ROOT / "config/hitrac_preprocess/tools.lock.json").read_bytes())
    monkeypatch.setattr(deployment, "__file__", str(copied / DEPLOYMENT))
    assert deployment.local_execution_executable(adapter) == str(runtime.python)
    lock.write_bytes(lock.read_bytes() + b"\n")
    assert deployment.local_execution_executable(adapter) is None
    assert adapter.execution_availability().execution == "not_configured"
