"""Plugin discovery from installed wheels outside the checkout."""

from importlib import metadata
import os
from pathlib import Path
import subprocess
import sys

import pytest

from encode_pipeline.platform.discovery import DiscoveryError, discover_registry


PLUGIN = "helixweave-fastq-qc-example"
CONFLICT = "helixweave-conflicting-example"


def test_wheel_provenance_and_discovery(tmp_path, caplog, monkeypatch):
    import helixweave.sdk
    import encode_pipeline
    import fastq_qc_example

    for package in (helixweave.sdk, encode_pipeline, fastq_qc_example):
        assert Path(package.__file__).resolve().is_relative_to(Path(sys.prefix))
    monkeypatch.setenv("QC_TEST_PROBE_DIR", str(tmp_path))
    # Bundled adapters are exercised with their dependencies in the release suite.
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", PLUGIN)
    loads = []
    original = metadata.EntryPoint.load

    def observe(entry):
        loads.append(entry.dist.name)
        return original(entry)

    monkeypatch.setattr(metadata.EntryPoint, "load", observe)
    assert discover_registry().has("fastq-qc")
    assert loads == [PLUGIN]
    assert "conflicting_example" not in sys.modules
    assert not (tmp_path / "import").exists() and not (tmp_path / "factory").exists()
    assert "ADAPTER_DISTRIBUTION_UNAUTHORIZED" in caplog.messages
    # Positive controls prove both installed probes are connected.
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", f"{PLUGIN},{CONFLICT}")
    for mode, code in (
        ("duplicate", "ADAPTER_WORKFLOW_DUPLICATE"),
        ("version", "ADAPTER_SDK_INCOMPATIBLE"),
        ("describe", "ADAPTER_LOAD_FAILED"),
        ("schema", "ADAPTER_LOAD_FAILED"),
    ):
        monkeypatch.setenv("QC_TEST_DECLARATION", mode)
        with pytest.raises(DiscoveryError) as rejected:
            discover_registry()
        assert str(rejected.value) == code
        assert rejected.value.__context__ is None
    assert (tmp_path / "import").read_text() == "1\n"
    assert (tmp_path / "factory").read_text().count("1\n") == 4
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", CONFLICT)
    monkeypatch.delenv("QC_TEST_DECLARATION")
    assert discover_registry().get("fastq-qc").capabilities.supports == ("validation",)
    sys.modules.pop("conflicting_example")
    print(
        "AC-2 unauthorized load/import/factory = 0/0/0; duplicate/version/describe/schema refused; validation-only admitted"
    )


def test_upgraded_distribution_is_rediscovered(monkeypatch):
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", PLUGIN)
    before = discover_registry().get("fastq-qc")
    assert before.admitted_distribution == (PLUGIN, "1.0.0")
    install = [sys.executable, "-I", "-m", "pip", "install", "--no-index", "--no-deps"]
    subprocess.run([*install, os.environ["QC_TEST_UPGRADE_WHEEL"]], check=True)
    try:
        after = discover_registry().get("fastq-qc")
        assert metadata.version(PLUGIN) == "1.0.1"
        assert after.admitted_distribution == (PLUGIN, "1.0.1")
        assert before.admitted_distribution == (PLUGIN, "1.0.0")
    finally:
        subprocess.run([*install, os.environ["QC_TEST_BASE_WHEEL"]], check=True)
