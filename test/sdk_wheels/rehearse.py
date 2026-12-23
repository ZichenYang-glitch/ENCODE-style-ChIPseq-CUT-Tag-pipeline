"""Build independent SDK wheels and exercise them outside the source checkout."""

import argparse
from configparser import ConfigParser
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import venv
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[2]
PLUGIN = ROOT / "examples/plugins/fastq_qc_plugin"
PROBE = ROOT / "test/fixtures/conflicting_plugin"
HERE = Path(__file__).resolve().parent


def prepare_wheels(work, *, locked_test_dependencies, legacy_host=False):
    work = work.resolve()
    wheels = work / "wheels"
    suite = work / "suite"
    suite.mkdir()
    environment = {
        key: value
        for key, value in os.environ.items()
        if key not in {"PYTHONHOME", "PYTHONPATH", "VIRTUAL_ENV"}
        and not key.startswith(("ENCODE_PIPELINE_", "HELIXWEAVE_", "QC_TEST_"))
    }

    def run(*command):
        subprocess.run(command, check=True, cwd=work, env=environment)

    # Build the same independently installable project with a new release number
    # for the upgrade rehearsal.
    ignore = shutil.ignore_patterns("__pycache__", "build", "*.egg-info")
    upgrade = work / "upgrade-source"
    shutil.copytree(PLUGIN, upgrade, ignore=ignore)
    config = upgrade / "pyproject.toml"
    config.write_text(
        config.read_text().replace('version = "1.0.0"', 'version = "1.0.1"')
    )
    wheel_cmd = (
        sys.executable,
        "-m",
        "pip",
        "wheel",
        "--no-index",
        "--no-deps",
        "--no-build-isolation",
        "--wheel-dir",
        wheels,
    )
    run(*wheel_cmd, ROOT, PLUGIN, PROBE)
    run(*wheel_cmd, upgrade)
    (core,) = wheels.glob("helixweave-*.whl")
    (plugin,) = wheels.glob("helixweave_fastq_qc_example-1.0.0-*.whl")
    (probe,) = wheels.glob("helixweave_conflicting_example-*.whl")
    (updated,) = wheels.glob("helixweave_fastq_qc_example-1.0.1-*.whl")
    with ZipFile(core) as archive:
        assert not any(
            "fastq_qc_example" in name or "conflicting_example" in name
            for name in archive.namelist()
        )
        (entry_file,) = [
            name
            for name in archive.namelist()
            if name.endswith(".dist-info/entry_points.txt")
        ]
        entries = ConfigParser()
        declarations = archive.read(entry_file).decode()
        assert (
            "fastq_qc_example" not in declarations
            and "conflicting_example" not in declarations
        )
        entries.read_string(declarations)
        assert all(
            target.startswith("encode_pipeline.")
            for target in entries["helixweave.adapters"].values()
        )
    print(
        "Core wheel contains only Core adapter entries and neither external package.",
        flush=True,
    )

    prefix = work / "venv"
    venv.EnvBuilder(
        with_pip=True, system_site_packages=locked_test_dependencies, symlinks=True
    ).create(prefix)
    python = prefix / "bin/python"
    if locked_test_dependencies:
        run(
            python,
            "-I",
            "-m",
            "pip",
            "install",
            "--no-index",
            "--no-deps",
            "--ignore-installed",
            core,
            plugin,
            probe,
        )
    else:
        run(
            python,
            "-I",
            "-m",
            "pip",
            "install",
            f"{core}[api]" if legacy_host else core,
            plugin,
            probe,
            "pytest",
        )
        run(python, "-I", "-m", "pip", "check")
        assert (
            "include-system-site-packages = false"
            in (prefix / "pyvenv.cfg").read_text()
        )
    environment.update(
        QC_TEST_UPGRADE_WHEEL=str(updated),
        QC_TEST_BASE_WHEEL=str(plugin),
    )
    return python, suite, environment


def rehearse(work, *, locked_test_dependencies=False):
    python, suite, environment = prepare_wheels(
        work, locked_test_dependencies=locked_test_dependencies
    )
    for source in (HERE / "installed.py", PLUGIN / "tests/test_fastq_qc.py"):
        shutil.copy(source, suite)
    subprocess.run(
        [
            python,
            "-I",
            "-c",
            """import sys
import unittest
from pathlib import Path
import encode_pipeline

# Keep version metadata available but make every legacy subpackage unreachable.
encode_pipeline.__path__ = []
from helixweave.testing import check_plugin_imports
check_plugin_imports(Path(sys.argv[1]))
check_plugin_imports(Path(sys.argv[2]), testing=True)
tests = unittest.defaultTestLoader.discover(sys.argv[2])
assert tests.countTestCases()
if not unittest.TextTestRunner().run(tests).wasSuccessful():
    raise SystemExit(1)

from fastq_qc_example.adapter import FastqQcAdapter
from helixweave.sdk import WorkflowInputs
from helixweave.testing import (
    AdapterConformanceCase, AdapterConformanceError, verify_adapter_conformance,
)

class Broken(FastqQcAdapter):
    extract_qc = None

valid = WorkflowInputs({"fastq": "@r\\nAT\\n+\\nII\\n"}, [{"sample_id": "A"}])
invalid = WorkflowInputs({"fastq": "invalid"}, [{"sample_id": "."}])
with unittest.TestCase().assertRaisesRegex(AdapterConformanceError, r"^adapter[.]capabilities:"):
    verify_adapter_conformance(AdapterConformanceCase(Broken(), valid, invalid))
""",
            PLUGIN / "src",
            PLUGIN / "tests",
        ],
        check=True,
        cwd=work,
        env=environment,
    )
    subprocess.run(
        [
            python,
            "-I",
            "-m",
            "pytest",
            "-q",
            suite / "test_fastq_qc.py",
            suite / "installed.py",
        ],
        check=True,
        cwd=work,
        env=environment,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--redis-server")
    arguments = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="sdk-wheels-") as directory:
        if arguments.redis_server:
            sys.path.insert(0, str(ROOT / "test"))
            from workers.test_legacy_sdk_wheel import rehearse_legacy

            rehearse_legacy(Path(directory), redis_server=arguments.redis_server)
        else:
            rehearse(Path(directory))
