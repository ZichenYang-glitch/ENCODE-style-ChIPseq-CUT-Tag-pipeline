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


def rehearse(work, *, locked_test_dependencies=False, redis_server=None):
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
            f"{core}[api]",
            plugin,
            probe,
            "pytest",
        )
        run(python, "-I", "-m", "pip", "check")
        assert (
            "include-system-site-packages = false"
            in (prefix / "pyvenv.cfg").read_text()
        )
    for filename in (
        "identity_upgrade_fixture.py",
        "test_migrations.py",
        "test_qc_metrics_repository.py",
    ):
        shutil.copy(ROOT / "test/persistence" / filename, suite)
    for source in (
        HERE / "installed.py",
        HERE / "runtime.py",
        PLUGIN / "tests/test_fastq_qc.py",
    ):
        shutil.copy(source, suite)
    schema = work / "http-schema.json"
    environment.update(
        QC_TEST_SCHEMA_FILE=str(schema),
        QC_TEST_UPGRADE_WHEEL=str(updated),
        QC_TEST_BASE_WHEEL=str(plugin),
    )
    if redis_server:
        environment["QC_TEST_REDIS_SERVER"] = str(
            Path(redis_server).resolve(strict=True)
        )
    run(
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
""",
        PLUGIN / "src",
        PLUGIN / "tests",
    )
    extra_tests = []
    if not locked_test_dependencies:
        # Also run the existing reference-binding and canonical-input drift matrix
        # against the installed Core; the FASTQ example needs no reference profile.
        lifecycle = suite / "test_reference_profile_lifecycle.py"
        shutil.copy(ROOT / "test/services" / lifecycle.name, lifecycle)
        extra_tests.append(
            f"{lifecycle}::test_structured_identity_drift_at_admission_boundaries"
        )
    run(
        python,
        "-I",
        "-m",
        "pytest",
        "-q",
        "-s",
        "-o",
        "markers=full_main: full deterministic contracts",
        suite / "test_fastq_qc.py",
        suite / "installed.py",
        *extra_tests,
    )
    if not locked_test_dependencies:
        subprocess.run(
            [
                ROOT / "frontend/node_modules/.bin/vite-node",
                HERE / "workbench.ts",
                schema,
            ],
            check=True,
            cwd=ROOT / "frontend",
            env=environment,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--redis-server", default=shutil.which("redis-server"))
    arguments = parser.parse_args()
    if not arguments.redis_server:
        parser.error("provide --redis-server or put redis-server on PATH")
    with tempfile.TemporaryDirectory(prefix="sdk-wheels-") as directory:
        rehearse(Path(directory), redis_server=arguments.redis_server)
