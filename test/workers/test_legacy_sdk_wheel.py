"""Old host only. The public wheel rehearsal runs without HTTP or a queue."""

from pathlib import Path
import shutil
import subprocess
from zipfile import ZipFile

from sdk_wheels.rehearse import HERE, ROOT, prepare_wheels


def test_legacy_plugin_wheel(tmp_path):
    rehearse_legacy(tmp_path, locked_test_dependencies=True)


def rehearse_legacy(work, *, locked_test_dependencies=False, redis_server=None):
    python, suite, environment = prepare_wheels(
        work, locked_test_dependencies=locked_test_dependencies, legacy_host=True
    )
    # Exercise the module launcher outside the checkout, without dependencies.
    (core,) = (work / "wheels").glob("helixweave-*.whl")
    launcher = work / "launcher"
    with ZipFile(core) as archive:
        archive.extractall(launcher)

    def launch(option):
        return subprocess.run(
            [python, "-S", "-m", "encode_pipeline", option],
            cwd=launcher,
            env=environment,
            capture_output=True,
            text=True,
        )

    module_help = launch("--help")
    assert module_help.returncode == 0, module_help.stderr
    assert module_help.stdout.startswith("usage: python -m encode_pipeline ")
    doctor = launch("--doctor")
    assert doctor.returncode == 1
    assert "Python package packaging is unavailable" in doctor.stderr
    assert "Traceback" not in doctor.stderr

    for filename in (
        "identity_upgrade_fixture.py",
        "test_migrations.py",
        "test_qc_metrics_repository.py",
    ):
        shutil.copy(ROOT / "test/persistence" / filename, suite)
    for filename in ("legacy_installed.py", "legacy_runtime.py"):
        shutil.copy(Path(__file__).with_name(filename), suite)
    schema = work / "http-schema.json"
    environment["QC_TEST_SCHEMA_FILE"] = str(schema)
    if redis_server:
        environment["QC_TEST_REDIS_SERVER"] = str(
            Path(redis_server).resolve(strict=True)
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
    subprocess.run(
        [
            python,
            "-I",
            "-m",
            "pytest",
            "-q",
            "-s",
            "-o",
            "markers=full_main: full deterministic contracts",
            suite / "legacy_installed.py",
            *extra_tests,
        ],
        check=True,
        cwd=work,
        env=environment,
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
