"""Release identity and installed-distribution contracts for HelixWeave."""

from __future__ import annotations

from configparser import ConfigParser
from datetime import date
from email.parser import Parser
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tomllib
import venv
import zipfile

import pytest
import yaml
from packaging.requirements import Requirement

from encode_pipeline import __version__


REPO_ROOT = Path(__file__).resolve().parents[2]
RELEASE_VERSION = "0.4.1"
FRONTEND_VERSION = "1.0.0"
RETIRED_PATHS = (
    "encode_pipeline/canonical.py",
    "encode_pipeline/contracts/omics_intake/",
    "encode_pipeline/platform/input_bundles.py",
    "encode_pipeline/services/input_bundle_imports.py",
    "encode_pipeline/release_errors.py",
    "helixweave/sdk/",
    "helixweave/testing/",
    "helixweave/_conformance.py",
    "helixweave/_plugin_values.py",
    "helixweave/_public_text.py",
    "helixweave/_registry.py",
    "encode_pipeline/testing/",
    "encode_pipeline/platform/discovery.py",
    "encode_pipeline/adapters/composition.py",
    "encode_pipeline/adapters/bulk_rnaseq/deployment.py",
    "encode_pipeline/adapters/browser/",
    "encode_pipeline/adapters/encode_tracks.py",
    "encode_pipeline/adapters/hitrac_preprocess/tracks.py",
    "encode_pipeline/services/defaults.py",
    "encode_pipeline/services/authoring.py",
    "encode_pipeline/services/authoring_bridge.py",
    "encode_pipeline/services/browser_",
    "encode_pipeline/services/track_descriptions.py",
    "encode_pipeline/__main__.py",
    "encode_pipeline/api/",
    "encode_pipeline/workers/",
    "encode_pipeline/frontend_assets/",
    "encode_pipeline/cli/app.py",
    "encode_pipeline/cli/admin.py",
    "encode_pipeline/cli/local_platform.py",
    "encode_pipeline/cli/workflow",
    "encode_pipeline/cli/results_visibility_fixture.py",
    "encode_pipeline/services/agent",
    "encode_pipeline/services/llm",
    "encode_pipeline/services/run_queue.py",
    "encode_pipeline/services/run_submission.py",
    "encode_pipeline/services/local_run_driver.py",
)
NATIVE_CONSOLE_SCRIPTS = {
    "encode-dag": "encode_pipeline.cli.dag:main",
    "encode-manifest": "encode_pipeline.cli.manifest:main",
    "encode-validate": "encode_pipeline.cli.validate:main",
}
EXPECTED_CONSOLE_SCRIPTS = tomllib.loads(
    (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
)["project"]["scripts"]
CHECKOUT_BOOTSTRAP = REPO_ROOT / "scripts" / "checkout_bootstrap.py"


def _copy_release_source(build_root: Path) -> None:
    for filename in (
        "pyproject.toml",
        "README.md",
        "LICENSE",
        "THIRD_PARTY_NOTICES",
        "MANIFEST.in",
    ):
        shutil.copy2(REPO_ROOT / filename, build_root / filename)
    shutil.copytree(REPO_ROOT / "scripts", build_root / "scripts")
    shutil.copytree(REPO_ROOT / "workflow", build_root / "workflow")
    shutil.copytree(REPO_ROOT / "profiles", build_root / "profiles")
    shutil.copytree(
        REPO_ROOT / "src",
        build_root / "src",
        ignore=shutil.ignore_patterns(
            "*.egg-info", "__pycache__", "*.pyc", "static", "asset-manifest.json"
        ),
    )


def _build_wheel(tmp_path: Path) -> Path:
    build_root = tmp_path / "source"
    build_root.mkdir()
    _copy_release_source(build_root)
    wheel_root = tmp_path / "wheel"
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "wheel",
            "--no-index",
            "--no-deps",
            "--no-build-isolation",
            "--wheel-dir",
            str(wheel_root),
            str(build_root),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    wheels = tuple(wheel_root.glob("helixweave-*.whl"))
    assert len(wheels) == 1
    return wheels[0]


def _build_sdist(tmp_path: Path) -> Path:
    build_root = tmp_path / "source"
    build_root.mkdir()
    _copy_release_source(build_root)
    distribution_root = tmp_path / "dist"
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "build",
            "--no-isolation",
            "--sdist",
            "--outdir",
            str(distribution_root),
            str(build_root),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    sdists = tuple(distribution_root.glob("helixweave-*.tar.gz"))
    assert len(sdists) == 1
    return sdists[0]


def _snapshot_artifact(artifact: Path, destination_dir: Path) -> Path:
    destination_dir.mkdir(parents=True, exist_ok=True)
    copied = destination_dir / artifact.name
    shutil.copy2(artifact, copied)
    return copied


@pytest.fixture(scope="module")
def release_wheel(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Build the pristine checkout wheel once for read-only consumers."""
    return _build_wheel(tmp_path_factory.mktemp("release-wheel"))


@pytest.fixture(scope="module")
def release_sdist(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Build the pristine checkout sdist once for read-only consumers."""
    return _build_sdist(tmp_path_factory.mktemp("release-sdist"))


def _install_in_clean_room(tmp_path: Path, artifact: Path) -> Path:
    environment_root = tmp_path / "venv"
    venv.EnvBuilder(with_pip=False, system_site_packages=True).create(environment_root)
    python = environment_root / (
        "Scripts/python.exe" if os.name == "nt" else "bin/python"
    )
    site_packages = (
        environment_root / "Lib" / "site-packages"
        if os.name == "nt"
        else environment_root
        / "lib"
        / f"python{sys.version_info.major}.{sys.version_info.minor}"
        / "site-packages"
    )
    environment = {
        key: value
        for key, value in os.environ.items()
        if key not in {"PYTHONPATH", "PYTHONHOME"}
    }
    installed = subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "--target",
            str(site_packages),
            "--ignore-installed",
            "--no-index",
            "--no-deps",
            "--no-build-isolation",
            str(artifact),
        ],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )
    assert installed.returncode == 0, installed.stderr

    configuration = environment_root / "pyvenv.cfg"
    content = configuration.read_text(encoding="utf-8")
    assert "include-system-site-packages = true" in content
    configuration.write_text(
        content.replace(
            "include-system-site-packages = true",
            "include-system-site-packages = false",
        ),
        encoding="utf-8",
    )
    return python


@pytest.mark.parametrize("artifact_kind", ("wheel", "sdist"))
def test_clean_room_artifact_provenance_mode(
    tmp_path: Path,
    artifact_kind: str,
    request: pytest.FixtureRequest,
) -> None:
    case_root = tmp_path / artifact_kind
    case_root.mkdir()
    built = request.getfixturevalue(
        "release_wheel" if artifact_kind == "wheel" else "release_sdist"
    )
    artifact = _snapshot_artifact(built, case_root / "artifact")
    python = _install_in_clean_room(case_root, artifact)

    provenance = subprocess.run(
        [
            str(python),
            "-I",
            "-S",
            str(CHECKOUT_BOOTSTRAP),
            "--repository-root",
            str(REPO_ROOT),
            "installed-artifact",
        ],
        cwd=case_root,
        capture_output=True,
        text=True,
        check=False,
    )
    imported = subprocess.run(
        [
            str(python),
            "-c",
            """from importlib import metadata
import json, encode_pipeline
scripts = {
    ep.name: ep.value for ep in metadata.distribution("helixweave").entry_points
    if ep.group == "console_scripts"
}
print(json.dumps([encode_pipeline.__version__, scripts]))
""",
        ],
        cwd=case_root,
        capture_output=True,
        text=True,
        check=False,
    )

    assert provenance.returncode == 0, provenance.stderr
    assert provenance.stdout == ""
    assert provenance.stderr == ""
    assert imported.returncode == 0, imported.stderr
    assert json.loads(imported.stdout) == [RELEASE_VERSION, EXPECTED_CONSOLE_SCRIPTS]


def test_release_identity_is_consistent_across_public_metadata() -> None:
    pyproject = tomllib.loads(
        (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    )
    frontend = json.loads(
        (REPO_ROOT / "frontend/package.json").read_text(encoding="utf-8")
    )
    frontend_lock = json.loads(
        (REPO_ROOT / "frontend/package-lock.json").read_text(encoding="utf-8")
    )
    citation = yaml.safe_load((REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert pyproject["project"]["name"] == "helixweave"
    assert pyproject["project"]["version"] == RELEASE_VERSION
    assert pyproject["project"]["description"].startswith("HelixWeave")
    assert __version__ == RELEASE_VERSION
    assert frontend["name"] == "helixweave-frontend"
    assert frontend["private"] is True
    assert frontend["version"] == FRONTEND_VERSION
    assert frontend_lock["version"] == FRONTEND_VERSION
    assert frontend_lock["packages"][""]["version"] == FRONTEND_VERSION
    assert citation["title"] == "HelixWeave"
    assert citation["version"] == RELEASE_VERSION
    assert citation["date-released"] == date(2026, 9, 9)


def test_wheel_metadata_entrypoints_and_runtime_resources(
    tmp_path: Path,
    release_wheel: Path,
) -> None:
    wheel = _snapshot_artifact(release_wheel, tmp_path / "artifact")

    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        metadata_name = next(
            name for name in names if name.endswith(".dist-info/METADATA")
        )
        entry_points_name = next(
            name for name in names if name.endswith(".dist-info/entry_points.txt")
        )
        metadata_text = archive.read(metadata_name).decode("utf-8")
        metadata = Parser().parsestr(metadata_text)
        entry_points = ConfigParser(interpolation=None)
        entry_points.optionxform = str
        entry_points.read_string(archive.read(entry_points_name).decode("utf-8"))

        assert metadata["Name"] == "helixweave"
        assert metadata["Version"] == RELEASE_VERSION
        assert metadata["Summary"].startswith("HelixWeave")
        assert metadata["Description-Content-Type"] == "text/markdown"
        assert "\n# HelixWeave\n" in metadata_text
        requirements = tuple(
            Requirement(raw) for raw in metadata.get_all("Requires-Dist", [])
        )
        assert {req for req in requirements if req.marker is None} == {
            Requirement("pyyaml"),
        }
        assert {req for req in requirements if req.name.lower() == "jsonschema"} == {
            Requirement('jsonschema>=4.23,<5; extra == "legacy"')
        }
        assert {req for req in requirements if req.name.lower() == "packaging"} == {
            Requirement('packaging>=24.2,<27; extra == "dev"')
        }
        assert set(metadata.get_all("Provides-Extra")) == {"legacy", "dev"}
        assert not {req.name for req in requirements} & {
            "diff-cover",
            "mypy",
            "fastapi",
            "uvicorn",
            "httpx",
            "redis",
            "rq",
            "fakeredis",
            "openai",
        }
        assert dict(entry_points["console_scripts"]) == EXPECTED_CONSOLE_SCRIPTS
        assert "helixweave.adapters" not in entry_points
        assert dict(entry_points["console_scripts"]) == NATIVE_CONSOLE_SCRIPTS
        assert "helixweave.worker_policy" not in entry_points
        assert not any(name.startswith(RETIRED_PATHS) for name in names)
        assert {
            "helixweave/__init__.py",
            "encode_pipeline/__init__.py",
        }.issubset(names)
        for module in ("dag", "manifest", "validate"):
            assert f"encode_pipeline/cli/{module}.py" in names
        assert not any(name.startswith("encode_pipeline/deployment/") for name in names)
        assert "encode_pipeline/artifacts/artifact-inventory.yaml" in names
        assert "encode_pipeline/persistence/alembic/script.py.mako" in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260726_09_project_sample_registry.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/20260726_10_input_registry.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260803_11_reference_profiles.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260807_12_artifact_publications.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260809_13_run_recovery_markers.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260818_14_lan_authentication.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20260827_15_terminal_email_notifications.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261110_16_agent_authoring.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261118_17_experiment_catalog.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261119_18_experiment_snapshot_bindings.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261119_32_catalog_proposal_adoption.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261119_39_registered_results.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261125_77_archived_track_versions.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261125_77b_archive_version_guards.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261126_40_peri_bound_proposal_source.py"
        ) in names
        assert (
            "encode_pipeline/persistence/alembic/versions/"
            "20261209_41_structured_identity.py"
        ) in names
        assert (
            sum(
                "/persistence/alembic/versions/" in name and name.endswith(".py")
                for name in names
            )
            == 25
        )
        assert not any(name.startswith("test/") for name in names)


def test_pep517_build_produces_bounded_wheel_and_sdist(tmp_path: Path) -> None:
    build_root = tmp_path / "source"
    build_root.mkdir()
    _copy_release_source(build_root)
    distribution_root = tmp_path / "dist"
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "build",
            "--no-isolation",
            "--sdist",
            "--wheel",
            "--outdir",
            str(distribution_root),
            str(build_root),
        ],
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    assert {path.name for path in distribution_root.iterdir()} == {
        "helixweave-0.4.1-py3-none-any.whl",
        "helixweave-0.4.1.tar.gz",
    }
    with tarfile.open(distribution_root / "helixweave-0.4.1.tar.gz", "r:gz") as archive:
        names = archive.getnames()
    assert "helixweave-0.4.1/README.md" in names
    assert (
        "helixweave-0.4.1/src/encode_pipeline/artifacts/artifact-inventory.yaml"
    ) in names
    assert not any("/encode_pipeline/deployment/" in name for name in names)
    assert not any(
        name.removeprefix("helixweave-0.4.1/src/").startswith(RETIRED_PATHS)
        for name in names
    )
    assert not any(name.startswith("helixweave-0.4.1/test/") for name in names)


def test_extracted_wheel_supports_native_commands_without_sdk(
    tmp_path: Path,
    release_wheel: Path,
) -> None:
    wheel = _snapshot_artifact(release_wheel, tmp_path / "artifact")
    installed = tmp_path / "installed"
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(installed)
    outside = tmp_path / "outside"
    outside.mkdir()
    code = """
import json
import sys
from importlib import metadata
from pathlib import Path

import helixweave
from encode_pipeline.platform import registry

root = Path(sys.argv[1])
for module in (helixweave, registry):
    assert Path(module.__file__).resolve().is_relative_to(root)
assert helixweave.__version__ == metadata.version("helixweave")
for entry in metadata.distribution("helixweave").entry_points:
    if entry.group == "console_scripts" and entry.name in ("encode-dag", "encode-manifest", "encode-validate"):
        assert callable(entry.load())
adapters = registry.WorkflowRegistry()
assert not any(name.startswith(("encode_pipeline.api", "encode_pipeline.workers", "encode_pipeline.adapters")) for name in sys.modules)
print(json.dumps([item.workflow_id for item in adapters.list_metadata()]))
"""
    environment = {
        **os.environ,
        "PYTHONPATH": str(installed),
        "PYTHONNOUSERSITE": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    completed = subprocess.run(
        [sys.executable, "-c", code, str(installed)],
        cwd=outside,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    assert json.loads(completed.stdout) == []
