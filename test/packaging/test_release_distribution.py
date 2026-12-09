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
from encode_pipeline.api.main import create_app
from encode_pipeline.services.defaults import create_default_workflow_registry
from encode_pipeline.deployment.encode_release_archive import EncodeReleaseArchive


REPO_ROOT = Path(__file__).resolve().parents[2]
RELEASE_VERSION = "0.4.1"
EXPECTED_CONSOLE_SCRIPTS = {
    "encode-dag": "encode_pipeline.cli.dag:main",
    "encode-manifest": "encode_pipeline.cli.manifest:main",
    "encode-validate": "encode_pipeline.cli.validate:main",
    "encode-worker": "encode_pipeline.workers.cli:main",
    "helixweave": "encode_pipeline.cli.app:main",
}
CHECKOUT_BOOTSTRAP = REPO_ROOT / "scripts" / "checkout_bootstrap.py"


def _copy_release_source(build_root: Path) -> None:
    for filename in ("pyproject.toml", "README.md", "LICENSE", "MANIFEST.in"):
        shutil.copy2(REPO_ROOT / filename, build_root / filename)
    shutil.copytree(REPO_ROOT / "scripts", build_root / "scripts")
    shutil.copytree(REPO_ROOT / "workflow", build_root / "workflow")
    shutil.copytree(REPO_ROOT / "profiles", build_root / "profiles")
    (build_root / "docs" / "architecture").mkdir(parents=True)
    shutil.copy2(
        REPO_ROOT / "docs" / "architecture" / "artifact-inventory.yaml",
        build_root / "docs" / "architecture" / "artifact-inventory.yaml",
    )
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
            "import encode_pipeline; print(encode_pipeline.__version__)",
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
    assert imported.stdout.strip() == RELEASE_VERSION


def test_release_identity_is_consistent_across_public_metadata(
    tmp_path: Path,
) -> None:
    pyproject = tomllib.loads(
        (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    )
    frontend = json.loads(
        (REPO_ROOT / "frontend/package.json").read_text(encoding="utf-8")
    )
    frontend_lock = json.loads(
        (REPO_ROOT / "frontend/package-lock.json").read_text(encoding="utf-8")
    )
    changelog = (REPO_ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    citation = yaml.safe_load((REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    app = create_app(
        database_url=f"sqlite:///{tmp_path / 'release-identity.db'}",
        workspace_root=tmp_path / "workspaces",
        project_root=REPO_ROOT,
    )
    try:
        assert pyproject["project"]["name"] == "helixweave"
        assert pyproject["project"]["version"] == RELEASE_VERSION
        assert pyproject["project"]["description"].startswith("HelixWeave")
        assert __version__ == RELEASE_VERSION
        assert app.title == "HelixWeave API"
        assert app.version == RELEASE_VERSION
        assert frontend["name"] == "helixweave-frontend"
        assert frontend["private"] is True
        assert frontend["version"] == RELEASE_VERSION
        assert frontend_lock["version"] == RELEASE_VERSION
        assert frontend_lock["packages"][""]["version"] == RELEASE_VERSION
        assert citation["title"] == "HelixWeave"
        assert citation["version"] == RELEASE_VERSION
        assert citation["date-released"] == date(2026, 9, 9)
        assert "## [Unreleased]\n" in changelog
        assert f"## [{RELEASE_VERSION}] - 2026-09-09\n" in changelog
        assert "## [0.4.0] - 2026-09-09\n" in changelog
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()


def test_packaged_artifact_inventory_matches_documented_contract() -> None:
    documented = REPO_ROOT / "docs/architecture/artifact-inventory.yaml"
    packaged = REPO_ROOT / "src/encode_pipeline/artifacts/artifact-inventory.yaml"

    assert packaged.read_bytes() == documented.read_bytes()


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
        runtime_requirements = {
            requirement.name: requirement
            for requirement in requirements
            if requirement.marker is None
        }
        assert str(runtime_requirements["packaging"].specifier) == "<27,>=24.2"
        (openai_requirement,) = tuple(
            requirement for requirement in requirements if requirement.name == "openai"
        )
        assert openai_requirement.marker is not None
        assert openai_requirement.marker.evaluate({"extra": "llm-openai"})
        assert not openai_requirement.marker.evaluate({"extra": "api"})
        for name, target in EXPECTED_CONSOLE_SCRIPTS.items():
            assert entry_points["console_scripts"][name] == target
        assert dict(entry_points["helixweave.adapters"]) == {
            "01-encode": "encode_pipeline.adapters.composition:encode_factory",
            "02-bulk-rnaseq": "encode_pipeline.adapters.composition:bulk_factory",
            "03-hitrac": "encode_pipeline.adapters.composition:hitrac_factory",
        }
        assert entry_points["helixweave.worker_policy"]["bundled"] == (
            "encode_pipeline.adapters.composition:BundledWorkerPolicy"
        )
        assert {
            "helixweave/__init__.py",
            "helixweave/sdk/__init__.py",
            "helixweave/testing/__init__.py",
            "encode_pipeline/__init__.py",
            "encode_pipeline/adapters/composition.py",
        }.issubset(names)
        assert "encode_pipeline/__main__.py" in names
        assert "encode_pipeline/cli/app.py" in names
        assert "encode_pipeline/cli/admin.py" in names
        assert "encode_pipeline/cli/local_platform.py" in names
        assert "encode_pipeline/cli/results_visibility_fixture.py" in names
        assert "encode_pipeline/cli/profiles/results_visibility/config.yaml" in names
        assert "encode_pipeline/cli/profiles/results_visibility/samples.tsv" in names
        assert "encode_pipeline/deployment/cli.py" in names
        assert "encode_pipeline/deployment/bundle_cli.py" in names
        assert "encode_pipeline/deployment/frontend.py" in names
        expected_deployment_resources = {
            "encode_pipeline/contracts/deployment/deployment-bundle-v1.schema.json",
            "encode_pipeline/contracts/deployment/deployment-state-v1.schema.json",
            *{
                f"encode_pipeline/deployment/templates/{path.name}"
                for path in (
                    REPO_ROOT / "src/encode_pipeline/deployment/templates"
                ).iterdir()
                if path.is_file() and path.name != "__init__.py"
            },
        }
        assert expected_deployment_resources.issubset(names)
        assert "encode_pipeline/platform/run_recovery.py" in names
        assert "encode_pipeline/services/run_recovery.py" in names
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
    assert (
        "helixweave-0.4.1/src/encode_pipeline/contracts/deployment/"
        "deployment-bundle-v1.schema.json"
    ) in names
    assert (
        "helixweave-0.4.1/src/encode_pipeline/deployment/templates/"
        "helixweave-api.service.in"
    ) in names
    assert (
        "helixweave-0.4.1/src/encode_pipeline/frontend_assets/asset-manifest.json"
    ) not in names
    assert "helixweave-0.4.1/src/helixweave_frontend_build.py" in names
    assert ("helixweave-0.4.1/scripts/bootstrap_helixweave_operator.py") in names
    with zipfile.ZipFile(
        distribution_root / "helixweave-0.4.1-py3-none-any.whl"
    ) as wheel_archive:
        wheel_names = wheel_archive.namelist()
    assert "helixweave_frontend_build.py" not in wheel_names
    assert not any(
        name.endswith("/helixweave_frontend_build.py") for name in wheel_names
    )
    assert not any(name.startswith("helixweave-0.4.1/test/") for name in names)


def test_sdist_contains_the_exact_encode_runtime_source_manifest(
    tmp_path: Path,
    release_sdist: Path,
) -> None:
    sdist = _snapshot_artifact(release_sdist, tmp_path / "artifact")
    expected = dict(
        EncodeReleaseArchive(
            create_default_workflow_registry(environ={}),
            project_root=REPO_ROOT,
        ).source_manifest()
    )
    # Runtime scripts must stay in the fingerprint closure when rule params change.
    assert {
        "scripts/aggregate_qc_summary.py",
        "scripts/assemble_qc_summary.py",
        "scripts/calc_analysis_template_metrics.py",
        "scripts/calc_cuttag_fragment_size.py",
        "scripts/calc_frip.py",
        "scripts/calc_nrf_pbc.py",
        "scripts/chipseq_idr_summary.py",
        "scripts/compute_consensus.py",
        "scripts/gtf_to_tss_bed.py",
        "scripts/idr_reproducibility_summary.py",
        "scripts/make_manifest.py",
        "scripts/mnase_qc_summary.py",
        "scripts/parse_cross_correlation.py",
        "scripts/make_cross_correlation_tagalign.py",
        "scripts/cross_correlation_spp_window.py",
        "scripts/write_cross_correlation_qc.py",
        "scripts/summarize_cross_correlation.py",
        "scripts/parse_dup_metrics.py",
        "scripts/pooled_qc_summary.py",
        "scripts/split_pseudoreps.py",
    } <= set(expected)
    # The shared QC package is imported directly by the scientific scripts.
    assert {
        "src/encode_pipeline/__init__.py",
        "src/encode_pipeline/qc/__init__.py",
        "src/encode_pipeline/qc/contract.py",
        "src/encode_pipeline/qc/histone.py",
        "src/encode_pipeline/qc/policy.py",
    } <= set(expected)

    with tarfile.open(sdist, "r:gz") as archive:
        files = {item.name: item for item in archive.getmembers() if item.isfile()}
        prefix = next(iter(files)).split("/", 1)[0]
        for relative, content in expected.items():
            name = f"{prefix}/{relative}"
            assert name in files
            extracted = archive.extractfile(files[name])
            assert extracted is not None
            assert extracted.read() == content
        source_members = {
            name.removeprefix(f"{prefix}/")
            for name in files
            if name.startswith(
                (
                    f"{prefix}/workflow/",
                    f"{prefix}/profiles/default/",
                    f"{prefix}/src/encode_pipeline/qc/",
                    f"{prefix}/src/encode_pipeline/config/",
                    f"{prefix}/src/encode_pipeline/samples/",
                )
            )
            or name
            in {
                f"{prefix}/docs/architecture/artifact-inventory.yaml",
                f"{prefix}/src/encode_pipeline/__init__.py",
                f"{prefix}/src/encode_pipeline/errors.py",
                f"{prefix}/pyproject.toml",
            }
            or (
                name.startswith(f"{prefix}/scripts/")
                and not name.endswith("bootstrap_helixweave_operator.py")
            )
        }
        assert source_members == set(expected)
        assert not any(
            forbidden in name
            for name in files
            for forbidden in (
                "node_modules/",
                "/.snakemake/",
                "/.conda/",
                "/.mamba/",
                "/results/",
                ".fastq",
                ".bam",
                ".sqlite",
            )
        )


def test_sdist_bootstrap_asset_is_self_contained_outside_a_checkout(
    tmp_path: Path,
    release_sdist: Path,
) -> None:
    sdist = _snapshot_artifact(release_sdist, tmp_path / "artifact")
    extracted = tmp_path / "extracted"
    with tarfile.open(sdist, "r:gz") as archive:
        archive.extractall(extracted, filter="data")
    release_root = extracted / "helixweave-0.4.1"
    host_root = tmp_path / "host"
    host_root.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    code = """
import importlib.util
import json
import os
from pathlib import Path
import sys

script = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location("helixweave_bootstrap_asset", script)
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)
backend = module.HostBootstrapBackend(
    root_prefix=Path(sys.argv[2]),
    owner_uid=os.getuid(),
    owner_gid=os.getgid(),
    command_runner=lambda _command: True,
    sudoers_validator=lambda _path: True,
)
result = backend.apply(operation="install", invoking_user="operator")
print(json.dumps({"count": result.installed_files, "identity": result.closure_identity}))
"""
    environment = {
        key: value
        for key, value in os.environ.items()
        if key not in {"PYTHONHOME", "PYTHONPATH"}
    }

    completed = subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            "-c",
            code,
            str(release_root / "scripts" / "bootstrap_helixweave_operator.py"),
            str(host_root),
        ],
        cwd=outside,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    receipt = json.loads(completed.stdout)
    assert receipt["count"] > 20
    assert receipt["identity"].startswith("sha256-")
    assert (host_root / "usr" / "libexec" / "helixweave-operator").is_file()


def test_extracted_wheel_supports_registry_and_openapi_outside_source_tree(
    tmp_path: Path,
    release_wheel: Path,
) -> None:
    wheel = _snapshot_artifact(release_wheel, tmp_path / "artifact")
    installed = tmp_path / "installed"
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(installed)
    outside = tmp_path / "outside"
    outside.mkdir()
    runtime = tmp_path / "runtime"
    code = """
import json
from pathlib import Path
from encode_pipeline.api.main import create_app
from encode_pipeline.cli.local_platform import build_parser, prepare_runtime, run_workflow_doctor
from encode_pipeline.services.defaults import create_default_workflow_registry
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider

runtime = Path(__import__("os").environ["RELEASE_RUNTIME_ROOT"])
args = build_parser().parse_args(["--results-visibility-demo", "--runtime-root", str(runtime)])
demo, inputs_path = prepare_runtime(args)
assert not (demo.project_root / "docs").exists()
registry = create_default_workflow_registry(project_root=demo.project_root, environ={})
checks = run_workflow_doctor(demo.project_root, environ={})
workflow_id = json.loads(inputs_path.read_text())["workflowId"]
assert workflow_id in {check.workflow_id for check in checks}
assert WorkflowBuildIdentityProvider(registry, project_root=demo.project_root).capture(workflow_id).is_success
import os
os.chdir(demo.project_root)
assert WorkflowBuildIdentityProvider(registry).capture_executable(workflow_id).is_success
metadata = registry.list_metadata()
assert [item.workflow_id for item in metadata] == [
    "encode-style-chipseq-cuttag-atac-mnase",
    "bulk-rnaseq",
    "hitrac-preprocess",
]
app = create_app(
    database_url=f"sqlite:///{runtime / 'platform.db'}",
    workspace_root=runtime / "workspaces",
)
try:
    schema = app.openapi()
    assert schema["info"]["title"] == "HelixWeave API"
    assert schema["info"]["version"] == "0.4.1"
    assert "/api/v1/workflows/" in schema["paths"]
finally:
    app.state.run_queue.close()
    app.state.persistence.close()
print(json.dumps([item.workflow_id for item in metadata]))
"""
    environment = {
        **os.environ,
        "PYTHONPATH": str(installed),
        "PYTHONNOUSERSITE": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
        "RELEASE_RUNTIME_ROOT": str(runtime),
    }
    completed = subprocess.run(
        [sys.executable, "-c", code],
        cwd=outside,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stderr
    assert json.loads(completed.stdout) == [
        "encode-style-chipseq-cuttag-atac-mnase",
        "bulk-rnaseq",
        "hitrac-preprocess",
    ]
