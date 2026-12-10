"""Installed distributions used by the lab host operator."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import zipfile

from encode_pipeline.deployment.encode_release_archive import EncodeReleaseArchive
from encode_pipeline.frontend_assets import load_frontend_asset_directory
from encode_pipeline.services.defaults import create_default_workflow_registry
from test_release_distribution import (
    REPO_ROOT,
    _snapshot_artifact,
    release_sdist as release_sdist,
)
from test_deployment_frontend_distribution import (
    REPOSITORY_ROOT,
    frontend_distributions as frontend_distributions,
)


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


def test_extracted_wheel_serves_frontend_and_api_without_node_or_checkout(
    frontend_release_dir: Path,
    tmp_path: Path,
    frontend_distributions: tuple[Path, Path],
) -> None:
    wheel, _sdist = frontend_distributions
    installed = tmp_path / "installed"
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(installed)
    outside = tmp_path / "outside"
    outside.mkdir()
    runtime = (
        tmp_path
        / "runtimes"
        / "encode"
        / ("sha256-" + "a" * 64)
        / "payload"
        / "contracts"
        / "encode-runtime"
    )
    shutil.copytree(REPOSITORY_ROOT / "workflow", runtime / "workflow")
    shutil.copytree(
        REPOSITORY_ROOT / "profiles" / "default",
        runtime / "profiles" / "default",
    )
    shutil.copytree(REPOSITORY_ROOT / "scripts", runtime / "scripts")
    (runtime / "docs" / "architecture").mkdir(parents=True)
    shutil.copy2(
        REPOSITORY_ROOT / "docs" / "architecture" / "artifact-inventory.yaml",
        runtime / "docs" / "architecture" / "artifact-inventory.yaml",
    )
    state_root = tmp_path / "state"
    state_root.mkdir()
    database = state_root / "platform.db"
    from encode_pipeline.persistence.runtime import open_run_persistence

    prepared = open_run_persistence(f"sqlite:///{database}")
    prepared.close()
    code = f"""
import asyncio
import json
import os
from pathlib import Path
import sys

import httpx

repository = Path({str(REPOSITORY_ROOT)!r}).resolve()
installed = Path({str(installed)!r}).resolve()
checkout_entries = {{repository, repository / "src"}}
sys.path[:] = [
    str(installed),
    *[
        item
        for item in sys.path
        if item and Path(item).resolve() not in checkout_entries
    ],
]

import encode_pipeline
import encode_pipeline.api.main as api_main
from encode_pipeline.deployment.frontend import create_app
from encode_pipeline.frontend_assets import load_packaged_frontend_assets
from encode_pipeline.persistence.authentication import (
    SqlAlchemyAuthenticationRepository,
)
from encode_pipeline.persistence.database import (
    create_database_engine,
    create_session_factory,
)
from encode_pipeline.services.authentication_service import (
    AccountAdministrationService,
)

assert Path(encode_pipeline.__file__).resolve().is_relative_to(installed)
assert Path(api_main.__file__).resolve().is_relative_to(installed)
assets = load_packaged_frontend_assets()
engine = create_database_engine(os.environ["ENCODE_PIPELINE_DATABASE_URL"])
try:
    AccountAdministrationService(
        repository=SqlAlchemyAuthenticationRepository(create_session_factory(engine))
    ).bootstrap_initial_administrator(
        "packaging-admin",
        "packaging admin password",
    )
finally:
    engine.dispose()
app = create_app()

async def verify():
    transport = httpx.ASGITransport(app=app)
    async with httpx.AsyncClient(
        transport=transport,
        base_url="http://helixweave.invalid",
    ) as client:
        index = await client.get("/", headers={{"accept": "text/html"}})
        javascript_path = next(
            path for path in sorted(assets.content) if path.endswith(".js")
        )
        script = await client.get("/" + javascript_path)
        login = await client.post(
            "/api/v1/auth/login",
            json={{
                "username": "packaging-admin",
                "password": "packaging admin password",
            }},
        )
        assert login.status_code == 200
        api = await client.get(
            "/api/v1/workflows/encode-style-chipseq-cuttag-atac-mnase/schema",
            headers={{"accept": "application/json"}},
        )
    assert index.status_code == script.status_code == api.status_code == 200
    assert index.content == assets.content["index.html"]
    assert script.content == assets.content[javascript_path]
    assert api.json()["workflow_id"] == "encode-style-chipseq-cuttag-atac-mnase"
    assert api.json()["schema"]["schema_version"]

try:
    asyncio.run(verify())
finally:
    app.state.run_queue.close()
    app.state.persistence.close()

print(json.dumps({{
    "api_status": 200,
    "frontend_identity": assets.manifest.identity,
}}, sort_keys=True))
"""
    environment = {
        "ENCODE_PIPELINE_DATABASE_URL": f"sqlite:///{database}",
        "ENCODE_PIPELINE_REDIS_URL": "redis://127.0.0.1:1/15",
        "ENCODE_PIPELINE_WORKSPACE_ROOT": str(state_root / "workspaces"),
        "HELIXWEAVE_ACTIVE_API_CONTRACT_SHA256": (
            load_frontend_asset_directory(
                frontend_release_dir
            ).manifest.api_contract_sha256
        ),
        "HELIXWEAVE_ENCODE_RUNTIME_ROOT": str(runtime),
        "PATH": "/node-and-npm-are-intentionally-unavailable",
        "PYTHONNOUSERSITE": "1",
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    completed = subprocess.run(
        [sys.executable, "-I", "-c", code],
        cwd=outside,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
        timeout=30,
    )

    assert completed.returncode == 0, completed.stderr
    receipt = json.loads(completed.stdout)
    assert receipt == {
        "api_status": 200,
        "frontend_identity": load_frontend_asset_directory(
            frontend_release_dir
        ).manifest.identity,
    }
