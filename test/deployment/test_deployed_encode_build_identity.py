"""ENCODE environment provenance through API validation, consumption and worker startup."""

import hashlib
import json
from pathlib import Path


from encode_pipeline.deployment.frontend import create_app as create_deployed_app
from encode_pipeline.frontend_assets import load_frontend_asset_directory
from encode_pipeline.persistence import open_run_persistence
from encode_pipeline.workers.runtime import open_worker_runtime
from encode_runner_fixture import write_runner_prefix


ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = "encode-style-chipseq-cuttag-atac-mnase"


def test_deployed_api_and_reopened_worker_capture_the_admitted_runtime(
    tmp_path, monkeypatch, frontend_release_dir
):
    deployment = "sha256-" + "c" * 64
    root = (
        tmp_path / "runtimes/encode" / deployment / "payload/contracts/encode-runtime"
    )
    source = root / "src/encode_pipeline/__init__.py"
    source.parent.mkdir(parents=True)
    source.write_text('__version__ = "9.1.2"\n')
    (root / "workflow").mkdir()
    (root / "workflow/Snakefile").touch()
    (root / "profiles/default").mkdir(parents=True)
    (root / "scripts").mkdir()
    runner = tmp_path / "scientific/encode" / deployment / "runner"
    lock = (ROOT / "workflow/envs/runner.lock").read_bytes()
    write_runner_prefix(runner, lock)
    revision = "sha256-" + "d" * 64
    index = {
        "schema_version": "helixweave-encode-runtime-package-index-v1",
        "workflow_build_identity": revision,
        "environments": [
            {
                "environment_path": "workflow/envs/runner.yml",
                "lock_path": "workflow/envs/runner.lock",
                "lock_sha256": hashlib.sha256(lock).hexdigest(),
                "packages": [
                    line
                    for line in lock.decode().splitlines()
                    if line.startswith("https://")
                ],
            }
        ],
    }
    (root / "package-index.json").write_text(json.dumps(index))
    monkeypatch.setenv("HELIXWEAVE_ENCODE_RUNTIME_ROOT", str(root))
    monkeypatch.setenv("HELIXWEAVE_ENCODE_RUNNER_ROOT", str(runner))
    monkeypatch.setenv(
        "HELIXWEAVE_ENCODE_CONDA_PREFIX", str(runner.parent / "conda-envs")
    )
    monkeypatch.setenv("PATH", str(tmp_path / "no-path-runner"))
    database = f"sqlite:///{tmp_path / 'platform.db'}"
    open_run_persistence(database).close()
    assets = load_frontend_asset_directory(frontend_release_dir)
    app = create_deployed_app(
        database_url=database,
        verified_assets=assets,
        api_contract_sha256=assets.manifest.api_contract_sha256,
    )
    try:
        api = app.state.build_identity_provider.capture_executable(WORKFLOW).value
        with open_worker_runtime(app.state.worker_settings) as runtime:
            worker = runtime.build_identity_provider.capture_executable(WORKFLOW).value
        assert api.matches(worker)
        assert api.adapter_version != "9.1.2"
        assert api.upstream_release == f"9.1.2@{revision}"
        assert api.upstream_commit is None
        assert api.engine_version == "8.30.0"
        assert api.conda_lock_id == "sha256:" + hashlib.sha256(lock).hexdigest()
        (root / "package-index.json").unlink()
        assert app.state.build_identity_provider.capture_executable(WORKFLOW).is_failure
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()
