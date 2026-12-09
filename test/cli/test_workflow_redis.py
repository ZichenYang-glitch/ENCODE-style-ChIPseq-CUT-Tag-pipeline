"""Installed CLI and RQ worker rehearsal using a private Redis Unix socket."""

from contextlib import ExitStack
import json
import os
from pathlib import Path
import runpy
import shutil
import signal
import sqlite3
import subprocess
import time
import venv

import pytest

from encode_pipeline.persistence.runtime import open_run_persistence


ROOT = Path(__file__).resolve().parents[2]


def until(probe, process):
    deadline = time.monotonic() + 45
    while time.monotonic() < deadline:
        value = probe()
        if value:
            return value
        assert process.poll() is None, process.communicate()
        time.sleep(0.05)
    pytest.fail("Timed out waiting for the CLI or worker")


@pytest.mark.platform_real_execution
def test_installed_workflow_cli_with_redis(tmp_path, monkeypatch):
    redis_server = os.environ.get("QC_TEST_REDIS_SERVER") or shutil.which(
        "redis-server"
    )
    assert redis_server, "Set QC_TEST_REDIS_SERVER to the redis-server executable"
    monkeypatch.setenv("QC_TEST_REDIS_SERVER", redis_server)
    prefix = tmp_path / "venv"
    venv.EnvBuilder(with_pip=True, system_site_packages=True, symlinks=True).create(
        prefix
    )
    scripts = prefix / "bin"
    # A private copy of the SDK example holds one execution open so we can
    # signal a live worker-owned command after the preflight has succeeded.
    plugin = tmp_path / "plugin"
    shutil.copytree(
        ROOT / "examples/plugins/fastq_qc_plugin",
        plugin,
        ignore=shutil.ignore_patterns("build", "*.egg-info", "__pycache__"),
    )
    runner = plugin / "src/fastq_qc_example/runner.py"
    runner.write_text(
        runner.read_text().replace(
            "    if not args.check:",
            """
    if not args.check and Path("input.fastq").read_bytes().startswith(b"@hold"):
        import os, time
        Path("executor.pid").write_text(str(os.getpid()))
        time.sleep(60)
    if not args.check:""",
        )
    )
    subprocess.run(
        [
            scripts / "python",
            "-I",
            "-m",
            "pip",
            "install",
            "--no-index",
            "--no-deps",
            "--ignore-installed",
            "--no-build-isolation",
            ROOT,
            plugin,
        ],
        check=True,
        cwd=tmp_path,
        stdout=subprocess.DEVNULL,
    )
    db = tmp_path / "runs.db"
    workspaces = tmp_path / "workspaces"
    for name, value in {
        "ENCODE_PIPELINE_DATABASE_URL": f"sqlite:///{db}",
        "ENCODE_PIPELINE_WORKSPACE_ROOT": str(workspaces),
        "HELIXWEAVE_ALLOWED_ADAPTERS": "helixweave-fastq-qc-example",
        "HELIXWEAVE_ALLOWED_EXECUTABLES": str(scripts / "fastq-qc-example"),
    }.items():
        monkeypatch.setenv(name, value)
    open_run_persistence().close()
    monkeypatch.delenv("PYTHONPATH", raising=False)
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample_id\nlibrary\n")
    config = tmp_path / "config.json"
    queue_runtime = runpy.run_path(str(ROOT / "test/sdk_wheels/runtime.py"))[
        "queue_runtime"
    ]
    with queue_runtime(), sqlite3.connect(db) as sql:
        for sample, expected in [("tiny", "succeeded"), ("hold", "cancelled")]:
            config.write_text(json.dumps({"fastq": f"@{sample}\nACGT\n+\nIIII\n"}))
            validation = subprocess.check_output(
                [
                    scripts / "helixweave",
                    "validate",
                    "--workflow",
                    "fastq-qc",
                    "--config",
                    config,
                    "--samples",
                    samples,
                    "--json",
                ],
                cwd=tmp_path,
                text=True,
            )
            print(validation.strip())
            snapshot_id = json.loads(validation)["snapshot_id"]
            command = [
                scripts / "helixweave",
                "run",
                "--snapshot",
                snapshot_id,
                "--wait",
                "--json",
            ]

            def queued():
                return sql.execute(
                    "SELECT run_id FROM runs JOIN validated_input_snapshots ON run_id=consumed_run_id WHERE snapshot_id=? AND status='queued'",
                    (snapshot_id,),
                ).fetchone()

            with ExitStack() as processes:
                cli = processes.enter_context(
                    subprocess.Popen(
                        command, cwd=tmp_path, stdout=subprocess.PIPE, text=True
                    )
                )
                processes.callback(cli.terminate)
                (run_id,) = until(queued, cli)
                worker = processes.enter_context(
                    subprocess.Popen(
                        [scripts / "encode-worker", "--burst"],
                        cwd=tmp_path,
                        stdout=subprocess.DEVNULL,
                    )
                )
                processes.callback(worker.terminate)
                if expected == "cancelled":
                    pid_file = workspaces / run_id / "executor.pid"
                    until(pid_file.is_file, worker)
                    cli.send_signal(signal.SIGTERM)
                output, _ = cli.communicate(timeout=45)
                print(output.strip())
                result = json.loads(output)
                assert result["run_id"] == run_id and result["status"] == expected
                assert (cli.returncode == 0) == (expected == "succeeded")
                assert worker.wait(timeout=45) == 0
            if expected == "cancelled":
                with pytest.raises(ProcessLookupError):
                    os.kill(int(pid_file.read_text()), 0)
            else:
                replay = json.loads(
                    subprocess.check_output(command, cwd=tmp_path, text=True)
                )
                assert replay["run_id"] == run_id
                generations = replay["result_generations"]
                assert (
                    generations["artifact_generation"]
                    == generations["qc_artifact_generation"]
                )
                assert generations["artifact_generation"].startswith("artifactgen-")
                assert generations["qc_generation"].startswith("qcgen-")
