"""Black-box CLI checks with independent processes, SQLite and a private RQ worker."""

from contextlib import ExitStack, closing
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


@pytest.fixture(scope="module")
def scripts(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("cli-install")
    prefix = tmp / "venv"
    venv.EnvBuilder(with_pip=True, system_site_packages=True, symlinks=True).create(
        prefix
    )
    scripts = prefix / "bin"
    plugin = tmp / "plugin"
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
    import os, subprocess, sys, time
    sample = Path("input.fastq").read_bytes().splitlines()[0]
    if args.check and sample == b"@preflight":
        with Path("check.pids").open("a") as stream:
            print(os.getpid(), file=stream)
        while not Path("release").exists():
            time.sleep(0.05)
    if args.check and sample == b"@tree":
        descendant = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], start_new_session=True)
        Path("tree.pids").write_text(f"{os.getppid()} {os.getpid()} {descendant.pid}")
        Path("tree.started").touch()
        while not Path("release").exists():
            time.sleep(0.05)
        descendant.terminate()
        descendant.wait()
    if not args.check and sample == b"@hold":
        Path("executor.pid").write_text(str(os.getpid()))
        time.sleep(60)
    if not args.check:""",
        )
    )
    adapter = plugin / "src/fastq_qc_example/adapter.py"
    adapter.write_text(
        adapter.read_text().replace(
            "        issues = []",
            """
        import ctypes, subprocess, sys
        ctypes.CDLL(None).puts(b"QC library ready")
        subprocess.run([sys.executable, "-c", "import sys; print('probe banner'); print('probe path', file=sys.stderr)"], check=True)
        issues = []""",
            1,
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
        cwd=tmp,
        stdout=subprocess.DEVNULL,
    )
    return scripts


@pytest.fixture
def deployment(tmp_path, scripts, monkeypatch):
    db = tmp_path / "runs.db"
    monkeypatch.setenv("ENCODE_PIPELINE_DATABASE_URL", f"sqlite:///{db}")
    monkeypatch.setenv("ENCODE_PIPELINE_WORKSPACE_ROOT", str(tmp_path / "workspaces"))
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", "helixweave-fastq-qc-example")
    monkeypatch.setenv(
        "HELIXWEAVE_ALLOWED_EXECUTABLES", str(scripts / "fastq-qc-example")
    )
    monkeypatch.delenv("PYTHONPATH", raising=False)
    open_run_persistence().close()
    with closing(sqlite3.connect(db)) as sql:
        yield sql


def validate(tmp, scripts, sample, *, valid=True):
    samples = tmp / "samples.tsv"
    samples.write_text("sample_id\nlibrary\n")
    config = tmp / "config.json"
    config.write_text(
        json.dumps({"fastq": f"@{sample}\nACGT\n+\nIIII\n" if valid else ""})
    )
    result = subprocess.run(
        [
            scripts / "python",
            "-I",
            "-m",
            "encode_pipeline",
            "validate",
            "--workflow",
            "fastq-qc",
            "--config",
            config,
            "--samples",
            samples,
            "--json",
        ],
        cwd=tmp,
        capture_output=True,
        text=True,
    )
    assert (result.returncode == 0) is valid
    assert result.stderr == "" and len(result.stdout.splitlines()) == 1
    payload = json.loads(result.stdout)
    assert payload["ok"] is valid
    return payload["snapshot_id"]


def client(stack, tmp, scripts, snapshot):
    child = stack.enter_context(
        subprocess.Popen(
            [
                scripts / "python",
                "-I",
                "-m",
                "encode_pipeline",
                "run",
                "--snapshot",
                snapshot,
                "--tags",
                '{"batch":"test"}',
                "--wait",
                "--json",
            ],
            cwd=tmp,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    )
    stack.callback(child.terminate)
    return child


def current(sql, snapshot, status):
    row = sql.execute(
        "SELECT run_id FROM runs JOIN validated_input_snapshots ON run_id=consumed_run_id WHERE snapshot_id=? AND status=?",
        (snapshot, status),
    ).fetchone()
    return row[0] if row else None


def result(child, expected):
    stdout, stderr = child.communicate(timeout=45)
    assert len(stdout.splitlines()) == 1 and not stderr
    payload = json.loads(stdout)
    assert payload["status"] == expected and (child.returncode == 0) == (
        expected == "succeeded"
    )
    return payload


def assert_cli_error(child, code):
    stdout, stderr = child.communicate(timeout=10)
    assert child.returncode == 1 and not stderr
    assert json.loads(stdout) == {"ok": False, "issues": [{"code": code}]}


def wait_for_handlers(child):
    # Poll the installed --wait handler before signalling a newly exec'd CLI.
    def waiting():
        for line in Path(f"/proc/{child.pid}/status").read_text().splitlines():
            if line.startswith("SigCgt:"):
                return int(line.split()[1], 16) & (1 << (signal.SIGTERM - 1))

    until(waiting, child)


@pytest.mark.parametrize("sig", [signal.SIGTERM, signal.SIGINT])
def test_signal_cleans_open_preflight_and_json_streams(
    deployment, tmp_path, scripts, sig
):
    sql = deployment
    snapshot = validate(tmp_path, scripts, "preflight")
    with ExitStack() as live:
        original = client(live, tmp_path, scripts, snapshot)
        run_id = until(lambda: current(sql, snapshot, "validating"), original)
        pids = tmp_path / "workspaces" / run_id / "check.pids"
        until(pids.is_file, original)
        waiter = original
        if sig == signal.SIGINT:
            original.kill()
            assert original.wait(timeout=5) == -signal.SIGKILL
            waiter = client(live, tmp_path, scripts, snapshot)
            wait_for_handlers(waiter)
        waiter.send_signal(sig)
        assert result(waiter, "cancelled")["run_id"] == run_id
        with pytest.raises(ProcessLookupError):
            os.kill(int(pids.read_text()), 0)
        assert current(sql, snapshot, "cancelled") == run_id
        assert sql.execute(
            "SELECT count(*) FROM run_execution_assignments"
        ).fetchone() == (0,)


@pytest.mark.parametrize("valid", [True, False])
def test_validate_json_with_buffered_native_stdio(deployment, tmp_path, scripts, valid):
    assert bool(validate(tmp_path, scripts, "banner", valid=valid)) is valid


@pytest.mark.parametrize("sig", [signal.SIGTERM, signal.SIGKILL])
def test_preflight_helper_loss_with_live_descendants(
    deployment, tmp_path, scripts, sig
):
    from encode_pipeline.services.process_runner import _LinuxSubreaper

    sql = deployment
    snapshot = validate(tmp_path, scripts, "tree")
    # In the SIGKILL case the test owns cleanup of the orphaned fixture.
    with _LinuxSubreaper(strict=True) as adopter, ExitStack() as live:
        live.callback(adopter.terminate_adopted)
        cli = client(live, tmp_path, scripts, snapshot)
        run_id = until(lambda: current(sql, snapshot, "validating"), cli)
        workspace = tmp_path / "workspaces" / run_id
        live.callback((workspace / "release").touch)
        until((workspace / "tree.started").is_file, cli)
        helper, check, descendant = map(
            int, (workspace / "tree.pids").read_text().split()
        )
        assert (
            str(helper)
            in Path(f"/proc/{cli.pid}/task/{cli.pid}/children").read_text().split()
        )
        os.kill(helper, sig)

        if sig == signal.SIGTERM:
            assert result(cli, "cancelled")["run_id"] == run_id
            for pid in (check, descendant):
                with pytest.raises(ProcessLookupError):
                    os.kill(pid, 0)
            assert (
                result(client(live, tmp_path, scripts, snapshot), "cancelled")["run_id"]
                == run_id
            )
            assert current(sql, snapshot, "cancelled") == run_id
        else:
            assert_cli_error(cli, "CLI_PREFLIGHT_UNAVAILABLE")
            assert_cli_error(
                client(live, tmp_path, scripts, snapshot),
                "PREFLIGHT_CLEANUP_UNCONFIRMED",
            )
            assert current(sql, snapshot, "validating") == run_id
            for pid in (check, descendant):
                os.kill(pid, 0)
            # Even an external SQLite cancellation cannot attest to tree exit.
            from encode_pipeline.workers.runtime import open_worker_runtime

            with open_worker_runtime() as worker:
                worker.run_service.cancel_run(run_id)
            assert_cli_error(
                client(live, tmp_path, scripts, snapshot),
                "PREFLIGHT_CLEANUP_UNCONFIRMED",
            )
        assert sql.execute(
            "SELECT count(*) FROM run_execution_assignments"
        ).fetchone() == (0,)


@pytest.mark.platform_real_execution
def test_installed_workflow_cli_with_redis(deployment, tmp_path, scripts, monkeypatch):
    from redis import Redis
    from rq import Queue

    sql = deployment
    redis_server = os.environ.get("QC_TEST_REDIS_SERVER") or shutil.which(
        "redis-server"
    )
    assert redis_server, "Set QC_TEST_REDIS_SERVER to the redis-server executable"
    monkeypatch.setenv("QC_TEST_REDIS_SERVER", redis_server)
    queue_runtime = runpy.run_path(str(ROOT / "test/workers/legacy_runtime.py"))[
        "queue_runtime"
    ]
    with (
        queue_runtime(),
        Redis.from_url(os.environ["ENCODE_PIPELINE_REDIS_URL"]) as redis,
    ):
        for sample, expected in [("preflight", "succeeded"), ("hold", "cancelled")]:
            snapshot = validate(tmp_path, scripts, sample)
            with ExitStack() as live:
                cli = client(live, tmp_path, scripts, snapshot)
                clients = [cli]
                if sample == "preflight":
                    run_id = until(lambda: current(sql, snapshot, "validating"), cli)
                    workspace = tmp_path / "workspaces" / run_id
                    pids = workspace / "check.pids"
                    until(pids.is_file, cli)
                    cli.kill()
                    assert cli.wait(timeout=5) == -signal.SIGKILL
                    clients = [
                        client(live, tmp_path, scripts, snapshot) for _ in range(2)
                    ]
                    for child in clients:
                        wait_for_handlers(child)
                    assert current(sql, snapshot, "validating") == run_id
                    (workspace / "release").touch()
                run_id = until(lambda: current(sql, snapshot, "queued"), clients[0])
                jobs = Queue("encode-pipeline", connection=redis).job_ids
                assignments = sql.execute(
                    "SELECT job_id FROM run_execution_assignments WHERE run_id=?",
                    (run_id,),
                ).fetchall()
                assert len(jobs) == 1 and assignments == [(jobs[0],)]
                worker = live.enter_context(
                    subprocess.Popen(
                        [scripts / "encode-worker", "--burst"],
                        cwd=tmp_path,
                        stdout=subprocess.DEVNULL,
                    )
                )
                live.callback(worker.terminate)
                if expected == "cancelled":
                    pid_file = tmp_path / "workspaces" / run_id / "executor.pid"
                    until(pid_file.is_file, worker)
                    cli.terminate()
                for child in clients:
                    payload = result(child, expected)
                    print(json.dumps(payload))
                    assert payload["run_id"] == run_id
                assert worker.wait(timeout=45) == 0
                if expected == "succeeded":
                    assert len(pids.read_text().splitlines()) == 1
                    replay = result(client(live, tmp_path, scripts, snapshot), expected)
                    generations = replay["result_generations"]
                    assert (
                        generations["artifact_generation"]
                        == generations["qc_artifact_generation"]
                    )
                    assert generations["artifact_generation"].startswith("artifactgen-")
                    assert generations["qc_generation"].startswith("qcgen-")
                else:
                    with pytest.raises(ProcessLookupError):
                        os.kill(int(pid_file.read_text()), 0)
