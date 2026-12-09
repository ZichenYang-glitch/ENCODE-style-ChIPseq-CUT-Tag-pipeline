"""Local HTTP and queue processes used by the installed-wheel rehearsal."""

from contextlib import contextmanager
from pathlib import Path
import os
import secrets
import socket
import subprocess
import sys
import tempfile
import threading
import time
from unittest.mock import patch

import httpx
import uvicorn
from redis import Redis
from redis.exceptions import ConnectionError as RedisConnectionError
from rq import SimpleWorker
from rq.serializers import JSONSerializer

from encode_pipeline.api.main import create_app
from encode_pipeline.workers.rq_queue import create_rq_queue
from encode_pipeline.workers.settings import load_worker_settings


@contextmanager
def queue_runtime():
    executable = os.environ.get("QC_TEST_REDIS_SERVER")
    if executable is None:
        from fakeredis import FakeRedis

        # RQ reads CLIENT LIST addr; fakeredis omits it on local clients.
        class LocalRedis(FakeRedis):
            def client_list(self, *args, **kwargs):
                clients = super().client_list(*args, **kwargs)
                return [{"addr": "127.0.0.1:0", **client} for client in clients]

        connection = LocalRedis()
        with patch(
            "encode_pipeline.workers.rq_queue.create_api_redis_connection",
            return_value=connection,
        ):

            def drain():
                queue = create_rq_queue(load_worker_settings(), connection=connection)
                SimpleWorker(
                    [queue], connection=connection, serializer=JSONSerializer
                ).work(burst=True)

            yield drain
        connection.close()
        return

    # AF_UNIX has a short path limit even when the checkout has a long path.
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="qc-redis-") as directory:
        sock = Path(directory) / "queue.sock"
        command = [
            executable,
            "--port",
            "0",
            "--unixsocket",
            str(sock),
            "--unixsocketperm",
            "700",
            "--save",
            "",
            "--appendonly",
            "no",
            "--dir",
            directory,
        ]
        process = subprocess.Popen(command, stdout=subprocess.DEVNULL)
        try:
            with (
                patch.dict(os.environ, ENCODE_PIPELINE_REDIS_URL="unix://" + str(sock)),
                Redis(unix_socket_path=str(sock)) as connection,
            ):
                deadline = time.monotonic() + 10
                while True:
                    try:
                        if connection.ping():
                            break
                    except RedisConnectionError:
                        if process.poll() is not None or time.monotonic() >= deadline:
                            raise
                    time.sleep(0.05)

                def drain():
                    subprocess.run(
                        [
                            sys.executable,
                            "-I",
                            "-m",
                            "encode_pipeline.workers.cli",
                            "--burst",
                        ],
                        check=True,
                        timeout=60,
                    )

                yield drain
        finally:
            process.terminate()
            process.wait(timeout=10)


@contextmanager
def http_api(password, *, bootstrap=False):
    app = create_app()
    if bootstrap:
        app.state.account_administration_service.bootstrap_initial_administrator(
            "qc-admin", password
        )
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        host, port = sock.getsockname()
        server = uvicorn.Server(
            uvicorn.Config(app, log_level="error", access_log=False)
        )
        thread = threading.Thread(target=server.run, kwargs={"sockets": [sock]})
        thread.start()
        try:
            deadline = time.monotonic() + 15
            while not server.started:
                if not thread.is_alive() or time.monotonic() >= deadline:
                    raise RuntimeError("HTTP API did not start")
                time.sleep(0.02)
            with httpx.Client(
                base_url=f"http://{host}:{port}/api/v1/", trust_env=False, timeout=15
            ) as client:
                response = client.post(
                    "auth/login", json={"username": "qc-admin", "password": password}
                )
                assert response.status_code == 200, response.text
                client.headers["X-CSRF-Token"] = client.cookies["helixweave_csrf"]
                yield client
        finally:
            server.should_exit = True
            thread.join(timeout=15)
            assert not thread.is_alive()


def password():
    return secrets.token_urlsafe(32)


def await_status(client, run_id, status):
    deadline = time.monotonic() + 15
    while True:
        response = client.get(f"runs/{run_id}")
        assert response.status_code == 200, response.text
        actual = response.json()["run"]["status"]
        if actual == status:
            return
        if (
            actual in {"succeeded", "failed", "cancelled"}
            or time.monotonic() >= deadline
        ):
            events = client.get(f"runs/{run_id}/events").json()["events"]
            raise AssertionError(
                (status, actual, [e["event_type"] for e in events], events[-1])
            )
        time.sleep(0.04)
