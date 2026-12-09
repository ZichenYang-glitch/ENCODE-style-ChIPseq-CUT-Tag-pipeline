"""Keep the local preflight alive across client disconnects.

The helper inherits the exclusive snapshot lock before it can claim VALIDATING.
SQLite still arbitrates the transition against API clients. A second CLI can
follow progress and request cancellation using just the database and snapshot.
"""

from contextlib import ExitStack, contextmanager
import fcntl
import os
from pathlib import Path
import signal
import stat
import subprocess
import sys
import threading

from sqlalchemy.exc import OperationalError

from encode_pipeline.cli.workflow import InputError
from encode_pipeline.persistence.runtime import DATABASE_URL_ENV
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services.process_runner import (
    ProcessRunnerCleanupError,
    _LinuxSubreaper,
)
from encode_pipeline.services.run_repositories import ConcurrentRunUpdateError
from encode_pipeline.workers.runtime import open_worker_runtime
from encode_pipeline.workers.settings import WORKSPACE_ROOT_ENV


_STAGE = "cli_preflight"


class _PreflightCancelled(BaseException):
    """Unwind the ProcessRunner cleanup scope before releasing the lock."""


def needs_preflight(record):
    return record.status is RunStatus.CREATED or (
        record.status is RunStatus.VALIDATING and record.current_stage == _STAGE
    )


def lock_path(runtime, snapshot_id):
    # snapshot_id has already been admitted by ValidatedRunCreationService.
    database = Path(runtime.persistence.engine.url.database)
    return database.with_name(
        f".helixweave-{database.stat().st_ino}-{snapshot_id}.preflight"
    )


def _open_lock(path, flags):
    fd = os.open(path, flags | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600)
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode) or info.st_nlink > 1:
        os.close(fd)
        raise InputError("CLI_PREFLIGHT_UNAVAILABLE")
    return fd


def launch(runtime, run_id, path):
    fd = _open_lock(path, os.O_CREAT | os.O_RDWR)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return None
        # The previous owner may have finished since the caller read its record.
        if not needs_preflight(runtime.run_service.get_run(run_id)):
            return None
        if os.pread(fd, 1, 0):
            raise InputError("PREFLIGHT_CLEANUP_UNCONFIRMED")
        return _spawn(runtime.settings, run_id, fd)
    finally:
        os.close(fd)


def _spawn(settings, run_id, fd):
    env = {
        **os.environ,
        DATABASE_URL_ENV: settings.database_url,
        WORKSPACE_ROOT_ENV: str(settings.workspace_root),
    }
    return subprocess.Popen(
        [sys.executable, "-I", "-m", __name__, run_id, str(fd)],
        env=env,
        pass_fds=(fd,),
        start_new_session=True,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )


def finish(path):
    """Join even another client's helper before reporting a terminal result."""
    try:
        fd = _open_lock(path, os.O_RDONLY)
    except FileNotFoundError:
        return
    try:
        fcntl.flock(fd, fcntl.LOCK_SH)
        if os.read(fd, 1):
            raise InputError("PREFLIGHT_CLEANUP_UNCONFIRMED")
        # Called after the run has left preflight.
        path.unlink(missing_ok=True)
    finally:
        os.close(fd)


@contextmanager
def _interrupt_on_cancel(service, run_id, terminating):
    stopped = threading.Event()

    def interrupt(signum, frame):
        raise _PreflightCancelled

    def monitor():
        while not stopped.wait(0.25):
            try:
                cancelled = (
                    terminating()
                    or service.get_run(run_id).status is RunStatus.CANCELLED
                )
            except OperationalError:
                continue  # Retry a transient SQLite read while the owner is live.
            if cancelled:
                signal.pthread_kill(main_thread, signal.SIGUSR1)
                return

    main_thread = threading.get_ident()
    previous = signal.signal(signal.SIGUSR1, interrupt)
    watcher = threading.Thread(target=monitor)
    try:
        watcher.start()
        yield
    finally:
        # A signal already sent by the watcher can arrive during teardown.
        signal.signal(signal.SIGUSR1, signal.SIG_IGN)
        stopped.set()
        watcher.join()
        signal.signal(signal.SIGUSR1, previous)


def _execute(runtime, run_id, terminating):
    service = runtime.run_service
    record = service.get_run(run_id)
    if record.status is RunStatus.CREATED:
        try:
            service.transition_run(
                run_id,
                RunStatus.VALIDATING,
                stage=_STAGE,
                message="Local CLI preflight started.",
            )
        except (ConcurrentRunUpdateError, ValueError):
            return  # An API preflight or a cancellation won the SQLite CAS.
    elif not needs_preflight(record):
        return

    with _interrupt_on_cancel(service, run_id, terminating):
        runtime.preflight_service.run_preflight(run_id)


def _run_helper(run_id, fd, settings=None):
    terminating = False

    def request_stop(signum, frame):
        nonlocal terminating
        terminating = True

    with ExitStack() as stack:
        previous = signal.signal(signal.SIGTERM, request_stop)
        stack.callback(signal.signal, signal.SIGTERM, previous)
        tree = stack.enter_context(_LinuxSubreaper(strict=True))
        # A released flock only proves its owner exited. Arm the marker before
        # loading plugins and clear it only after the cleanup scope closes.
        os.pwrite(fd, b"!", 0)
        interrupted = False
        try:
            runtime = stack.enter_context(open_worker_runtime(settings))
            _execute(runtime, run_id, lambda: terminating)
        except _PreflightCancelled:
            interrupted = True
        finally:
            # Adapter hooks can spawn children outside the ProcessRunner scope.
            if not tree.terminate_adopted():
                raise ProcessRunnerCleanupError("Preflight descendants did not stop.")
        if (
            interrupted
            and terminating
            and runtime.run_service.get_run(run_id).status is RunStatus.VALIDATING
        ):
            runtime.run_service.cancel_run(
                run_id, reason="Local preflight helper stopped."
            )
    os.ftruncate(fd, 0)


if __name__ == "__main__":
    lock_fd = int(sys.argv[2])
    os.set_inheritable(lock_fd, False)
    _run_helper(sys.argv[1], lock_fd)
