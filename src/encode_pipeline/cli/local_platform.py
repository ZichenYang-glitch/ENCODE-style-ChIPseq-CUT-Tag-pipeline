#!/usr/bin/env python3
"""Run the durable HelixWeave local stack as one supervised foreground process."""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from enum import Enum
import importlib
import json
import logging
import os
from pathlib import Path
import platform
import re
import signal
import shutil
import socket
import subprocess
import sys
import time
from urllib.parse import urlparse
from urllib.request import ProxyHandler, build_opener

from encode_pipeline.cli import SOURCE_CHECKOUT_ROOT

REPOSITORY_ROOT = SOURCE_CHECKOUT_ROOT or Path.cwd()
DEFAULT_RUNTIME_ROOT = REPOSITORY_ROOT / ".local" / "platform-demo"
RESULTS_VISIBILITY_RUNTIME_ROOT = REPOSITORY_ROOT / ".local" / "results-visibility-demo"
RESULTS_VISIBILITY_WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"
DEFAULT_QUEUE_NAME = "encode-pipeline-demo"
RESULTS_VISIBILITY_QUEUE_NAME = "encode-pipeline-results-demo"
# Keep in step with workflow/envs/{runner,ci-fast}.yml.
SUPPORTED_PYTHON = ">=3.10,<3.13"
SUPPORTED_SNAKEMAKE = ">=8.0,<9"
MINIMUM_REDIS_MAJOR = 7
MINIMUM_NODE_MAJOR = 22
RUNTIME_IMPORTS = (
    "fastapi",
    "sqlalchemy",
    "alembic",
    "redis",
    "rq",
    "uvicorn",
)


@dataclass(frozen=True)
class EnvironmentCheck:
    name: str
    version: str


@dataclass(frozen=True)
class WorkflowCheck:
    workflow_id: str
    name: str
    authoring: str
    execution: str
    reason_code: str


class RecoveryDoctorStatus(str, Enum):
    READY = "ready"
    ATTENTION_REQUIRED = "attention_required"
    NOT_CONFIGURED = "not_configured"
    UNAVAILABLE = "unavailable"


@dataclass(frozen=True)
class RecoveryDoctorCounts:
    runs_examined: int = 0
    database_gaps: int = 0
    queue_gaps: int = 0
    callback_gaps: int = 0
    result_indexing_gaps: int = 0
    cleanup_gaps: int = 0

    def __post_init__(self) -> None:
        for name in (
            "runs_examined",
            "database_gaps",
            "queue_gaps",
            "callback_gaps",
            "result_indexing_gaps",
            "cleanup_gaps",
        ):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError("run recovery doctor counts must be nonnegative")


@dataclass(frozen=True)
class RecoveryDoctorCheck:
    status: RecoveryDoctorStatus
    reason_code: str
    counts: RecoveryDoctorCounts

    def __post_init__(self) -> None:
        if not isinstance(self.status, RecoveryDoctorStatus):
            raise ValueError("run recovery doctor status is invalid")
        if not isinstance(self.reason_code, str) or not self.reason_code:
            raise ValueError("run recovery doctor reason_code is invalid")
        if not isinstance(self.counts, RecoveryDoctorCounts):
            raise ValueError("run recovery doctor counts are invalid")


@dataclass(frozen=True)
class RuntimeConfig:
    project_root: Path
    frontend_root: Path
    runtime_root: Path
    redis_url: str
    queue_name: str
    api_host: str
    api_port: int
    frontend_host: str
    frontend_port: int
    readiness_timeout: float

    @property
    def database_url(self) -> str:
        return f"sqlite:///{self.runtime_root / 'platform.db'}"

    @property
    def workspace_root(self) -> Path:
        return self.runtime_root / "workspaces"


@dataclass
class ManagedProcess:
    name: str
    process: subprocess.Popen[str]
    log_handle: object


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="helixweave",
        description=(
            "Start the HelixWeave local stack: Redis, FastAPI, one RQ worker, "
            "and the React frontend."
        ),
        epilog=(
            "Deployment commands: install, status, doctor, verify, upgrade, "
            "rollback, and bundle. Run `helixweave bundle --help` to build "
            "offline deployment transports. Run `helixweave catalog --help` "
            "to preview catalog classification changes."
        ),
    )
    parser.add_argument("--project-root", type=Path)
    parser.add_argument(
        "--frontend-root", type=Path, default=REPOSITORY_ROOT / "frontend"
    )
    parser.add_argument(
        "--runtime-root",
        type=Path,
    )
    parser.add_argument(
        "--results-visibility-demo",
        "--input-authoring-demo",
        dest="results_visibility_demo",
        action="store_true",
        help=(
            "Use the deterministic input-authoring, QC, artifact, and download "
            "demonstration project."
        ),
    )
    parser.add_argument("--redis-url", default="redis://127.0.0.1:6379/0")
    parser.add_argument("--queue-name")
    parser.add_argument("--api-host", default="127.0.0.1")
    parser.add_argument("--api-port", type=int, default=8000)
    parser.add_argument("--frontend-host", default="127.0.0.1")
    parser.add_argument("--frontend-port", type=int, default=5173)
    parser.add_argument("--readiness-timeout", type=float, default=60.0)
    parser.add_argument(
        "--doctor",
        action="store_true",
        help="Check the complete local runtime toolchain without starting services.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit the doctor report as compact, machine-readable JSON.",
    )
    parser.add_argument(
        "--cleanup-service-pids",
        type=Path,
        help=argparse.SUPPRESS,
    )
    return parser


def _import_runtime_dependency(module: str) -> None:
    importlib.import_module(module)


def _read_tool_version(executable: str, arguments: Sequence[str]) -> str:
    if shutil.which(executable) is None:
        raise RuntimeError(f"{executable} is unavailable on PATH")
    try:
        completed = subprocess.run(
            [executable, *arguments],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        raise RuntimeError(
            f"{executable} could not report a version within five seconds"
        ) from None
    if completed.returncode != 0:
        raise RuntimeError(f"{executable} could not report a version")
    return f"{completed.stdout}\n{completed.stderr}".strip()


def _parse_version(
    output: str,
    pattern: str,
    *,
    requirement: str,
) -> tuple[int, ...]:
    match = re.search(pattern, output)
    if match is None:
        raise RuntimeError(f"{requirement}; the installed version is unsupported")
    return tuple(int(part) for part in match.groups())


def _read_reachable_redis_version(redis_url: str) -> tuple[int, ...]:
    """Read a bounded server version without exposing connection details."""
    from redis import Redis

    connection = None
    try:
        connection = Redis.from_url(
            redis_url,
            socket_connect_timeout=0.5,
            socket_timeout=0.5,
        )
        server_info = connection.info(section="server")
        if not isinstance(server_info, Mapping):
            raise ValueError("Redis server information is invalid")
        raw_version = server_info.get("redis_version")
        if not isinstance(raw_version, str):
            raise ValueError("Redis server version is invalid")
        redis_version = _parse_version(
            raw_version,
            r"^(\d+)\.(\d+)\.(\d+)",
            requirement="Redis server 7.x is required",
        )
    except Exception:
        raise RuntimeError(
            "the configured Redis server version is unavailable"
        ) from None
    finally:
        if connection is not None:
            try:
                connection.close()
            except Exception:
                pass
    return redis_version


def _automatic_redis_start_target(redis_url: str) -> tuple[str, int] | None:
    """Return the bounded local endpoint the supervisor may create."""
    try:
        parsed = urlparse(redis_url)
        parsed_port = parsed.port
    except (TypeError, ValueError):
        return None
    port = 6379 if parsed_port is None else parsed_port
    if (
        parsed.scheme != "redis"
        or parsed.hostname not in {"127.0.0.1", "localhost"}
        or not 1 <= port <= 65535
        or parsed.password
        or parsed.username
        or parsed.path not in {"", "/", "/0"}
        or parsed.query
        or parsed.fragment
    ):
        return None
    return parsed.hostname, port


def _compatible_version(name: str, reported: str, requirement: str) -> str:
    try:
        from packaging.specifiers import SpecifierSet
        from packaging.version import InvalidVersion, Version
    except ImportError:
        raise RuntimeError(
            "Python package packaging is unavailable. "
            "Install HelixWeave with its dependencies."
        ) from None

    try:
        version = Version(reported)
    except InvalidVersion:
        raise RuntimeError(
            f"{name} {requirement} is required (unrecognized version)"
        ) from None
    if not SpecifierSet(requirement).contains(version, prereleases=False):
        raise RuntimeError(f"{name} {requirement} is required (found {version})")
    return str(version)


def run_environment_doctor(
    frontend_root: Path,
    *,
    redis_url: str = "redis://127.0.0.1:6379/0",
) -> tuple[EnvironmentCheck, ...]:
    """Verify the local toolchain before any port, directory, or process mutation."""
    python_version = _compatible_version(
        "Python", platform.python_version(), SUPPORTED_PYTHON
    )

    for module in RUNTIME_IMPORTS:
        try:
            _import_runtime_dependency(module)
        except Exception:
            raise RuntimeError(
                f"Python package {module} is unavailable; install the project "
                "with the api extra in the locked local environment"
            ) from None

    snakemake_output = _read_tool_version("snakemake", ("--version",))
    snakemake_version = _compatible_version(
        "Snakemake", snakemake_output.strip(), SUPPORTED_SNAKEMAKE
    )

    try:
        redis_version = _read_reachable_redis_version(redis_url)
    except RuntimeError:
        automatic_target = _automatic_redis_start_target(redis_url)
        if automatic_target is None or not _port_available(*automatic_target):
            raise RuntimeError(
                "the configured Redis server version is unavailable"
            ) from None
        if shutil.which("redis-server") is None:
            raise RuntimeError("redis-server is unavailable on PATH") from None
        redis_output = _read_tool_version("redis-server", ("--version",))
        redis_version = _parse_version(
            redis_output,
            r"\bv=(\d+)\.(\d+)\.(\d+)\b",
            requirement="Redis server 7.x is required",
        )
    if redis_version[0] < MINIMUM_REDIS_MAJOR:
        raise RuntimeError(
            "Redis server 7.x is required; install Redis 7 or newer in the "
            "project environment"
        )

    node_output = _read_tool_version("node", ("--version",))
    node_version = _parse_version(
        node_output,
        r"\bv(\d+)\.(\d+)\.(\d+)\b",
        requirement="Node.js 22 or newer is required",
    )
    if node_version[0] < MINIMUM_NODE_MAJOR:
        raise RuntimeError("Node.js 22 or newer is required")

    npm_output = _read_tool_version("npm", ("--version",))
    npm_version = _parse_version(
        npm_output,
        r"\b(\d+)\.(\d+)\.(\d+)\b",
        requirement="npm is required",
    )

    normalized_frontend = frontend_root.expanduser().resolve()
    required_frontend_paths = (
        normalized_frontend / "package-lock.json",
        normalized_frontend / "node_modules" / ".bin" / "vite",
    )
    if not all(path.is_file() for path in required_frontend_paths):
        raise RuntimeError(
            "Frontend dependencies are unavailable; run npm ci in the frontend directory"
        )

    return (
        EnvironmentCheck("Python", python_version),
        EnvironmentCheck("Python packages", "available"),
        EnvironmentCheck("Snakemake", snakemake_version),
        EnvironmentCheck("Redis server", ".".join(str(part) for part in redis_version)),
        EnvironmentCheck("Node.js", ".".join(str(part) for part in node_version)),
        EnvironmentCheck("npm", ".".join(str(part) for part in npm_version)),
        EnvironmentCheck("Frontend dependencies", "available"),
    )


def run_workflow_doctor(
    project_root: Path | None = None,
    *,
    environ: Mapping[str, str] | None = None,
) -> tuple[WorkflowCheck, ...]:
    """Report registered workflows, checking the entrypoint of an explicit project."""
    from encode_pipeline.services.defaults import create_default_workflow_registry
    from encode_pipeline.services.workflow_info import WorkflowInfoService

    try:
        if (
            project_root is not None
            and not (project_root.expanduser() / "workflow" / "Snakefile").is_file()
        ):
            raise ValueError("workflow entrypoint missing")
        registry = create_default_workflow_registry(
            project_root=project_root,
            environ=os.environ if environ is None else environ,
        )
        registered = {metadata.workflow_id for metadata in registry.list_metadata()}
        descriptors = WorkflowInfoService(registry).list_descriptors()
        if (
            not registered
            or len(descriptors) != len(registered)
            or {item.metadata.workflow_id for item in descriptors} != registered
        ):
            raise ValueError("incomplete workflow descriptors")
        return tuple(
            WorkflowCheck(
                workflow_id=descriptor.metadata.workflow_id,
                name=descriptor.metadata.name,
                authoring=descriptor.availability.authoring,
                execution=descriptor.availability.execution,
                reason_code=descriptor.availability.reason_code,
            )
            for descriptor in descriptors
        )
    except Exception:
        raise RuntimeError("workflow product information is unavailable") from None


def run_recovery_doctor(
    *,
    database_url: str,
    redis_url: str,
    queue_name: str,
) -> RecoveryDoctorCheck:
    """Return aggregate recovery visibility without creating runtime state."""
    from sqlalchemy.engine import make_url

    from redis.connection import parse_url

    from encode_pipeline.cli.admin import (
        _RunRecoveryDatabaseUnavailable,
        _open_run_recovery,
    )
    from encode_pipeline.persistence.runtime import resolve_database_url
    from encode_pipeline.services.run_queue import RunQueueError

    empty = RecoveryDoctorCounts()
    try:
        resolved_url = resolve_database_url(database_url)
        database_path = Path(str(make_url(resolved_url).database))
    except Exception:
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_DATABASE_UNAVAILABLE",
            empty,
        )
    if not database_path.is_file():
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.NOT_CONFIGURED,
            "RUN_RECOVERY_DATABASE_NOT_CONFIGURED",
            empty,
        )
    try:
        parse_url(redis_url)
        if not isinstance(queue_name, str) or not queue_name.strip():
            raise ValueError("queue name is invalid")
    except (TypeError, ValueError):
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_QUEUE_UNAVAILABLE",
            empty,
        )

    try:
        with _open_run_recovery(
            resolved_url,
            read_only=True,
            redis_url=redis_url,
            queue_name=queue_name,
        ) as recovery:
            summary = recovery.summarize()
        counts = RecoveryDoctorCounts(
            runs_examined=summary.runs_examined,
            database_gaps=summary.database_gaps,
            queue_gaps=summary.queue_gaps,
            callback_gaps=summary.callback_gaps,
            result_indexing_gaps=summary.result_indexing_gaps,
            cleanup_gaps=summary.cleanup_gaps,
        )
    except _RunRecoveryDatabaseUnavailable:
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_DATABASE_UNAVAILABLE",
            empty,
        )
    except RunQueueError:
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_QUEUE_UNAVAILABLE",
            empty,
        )
    except Exception as error:
        code = getattr(error, "code", None)
        if code == "RUN_RECOVERY_QUEUE_UNAVAILABLE":
            reason_code = "RUN_RECOVERY_QUEUE_UNAVAILABLE"
        elif code == "RUN_RECOVERY_DATA_INVALID":
            reason_code = "RUN_RECOVERY_DATABASE_UNAVAILABLE"
        else:
            reason_code = "RUN_RECOVERY_INTERNAL_ERROR"
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            reason_code,
            empty,
        )
    if summary.queue_unavailable:
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_QUEUE_UNAVAILABLE",
            counts,
        )
    if any(
        (
            counts.database_gaps,
            counts.queue_gaps,
            counts.callback_gaps,
            counts.result_indexing_gaps,
            counts.cleanup_gaps,
        )
    ):
        return RecoveryDoctorCheck(
            RecoveryDoctorStatus.ATTENTION_REQUIRED,
            "RUN_RECOVERY_ATTENTION_REQUIRED",
            counts,
        )
    return RecoveryDoctorCheck(
        RecoveryDoctorStatus.READY,
        "RUN_RECOVERY_READY",
        counts,
    )


def _doctor_scalar(value: object) -> object:
    return getattr(value, "value", value)


def _doctor_json_payload(
    environment_checks: Sequence[EnvironmentCheck],
    workflow_checks: Sequence[WorkflowCheck],
    recovery_check: object,
    *,
    errors: Sequence[Mapping[str, str]] = (),
) -> dict[str, object]:
    """Return only the reviewed, path-free doctor report fields."""
    counts = getattr(recovery_check, "counts")
    payload: dict[str, object] = {
        "schema_version": "1.0.0",
        "environment": [
            {"name": check.name, "version": check.version}
            for check in environment_checks
        ],
        "workflows": [
            {
                "workflow_id": check.workflow_id,
                "name": check.name,
                "authoring": check.authoring,
                "execution": check.execution,
                "reason_code": check.reason_code,
            }
            for check in workflow_checks
        ],
        "run_recovery": {
            "status": _doctor_scalar(getattr(recovery_check, "status")),
            "reason_code": getattr(recovery_check, "reason_code"),
            "counts": {
                "runs_examined": getattr(counts, "runs_examined"),
                "database_gaps": getattr(counts, "database_gaps"),
                "queue_gaps": getattr(counts, "queue_gaps"),
                "callback_gaps": getattr(counts, "callback_gaps"),
                "result_indexing_gaps": getattr(counts, "result_indexing_gaps"),
                "cleanup_gaps": getattr(counts, "cleanup_gaps"),
            },
        },
    }
    if errors:
        payload["errors"] = [dict(error) for error in errors]
    return payload


def _write_compact_json(payload: object) -> None:
    json.dump(
        payload,
        sys.stdout,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    )
    sys.stdout.write("\n")


def _run_json_doctor(args: argparse.Namespace) -> int:
    errors: list[dict[str, str]] = []
    try:
        environment_checks = run_environment_doctor(
            args.frontend_root,
            redis_url=args.redis_url,
        )
    except Exception:
        environment_checks = ()
        try:
            logging.getLogger(__name__).warning(
                "ENVIRONMENT_CHECK_FAILED "
                "component=local_platform_doctor phase=environment",
                extra={
                    "component": "local_platform_doctor",
                    "phase": "environment",
                    "reason_code": "ENVIRONMENT_CHECK_FAILED",
                },
            )
        except Exception:
            pass
        errors.append(
            {
                "component": "environment",
                "reason_code": "ENVIRONMENT_CHECK_FAILED",
            }
        )
    try:
        workflow_checks = run_workflow_doctor(
            args.project_root or SOURCE_CHECKOUT_ROOT,
            environ=os.environ,
        )
    except Exception:
        workflow_checks = ()
        try:
            logging.getLogger(__name__).warning(
                "WORKFLOW_CHECK_FAILED component=local_platform_doctor phase=workflows",
                extra={
                    "component": "local_platform_doctor",
                    "phase": "workflows",
                    "reason_code": "WORKFLOW_CHECK_FAILED",
                },
            )
        except Exception:
            pass
        errors.append(
            {
                "component": "workflows",
                "reason_code": "WORKFLOW_CHECK_FAILED",
            }
        )
    try:
        config = config_from_args(args)
        recovery_check = run_recovery_doctor(
            database_url=config.database_url,
            redis_url=config.redis_url,
            queue_name=config.queue_name,
        )
    except Exception:
        recovery_check = RecoveryDoctorCheck(
            RecoveryDoctorStatus.UNAVAILABLE,
            "RUN_RECOVERY_INTERNAL_ERROR",
            RecoveryDoctorCounts(),
        )
        try:
            logging.getLogger(__name__).warning(
                "RUN_RECOVERY_INTERNAL_ERROR "
                "component=local_platform_doctor phase=recovery",
                extra={
                    "component": "local_platform_doctor",
                    "phase": "recovery",
                    "reason_code": "RUN_RECOVERY_INTERNAL_ERROR",
                },
            )
        except Exception:
            pass
    _write_compact_json(
        _doctor_json_payload(
            environment_checks,
            workflow_checks,
            recovery_check,
            errors=errors,
        )
    )
    return int(
        bool(errors)
        or _doctor_scalar(recovery_check.status)
        == RecoveryDoctorStatus.UNAVAILABLE.value
    )


def config_from_args(args: argparse.Namespace) -> RuntimeConfig:
    demo_mode = bool(getattr(args, "results_visibility_demo", False))
    project_root = args.project_root or REPOSITORY_ROOT
    runtime_root = args.runtime_root or (
        RESULTS_VISIBILITY_RUNTIME_ROOT if demo_mode else DEFAULT_RUNTIME_ROOT
    )
    queue_name = args.queue_name or (
        RESULTS_VISIBILITY_QUEUE_NAME if demo_mode else DEFAULT_QUEUE_NAME
    )
    return RuntimeConfig(
        project_root=project_root.expanduser().resolve(),
        frontend_root=args.frontend_root.expanduser().resolve(),
        runtime_root=runtime_root.expanduser().resolve(),
        redis_url=args.redis_url,
        queue_name=queue_name,
        api_host=args.api_host,
        api_port=args.api_port,
        frontend_host=args.frontend_host,
        frontend_port=args.frontend_port,
        readiness_timeout=args.readiness_timeout,
    )


def prepare_runtime(
    args: argparse.Namespace,
) -> tuple[RuntimeConfig, Path | None]:
    """Prepare an optional controlled demo before any process or port mutation."""
    config = config_from_args(args)
    if not args.results_visibility_demo:
        return config, None
    if args.project_root is not None:
        raise ValueError(
            "--project-root cannot be combined with --results-visibility-demo"
        )

    from encode_pipeline.cli.results_visibility_fixture import (
        prepare_results_visibility_fixture,
    )

    project_root = config.runtime_root / "results-visibility-project"
    inputs = prepare_results_visibility_fixture(project_root)
    inputs_path = config.runtime_root / "results-visibility-inputs.json"
    _write_results_visibility_inputs(
        inputs_path,
        {
            "workflowId": RESULTS_VISIBILITY_WORKFLOW_ID,
            "samplesPath": str(inputs.samples_path),
            "resultsConfig": inputs.results_config,
        },
    )
    return replace(config, project_root=project_root), inputs_path


def _write_results_visibility_inputs(
    destination: Path,
    payload: Mapping[str, object],
) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.{os.getpid()}.tmp")
    try:
        with temporary.open("x", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def build_shared_environment(
    config: RuntimeConfig, environ: Mapping[str, str] | None = None
) -> dict[str, str]:
    environment = dict(os.environ if environ is None else environ)
    existing_pythonpath = environment.get("PYTHONPATH")
    source_root = str(config.project_root / "src")
    no_proxy = environment.get("NO_PROXY", environment.get("no_proxy", ""))
    no_proxy_entries = [entry for entry in no_proxy.split(",") if entry]
    for entry in ("127.0.0.1", "localhost", "::1"):
        if entry not in no_proxy_entries:
            no_proxy_entries.append(entry)
    normalized_no_proxy = ",".join(no_proxy_entries)
    environment.update(
        {
            "ENCODE_PIPELINE_DATABASE_URL": config.database_url,
            "ENCODE_PIPELINE_WORKSPACE_ROOT": str(config.workspace_root),
            "ENCODE_PIPELINE_REDIS_URL": config.redis_url,
            "ENCODE_PIPELINE_QUEUE_NAME": config.queue_name,
            "ENCODE_PIPELINE_REDIS_CONNECT_TIMEOUT_SECONDS": "2",
            "ENCODE_PIPELINE_REDIS_API_READ_TIMEOUT_SECONDS": "5",
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONPATH": (
                source_root
                if not existing_pythonpath
                else os.pathsep.join((source_root, existing_pythonpath))
            ),
            "VITE_API_PROXY_TARGET": f"http://{config.api_host}:{config.api_port}",
            "TMPDIR": str(config.runtime_root / "tmp"),
            "NO_PROXY": normalized_no_proxy,
            "no_proxy": normalized_no_proxy,
        }
    )
    return environment


class PlatformSupervisor:
    def __init__(self, config: RuntimeConfig) -> None:
        self.config = config
        self.environment = build_shared_environment(config)
        self.processes: list[ManagedProcess] = []
        self._stopping = False

    def run(self) -> int:
        self._prepare()
        previous_handlers = {
            signum: signal.signal(signum, self._handle_signal)
            for signum in (signal.SIGINT, signal.SIGTERM)
        }
        try:
            self._ensure_redis()
            self._start_services()
            self._wait_ready()
            print(
                f"HelixWeave ready: http://{self.config.frontend_host}:"
                f"{self.config.frontend_port}"
            )
            print(f"Runtime data: {self.config.runtime_root}")
            print("Press Ctrl-C to stop every service.")
            while not self._stopping:
                for managed in self.processes:
                    return_code = managed.process.poll()
                    if return_code is not None:
                        raise RuntimeError(
                            f"{managed.name} exited unexpectedly with status {return_code}; "
                            f"see {self.config.runtime_root / 'logs' / (managed.name + '.log')}"
                        )
                time.sleep(0.2)
            return 0
        except KeyboardInterrupt:
            return 0
        finally:
            self.stop()
            for signum, handler in previous_handlers.items():
                signal.signal(signum, handler)

    def _prepare(self) -> None:
        if not (self.config.project_root / "src" / "encode_pipeline").is_dir():
            raise ValueError("project root must contain src/encode_pipeline")
        if not (self.config.frontend_root / "package.json").is_file():
            raise ValueError("frontend root must contain package.json")
        if self.config.readiness_timeout <= 0:
            raise ValueError("readiness timeout must be positive")
        self.config.runtime_root.mkdir(parents=True, exist_ok=True)
        self.config.workspace_root.mkdir(parents=True, exist_ok=True)
        (self.config.runtime_root / "tmp").mkdir(parents=True, exist_ok=True)
        (self.config.runtime_root / "logs").mkdir(parents=True, exist_ok=True)
        (self.config.runtime_root / "supervisor.pid").write_text(
            str(os.getpid()), encoding="utf-8"
        )

    def _ensure_redis(self) -> None:
        if _redis_ready(self.config.redis_url):
            return
        automatic_target = _automatic_redis_start_target(self.config.redis_url)
        if automatic_target is None:
            raise RuntimeError(
                "configured Redis is unavailable and cannot be started locally"
            )
        host, port = automatic_target
        redis_root = self.config.runtime_root / "redis"
        redis_root.mkdir(parents=True, exist_ok=True)
        self._start(
            "redis",
            [
                "redis-server",
                "--bind",
                host,
                "--port",
                str(port),
                "--dir",
                str(redis_root),
                "--save",
                "",
                "--appendonly",
                "no",
            ],
            cwd=self.config.runtime_root,
        )
        _wait_until(
            lambda: _redis_ready(self.config.redis_url),
            self.config.readiness_timeout,
            "Redis",
            self._assert_processes_alive,
        )

    def _start_services(self) -> None:
        self._start(
            "api",
            [
                sys.executable,
                "-m",
                "uvicorn",
                "encode_pipeline.api.main:create_app",
                "--factory",
                "--host",
                self.config.api_host,
                "--port",
                str(self.config.api_port),
            ],
            cwd=self.config.project_root,
        )
        # The API prepares a fresh database. The worker only opens an existing
        # current schema, so it must wait for the public session route.
        _wait_until(
            lambda: _http_ready(
                f"http://{self.config.api_host}:{self.config.api_port}"
                "/api/v1/auth/session"
            ),
            self.config.readiness_timeout,
            "FastAPI",
            self._assert_processes_alive,
        )
        self._start(
            "worker",
            [sys.executable, "-m", "encode_pipeline.workers.cli"],
            cwd=self.config.project_root,
        )
        _wait_until(
            self._worker_ready,
            self.config.readiness_timeout,
            "RQ worker",
            self._assert_processes_alive,
        )
        self._start(
            "frontend",
            [
                "npm",
                "run",
                "dev",
                "--",
                "--host",
                self.config.frontend_host,
                "--port",
                str(self.config.frontend_port),
                "--strictPort",
            ],
            cwd=self.config.frontend_root,
        )

    def _start(self, name: str, argv: Sequence[str], *, cwd: Path) -> None:
        log_path = self.config.runtime_root / "logs" / f"{name}.log"
        log_handle = log_path.open("a", encoding="utf-8")
        try:
            process = subprocess.Popen(
                list(argv),
                cwd=cwd,
                env=self.environment,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                text=True,
                start_new_session=True,
            )
        except Exception:
            log_handle.close()
            raise
        self.processes.append(ManagedProcess(name, process, log_handle))
        (self.config.runtime_root / "service-pids.json").write_text(
            json.dumps({item.name: item.process.pid for item in self.processes}),
            encoding="utf-8",
        )

    def _wait_ready(self) -> None:
        _wait_until(
            lambda: _http_ready(
                f"http://{self.config.frontend_host}:{self.config.frontend_port}"
            ),
            self.config.readiness_timeout,
            "frontend",
            self._assert_processes_alive,
        )

    def _worker_ready(self) -> bool:
        from redis import Redis
        from rq import Worker

        connection = Redis.from_url(
            self.config.redis_url,
            socket_connect_timeout=1,
            socket_timeout=1,
        )
        try:
            return any(
                self.config.queue_name in worker.queue_names()
                for worker in Worker.all(connection=connection)
            )
        except Exception:
            return False
        finally:
            connection.close()

    def _assert_processes_alive(self) -> None:
        if self._stopping:
            raise KeyboardInterrupt
        for managed in self.processes:
            return_code = managed.process.poll()
            if return_code is not None:
                raise RuntimeError(
                    f"{managed.name} exited during startup with status {return_code}"
                )

    def _handle_signal(self, _signum: int, _frame: object) -> None:
        self._stopping = True

    def stop(self) -> None:
        try:
            if not self.processes:
                return
            self._stopping = True
            for managed in reversed(self.processes):
                _signal_session(managed.process.pid, signal.SIGTERM)
            deadline = time.monotonic() + 3
            while time.monotonic() < deadline and any(
                managed.process.poll() is None for managed in self.processes
            ):
                time.sleep(0.05)
            for managed in reversed(self.processes):
                _signal_session(managed.process.pid, signal.SIGKILL)
                try:
                    managed.process.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    try:
                        managed.process.kill()
                    except ProcessLookupError:
                        pass
                managed.log_handle.close()
            self.processes.clear()
        finally:
            (self.config.runtime_root / "supervisor.pid").unlink(missing_ok=True)


def _redis_ready(redis_url: str) -> bool:
    from redis import Redis

    connection = Redis.from_url(
        redis_url, socket_connect_timeout=0.5, socket_timeout=0.5
    )
    try:
        return bool(connection.ping())
    except Exception:
        return False
    finally:
        connection.close()


def _http_ready(url: str) -> bool:
    try:
        opener = build_opener(ProxyHandler({}))
        with opener.open(url, timeout=1) as response:  # noqa: S310 - fixed local URLs
            return 200 <= response.status < 300
    except Exception:
        return False


def _wait_until(
    predicate,
    timeout_seconds: float,
    description: str,
    health_check=lambda: None,
) -> None:
    deadline = time.monotonic() + timeout_seconds
    while time.monotonic() < deadline:
        health_check()
        if predicate():
            return
        time.sleep(0.1)
    raise RuntimeError(f"Timed out waiting for {description} readiness")


def _session_process_groups(session_id: int) -> tuple[int, ...]:
    groups: set[int] = set()
    try:
        candidates = tuple(Path("/proc").iterdir())
    except OSError:
        return (session_id,)
    for candidate in candidates:
        if not candidate.name.isdigit():
            continue
        try:
            pid = int(candidate.name)
            if os.getsid(pid) != session_id:
                continue
            group = os.getpgid(pid)
        except (OSError, ValueError):
            continue
        if group > 0 and group != os.getpgrp():
            groups.add(group)
    return tuple(sorted(groups, reverse=True))


def _signal_session(session_id: int, signum: signal.Signals) -> None:
    for group in _session_process_groups(session_id):
        try:
            os.killpg(group, signum)
        except ProcessLookupError:
            pass


def cleanup_service_sessions(pid_file: Path) -> int:
    """Terminate every process group in the recorded service sessions."""
    try:
        raw = json.loads(pid_file.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        print("service PID evidence is invalid", file=sys.stderr)
        return 1
    if not isinstance(raw, dict) or not raw:
        print("service PID evidence is invalid", file=sys.stderr)
        return 1
    session_ids: list[int] = []
    for name, value in raw.items():
        if (
            not isinstance(name, str)
            or isinstance(value, bool)
            or not isinstance(value, int)
            or value <= 1
            or value == os.getpid()
            or value == os.getsid(0)
        ):
            print("service PID evidence is unsafe", file=sys.stderr)
            return 1
        session_ids.append(value)

    for session_id in reversed(session_ids):
        _signal_session(session_id, signal.SIGTERM)
    deadline = time.monotonic() + 3
    while time.monotonic() < deadline:
        if all(not _session_process_groups(session_id) for session_id in session_ids):
            return 0
        time.sleep(0.05)
    for session_id in reversed(session_ids):
        _signal_session(session_id, signal.SIGKILL)
    deadline = time.monotonic() + 3
    while time.monotonic() < deadline:
        if all(not _session_process_groups(session_id) for session_id in session_ids):
            return 0
        time.sleep(0.05)
    print("service sessions could not be reaped", file=sys.stderr)
    return 1


def _port_available(host: str, port: int) -> bool:
    with socket.socket() as probe:
        probe.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        try:
            probe.bind((host, port))
        except OSError:
            return False
    return True


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.json and not args.doctor:
        parser.error("--json requires --doctor")
    if args.cleanup_service_pids is not None:
        return cleanup_service_sessions(args.cleanup_service_pids.resolve())
    if args.doctor and args.json:
        return _run_json_doctor(args)
    try:
        environment_checks = run_environment_doctor(
            args.frontend_root,
            redis_url=args.redis_url,
        )
        workflow_checks = run_workflow_doctor(
            args.project_root or SOURCE_CHECKOUT_ROOT,
            environ=os.environ,
        )
    except RuntimeError as error:
        print(f"HelixWeave environment check failed: {error}", file=sys.stderr)
        return 1
    if args.doctor:
        print("HelixWeave environment check")
        for check in environment_checks:
            print(f"{check.name}: {check.version}")
        print("HelixWeave workflow availability")
        for check in workflow_checks:
            print(
                f"{check.workflow_id}: authoring={check.authoring} "
                f"execution={check.execution} reason={check.reason_code}"
            )
        if any(
            check.workflow_id == "bulk-rnaseq" and check.execution != "available"
            for check in workflow_checks
        ):
            print(
                "Bulk RNA-seq execution is optional; authoring and validation "
                "remain available."
            )
            print(
                "Provisioning: docs/development/local-platform-runtime.md "
                "(HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT, "
                "ENCODE_PIPELINE_MANAGED_DOCKER_EXECUTABLE, "
                "ENCODE_PIPELINE_MANAGED_DOCKER_SOCKET; Reference Profiles use "
                "ENCODE_PIPELINE_REFERENCE_PROFILE_CONFIG)."
            )
        return 0
    try:
        config = config_from_args(args)
    except (RuntimeError, ValueError, OSError) as error:
        print(f"HelixWeave startup failed: {error}", file=sys.stderr)
        return 1
    if not _port_available(config.api_host, config.api_port):
        raise SystemExit(f"API port {config.api_port} is already in use")
    if not _port_available(config.frontend_host, config.frontend_port):
        raise SystemExit(f"frontend port {config.frontend_port} is already in use")
    try:
        config, demo_inputs_path = (
            prepare_runtime(args) if args.results_visibility_demo else (config, None)
        )
    except (RuntimeError, ValueError, OSError) as error:
        print(f"HelixWeave startup failed: {error}", file=sys.stderr)
        return 1
    if demo_inputs_path is not None:
        print(f"HelixWeave demo inputs: {demo_inputs_path}")
    try:
        return PlatformSupervisor(config).run()
    except (RuntimeError, ValueError, OSError) as error:
        print(f"HelixWeave startup failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
