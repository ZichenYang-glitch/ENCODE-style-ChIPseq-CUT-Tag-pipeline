from __future__ import annotations

from dataclasses import dataclass, replace
from contextlib import closing
import errno
import importlib.util
import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import sqlite3
import stat
import subprocess
import sys
from types import SimpleNamespace

import pytest

import encode_pipeline.deployment.database as database_module
import encode_pipeline.deployment.operator as operator_module
from encode_pipeline.deployment.bundle import BundleStore
from encode_pipeline.deployment.bulk_docker_boundary import BulkDockerBoundary
from encode_pipeline.deployment.canonical import canonical_json_bytes
from encode_pipeline.deployment.errors import DeploymentError, fail
from encode_pipeline.deployment.database import (
    database_content_identity,
    fresh_database_candidate_path,
    inspect_database,
    observe_online_database,
)
from encode_pipeline.deployment.layout import DeploymentLayout
from encode_pipeline.deployment.models import BundleManifest, DeploymentState
from encode_pipeline.deployment.operator import (
    CommandResult,
    FixedObservationProvider,
    FixedSystemctl,
    HostBoundaryUninstaller,
    HostDeploymentActionController,
    HostOperatorBoundaryObserver,
    HostOperatorBackend,
    LinuxServiceProbe,
    OperatorOutcome,
    OperatorBoundaryObservation,
    OperatorObservation,
    OperatorRequest,
    SERVICE_UNITS,
    SystemdServiceController,
    SystemdBulkRuntimePreparer,
    UNINSTALL_BOUNDARY_FILES,
    UNINSTALL_LINKED_BOUNDARY_TARGETS,
    WRITER_UNITS,
    ServiceIdentity,
    SocketWitness,
    bundle_ingress_path,
    execute_request,
    parse_request,
    _candidate_schema_target,
    _plan_schema_transition,
    _reference_api_readiness,
    _resolve_account_identity,
)
from encode_pipeline.deployment.operator_boundary import (
    StableBoundaryError,
    verify_stable_operator_boundary,
)
from encode_pipeline.deployment.operator_action import (
    VERIFICATION_CHECKS,
    BulkRuntimePrepareReceipt,
    BulkRuntimePrepareRequest,
    DatabasePrepareReceipt,
    DatabasePrepareRequest,
    DeploymentActionReceipt,
    DeploymentActionRequest,
    EncodeRuntimeEntry,
    EncodeRuntimeInventory,
    EncodeRuntimePrepareReceipt,
    EncodeRuntimePrepareRequest,
    ReadinessCheck,
    SystemdEncodeRuntimePreparer,
    snakemake_environment_hash,
    verify_materialized_encode_runtime,
)
from encode_pipeline.deployment.operator_transaction import (
    OperatorJournalStore,
    OperatorTransaction,
)
from encode_pipeline.deployment.state import StateStore, render_platform_environment
from .support import manifest_for, write_bundle


ROOT = Path(__file__).resolve().parents[2]
TEMPLATES = ROOT / "src" / "encode_pipeline" / "deployment" / "templates"
BOOTSTRAP_SCRIPT = ROOT / "scripts" / "bootstrap_helixweave_operator.py"
IDENTITY = f"sha256-{'a' * 64}"
SERVICE_IDENTITY = f"sha256-{'b' * 64}"
THIRD_IDENTITY = f"sha256-{'c' * 64}"
OLD_PLATFORM_IDENTITY = f"sha256-{'d' * 64}"
OLD_ENCODE_IDENTITY = f"sha256-{'e' * 64}"
OLD_BULK_IDENTITY = f"sha256-{'f' * 64}"
TASK_IDENTITY = f"task-{'c' * 32}"


def _encode_runtime_inventory() -> EncodeRuntimeInventory:
    full_hash = "d" * 32
    link_target = "snakemake"
    entries = (
        EncodeRuntimeEntry(
            f"conda-envs/{full_hash}.env_setup_done",
            "file",
            hashlib.sha256(b"").hexdigest(),
            0,
            0o444,
            None,
        ),
        EncodeRuntimeEntry(
            f"conda-envs/{full_hash}/share/Lorem ipsum.txt",
            "file",
            hashlib.sha256(b"").hexdigest(),
            0,
            0o444,
            None,
        ),
        EncodeRuntimeEntry(
            "runner/bin/conda",
            "file",
            hashlib.sha256(b"").hexdigest(),
            0,
            0o555,
            None,
        ),
        EncodeRuntimeEntry(
            "runner/bin/snakemake",
            "file",
            hashlib.sha256(b"snakemake").hexdigest(),
            len(b"snakemake"),
            0o555,
            None,
        ),
        EncodeRuntimeEntry(
            "runner/bin/snakemake-link",
            "symlink",
            hashlib.sha256(link_target.encode()).hexdigest(),
            len(link_target),
            None,
            link_target,
        ),
    )
    return EncodeRuntimeInventory.create(entries)


def _load_bootstrap_module():
    spec = importlib.util.spec_from_file_location(
        "test_bootstrap_helixweave_operator",
        BOOTSTRAP_SCRIPT,
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


bootstrap = _load_bootstrap_module()


@dataclass
class RecordingBackend:
    outcome: OperatorOutcome
    request: OperatorRequest | None = None
    bundle_path: Path | None = None

    def execute(
        self,
        request: OperatorRequest,
        *,
        bundle_path: Path | None,
    ) -> OperatorOutcome:
        self.request = request
        self.bundle_path = bundle_path
        return self.outcome


def _worker_service_identity() -> ServiceIdentity:
    return ServiceIdentity.create(
        unit="helixweave-worker.service",
        deployment_identity=IDENTITY,
        task_identity=TASK_IDENTITY,
        main_pid=1234,
        process_start_ticks=5678,
        executable_device=42,
        executable_inode=84,
        cmdline_identity=f"sha256-{'d' * 64}",
        boot_identity=f"sha256-{'e' * 64}",
        invocation_identity=f"sha256-{'f' * 64}",
        cgroup_identity=f"sha256-{'1' * 64}",
        sockets=(),
    )


def _docker_service_identity(
    unit: str = "helixweave-docker-rootless.service",
) -> ServiceIdentity:
    return ServiceIdentity.create(
        unit=unit,
        deployment_identity=IDENTITY,
        task_identity=TASK_IDENTITY,
        main_pid=1234,
        process_start_ticks=5678,
        executable_device=42,
        executable_inode=84,
        cmdline_identity=f"sha256-{'d' * 64}",
        boot_identity=f"sha256-{'e' * 64}",
        invocation_identity=f"sha256-{'f' * 64}",
        cgroup_identity=f"sha256-{'1' * 64}",
        sockets=(
            SocketWitness(
                name="api-http" if unit == "helixweave-api.service" else "bulk-docker",
                device=41,
                inode=84,
                kernel_inode=4567,
            ),
        ),
    )


@pytest.mark.parametrize(
    ("argv", "operation", "component", "unit", "service_identity"),
    [
        (
            ("stage", "platform", IDENTITY, TASK_IDENTITY),
            "stage",
            "platform",
            None,
            None,
        ),
        (
            ("activate", "encode-runtime", IDENTITY, TASK_IDENTITY),
            "activate",
            "encode-runtime",
            None,
            None,
        ),
        (
            ("rollback", "bulk-rnaseq-runtime", IDENTITY, TASK_IDENTITY),
            "rollback",
            "bulk-rnaseq-runtime",
            None,
            None,
        ),
        (
            ("start", "helixweave-worker.service", IDENTITY, TASK_IDENTITY),
            "start",
            None,
            "helixweave-worker.service",
            None,
        ),
        (
            (
                "status",
                "helixweave-worker.service",
                IDENTITY,
                TASK_IDENTITY,
            ),
            "status",
            None,
            "helixweave-worker.service",
            None,
        ),
        (("uninstall", IDENTITY, TASK_IDENTITY), "uninstall", None, None, None),
    ],
)
def test_request_grammar_is_fixed(
    argv: tuple[str, ...],
    operation: str,
    component: str | None,
    unit: str | None,
    service_identity: str | None,
) -> None:
    request = parse_request(argv)

    assert request.operation == operation
    assert request.component == component
    assert request.unit == unit
    assert request.service_identity == service_identity
    assert request.deployment_identity == IDENTITY
    assert request.task_identity == TASK_IDENTITY


@pytest.mark.parametrize(
    "argv",
    [
        (),
        ("stage", "platform", "/tmp/private-bundle.tar", TASK_IDENTITY),
        ("stage", "platform", IDENTITY, TASK_IDENTITY, "--extra"),
        ("stage", "unknown", IDENTITY, TASK_IDENTITY),
        ("start", "/bin/sh", IDENTITY, TASK_IDENTITY),
        ("start", "helixweave-api.service", IDENTITY, "task-bad;id"),
        (
            "status",
            "helixweave-api.service",
            IDENTITY,
            TASK_IDENTITY,
            "--environment=LD_PRELOAD=/tmp/attack.so",
        ),
        ("exec", "/bin/sh", "-c", "id"),
        ("stage\nstart", "platform", IDENTITY, TASK_IDENTITY),
    ],
)
def test_request_grammar_rejects_paths_shells_environment_and_extra_args(
    argv: tuple[str, ...],
) -> None:
    with pytest.raises(DeploymentError) as caught:
        parse_request(argv)

    assert caught.value.issue.code == "OPERATOR_REQUEST_INVALID"
    assert caught.value.issue.message == "Operator request is invalid."
    assert "/tmp" not in str(caught.value)


def test_stage_derives_the_bundle_from_fixed_ingress_and_identity(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path)
    backend = RecordingBackend(OperatorOutcome("staged"))

    receipt = execute_request(
        ("stage", "platform", IDENTITY, TASK_IDENTITY),
        backend=backend,
        layout=layout,
    )

    assert backend.bundle_path == layout.ingress / "platform" / f"{IDENTITY}.tar"
    assert receipt == {
        "schema_version": "helixweave-operator-receipt-v1",
        "operation": "stage",
        "state": "staged",
        "task_identity": TASK_IDENTITY,
        "deployment_identity": IDENTITY,
        "component": "platform",
    }


def test_non_stage_requests_cannot_derive_an_ingress_path() -> None:
    request = parse_request(("activate", "platform", IDENTITY, TASK_IDENTITY))

    with pytest.raises(DeploymentError) as caught:
        bundle_ingress_path(DeploymentLayout.supported(), request)

    assert caught.value.issue.code == "OPERATOR_REQUEST_INVALID"


@dataclass
class FakeServiceController:
    service: ServiceIdentity | None = None
    stopped: tuple[str, bool] | None = None

    def prepare_redis_transfer(self, **kwargs):
        assert self.service is None or self.service.unit != "helixweave-redis.service"
        return None

    def start(self, request: OperatorRequest) -> ServiceIdentity:
        assert self.service is not None
        return self.service

    def status(self, request: OperatorRequest) -> ServiceIdentity | None:
        return self.service

    def stop(self, request: OperatorRequest, *, cleanup: bool) -> None:
        assert request.unit is not None
        self.stopped = (request.unit, cleanup)


def _host_backend(
    layout: DeploymentLayout,
    *,
    service_controller: FakeServiceController | None = None,
    observation_provider=None,
    verification_controller=None,
    boundary_observer=None,
    state_store: StateStore | None = None,
) -> HostOperatorBackend:
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    return HostOperatorBackend(
        layout=layout,
        service_controller=service_controller or FakeServiceController(),
        observation_provider=observation_provider,
        verification_controller=verification_controller,
        boundary_observer=boundary_observer,
        state_store=state_store,
        journal_store=OperatorJournalStore(
            layout, owner_uid=owner_uid, owner_gid=owner_gid
        ),
        root_uid=owner_uid,
        root_gid=owner_gid,
        operator_group_gid=owner_gid,
        service_uid=owner_uid + 10,
        service_gid=owner_gid + 10,
        api_uid=owner_uid + 20,
        api_gid=owner_gid + 20,
        candidate_uid=owner_uid + 30,
        candidate_gid=owner_gid + 30,
    )


def _operator_ingress(layout: DeploymentLayout, component: str) -> Path:
    path = layout.ingress / component
    path.mkdir(parents=True)
    (layout.data_root / "operator").chmod(0o710)
    layout.ingress.chmod(0o750)
    path.chmod(0o2770)
    return path


def test_host_backend_binds_distinct_service_api_and_candidate_identities(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    backend = _host_backend(layout)

    assert len({backend.service_uid, backend.api_uid, backend.candidate_uid}) == 3
    assert len({backend.service_gid, backend.api_gid, backend.candidate_gid}) == 3
    controller = backend.deployment_controller
    assert isinstance(controller, HostDeploymentActionController)
    assert (controller.service_uid, controller.service_gid) == (
        backend.service_uid,
        backend.service_gid,
    )
    assert (controller.candidate_uid, controller.candidate_gid) == (
        backend.candidate_uid,
        backend.candidate_gid,
    )


def test_host_backend_rejects_reused_runtime_account_identity(tmp_path: Path) -> None:
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    with pytest.raises(DeploymentError) as caught:
        HostOperatorBackend(
            layout=DeploymentLayout.isolated(tmp_path / "host"),
            service_controller=FakeServiceController(),
            root_uid=owner_uid,
            root_gid=owner_gid,
            operator_group_gid=owner_gid,
            service_uid=owner_uid + 10,
            service_gid=owner_gid + 10,
            api_uid=owner_uid + 10,
            api_gid=owner_gid + 20,
            candidate_uid=owner_uid + 30,
            candidate_gid=owner_gid + 30,
        )

    assert caught.value.issue.code == "OPERATOR_ACCOUNT_BOUNDARY_UNAVAILABLE"


def test_production_account_resolution_rejects_supplementary_group_drift(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    account = SimpleNamespace(pw_name="helixweave-candidate", pw_uid=4101, pw_gid=3101)
    group = SimpleNamespace(gr_name="helixweave-candidate", gr_gid=3101)
    monkeypatch.setattr(
        _resolve_account_identity.__globals__["pwd"],
        "getpwnam",
        lambda _name: account,
    )
    monkeypatch.setattr(
        _resolve_account_identity.__globals__["grp"],
        "getgrnam",
        lambda _name: group,
    )
    monkeypatch.setattr(
        _resolve_account_identity.__globals__["os"],
        "getgrouplist",
        lambda _user, primary: [primary, 9999],
    )

    with pytest.raises(DeploymentError) as caught:
        _resolve_account_identity(
            user="helixweave-candidate",
            group="helixweave-candidate",
            uid=None,
            gid=None,
        )

    assert caught.value.issue.code == "OPERATOR_ACCOUNT_BOUNDARY_UNAVAILABLE"


def test_host_backend_stages_only_the_requested_flat_manifest_identity(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    manifest, payload = manifest_for("encode-runtime")
    _operator_ingress(layout, manifest.component)
    bundle = write_bundle(
        layout.ingress_bundle(manifest.component, manifest.identity),
        manifest,
        payload,
    )
    bundle.chmod(0o440)
    backend = _host_backend(layout)

    receipt = execute_request(
        ("stage", manifest.component, manifest.identity, TASK_IDENTITY),
        backend=backend,
        layout=layout,
    )

    assert receipt["state"] == "staged"
    assert (
        layout.component_store(manifest.component) / manifest.identity / "manifest.json"
    ).is_file()
    journal = layout.operator_transaction_history / f"{TASK_IDENTITY}.json"
    assert json.loads(journal.read_text())["phase"] == "complete"
    assert not layout.operator_transaction_active.exists()


def test_host_backend_rejects_legacy_ingress_mode_before_staging(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    manifest, payload = manifest_for("encode-runtime")
    ingress = _operator_ingress(layout, manifest.component)
    ingress.chmod(0o2730)
    bundle = write_bundle(
        layout.ingress_bundle(manifest.component, manifest.identity),
        manifest,
        payload,
    )
    bundle.chmod(0o440)

    with pytest.raises(DeploymentError) as captured:
        _host_backend(layout).execute(
            parse_request(
                ("stage", manifest.component, manifest.identity, TASK_IDENTITY)
            ),
            bundle_path=bundle,
        )

    assert captured.value.issue.code == "OPERATOR_INGRESS_UNTRUSTED"
    assert not (layout.component_store(manifest.component) / manifest.identity).exists()


def test_host_backend_fsyncs_service_start_point_of_no_return_before_start(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states = StateStore(layout, reader_gid=owner_gid, service_gid=owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        initial = transaction.initialize()
        staged = initial.stage("platform", IDENTITY)
        transaction.commit(
            staged,
            operation="stage-platform",
            expected_current_identity=initial.identity,
        )
        active = staged.activate("platform")
        transaction.commit(
            active,
            operation="activate-platform",
            expected_current_identity=staged.identity,
            platform_environment=render_platform_environment(
                layout,
                active,
                api_contract_sha256="a" * 64,
            ),
        )
    witnessed: list[dict[str, object]] = []

    class WitnessingServiceController(FakeServiceController):
        def start(self, request: OperatorRequest) -> ServiceIdentity:
            witnessed.append(json.loads(layout.operator_transaction_active.read_text()))
            return _worker_service_identity()

    backend = _host_backend(
        layout,
        service_controller=WitnessingServiceController(),
        state_store=states,
    )

    backend.execute(
        parse_request(("start", "helixweave-worker.service", IDENTITY, TASK_IDENTITY)),
        bundle_path=None,
    )

    assert witnessed[0]["phase"] == "service-starting"
    assert witnessed[0]["point_of_no_return"] is True
    assert witnessed[0]["restart_units"] == ["helixweave-worker.service"]
    assert not layout.operator_transaction_active.exists()


def test_host_backend_rejects_start_for_non_active_deployment_identity(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, _state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )

    class NeverStart(FakeServiceController):
        def start(self, request: OperatorRequest) -> ServiceIdentity:
            raise AssertionError(f"unexpected start: {request.unit}")

    backend = _host_backend(
        layout,
        service_controller=NeverStart(),
        state_store=states,
    )
    with pytest.raises(DeploymentError) as captured:
        backend.execute(
            parse_request(
                ("start", "helixweave-worker.service", IDENTITY, TASK_IDENTITY)
            ),
            bundle_path=None,
        )

    assert captured.value.issue.code == "OPERATOR_STATE_IDENTITY_MISMATCH"
    archived = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert archived["phase"] == "aborted"


@pytest.mark.parametrize("operation", ("stop", "cleanup"))
def test_bound_service_identity_is_validated_before_the_unsafe_journal_phase(
    tmp_path: Path,
    operation: str,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / operation)
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, _state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    unit = "helixweave-worker.service"
    service = _TrackingServices._identity(
        OperatorRequest(
            operation="start",
            task_identity=TASK_IDENTITY,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            unit=unit,
        )
    )
    services = FakeServiceController(service=service)
    backend = _host_backend(
        layout,
        service_controller=services,
        state_store=states,
    )

    with pytest.raises(DeploymentError) as captured:
        backend.execute(
            OperatorRequest(
                operation=operation,
                task_identity=TASK_IDENTITY,
                deployment_identity=OLD_PLATFORM_IDENTITY,
                unit=unit,
                service_identity=THIRD_IDENTITY,
            ),
            bundle_path=None,
        )

    assert captured.value.issue.code == "OPERATOR_SERVICE_IDENTITY_MISMATCH"
    assert services.stopped is None
    assert not layout.operator_transaction_active.exists()
    first = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert first["phase"] == "aborted"
    assert first["failure_phase"] is None

    retry_task = "task-" + "9" * 32
    outcome = backend.execute(
        OperatorRequest(
            operation=operation,
            task_identity=retry_task,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            unit=unit,
            service_identity=service.identity,
        ),
        bundle_path=None,
    )

    assert outcome.state == ("clean" if operation == "cleanup" else "stopped")
    assert services.stopped == (unit, operation == "cleanup")
    assert (
        json.loads(
            (layout.operator_transaction_history / f"{retry_task}.json").read_text()
        )["phase"]
        == "complete"
    )


def test_host_backend_rejects_wrong_manifest_before_staging_any_release(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    manifest, payload = manifest_for("encode-runtime")
    _operator_ingress(layout, manifest.component)
    requested = IDENTITY
    assert requested != manifest.identity
    bundle = write_bundle(
        layout.ingress_bundle(manifest.component, requested), manifest, payload
    )
    bundle.chmod(0o440)

    with pytest.raises(DeploymentError) as captured:
        _host_backend(layout).execute(
            parse_request(("stage", manifest.component, requested, TASK_IDENTITY)),
            bundle_path=bundle,
        )

    assert captured.value.issue.code == "DEPLOYMENT_BUNDLE_IDENTITY_MISMATCH"
    assert not (layout.component_store(manifest.component) / manifest.identity).exists()
    journal = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert journal["phase"] == "aborted"
    assert not layout.operator_transaction_active.exists()


def test_host_backend_status_is_read_only_and_accepts_stopped(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    backend = _host_backend(layout, service_controller=FakeServiceController())

    outcome = backend.execute(
        parse_request(("status", "helixweave-worker.service", IDENTITY, TASK_IDENTITY)),
        bundle_path=None,
    )

    assert outcome == OperatorOutcome("stopped")
    assert not layout.transactions.exists()


@dataclass
class RecordingCommandExecutor:
    result: CommandResult
    calls: list[tuple[tuple[str, ...], float]]

    def run(self, argv: tuple[str, ...], *, timeout: float) -> CommandResult:
        self.calls.append((argv, timeout))
        return self.result


def test_systemctl_surface_builds_only_fixed_absolute_argv() -> None:
    executor = RecordingCommandExecutor(CommandResult(0), [])
    systemctl = FixedSystemctl(executor)

    systemctl.control("stop", "helixweave-worker.service")

    argv, timeout = executor.calls[0]
    assert argv == (
        "/usr/bin/systemctl",
        "--no-ask-password",
        "stop",
        "--",
        "helixweave-worker.service",
    )
    assert timeout == 15.0
    with pytest.raises(DeploymentError) as injected:
        systemctl.control("stop; /bin/sh", "helixweave-worker.service")
    assert injected.value.issue.code == "OPERATOR_COMMAND_INVALID"


def test_systemctl_observation_fails_closed_until_daemon_reload_completes() -> None:
    output = (
        b"ActiveState=inactive\n"
        b"SubState=dead\n"
        b"MainPID=0\n"
        b"InvocationID=\n"
        b"ControlGroup=\n"
        b"NeedDaemonReload=yes\n"
    )
    executor = RecordingCommandExecutor(CommandResult(0, output), [])

    with pytest.raises(DeploymentError) as captured:
        FixedSystemctl(executor).show("helixweave-worker.service")

    assert captured.value.issue.code == "OPERATOR_SYSTEMD_RELOAD_REQUIRED"
    assert "--property=" in executor.calls[0][0][4]
    assert "NeedDaemonReload" in executor.calls[0][0][4]


@pytest.mark.parametrize(
    "unit",
    (
        "helixweave-worker.service",
        "helixweave-api.service",
        "helixweave-docker-rootless.service",
    ),
)
def test_service_start_stops_synchronously_when_identity_persistence_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    unit: str,
) -> None:
    service = (
        _worker_service_identity()
        if unit == "helixweave-worker.service"
        else _docker_service_identity(unit)
    )

    class SequencedProbe:
        def __init__(self) -> None:
            self.values = iter((None, service, None))

        def observe(self, **_kwargs):
            return next(self.values)

    class RecordingSystemctl:
        def __init__(self) -> None:
            self.calls: list[tuple[str, str]] = []

        def control(self, action: str, unit: str) -> None:
            self.calls.append((action, unit))

    systemctl = RecordingSystemctl()
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=systemctl,
        probe=SequencedProbe(),
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )

    def fail_write(_service: ServiceIdentity) -> None:
        raise fail(
            "OPERATOR_SERVICE_IDENTITY_UNAVAILABLE",
            "Service identity could not be persisted.",
        )

    monkeypatch.setattr(controller, "_write_identity", fail_write)
    with pytest.raises(DeploymentError) as captured:
        controller.start(
            OperatorRequest(
                operation="start",
                unit=unit,
                deployment_identity=IDENTITY,
                task_identity=TASK_IDENTITY,
            )
        )

    assert captured.value.issue.code == "OPERATOR_SERVICE_IDENTITY_UNAVAILABLE"
    assert systemctl.calls == [
        ("start", unit),
        ("stop", unit),
    ]
    diagnostics = [json.loads(line.split(" ", 1)[1]) for line in logs]
    failures = [d for d in diagnostics if d["status"] == "failure"]
    assert [(d["phase"], d["code"]) for d in failures] == [
        ("identity-persist", "OPERATOR_SERVICE_IDENTITY_UNAVAILABLE"),
    ]
    assert all(d["unit"] == unit for d in diagnostics)
    assert all(d["task_identity"] == TASK_IDENTITY for d in diagnostics)
    assert diagnostics[-1]["phase"] == "persist-cleanup-observe"
    assert diagnostics[-1]["status"] == "success"


def test_persist_and_cleanup_failures_are_logged_separately(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    service = _worker_service_identity()
    controller = SystemdServiceController(DeploymentLayout.isolated(tmp_path))

    def broken_write(_service):
        raise fail("OPERATOR_SERVICE_IDENTITY_UNAVAILABLE", "private write details")

    def broken_stop(*_args):
        raise fail("OPERATOR_SYSTEMCTL_FAILED", "private stop details")

    monkeypatch.setattr(controller, "_write_identity", broken_write)
    monkeypatch.setattr(controller.systemctl, "control", broken_stop)
    with pytest.raises(DeploymentError) as caught:
        controller._persist_started_service(service)
    assert caught.value.issue.code == "OPERATOR_SERVICE_RECOVERY_REQUIRED"
    records = [json.loads(line.split(" ", 1)[1]) for line in logs]
    assert [(r["phase"], r["code"]) for r in records if r["status"] == "failure"] == [
        ("identity-persist", "OPERATOR_SERVICE_IDENTITY_UNAVAILABLE"),
        ("persist-cleanup-stop", "OPERATOR_SYSTEMCTL_FAILED"),
    ]
    assert "private" not in "".join(logs)


def test_rootless_docker_start_waits_for_full_service_identity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    service = _docker_service_identity()

    class PendingThenReadyProbe:
        starting_calls = 0

        def observe(self, **_kwargs):
            return None

        def observe_starting(self, **_kwargs):
            self.starting_calls += 1
            if self.starting_calls < 3:
                raise operator_module._ServiceReadinessPending(
                    (
                        service.main_pid,
                        service.process_start_ticks,
                        service.invocation_identity,
                        service.boot_identity,
                    )
                )
            return service

    class RecordingSystemctl:
        calls: list[tuple[str, str]] = []

        def control(self, action: str, unit: str) -> None:
            self.calls.append((action, unit))

    now = [100.0]
    sleeps: list[float] = []
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])

    def advance(delay: float) -> None:
        sleeps.append(delay)
        now[0] += delay

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    persisted: list[ServiceIdentity] = []
    probe = PendingThenReadyProbe()
    systemctl = RecordingSystemctl()
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=systemctl,
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    monkeypatch.setattr(controller, "_write_identity", persisted.append)

    observed = controller.start(
        OperatorRequest(
            operation="start",
            unit="helixweave-docker-rootless.service",
            deployment_identity=IDENTITY,
            task_identity=TASK_IDENTITY,
        )
    )

    assert observed == service
    assert probe.starting_calls == 3
    assert systemctl.calls == [("start", "helixweave-docker-rootless.service")]
    assert sleeps == [0.1, 0.1]
    assert persisted == [service]


@pytest.mark.parametrize("unit", operator_module._READINESS_UNITS)
def test_socket_service_start_readiness_wait_is_bounded(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    unit: str,
) -> None:
    class PendingProbe:
        starting_calls = 0

        def observe(self, **_kwargs):
            return None

        def observe_starting(self, **_kwargs):
            self.starting_calls += 1
            raise operator_module._ServiceReadinessPending(
                (123, 456, IDENTITY, IDENTITY), entry_stages=(0, 0)
            )

    class RecordingSystemctl:
        calls: list[tuple[str, str]] = []

        def control(self, action: str, unit: str) -> None:
            self.calls.append((action, unit))
            now[0] += 5.0

    now = [0.0]
    sleeps: list[float] = []
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])

    def advance(delay: float) -> None:
        sleeps.append(delay)
        now[0] += delay

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    persisted: list[ServiceIdentity] = []
    probe = PendingProbe()
    systemctl = RecordingSystemctl()
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=systemctl,
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    monkeypatch.setattr(controller, "_write_identity", persisted.append)

    with pytest.raises(DeploymentError) as captured:
        controller.start(
            OperatorRequest(
                operation="start",
                unit=unit,
                deployment_identity=IDENTITY,
                task_identity=TASK_IDENTITY,
            )
        )

    assert captured.value.issue.code == "OPERATOR_SERVICE_START_FAILED"
    assert probe.starting_calls > 1
    assert sum(sleeps) == pytest.approx(10.0)
    assert now[0] == pytest.approx(15.0)
    assert all(0 < delay <= 0.1 for delay in sleeps)
    assert systemctl.calls == [("start", unit)]
    assert persisted == []


@pytest.mark.parametrize("unit", operator_module._READINESS_UNITS)
def test_socket_service_start_does_not_retry_hard_identity_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    unit: str,
) -> None:
    class HardFailureProbe:
        starting_calls = 0

        def observe(self, **_kwargs):
            return None

        def observe_starting(self, **_kwargs):
            self.starting_calls += 1
            raise fail(
                "OPERATOR_SERVICE_OBSERVE_FAILED",
                "Service identity could not be observed.",
            )

    probe = HardFailureProbe()
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=SimpleNamespace(control=lambda *_args: None),
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    monkeypatch.setattr(
        operator_module.time,
        "sleep",
        lambda _delay: pytest.fail("hard identity failure was retried"),
    )
    monkeypatch.setattr(
        controller,
        "_write_identity",
        lambda _service: pytest.fail("invalid service identity was persisted"),
    )

    with pytest.raises(DeploymentError) as captured:
        controller.start(
            OperatorRequest(
                operation="start",
                unit=unit,
                deployment_identity=IDENTITY,
                task_identity=TASK_IDENTITY,
            )
        )

    assert captured.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"
    assert probe.starting_calls == 1


def test_redis_start_keeps_single_observation_behavior(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    unit = "helixweave-redis.service"
    fields = _worker_service_identity().to_dict()
    for key in ("identity", "unit", "sockets"):
        fields.pop(key)
    service = ServiceIdentity.create(
        **fields, unit=unit, sockets=(SocketWitness("redis-queue", 1, 2, 3),)
    )

    class SequencedProbe:
        observe_calls = 0

        def observe(self, **_kwargs):
            self.observe_calls += 1
            return None if self.observe_calls == 1 else service

        def observe_starting(self, **_kwargs):
            pytest.fail("Redis start used readiness polling")

    probe = SequencedProbe()
    persisted: list[ServiceIdentity] = []
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=SimpleNamespace(control=lambda *_args: None),
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    monkeypatch.setattr(controller, "_write_identity", persisted.append)
    monkeypatch.setattr(
        operator_module.time,
        "sleep",
        lambda _delay: pytest.fail("non-Docker start slept"),
    )

    observed = controller.start(
        OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=IDENTITY,
            task_identity=TASK_IDENTITY,
        )
    )

    assert observed == service
    assert probe.observe_calls == 2
    assert persisted == [service]


def test_cleanup_recovery_resets_failed_unit_after_stop_already_completed(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    service = _worker_service_identity()

    class StoppedProbe:
        def observe(self, **_kwargs):
            return None

    class RecordingSystemctl:
        def __init__(self) -> None:
            self.calls: list[tuple[str, str]] = []

        def control(self, action: str, unit: str) -> None:
            self.calls.append((action, unit))

    systemctl = RecordingSystemctl()
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=systemctl,
        probe=StoppedProbe(),
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    monkeypatch.setattr(
        controller,
        "_read_identity",
        lambda _unit, *, required: service if required else None,
    )

    controller.recover_stop(
        OperatorRequest(
            operation="stop",
            unit="helixweave-worker.service",
            deployment_identity=service.deployment_identity,
            task_identity=TASK_IDENTITY,
            service_identity=service.identity,
        ),
        cleanup=True,
    )

    assert systemctl.calls == [("reset-failed", "helixweave-worker.service")]


def test_service_status_ignores_stale_identity_only_after_confirming_stopped(
    tmp_path: Path,
) -> None:
    prior = _worker_service_identity()

    class Probe:
        running = False

        def observe(
            self,
            *,
            unit: str,
            deployment_identity: str,
            task_identity: str,
        ) -> ServiceIdentity | None:
            if not self.running:
                return None
            return ServiceIdentity.create(
                unit=unit,
                deployment_identity=deployment_identity,
                task_identity=task_identity,
                main_pid=1234,
                process_start_ticks=5678,
                executable_device=42,
                executable_inode=84,
                cmdline_identity=OLD_PLATFORM_IDENTITY,
                boot_identity=OLD_ENCODE_IDENTITY,
                invocation_identity=OLD_BULK_IDENTITY,
                cgroup_identity=THIRD_IDENTITY,
                sockets=(),
            )

    probe = Probe()
    layout = DeploymentLayout.isolated(tmp_path / "host")
    layout.service_identities.mkdir(parents=True, mode=0o700)
    layout.service_identities.chmod(0o700)
    controller = SystemdServiceController(
        layout,
        systemctl=SimpleNamespace(),
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    controller._write_identity(prior)
    request = OperatorRequest(
        operation="status",
        unit=prior.unit,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        task_identity=f"task-{'d' * 32}",
    )

    assert controller.status(request) is None

    probe.running = True
    with pytest.raises(DeploymentError) as captured:
        controller.status(request)
    assert captured.value.issue.code == "OPERATOR_SERVICE_IDENTITY_MISMATCH"


def test_uninstall_removes_only_fixed_boundary_and_preserves_data(
    tmp_path: Path,
) -> None:
    root = tmp_path / "host"
    for fixed in UNINSTALL_BOUNDARY_FILES:
        path = root / str(fixed).lstrip("/")
        path.parent.mkdir(parents=True, exist_ok=True)
        linked_target = UNINSTALL_LINKED_BOUNDARY_TARGETS.get(fixed)
        if linked_target is None:
            path.write_bytes(b"boundary")
            path.chmod(0o444)
        else:
            path.symlink_to(linked_target)
    secret = root / "etc/helixweave/secrets.env"
    secret.write_text("SECRET=preserve\n")
    database = root / "var/lib/helixweave/database/live/platform.db"
    database.parent.mkdir(parents=True)
    database.write_bytes(b"preserve")
    executor = RecordingCommandExecutor(CommandResult(0), [])
    uninstaller = HostBoundaryUninstaller(
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        executor=executor,
        root_prefix=root,
    )

    callback_observations: list[tuple[bool, bool]] = []

    def before_control_removal() -> None:
        callback_observations.append(
            (
                (root / "usr/libexec/helixweave-operator").is_file(),
                (root / "etc/sudoers.d/helixweave-operator").is_file(),
            )
        )

    uninstaller.uninstall(before_control_removal=before_control_removal)

    assert callback_observations == [(True, True)]
    assert all(
        not (root / str(path).lstrip("/")).exists()
        and not (root / str(path).lstrip("/")).is_symlink()
        for path in UNINSTALL_BOUNDARY_FILES
    )
    assert secret.read_text() == "SECRET=preserve\n"
    assert database.read_bytes() == b"preserve"
    assert executor.calls == [(("/usr/bin/systemctl", "daemon-reload"), 15.0)]


def test_uninstall_link_contract_matches_bootstrap_boundary_inventory() -> None:
    assert UNINSTALL_LINKED_BOUNDARY_TARGETS == {
        spec.destination: bootstrap.HostBootstrapBackend._boundary_link_target(spec)
        for spec in bootstrap.LINKED_BOUNDARY_SPECS
    }


def test_uninstall_preflights_every_boundary_before_removing_anything(
    tmp_path: Path,
) -> None:
    root = tmp_path / "host"
    for fixed in UNINSTALL_BOUNDARY_FILES:
        path = root / str(fixed).lstrip("/")
        path.parent.mkdir(parents=True, exist_ok=True)
        linked_target = UNINSTALL_LINKED_BOUNDARY_TARGETS.get(fixed)
        if linked_target is None:
            path.write_bytes(b"boundary")
            path.chmod(0o444)
        else:
            path.symlink_to(linked_target)
    invalid = root / "etc/helixweave/redis.conf"
    invalid.unlink()
    invalid.symlink_to("/tmp/untrusted")
    executor = RecordingCommandExecutor(CommandResult(0), [])

    with pytest.raises(DeploymentError) as captured:
        HostBoundaryUninstaller(
            owner_uid=os.getuid(),
            owner_gid=os.getgid(),
            executor=executor,
            root_prefix=root,
        ).uninstall(before_control_removal=lambda: None)

    assert captured.value.issue.code == "OPERATOR_UNINSTALL_FAILED"
    assert executor.calls == []
    for fixed in UNINSTALL_BOUNDARY_FILES:
        path = root / str(fixed).lstrip("/")
        assert path.exists() or path.is_symlink()


def test_uninstall_restores_staged_boundaries_when_daemon_reload_fails(
    tmp_path: Path,
) -> None:
    root = tmp_path / "host"
    for fixed in UNINSTALL_BOUNDARY_FILES:
        path = root / str(fixed).lstrip("/")
        path.parent.mkdir(parents=True, exist_ok=True)
        linked_target = UNINSTALL_LINKED_BOUNDARY_TARGETS.get(fixed)
        if linked_target is None:
            path.write_bytes(b"boundary")
            path.chmod(0o444)
        else:
            path.symlink_to(linked_target)
    executor = RecordingCommandExecutor(CommandResult(1), [])

    with pytest.raises(DeploymentError) as captured:
        HostBoundaryUninstaller(
            owner_uid=os.getuid(),
            owner_gid=os.getgid(),
            executor=executor,
            root_prefix=root,
        ).uninstall(before_control_removal=lambda: None)

    assert captured.value.issue.code == "OPERATOR_UNINSTALL_FAILED"
    for fixed in UNINSTALL_BOUNDARY_FILES:
        path = root / str(fixed).lstrip("/")
        assert path.exists() or path.is_symlink()
        assert not path.with_name(f".{path.name}.helixweave-uninstall-pending").exists()


@pytest.mark.parametrize("repair_operation", ("install", "update"))
def test_bootstrap_repairs_a_post_commit_partial_uninstall_without_journal_deadlock(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    repair_operation: str,
) -> None:
    root = tmp_path / repair_operation
    root.mkdir()
    bootstrap_backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=root,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: True,
    )
    installed = bootstrap_backend.apply(
        operation="install",
        invoking_user="labadmin",
    )
    layout = DeploymentLayout.isolated(root)
    (layout.data_root / "operator").mkdir(parents=True, mode=0o700)
    journals = OperatorJournalStore(
        layout,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    uninstaller = HostBoundaryUninstaller(
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        executor=RecordingCommandExecutor(CommandResult(0), []),
        root_prefix=root,
    )
    sudoers_parent = root / "etc/sudoers.d"
    original_fsync = operator_module._fsync_directory
    injected = False

    def fail_after_sudoers_unlink(path: Path) -> None:
        nonlocal injected
        if path == sudoers_parent and not injected:
            injected = True
            raise OSError("injected post-commit fsync failure")
        original_fsync(path)

    monkeypatch.setattr(operator_module, "_fsync_directory", fail_after_sudoers_unlink)
    active = {
        "platform": OLD_PLATFORM_IDENTITY,
        "encode-runtime": OLD_ENCODE_IDENTITY,
        "bulk-rnaseq-runtime": OLD_BULK_IDENTITY,
    }
    state_identity = IDENTITY

    with pytest.raises(DeploymentError) as captured:
        with journals.operation(
            operation="uninstall",
            task_identity=TASK_IDENTITY,
            deployment_identity=state_identity,
            component=None,
            unit=None,
        ) as journal:
            journal.advance(
                "writers-stopped",
                write_fence=True,
                prior_active=active,
                candidate_active=active,
                evidence={
                    "prior_state_identity": state_identity,
                    "candidate_state_identity": state_identity,
                },
            )
            uninstaller.uninstall(before_control_removal=journal.complete)

    assert captured.value.issue.code == "OPERATOR_UNINSTALL_FAILED"
    assert injected
    assert not layout.operator_transaction_active.exists()
    assert (
        json.loads(
            (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
        )["phase"]
        == "complete"
    )
    assert not (root / "etc/sudoers.d/helixweave-operator").exists()
    assert (root / "usr/libexec/helixweave-operator").is_file()

    repaired = bootstrap_backend.apply(
        operation=repair_operation,
        invoking_user="labadmin",
    )

    assert repaired.closure_identity == installed.closure_identity
    assert bootstrap_backend.verify_selected_boundaries() == installed.closure_identity
    assert (root / "etc/sudoers.d/helixweave-operator").is_file()
    assert (root / "usr/libexec/helixweave-operator").is_file()


@pytest.mark.parametrize(
    "error",
    [
        RuntimeError("/private/reference secret=value"),
        PermissionError(errno.EACCES, "/private/reference secret=value"),
        fail("BACKEND_PRIVATE", "/private/reference secret=value"),
    ],
)
def test_backend_errors_are_replaced_by_one_redacted_failure(
    error: Exception, monkeypatch: pytest.MonkeyPatch
) -> None:
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )

    class FailingBackend:
        def execute(self, request, *, bundle_path):
            del request, bundle_path
            raise error

    with pytest.raises(DeploymentError) as caught:
        execute_request(
            ("stage", "platform", IDENTITY, TASK_IDENTITY),
            backend=FailingBackend(),
        )

    assert caught.value.issue.code == "OPERATOR_OPERATION_FAILED"
    assert caught.value.issue.message == "Operator action failed."
    assert "private" not in str(caught.value)
    assert "secret" not in str(caught.value)
    records = [json.loads(line.split(" ", 1)[1]) for line in logs]
    diagnostic = records[-1]
    assert diagnostic["phase"] == "operator-execute"
    assert diagnostic["status"] == "failure"
    assert diagnostic["error_type"] == type(error).__name__
    assert diagnostic["task_identity"] == TASK_IDENTITY
    if isinstance(error, DeploymentError):
        assert diagnostic["code"] == error.issue.code
    elif isinstance(error, OSError):
        assert diagnostic["errno"] == errno.EACCES
    assert "private" not in "".join(logs) and "secret" not in "".join(logs)

    def broken_log(*_args):
        raise RuntimeError("logging unavailable")

    monkeypatch.setattr(operator_module.syslog, "syslog", broken_log)
    with pytest.raises(DeploymentError) as again:
        execute_request(
            ("stage", "platform", IDENTITY, TASK_IDENTITY), backend=FailingBackend()
        )
    assert again.value.issue == caught.value.issue


def test_start_receipt_binds_task_process_executable_cmdline_and_socket_contract() -> (
    None
):
    service = _worker_service_identity()
    backend = RecordingBackend(OperatorOutcome("running", service=service))

    receipt = execute_request(
        ("start", "helixweave-worker.service", IDENTITY, TASK_IDENTITY),
        backend=backend,
    )

    assert receipt["service_identity"] == service.to_dict()
    assert service.identity.startswith("sha256-")
    assert service.main_pid == 1234
    assert service.process_start_ticks == 5678
    assert service.executable_device == 42
    assert service.executable_inode == 84
    assert service.cmdline_identity == f"sha256-{'d' * 64}"
    assert service.invocation_identity == f"sha256-{'f' * 64}"
    assert service.cgroup_identity == f"sha256-{'1' * 64}"


def test_status_observes_the_current_service_identity_without_a_prior_identity() -> (
    None
):
    service = _worker_service_identity()
    backend = RecordingBackend(OperatorOutcome("running", service=service))

    receipt = execute_request(
        (
            "status",
            "helixweave-worker.service",
            IDENTITY,
            TASK_IDENTITY,
        ),
        backend=backend,
    )

    assert receipt["state"] == "running"
    assert receipt["service_identity"] == service.to_dict()


def test_status_can_report_stopped_without_a_service_identity() -> None:
    receipt = execute_request(
        ("status", "helixweave-worker.service", IDENTITY, TASK_IDENTITY),
        backend=RecordingBackend(OperatorOutcome("stopped")),
    )

    assert receipt["state"] == "stopped"
    assert "service_identity" not in receipt


@pytest.mark.parametrize(
    ("operation", "state"), (("stop", "stopped"), ("cleanup", "clean"))
)
def test_bound_service_receipt_retains_the_prior_identity(
    operation: str,
    state: str,
) -> None:
    receipt = execute_request(
        (
            operation,
            "helixweave-worker.service",
            IDENTITY,
            TASK_IDENTITY,
            SERVICE_IDENTITY,
        ),
        backend=RecordingBackend(OperatorOutcome(state)),
    )

    assert receipt["prior_service_identity"] == SERVICE_IDENTITY


def test_service_socket_contract_is_unit_specific() -> None:
    api_socket = SocketWitness(name="api-http", device=1, inode=2, kernel_inode=3)

    with pytest.raises(DeploymentError) as caught:
        ServiceIdentity.create(
            unit="helixweave-worker.service",
            deployment_identity=IDENTITY,
            task_identity=TASK_IDENTITY,
            main_pid=1,
            process_start_ticks=1,
            executable_device=1,
            executable_inode=1,
            cmdline_identity=IDENTITY,
            boot_identity=IDENTITY,
            invocation_identity=IDENTITY,
            cgroup_identity=IDENTITY,
            sockets=(api_socket,),
        )

    assert caught.value.issue.code == "OPERATOR_SERVICE_IDENTITY_INVALID"


def _unix_socket_probe(
    tmp_path: Path,
    *,
    kernel_inode: int = 4567,
    owned_inode: int | None = None,
    flags: str = "00010000",
) -> tuple[LinuxServiceProbe, Path]:
    proc_root = tmp_path / "proc"
    cgroup_root = tmp_path / "cgroup"
    fd_root = proc_root / "123/fd"
    fd_root.mkdir(parents=True)
    group = cgroup_root / "system.slice/helixweave-redis.service"
    group.mkdir(parents=True)
    (group / "cgroup.procs").write_text("123\n", encoding="ascii")
    (fd_root / "3").symlink_to(f"socket:[{owned_inode or kernel_inode}]")
    socket_path = tmp_path / "run/redis.sock"
    socket_path.parent.mkdir(parents=True)
    filesystem_witness = SimpleNamespace(
        st_mode=stat.S_IFSOCK | 0o660,
        st_nlink=1,
        st_dev=41,
        st_ino=84,
        st_uid=os.getuid(),
        st_gid=os.getgid(),
        st_size=0,
        st_mtime_ns=1,
        st_ctime_ns=2,
    )
    (proc_root / "net").mkdir()
    (proc_root / "net/unix").write_text(
        "Num RefCount Protocol Flags Type St Inode Path\n"
        f"00000000: 00000002 00000000 {flags} 0001 01 "
        f"{kernel_inode} {socket_path}\n",
        encoding="utf-8",
    )
    probe = LinuxServiceProbe(
        SimpleNamespace(),
        proc_root=proc_root,
        cgroup_root=cgroup_root,
        unix_sockets={
            "helixweave-redis.service": socket_path,
            "helixweave-docker-rootless.service": tmp_path / "run/docker.sock",
        },
        filesystem_socket_stat=lambda _path: filesystem_witness,
    )
    return probe, socket_path


def test_linux_service_probe_binds_filesystem_and_kernel_socket_inodes(
    tmp_path: Path,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path)
    witnesses = probe._socket_witnesses(
        unit="helixweave-redis.service",
        cgroup="/system.slice/helixweave-redis.service",
        main_pid=123,
    )

    assert witnesses == (
        SocketWitness(
            "redis-queue",
            41,
            84,
            4567,
        ),
    )


@pytest.mark.parametrize("connected_first", (True, False))
def test_unix_listener_ignores_connected_rows_without_changing_identity(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    connected_first: bool,
) -> None:
    probe, path = _unix_socket_probe(tmp_path)
    table = probe.proc_root / "net/unix"
    header, listener = table.read_text().splitlines()
    connected = f"00000000: 00000003 00000000 00000000 0001 03 9999 {path}"
    records = [connected, listener] if connected_first else [listener, connected]
    table.write_text("\n".join([header, *records]) + "\n")
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )

    witnesses = probe._socket_witnesses(
        unit="helixweave-redis.service",
        cgroup="/system.slice/helixweave-redis.service",
        main_pid=123,
    )

    assert witnesses == (SocketWitness("redis-queue", 41, 84, 4567),)
    assert json.loads(logs[-1].split(" ", 1)[1]) == {
        "phase": "unix-listener",
        "code": "OK",
        "unit": "helixweave-redis.service",
    }
    assert str(path) not in "".join(logs)


@pytest.mark.parametrize(
    "case", ("connected-only", "two-listeners", "bad-connected-inode")
)
def test_unix_connected_rows_do_not_weaken_unique_listener_requirement(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    case: str,
) -> None:
    probe, path = _unix_socket_probe(tmp_path)
    table = probe.proc_root / "net/unix"
    header, listener = table.read_text().splitlines()
    connected = f"00000000: 00000003 00000000 00000000 0001 03 9999 {path}"
    rows = {
        "connected-only": [connected],
        "two-listeners": [listener, listener.replace("4567", "5678"), connected],
        "bad-connected-inode": [listener, connected.replace("9999", "0")],
    }
    table.write_text("\n".join([header, *rows[case]]) + "\n")
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
        )
    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"
    assert (
        json.loads(logs[-1].split(" ", 1)[1])["code"]
        == {
            "connected-only": "LISTENER_MISSING",
            "two-listeners": "LISTENER_AMBIGUOUS",
            "bad-connected-inode": "UNIX_SOCKET_ROW_INVALID",
        }[case]
    )


def test_status_diagnostic_identifies_mismatch_without_rebinding_or_leaking(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    saved = _worker_service_identity()
    values = saved.to_dict()
    values.pop("identity")
    values["main_pid"] += 1
    observed = ServiceIdentity.create(**values)
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path),
        probe=SimpleNamespace(observe=lambda **_kw: observed),
    )
    monkeypatch.setattr(controller, "_read_identity", lambda *_a, **_kw: saved)
    monkeypatch.setattr(
        controller, "_write_identity", lambda *_a: pytest.fail("status wrote identity")
    )
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    request = OperatorRequest(
        operation="status",
        unit=saved.unit,
        deployment_identity=saved.deployment_identity,
        task_identity=TASK_IDENTITY,
    )
    with pytest.raises(DeploymentError) as caught:
        controller.status(request)
    assert caught.value.issue.code == "OPERATOR_SERVICE_IDENTITY_MISMATCH"
    assert json.loads(logs[-1].split(" ", 1)[1]) == {
        "phase": "service-identity",
        "code": "IDENTITY_MISMATCH",
        "unit": saved.unit,
        "task_identity": TASK_IDENTITY,
        "differing_fields": ["identity", "main_pid"],
    }

    # Logging is not part of the identity authority or the error outcome.
    def unavailable_log(*_args):
        raise OSError("/private/token=secret")

    monkeypatch.setattr(operator_module.syslog, "syslog", unavailable_log)
    with pytest.raises(DeploymentError) as caught:
        controller.status(request)
    assert caught.value.issue.code == "OPERATOR_SERVICE_IDENTITY_MISMATCH"
    assert "secret" not in str(caught.value)


def _api_start_probe(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    probe, _ = _unix_socket_probe(tmp_path)
    unit = "helixweave-api.service"
    group = probe.cgroup_root / "system.slice" / unit
    group.mkdir()
    (group / "cgroup.procs").write_text("123\n")
    process = probe.proc_root / "123"
    (process / "stat").write_bytes(b"123 (python) " + b"0 " * 19 + b"5678\n")
    (process / "cmdline").write_bytes(b"python\x00-m\x00encode_pipeline\x00api\x00")
    (process / "exe").symlink_to(Path(sys.executable).resolve())
    (process / "status").write_text("Uid:\t997 997 997 997\nGid:\t456 456 456 456\n")
    monkeypatch.setattr(
        operator_module.pwd,
        "getpwnam",
        lambda _name: SimpleNamespace(pw_uid=997, pw_gid=987),
    )
    monkeypatch.setattr(
        operator_module.grp, "getgrnam", lambda _name: SimpleNamespace(gr_gid=456)
    )
    forms = tuple(
        (command, (process / "exe").stat())
        for command in (
            b"verified-api-dispatcher\0",
            b"verified-api-launcher\0",
            (process / "cmdline").read_bytes(),
        )
    )
    monkeypatch.setattr(
        probe,
        "_candidate_launch_forms",
        lambda identity, command: (
            forms if identity == IDENTITY and command == "api" else ()
        ),
    )
    boot = probe.proc_root / "sys/kernel/random/boot_id"
    boot.parent.mkdir(parents=True)
    boot.write_text("00112233-4455-6677-8899-aabbccddeeff\n")
    (probe.proc_root / "net/tcp").write_text("header\n")
    (probe.proc_root / "net/tcp6").write_text("header\n")
    values = dict(
        ActiveState="inactive",
        SubState="dead",
        MainPID="0",
        InvocationID="a" * 32,
        ControlGroup=f"/system.slice/{unit}",
        NeedDaemonReload="no",
    )

    def control(action, name):
        assert (action, name) == ("start", unit)
        values.update(ActiveState="active", SubState="running", MainPID="123")

    systemctl = SimpleNamespace(control=control, show=lambda _unit: dict(values))
    probe.systemctl = systemctl
    monkeypatch.setattr(
        probe,
        "_cgroup_socket_stat",
        lambda *_args, **_kwargs: SimpleNamespace(st_dev=41, st_ino=4567),
    )
    controller = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        systemctl=systemctl,
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    request = OperatorRequest(
        operation="start",
        unit=unit,
        deployment_identity=IDENTITY,
        task_identity=TASK_IDENTITY,
    )
    return controller, probe, request, values


def test_api_observe_failure_is_distinct_from_persist_and_public_conversion(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    controller, probe, request, _values = _api_start_probe(tmp_path, monkeypatch)
    logs = []
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    error = fail("OPERATOR_SERVICE_OBSERVE_FAILED", "private detail")

    def observe(**_kwargs):
        raise error

    monkeypatch.setattr(probe, "observe_starting", observe)
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persist called")
    )
    with pytest.raises(DeploymentError) as caught:
        controller.start(request)
    assert caught.value is error
    records = [json.loads(line.split(" ", 1)[1]) for line in logs]
    failures = [r for r in records if r.get("status") == "failure"]
    assert [(r["phase"], r["code"]) for r in failures] == [
        ("strong-observe", "OPERATOR_SERVICE_OBSERVE_FAILED")
    ]
    assert failures[0]["unit"] == request.unit
    assert failures[0]["task_identity"] == request.task_identity
    assert not any(r["phase"].startswith("identity-persist") for r in records)
    assert "private" not in "".join(logs)


def test_api_start_waits_for_same_invocation_then_persists_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    controller, probe, request, _ = _api_start_probe(tmp_path, monkeypatch)
    persisted = []
    monkeypatch.setattr(controller, "_write_identity", persisted.append)
    now = [0.0]
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])

    def ready(delay):
        assert delay == 0.1
        assert persisted == []
        now[0] += delay
        (probe.proc_root / "net/tcp").write_text(
            "header\n0: 0100007F:1F40 00000000:0000 0A 0 0 0 997 0 4567\n"
        )

    monkeypatch.setattr(operator_module.time, "sleep", ready)
    observed = controller.start(request)
    assert persisted == [observed]
    assert now[0] == 0.1
    assert observed.main_pid == 123
    assert observed.sockets == (SocketWitness("api-http", 41, 4567, 4567),)


@pytest.mark.parametrize("case", ("changed-fields", "invalid-stat", "logging-failure"))
def test_rejected_observe_diagnoses_the_same_snapshots_without_retry_or_persist(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, case: str
) -> None:
    controller, probe, request, values = _api_start_probe(tmp_path, monkeypatch)
    process = probe.proc_root / "123"
    executable = (process / "exe").stat()
    witness_fields = (
        "st_dev",
        "st_ino",
        "st_mode",
        "st_uid",
        "st_gid",
        "st_nlink",
        "st_size",
        "st_mtime_ns",
        "st_ctime_ns",
    )
    final_executable = SimpleNamespace(
        **{
            k: getattr(executable, k) + (1 if case == "changed-fields" else 0)
            for k in witness_fields
        }
    )
    snapshots = []
    read_counts = {}
    original_read = Path.read_bytes
    original_stat = Path.stat

    def captured_stat(path, *args, **kwargs):
        if path == process / "exe":
            snapshots.append(path)
            assert len(snapshots) <= 2, "diagnostic re-read executable"
            return executable if len(snapshots) == 1 else final_executable
        return original_stat(path, *args, **kwargs)

    def captured_read(path):
        if path in (process / "stat", process / "cmdline"):
            read_counts[path.name] = read_counts.get(path.name, 0) + 1
            assert read_counts[path.name] <= 2, "diagnostic re-read process"
        return original_read(path)

    def socket_observation(**_kwargs):
        if case == "changed-fields":
            values.update(
                ActiveState="activating",
                SubState="start",
                MainPID="456",
                InvocationID="b" * 32,
                ControlGroup="/private/secret",
                NeedDaemonReload="yes",
            )
            (process / "stat").write_bytes(b"123 (python) " + b"0 " * 19 + b"9999\n")
        elif case == "invalid-stat":
            (process / "stat").write_bytes(b") " + b"0 " * 19 + b"5678\n")
        if case != "invalid-stat":
            (process / "cmdline").write_bytes(b"/private/secret\0")
        return (SocketWitness("api-http", 41, 4567, 4567),)

    candidate_forms = probe._candidate_launch_forms(IDENTITY, "api")
    form_reads = []

    def unavailable_forms(*_args):
        form_reads.append(True)
        if len(form_reads) == 1:
            return candidate_forms
        raise RuntimeError("/private/secret")

    monkeypatch.setattr(Path, "stat", captured_stat)
    monkeypatch.setattr(Path, "read_bytes", captured_read)
    monkeypatch.setattr(probe, "_socket_witnesses", socket_observation)
    monkeypatch.setattr(probe, "_candidate_launch_forms", unavailable_forms)
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )
    monkeypatch.setattr(
        operator_module.time, "sleep", lambda _s: pytest.fail("retried")
    )
    logs = []

    def log(_priority, text):
        if case == "logging-failure":
            raise ValueError("secret log failure")
        logs.append(text)

    monkeypatch.setattr(operator_module.syslog, "syslog", log)
    with pytest.raises(DeploymentError) as caught:
        controller.start(request)
    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"
    assert "secret" not in str(caught.value)
    assert read_counts == {"stat": 2, "cmdline": 2} and len(snapshots) == 2
    if case == "logging-failure":
        return
    record = next(
        json.loads(s.split(" ", 1)[1])
        for s in logs
        if json.loads(s.split(" ", 1)[1])["phase"] == "process-stability"
    )
    expected = (
        ["systemd." + k for k in FixedSystemctl._SHOW_PROPERTIES]
        + ["process_start_ticks"]
        + ["executable." + k for k in witness_fields]
        + ["cmdline"]
        if case == "changed-fields"
        else ["stat_parse_validity"]
    )
    assert record["changed_fields"] == expected
    assert record["stat_parse_validity"] == {
        "before": True,
        "after": case != "invalid-stat",
    }
    assert record["launcher_forms"] == {"before": "unknown", "after": "unknown"}
    assert "secret" not in "".join(logs)


def _docker_start_probe(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    controller, probe, request, values = _api_start_probe(tmp_path, monkeypatch)
    unit = "helixweave-docker-rootless.service"
    group = probe.cgroup_root / "system.slice" / unit
    group.mkdir()
    (group / "cgroup.procs").write_text("123\n")
    values["ControlGroup"] = f"/system.slice/{unit}"
    probe.unix_sockets[unit] = probe.unix_sockets["helixweave-redis.service"]
    process = probe.proc_root / "123"
    uid, gid = os.getuid(), os.getgid()
    (process / "status").write_text(
        f"Uid:\t{uid} {uid} {uid} {uid}\nGid:\t{gid} {gid} {gid} {gid}\n"
    )
    monkeypatch.setattr(
        operator_module.pwd,
        "getpwnam",
        lambda _name: SimpleNamespace(pw_uid=uid, pw_gid=gid),
    )
    forms = (
        ((b"fixed-rootless-script\0",), Path(sys.executable).stat()),
        (((process / "cmdline").read_bytes(),), Path(sys.executable).stat()),
    )
    monkeypatch.setattr(probe, "_docker_launch_forms", lambda: forms)

    def control(action, name):
        assert (action, name) == ("start", unit)
        values.update(ActiveState="active", SubState="running", MainPID="123")

    controller.systemctl.control = control
    now = [0.0]
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])
    monkeypatch.setattr(
        operator_module.time, "sleep", lambda d: now.__setitem__(0, now[0] + d)
    )
    return controller, probe, replace(request, unit=unit), values, now


@pytest.mark.parametrize("during_observation", (False, True))
def test_docker_start_accepts_only_verified_script_to_rootlesskit_exec(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, during_observation: bool
) -> None:
    controller, probe, request, _values, now = _docker_start_probe(
        tmp_path, monkeypatch
    )
    process = probe.proc_root / "123"
    shell = tmp_path / "shell"
    shell.write_bytes(b"fixed-shell")
    forms = (
        ((b"fixed-rootless-script\0",), shell.stat()),
        ((b"fixed-rootlesskit-parent\0",), Path(sys.executable).stat()),
    )
    monkeypatch.setattr(probe, "_docker_launch_forms", lambda: forms)

    def set_stage(stage):
        (process / "exe").unlink()
        (process / "exe").symlink_to(
            shell if stage == 0 else Path(sys.executable).resolve()
        )
        (process / "cmdline").write_bytes(forms[stage][0][0])

    set_stage(0)
    original = probe._socket_witnesses
    observations = []

    def sockets(**kwargs):
        observations.append(1)
        if during_observation:
            set_stage(1)
        return original(**kwargs)

    monkeypatch.setattr(probe, "_socket_witnesses", sockets)

    def advance(delay):
        now[0] += delay
        set_stage(1)

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    saved = []
    monkeypatch.setattr(controller, "_write_identity", saved.append)
    result = controller.start(request)
    assert saved == [result] and len(observations) == 2
    assert result.cmdline_identity == operator_module._bytes_identity(forms[1][0][0])
    assert result.main_pid == 123 and result.process_start_ticks == 5678
    assert now[0] == pytest.approx(0.1)


@pytest.mark.parametrize("case", ("unknown", "restart", "timeout", "status-exec"))
def test_docker_exec_readiness_does_not_accept_unknown_or_unstable_process(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, case: str
) -> None:
    controller, probe, request, values, now = _docker_start_probe(tmp_path, monkeypatch)
    process = probe.proc_root / "123"
    forms = (
        ((b"fixed-rootless-script\0",), Path(sys.executable).stat()),
        ((b"fixed-rootlesskit-parent\0",), Path(sys.executable).stat()),
    )
    monkeypatch.setattr(probe, "_docker_launch_forms", lambda: forms)
    (process / "cmdline").write_bytes(
        b"unknown\0" if case == "unknown" else forms[0][0][0]
    )
    monkeypatch.setattr(
        controller, "_write_identity", lambda _v: pytest.fail("persisted")
    )

    def advance(delay):
        assert case in {"restart", "timeout"}, "hard failure retried"
        now[0] += delay
        if case == "restart":
            values["InvocationID"] = "b" * 32
            (process / "cmdline").write_bytes(forms[1][0][0])

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    if case == "status-exec":
        values.update(ActiveState="active", SubState="running", MainPID="123")
        original = probe._socket_witnesses

        def sockets(**kwargs):
            (process / "cmdline").write_bytes(forms[1][0][0])
            return original(**kwargs)

        monkeypatch.setattr(probe, "_socket_witnesses", sockets)
    with pytest.raises(DeploymentError) as caught:
        if case == "status-exec":
            probe.observe(
                unit=request.unit,
                deployment_identity=IDENTITY,
                task_identity=TASK_IDENTITY,
            )
        else:
            controller.start(request)
    assert caught.value.issue.code == (
        "OPERATOR_SERVICE_START_FAILED"
        if case == "timeout"
        else "OPERATOR_SERVICE_OBSERVE_FAILED"
    )
    assert now[0] == pytest.approx(
        15.0 if case == "timeout" else 0.1 if case == "restart" else 0
    )


def test_docker_launch_forms_come_from_verified_script_and_shipped_unit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    probe, _ = _unix_socket_probe(tmp_path)
    script = b"#!/bin/sh\n# fixed fixture\n"
    unit = (TEMPLATES / "helixweave-docker-rootless.service").read_bytes()
    witness = SimpleNamespace(st_mode=stat.S_IFREG | 0o555, st_uid=0, st_gid=0)
    monkeypatch.setattr(
        operator_module, "verify_stable_operator_boundary", lambda: IDENTITY
    )
    monkeypatch.setattr(
        operator_module,
        "_DOCKER_ROOTLESS_SCRIPT_SHA256",
        hashlib.sha256(script).hexdigest(),
    )
    monkeypatch.setattr(
        operator_module,
        "read_regular_file",
        lambda path, **_kw: (
            script if str(path) == "/usr/bin/dockerd-rootless.sh" else unit,
            witness,
        ),
    )
    original = Path.stat
    monkeypatch.setattr(
        Path,
        "stat",
        lambda path, *a, **kw: (
            witness
            if str(path) in {"/bin/sh", "/usr/bin/rootlesskit"}
            else original(path, *a, **kw)
        ),
    )
    forms = probe._docker_launch_forms()
    assert len(forms) == 2 and len(forms[0][0]) == 1 and len(forms[1][0]) == 4
    assert forms[0][0][0].startswith(b"/bin/sh\0/usr/bin/dockerd-rootless.sh\0")
    assert all(
        c.startswith(
            b"rootlesskit\0--state-dir=/run/helixweave/docker/dockerd-rootless\0"
        )
        and c.endswith(b"--group=0\0")
        for c in forms[1][0]
    )
    assert any(b"--net=gvisor-tap-vsock\0--mtu=65520\0" in c for c in forms[1][0])
    monkeypatch.setattr(operator_module, "_DOCKER_ROOTLESS_SCRIPT_SHA256", "0" * 64)
    with pytest.raises(OSError):
        probe._docker_launch_forms()


@pytest.mark.parametrize("boundary", ("fd", "pid-directory"))
def test_docker_proc_enoent_repeats_full_observation_before_persisting(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, boundary: str
) -> None:
    controller, probe, request, _, now = _docker_start_probe(tmp_path, monkeypatch)
    operation = "readlink" if boundary == "fd" else "scandir"
    original = getattr(os, operation)
    scans = []
    logs = []
    persisted = []

    def vanishing(path, *args, **kwargs):
        if str(path).startswith(str(probe.proc_root / "123/fd")):
            scans.append(path)
            if len(scans) == 1:
                raise FileNotFoundError(errno.ENOENT, "private path must not be logged")
        return original(path, *args, **kwargs)

    monkeypatch.setattr(os, operation, vanishing)
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _priority, text: logs.append(text)
    )
    monkeypatch.setattr(controller, "_write_identity", persisted.append)
    service = controller.start(request)
    assert len(scans) == 2 and now[0] == 0.1
    assert persisted == [service]
    assert service.main_pid == 123 and service.process_start_ticks == 5678
    assert service.sockets == (SocketWitness("bulk-docker", 41, 84, 4567),)
    diagnostics = [
        json.loads(line.split(" ", 1)[1])
        for line in logs
        if line.startswith("helixweave-operator-phase ")
    ]
    assert [
        (d["phase"], d["status"]) for d in diagnostics if d["status"] != "begin"
    ] == [
        ("start-preflight-observe", "success"),
        ("systemctl-start", "success"),
        ("strong-observe", "success"),
        ("identity-persist", "success"),
    ]
    assert "private" not in "".join(logs)


@pytest.mark.parametrize(
    "failure",
    (
        "deadline",
        "permission",
        "restart",
        "start-time",
        "exit",
        "main-missing",
        "socket-swap",
        "other-missing",
    ),
)
def test_docker_proc_scan_failure_is_narrow_and_process_bound(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    controller, probe, request, values, now = _docker_start_probe(tmp_path, monkeypatch)
    original = os.readlink
    calls = []
    logs = []

    def missing(path, *args, **kwargs):
        if str(path).startswith(str(probe.proc_root / "123/fd")):
            calls.append(path)
            if failure == "main-missing":
                (probe.proc_root / "123/stat").unlink()
            if failure == "permission":
                raise PermissionError(errno.EACCES, "private")
            raise FileNotFoundError(errno.ENOENT, "private")
        return original(path, *args, **kwargs)

    monkeypatch.setattr(os, "readlink", missing)
    if failure == "other-missing":
        (probe.proc_root / "net/unix").unlink()
    elif failure == "socket-swap":
        original_stat = probe.filesystem_socket_stat

        def swapped(path):
            value = original_stat(path)
            return SimpleNamespace(
                **{**vars(value), "st_ino": value.st_ino + len(calls)}
            )

        monkeypatch.setattr(probe, "filesystem_socket_stat", swapped)

    def advance(delay):
        assert failure in {"deadline", "restart", "start-time", "exit"}, (
            "hard error retried"
        )
        now[0] += delay
        if failure == "restart":
            values["InvocationID"] = "b" * 32
        elif failure == "start-time":
            (probe.proc_root / "123/stat").write_bytes(
                b"123 (python) " + b"0 " * 19 + b"9999\n"
            )
        elif failure == "exit":
            values.update(ActiveState="failed", SubState="dead", MainPID="0")

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )
    monkeypatch.setattr(
        operator_module.syslog, "syslog", lambda _p, text: logs.append(text)
    )
    with pytest.raises(DeploymentError) as caught:
        controller.start(request)
    assert caught.value.issue.code == (
        "OPERATOR_SERVICE_START_FAILED"
        if failure in {"deadline", "exit"}
        else "OPERATOR_SERVICE_OBSERVE_FAILED"
    )
    assert [
        json.loads(s.split(" ", 1)[1])["phase"]
        for s in logs
        if s.startswith("helixweave-operator-phase ")
        and json.loads(s.split(" ", 1)[1])["status"] != "begin"
    ] == [
        "start-preflight-observe",
        "systemctl-start",
        "strong-observe",
    ]
    if failure == "deadline":
        assert now[0] == pytest.approx(15.0)


@pytest.mark.parametrize(
    "unit", ("helixweave-redis.service", "helixweave-docker-rootless.service")
)
def test_proc_scan_pending_is_not_a_status_retry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, unit: str
) -> None:
    probe, _ = _unix_socket_probe(tmp_path)

    def missing(_path):
        raise FileNotFoundError(errno.ENOENT, "gone")

    monkeypatch.setattr(os, "scandir", missing)
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit=unit, cgroup="/system.slice/helixweave-redis.service", main_pid=123
        )
    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


def _worker_start_probe(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    controller, probe, _request, values = _api_start_probe(tmp_path, monkeypatch)
    unit = "helixweave-worker.service"
    group = probe.cgroup_root / "system.slice" / unit
    group.mkdir()
    (group / "cgroup.procs").write_text("123\n")
    process = probe.proc_root / "123"
    (process / "status").write_text("Uid:\t123 123 123 123\nGid:\t456 456 456 456\n")
    monkeypatch.setattr(
        operator_module.pwd,
        "getpwnam",
        lambda _name: SimpleNamespace(pw_uid=123, pw_gid=456),
    )
    values["ControlGroup"] = f"/system.slice/{unit}"
    forms = tuple(
        (command, (process / "exe").stat())
        for command in (
            b"verified-dispatcher\0",
            b"verified-candidate-launcher\0",
            b"verified-final\0",
        )
    )
    (process / "cmdline").write_bytes(forms[0][0])
    monkeypatch.setattr(
        probe,
        "_worker_launch_forms",
        lambda identity: forms if identity == IDENTITY else (),
    )

    def start(action, name):
        assert (action, name) == ("start", unit)
        values.update(ActiveState="active", SubState="running", MainPID="123")

    probe.systemctl.control = start
    request = OperatorRequest(
        operation="start",
        unit=unit,
        deployment_identity=IDENTITY,
        task_identity=TASK_IDENTITY,
    )
    now = [0.0]
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])
    return controller, probe, request, values, forms, now


@pytest.mark.parametrize("command", ("api", "worker"))
@pytest.mark.parametrize(
    ("launcher_revision", "expected_sha256"),
    [
        pytest.param(
            "89400d6670154446e62f3607f99c38cb0b9fe00f",
            "9665d1c245604e90347c42e1216d7f2e223d24008ffbe7473e511af9f24ba904",
            id="previous",
        ),
        pytest.param(
            "8460744a2674892358c0ed119c261361cfda79b4",
            "36e37e33665c54a0a8a77f1282924646993f09ccd889fc2e63110c7d7a4c818b",
            id="locked-runner",
        ),
        pytest.param(
            "current",
            "9fd3e6f9acdfa8204ae2592dfd7ffc9dbc7dd9e768600c727867214f6b4de91f",
            id="current",
        ),
        pytest.param("unknown", None, id="unknown"),
    ],
)
def test_service_argv_is_derived_from_bound_release_launcher(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    command: str,
    launcher_revision: str,
    expected_sha256: str | None,
) -> None:
    relative = "payload/platform/bin/helixweave-service"
    if launcher_revision in {"current", "unknown"}:
        content = (TEMPLATES / "helixweave-service").read_bytes()
        if launcher_revision == "unknown":
            content += b"\n# unreviewed release template\n"
    else:
        content = subprocess.run(
            [
                "git",
                "show",
                f"{launcher_revision}:src/encode_pipeline/deployment/templates/helixweave-service",
            ],
            cwd=ROOT,
            check=True,
            capture_output=True,
        ).stdout
    if expected_sha256 is not None:
        assert hashlib.sha256(content).hexdigest() == expected_sha256
    manifest, payload = manifest_for("platform", extra_payload={relative: content})
    manifest = type(manifest).create(
        component=manifest.component,
        contracts=manifest.contracts,
        files=tuple(
            replace(f, mode=0o555) if f.path == relative else f for f in manifest.files
        ),
    )
    bundle = tmp_path / "platform.tar"
    write_bundle(bundle, manifest, payload)
    layout = DeploymentLayout.isolated(tmp_path / "host")
    BundleStore(layout).stage(bundle)
    probe = LinuxServiceProbe(
        SimpleNamespace(), layout=layout, owner_uid=os.getuid(), owner_gid=os.getgid()
    )
    monkeypatch.setattr(
        operator_module, "verify_stable_operator_boundary", lambda: IDENTITY
    )
    if launcher_revision == "unknown":
        with pytest.raises(OSError):
            probe._candidate_launch_forms(manifest.identity, command)
        return
    forms = probe._candidate_launch_forms(manifest.identity, command)
    if command == "worker":
        assert forms == probe._worker_launch_forms(manifest.identity)
    release = layout.platform_releases / manifest.identity
    main = runpy.run_path(str(release / relative))["main"]
    calls = []
    monkeypatch.setitem(
        main.__globals__,
        "_fixed_release",
        lambda: (release, release / "payload/platform/lib/python3.12/site-packages"),
    )
    monkeypatch.setattr(
        os, "execve", lambda executable, argv, env: calls.append((executable, argv))
    )
    assert main((command,)) == 70  # execve was recorded, not executed.
    assert forms[2][0] == b"\0".join(a.encode() for a in calls[0][1]) + b"\0"
    assert str(release).encode() in forms[1][0] and str(release).encode() in forms[2][0]
    logs = []
    monkeypatch.setattr(operator_module.syslog, "syslog", lambda _p, s: logs.append(s))
    # The forms used for diagnostics come from these verified candidate bytes,
    # not from the observed command. Unknown/other-candidate argv stays unknown.
    for before, after, names in (
        (forms[0][0], forms[1][0], ("dispatcher", "platform-launcher")),
        (forms[1][0], forms[2][0], ("platform-launcher", "final-entry")),
        (forms[2][0], b"private-token/unknown\0", ("final-entry", "unknown")),
    ):
        probe._stability_diagnostic(
            unit=f"helixweave-{command}.service",
            deployment_identity=manifest.identity,
            task_identity=TASK_IDENTITY,
            values={},
            final_values={},
            closing=12,
            final_closing=12,
            start_ticks=1,
            final_start_ticks=1,
            executable=forms[0][1],
            final_executable=forms[0][1],
            cmdline=before,
            final_cmdline=after,
        )
        record = json.loads(logs[-1].split(" ", 1)[1])
        assert record["launcher_forms"] == dict(zip(("before", "after"), names))
        assert record["changed_fields"] == ["cmdline"]
    assert str(release) not in "".join(logs)
    assert "private-token" not in "".join(logs)
    binary = release / relative
    binary.chmod(0o755)
    binary.write_bytes(content + b"# drift\n")
    binary.chmod(0o555)
    with pytest.raises(OSError):
        probe._candidate_launch_forms(manifest.identity, command)


@pytest.mark.parametrize(
    ("command_name", "method", "exec_during_observation", "skip_launcher"),
    (
        ("worker", "start", False, False),
        ("worker", "start", True, False),
        ("worker", "recover_observe", False, False),
        ("api", "start", True, False),
        ("api", "start", False, True),
        ("api", "recover_start", True, False),
        ("api", "recover_observe", True, False),
    ),
)
def test_service_start_only_persists_final_verified_entry(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    command_name: str,
    method: str,
    exec_during_observation: bool,
    skip_launcher: bool,
) -> None:
    if command_name == "worker":
        controller, probe, request, values, forms, now = _worker_start_probe(
            tmp_path, monkeypatch
        )
    else:
        controller, probe, request, values = _api_start_probe(tmp_path, monkeypatch)
        forms = probe._candidate_launch_forms(IDENTITY, "api")
        (probe.proc_root / "123/cmdline").write_bytes(forms[0][0])
        now = [0.0]
        monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])
        if skip_launcher:
            (probe.proc_root / "net/tcp").write_text(
                "header\n0: 0100007F:1F40 00000000:0000 0A 0 0 0 997 0 4567\n"
            )
    if method == "recover_observe":
        values.update(ActiveState="active", SubState="running", MainPID="123")
    persisted = []
    monkeypatch.setattr(controller, "_write_identity", persisted.append)
    command = probe.proc_root / "123/cmdline"
    if exec_during_observation:
        original = probe._socket_witnesses

        def exec_to_launcher(**kwargs):
            try:
                return original(**kwargs)
            finally:
                if command.read_bytes() == forms[0][0]:
                    command.write_bytes(forms[1][0])

        monkeypatch.setattr(probe, "_socket_witnesses", exec_to_launcher)

    def advance(delay):
        assert not persisted
        now[0] += delay
        stage = next(
            i for i, form in enumerate(forms) if form[0] == command.read_bytes()
        )
        command.write_bytes(forms[2 if skip_launcher else min(stage + 1, 2)][0])
        if command_name == "api" and stage == 2:
            # Reaching final argv alone is not readiness: the listener appears
            # only after another complete observation of the final process.
            (probe.proc_root / "net/tcp").write_text(
                "header\n0: 0100007F:1F40 00000000:0000 0A 0 0 0 997 0 4567\n"
            )

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    observed = getattr(controller, method)(request)
    assert persisted == [observed]
    assert (
        observed.cmdline_identity == "sha256-" + hashlib.sha256(forms[2][0]).hexdigest()
    )
    assert observed.main_pid == 123 and observed.process_start_ticks == 5678
    if command_name == "api":
        assert observed.sockets == (SocketWitness("api-http", 41, 4567, 4567),)


@pytest.mark.parametrize(
    "failure",
    ("unknown", "regress-during-observe", "regress-between-observes", "stuck"),
)
def test_api_entry_transition_is_not_arbitrary_process_adoption(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    controller, probe, request, _values = _api_start_probe(tmp_path, monkeypatch)
    forms = probe._candidate_launch_forms(IDENTITY, "api")
    command = probe.proc_root / "123/cmdline"
    command.write_bytes(b"foreign-candidate\0" if failure == "unknown" else forms[1][0])
    now = [0.0]
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )
    if failure == "regress-during-observe":

        def regress(**_kwargs):
            command.write_bytes(forms[0][0])
            raise operator_module._ServiceReadinessPending()

        monkeypatch.setattr(probe, "_socket_witnesses", regress)

    def advance(delay):
        assert failure in {"regress-between-observes", "stuck"}, "hard mismatch retried"
        now[0] += delay
        if failure == "regress-between-observes":
            assert now[0] == 0.1, "regression retried"
            command.write_bytes(forms[0][0])

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    with pytest.raises(DeploymentError) as caught:
        controller.start(request)
    assert caught.value.issue.code == (
        "OPERATOR_SERVICE_START_FAILED"
        if failure == "stuck"
        else "OPERATOR_SERVICE_OBSERVE_FAILED"
    )
    if failure == "stuck":
        assert now[0] == pytest.approx(15.0)


@pytest.mark.parametrize(
    "failure",
    ("wrong-candidate", "unknown", "exec-unknown", "restart", "exit", "stuck"),
)
def test_worker_start_fails_closed_without_persisting_transient_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, failure: str
) -> None:
    controller, probe, request, values, _forms, now = _worker_start_probe(
        tmp_path, monkeypatch
    )
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )
    command = probe.proc_root / "123/cmdline"
    if failure == "wrong-candidate":
        request = replace(request, deployment_identity=OLD_PLATFORM_IDENTITY)
    elif failure == "unknown":
        command.write_bytes(b"foreign-command\0")
    elif failure == "exec-unknown":
        original = probe._socket_witnesses

        def unknown_exec(**kwargs):
            result = original(**kwargs)
            command.write_bytes(b"foreign-command\0")
            return result

        monkeypatch.setattr(probe, "_socket_witnesses", unknown_exec)

    def advance(delay):
        assert failure in {"stuck", "restart", "exit"}, "hard mismatch retried"
        now[0] += delay
        if failure == "restart":
            values["InvocationID"] = "b" * 32
        elif failure == "exit":
            values.update(ActiveState="failed", SubState="dead", MainPID="0")

    monkeypatch.setattr(operator_module.time, "sleep", advance)
    with pytest.raises(DeploymentError) as caught:
        controller.start(request)
    assert caught.value.issue.code == (
        "OPERATOR_SERVICE_START_FAILED"
        if failure in {"stuck", "exit"}
        else "OPERATOR_SERVICE_OBSERVE_FAILED"
    )
    if failure == "stuck":
        assert now[0] == pytest.approx(15.0)


@pytest.mark.parametrize(
    "failure", ("exit", "restart", "restart-ready", "late-success")
)
def test_api_readiness_does_not_adopt_a_restart_exit_or_late_success(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    failure: str,
) -> None:
    controller, probe, request, values = _api_start_probe(tmp_path, monkeypatch)
    now = [0.0]
    monkeypatch.setattr(operator_module.time, "monotonic", lambda: now[0])
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )

    def change(delay):
        now[0] += delay
        if failure == "exit":
            values.update(ActiveState="failed", SubState="dead", MainPID="0")
        elif failure == "restart":
            values["InvocationID"] = "b" * 32
        else:
            if failure == "restart-ready":
                values["InvocationID"] = "b" * 32
            (probe.proc_root / "net/tcp").write_text(
                "header\n0: 0100007F:1F40 00000000:0000 0A 0 0 0 997 0 4567\n"
            )
            original = probe._cgroup_socket_stat

            def slow(*args, **kwargs):
                result = original(*args, **kwargs)
                if failure == "late-success":
                    now[0] = 15.0
                return result

            monkeypatch.setattr(probe, "_cgroup_socket_stat", slow)

    monkeypatch.setattr(operator_module.time, "sleep", change)
    with pytest.raises(DeploymentError) as captured:
        controller.start(request)
    assert captured.value.issue.code == (
        "OPERATOR_SERVICE_OBSERVE_FAILED"
        if failure in {"restart", "restart-ready"}
        else "OPERATOR_SERVICE_START_FAILED"
    )


@pytest.mark.parametrize(
    "failure", ("wrong-listener", "foreign-owner", "cgroup", "unstable-process")
)
def test_api_missing_listener_does_not_mask_hard_identity_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    failure: str,
) -> None:
    controller, probe, request, _ = _api_start_probe(tmp_path, monkeypatch)
    if failure in {"wrong-listener", "foreign-owner"}:
        endpoint = "00000000" if failure == "wrong-listener" else "0100007F"
        (probe.proc_root / "net/tcp").write_text(
            f"header\n0: {endpoint}:1F40 00000000:0000 0A 0 0 0 997 0 4567\n"
        )
        monkeypatch.setattr(probe, "_cgroup_socket_stat", lambda *_a, **_k: None)
    elif failure == "cgroup":
        (probe.cgroup_root / "system.slice" / request.unit / "cgroup.procs").write_text(
            "999\n"
        )
    else:
        original = probe._socket_witnesses

        def change_process(**kwargs):
            try:
                return original(**kwargs)
            finally:
                (probe.proc_root / "123/cmdline").write_bytes(b"wrong-command\x00")

        monkeypatch.setattr(probe, "_socket_witnesses", change_process)
    monkeypatch.setattr(
        operator_module.time, "sleep", lambda _d: pytest.fail("retried")
    )
    monkeypatch.setattr(
        controller, "_write_identity", lambda _s: pytest.fail("persisted")
    )
    with pytest.raises(DeploymentError) as captured:
        controller.start(request)
    assert captured.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


@pytest.mark.parametrize("pending_boundary", ("socket", "listener"))
def test_linux_service_start_probe_only_retries_absent_socket_or_listener(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    pending_boundary: str,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path)
    if pending_boundary == "socket":

        def missing_socket(_path: Path) -> os.stat_result:
            raise FileNotFoundError

        monkeypatch.setattr(probe, "filesystem_socket_stat", missing_socket)
    else:
        (probe.proc_root / "net/unix").write_text(
            "Num RefCount Protocol Flags Type St Inode Path\n",
            encoding="utf-8",
        )

    with pytest.raises(operator_module._ServiceReadinessPending):
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
            allow_socket_pending=True,
        )


def test_linux_service_probe_rejects_kernel_socket_owned_by_another_cgroup(
    tmp_path: Path,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path, owned_inode=9999)
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
            allow_socket_pending=True,
        )

    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


def test_linux_service_probe_rejects_stale_non_listening_proc_socket(
    tmp_path: Path,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path, flags="00000000")
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
            allow_socket_pending=True,
        )

    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


def test_linux_service_probe_rejects_filesystem_socket_swap(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path)
    observations = iter(
        (
            probe.filesystem_socket_stat(_socket_path),
            SimpleNamespace(
                st_mode=stat.S_IFSOCK | 0o660,
                st_nlink=1,
                st_dev=41,
                st_ino=85,
                st_uid=os.getuid(),
                st_gid=os.getgid(),
                st_size=0,
                st_mtime_ns=3,
                st_ctime_ns=4,
            ),
        )
    )
    monkeypatch.setattr(
        probe, "filesystem_socket_stat", lambda _path: next(observations)
    )
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
            allow_socket_pending=True,
        )

    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


@pytest.mark.parametrize("bounded_source", ("fds", "proc-net-unix"))
def test_linux_service_probe_applies_socket_scan_bounds_incrementally(
    tmp_path: Path,
    bounded_source: str,
) -> None:
    probe, _socket_path = _unix_socket_probe(tmp_path, owned_inode=9999)
    if bounded_source == "fds":
        probe._MAX_PROC_FDS = 1
        (probe.proc_root / "123/fd/4").symlink_to("socket:[8888]")
    else:
        probe._MAX_PROC_NET_UNIX_BYTES = 32
    with pytest.raises(DeploymentError) as caught:
        probe._socket_witnesses(
            unit="helixweave-redis.service",
            cgroup="/system.slice/helixweave-redis.service",
            main_pid=123,
        )

    assert caught.value.issue.code == "OPERATOR_SERVICE_OBSERVE_FAILED"


def test_only_supported_units_are_exposed() -> None:
    assert SERVICE_UNITS == (
        "helixweave-redis.service",
        "helixweave-docker-rootless.service",
        "helixweave-api.service",
        "helixweave-worker.service",
    )
    assert "docker.service" not in SERVICE_UNITS


def test_encode_runtime_inventory_is_bounded_canonical_and_path_free() -> None:
    inventory = _encode_runtime_inventory()
    request = EncodeRuntimePrepareRequest.create(
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        authority_platform_identity=SERVICE_IDENTITY,
        prior_state_identity=IDENTITY,
        candidate_state_identity=SERVICE_IDENTITY,
    )
    receipt = EncodeRuntimePrepareReceipt.create(
        request_identity=request.identity,
        deployment_identity=IDENTITY,
        inventory=inventory,
    )

    assert EncodeRuntimeInventory.from_dict(inventory.to_dict()) == inventory
    assert EncodeRuntimePrepareReceipt.from_dict(receipt.to_dict()) == receipt
    assert receipt.entry_count == len(inventory.entries)
    assert receipt.inventory_size == len(inventory.to_bytes())
    assert "entries" not in receipt.to_dict()
    assert b"/var/" not in inventory.to_bytes()
    assert any(" " in item.path for item in inventory.entries)


def test_encode_runtime_inventory_rejects_a_symlink_escape() -> None:
    raw = _encode_runtime_inventory().to_dict()
    escaped = dict(raw["entries"][-1])
    target = "../../../../etc/passwd"
    escaped.update(
        target=target,
        size=len(target),
        sha256=hashlib.sha256(target.encode()).hexdigest(),
    )
    raw["entries"][-1] = escaped

    with pytest.raises(DeploymentError) as caught:
        EncodeRuntimeInventory.from_dict(raw)

    assert caught.value.issue.code == "ENCODE_RUNTIME_PREPARE_RECEIPT_INVALID"


def test_encode_runtime_root_is_frozen_in_place_with_safe_relative_symlinks(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    inventory = _encode_runtime_inventory()
    root = layout.encode_runtime_active_root(IDENTITY)
    root.mkdir(parents=True)
    for entry in inventory.entries:
        path = root / entry.path
        path.parent.mkdir(parents=True, exist_ok=True)
        if entry.kind == "symlink":
            path.symlink_to(entry.target)
        else:
            path.write_bytes(b"snakemake" if entry.path.endswith("/snakemake") else b"")
            path.chmod(0o600)
    inventory_path = root / ".helixweave-runtime-inventory.json"
    inventory_path.write_bytes(inventory.to_bytes())
    inventory_path.chmod(0o600)
    for path in sorted(root.rglob("*"), key=lambda item: len(item.parts), reverse=True):
        if path.is_dir() and not path.is_symlink():
            path.chmod(0o700)
    root.chmod(0o700)
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    preparer = SystemdEncodeRuntimePreparer(
        layout,
        service_uid=owner_uid,
        service_gid=owner_gid,
        root_uid=owner_uid,
        root_gid=owner_gid,
        command_runner=lambda _argv: pytest.fail("systemd must not run"),
    )

    preparer._verify_and_freeze(root, inventory)
    preparer._verify_frozen_tree(root, inventory)

    assert stat.S_IMODE(root.stat().st_mode) == 0o555
    assert stat.S_IMODE((root / "runner/bin/snakemake").stat().st_mode) == 0o555
    assert stat.S_IMODE(inventory_path.stat().st_mode) == 0o444
    assert os.readlink(root / "runner/bin/snakemake-link") == "snakemake"


def test_materialized_encode_verifier_uses_final_prefix_hash_and_real_markers(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    environment_content = b"name: tool\ndependencies:\n  - samtools=1.20\n"
    root = layout.encode_runtime_active_root(IDENTITY)
    full_hash = snakemake_environment_hash(
        root / "conda-envs",
        environment_content,
    )
    entries = EncodeRuntimeInventory.create(
        (
            EncodeRuntimeEntry(
                f"conda-envs/{full_hash}.env_setup_done",
                "file",
                hashlib.sha256(b"").hexdigest(),
                0,
                0o444,
                None,
            ),
            EncodeRuntimeEntry(
                f"conda-envs/{full_hash}/bin/samtools",
                "file",
                hashlib.sha256(b"samtools").hexdigest(),
                len(b"samtools"),
                0o555,
                None,
            ),
            EncodeRuntimeEntry(
                "mamba-root/bin/activate",
                "file",
                hashlib.sha256(b"activate").hexdigest(),
                len(b"activate"),
                0o555,
                None,
            ),
            EncodeRuntimeEntry(
                "runner/bin/conda",
                "file",
                hashlib.sha256(b"conda").hexdigest(),
                len(b"conda"),
                0o555,
                None,
            ),
            EncodeRuntimeEntry(
                "runner/bin/snakemake",
                "file",
                hashlib.sha256(b"snakemake").hexdigest(),
                len(b"snakemake"),
                0o555,
                None,
            ),
            EncodeRuntimeEntry(
                "runner/libexec/micromamba",
                "file",
                hashlib.sha256(b"micromamba").hexdigest(),
                len(b"micromamba"),
                0o555,
                None,
            ),
        )
    )
    root.mkdir(parents=True)
    content_by_path = {
        f"conda-envs/{full_hash}.env_setup_done": b"",
        f"conda-envs/{full_hash}/bin/samtools": b"samtools",
        "mamba-root/bin/activate": b"activate",
        "runner/bin/conda": b"conda",
        "runner/bin/snakemake": b"snakemake",
        "runner/libexec/micromamba": b"micromamba",
    }
    for entry in entries.entries:
        path = root / entry.path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content_by_path[entry.path])
        path.chmod(0o700 if entry.mode == 0o555 else 0o600)
    inventory_path = root / ".helixweave-runtime-inventory.json"
    inventory_path.write_bytes(entries.to_bytes())
    inventory_path.chmod(0o600)
    for path in sorted(root.rglob("*"), key=lambda item: len(item.parts), reverse=True):
        if path.is_dir() and not path.is_symlink():
            path.chmod(0o700)
    root.chmod(0o700)
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    preparer = SystemdEncodeRuntimePreparer(
        layout,
        service_uid=owner_uid,
        service_gid=owner_gid,
        root_uid=owner_uid,
        root_gid=owner_gid,
        command_runner=lambda _argv: pytest.fail("systemd must not run"),
    )
    preparer._verify_and_freeze(root, entries)

    source = layout.encode_runtimes / IDENTITY / "payload/contracts/encode-runtime"
    environment_path = source / "workflow/envs/tool.yml"
    environment_path.parent.mkdir(parents=True)
    environment_path.write_bytes(environment_content)
    environment_path.chmod(0o444)
    index_path = source / "package-index.json"
    index_path.write_bytes(b"{}")
    index_path.chmod(0o444)
    import encode_pipeline.deployment.native_contracts as native_contracts

    monkeypatch.setattr(
        native_contracts,
        "parse_encode_runtime_index",
        lambda _content: SimpleNamespace(
            environments=(
                {
                    "environment_path": "workflow/envs/runner.yml",
                },
                {
                    "environment_path": "workflow/envs/tool.yml",
                },
            )
        ),
    )

    observed = verify_materialized_encode_runtime(
        layout,
        IDENTITY,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    assert observed.deployment_identity == IDENTITY
    assert observed.tree_identity == entries.tree_identity


def test_encode_runtime_failed_build_is_quarantined_without_deletion(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    destination = layout.encode_runtime_active_root(IDENTITY)
    destination.mkdir(parents=True)
    evidence = destination / "evidence.txt"
    evidence.write_text("preserve")
    request = EncodeRuntimePrepareRequest.create(
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        authority_platform_identity=SERVICE_IDENTITY,
        prior_state_identity=IDENTITY,
        candidate_state_identity=SERVICE_IDENTITY,
    )
    preparer = SystemdEncodeRuntimePreparer(
        layout,
        service_uid=os.getuid(),
        service_gid=os.getgid(),
        root_uid=os.getuid(),
        root_gid=os.getgid(),
        command_runner=lambda _argv: pytest.fail("systemd must not run"),
    )

    preparer._quarantine_failed(destination, request)

    failed = layout.encode_runtime_failed(IDENTITY, TASK_IDENTITY)
    assert not destination.exists()
    assert (failed / "evidence.txt").read_text() == "preserve"
    assert stat.S_IMODE(failed.stat().st_mode) == 0o500


def test_systemd_bulk_preparer_uses_fixed_canonical_exchange_and_unit(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    root = layout.bulk_runtime_prepare_root
    root.mkdir(parents=True)
    root.chmod(0o750)
    request = BulkRuntimePrepareRequest.create(
        operation="verify",
        task_identity=TASK_IDENTITY,
        candidate_bulk_identity=THIRD_IDENTITY,
        authority_platform_identity=IDENTITY,
        prior_state_identity=SERVICE_IDENTITY,
        candidate_state_identity=SERVICE_IDENTITY,
        docker_service_identity=IDENTITY,
        docker_client_identity=SERVICE_IDENTITY,
        docker_endpoint_identity=THIRD_IDENTITY,
        docker_daemon_uid=owner_uid,
        docker_daemon_gid=owner_gid,
    )
    expected_receipt = BulkRuntimePrepareReceipt.create(
        request_identity=request.identity,
        candidate_bulk_identity=THIRD_IDENTITY,
        runtime_identity=IDENTITY,
        image_set_identity=SERVICE_IDENTITY,
        image_count=2,
    )
    commands: list[tuple[str, ...]] = []

    def run(argv: tuple[str, ...]) -> int:
        commands.append(argv)
        layout.bulk_runtime_prepare_receipt.write_bytes(
            (
                json.dumps(
                    expected_receipt.to_dict(), sort_keys=True, separators=(",", ":")
                )
                + "\n"
            ).encode()
        )
        layout.bulk_runtime_prepare_receipt.chmod(0o600)
        return 0

    preparer = SystemdBulkRuntimePreparer(
        layout,
        service_uid=owner_uid,
        service_gid=owner_gid,
        root_uid=owner_uid,
        root_gid=owner_gid,
        command_runner=run,
        boundary_observer=lambda _uid, _gid: BulkDockerBoundary(
            SERVICE_IDENTITY,
            THIRD_IDENTITY,
            owner_uid,
            owner_gid,
        ),
    )

    observed = preparer.prepare(request)

    assert observed == expected_receipt
    assert commands == [
        (
            "/usr/bin/systemctl",
            "--no-ask-password",
            "start",
            "--",
            "helixweave-bulk-runtime-prepare.service",
        )
    ]
    assert (
        layout.bulk_runtime_prepare_request.read_bytes()
        == (
            json.dumps(request.to_dict(), sort_keys=True, separators=(",", ":")) + "\n"
        ).encode()
    )
    assert stat.S_IMODE(layout.bulk_runtime_prepare_request.stat().st_mode) == 0o640
    assert stat.S_IMODE(layout.bulk_runtime_prepare_receipt.stat().st_mode) == 0o600
    assert stat.S_IMODE((root / "operation.lock").stat().st_mode) == 0o600


@pytest.mark.parametrize(
    ("operation", "database_mode", "backup_receipt_identity"),
    (
        ("activate", "fresh-candidate", None),
        ("activate", "existing-live", OLD_PLATFORM_IDENTITY),
        ("rollback", "existing-live", OLD_PLATFORM_IDENTITY),
    ),
)
def test_database_prepare_dispatcher_accepts_canonical_request(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    operation: str,
    database_mode: str,
    backup_receipt_identity: str | None,
) -> None:
    request = DatabasePrepareRequest.create(
        operation=operation,
        database_mode=database_mode,
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        prior_state_identity=SERVICE_IDENTITY,
        candidate_state_identity=THIRD_IDENTITY,
        action_receipt_identity=IDENTITY,
        backup_receipt_identity=backup_receipt_identity,
        target_schema_heads=("schema-v1",),
    )
    request_path = tmp_path / "prepare.json"
    request_path.write_bytes(canonical_json_bytes(request.to_dict()))
    request_path.chmod(0o640)
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-db-prepare"))
    read_request = namespace["_read_request"]
    read_request.__globals__["REQUEST"] = request_path
    original_fstat = os.fstat

    def root_owned_fstat(descriptor: int):
        observed = original_fstat(descriptor)
        return SimpleNamespace(
            st_mode=observed.st_mode,
            st_nlink=observed.st_nlink,
            st_uid=0,
            st_gid=os.getegid(),
            st_size=observed.st_size,
            st_dev=observed.st_dev,
            st_ino=observed.st_ino,
            st_mtime_ns=observed.st_mtime_ns,
            st_ctime_ns=observed.st_ctime_ns,
        )

    with monkeypatch.context() as scoped:
        scoped.setattr(read_request.__globals__["os"], "fstat", root_owned_fstat)
        observed = read_request()

    assert observed == request.to_dict()


@pytest.mark.parametrize("encoding", ("missing-newline", "extra-newline", "pretty"))
def test_database_prepare_dispatcher_rejects_noncanonical_request(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    encoding: str,
) -> None:
    request = DatabasePrepareRequest.create(
        operation="rollback",
        database_mode="existing-live",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        prior_state_identity=SERVICE_IDENTITY,
        candidate_state_identity=THIRD_IDENTITY,
        action_receipt_identity=IDENTITY,
        backup_receipt_identity=OLD_PLATFORM_IDENTITY,
        target_schema_heads=("schema-v1",),
    )
    if encoding == "missing-newline":
        content = canonical_json_bytes(request.to_dict())[:-1]
    elif encoding == "extra-newline":
        content = canonical_json_bytes(request.to_dict()) + b"\n"
    else:
        content = (
            json.dumps(request.to_dict(), indent=2, sort_keys=True) + "\n"
        ).encode()
    request_path = tmp_path / "prepare.json"
    request_path.write_bytes(content)
    request_path.chmod(0o640)
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-db-prepare"))
    read_request = namespace["_read_request"]
    read_request.__globals__["REQUEST"] = request_path
    original_fstat = os.fstat

    def root_owned_fstat(descriptor: int):
        observed = original_fstat(descriptor)
        return SimpleNamespace(
            st_mode=observed.st_mode,
            st_nlink=observed.st_nlink,
            st_uid=0,
            st_gid=os.getegid(),
            st_size=observed.st_size,
            st_dev=observed.st_dev,
            st_ino=observed.st_ino,
            st_mtime_ns=observed.st_mtime_ns,
            st_ctime_ns=observed.st_ctime_ns,
        )

    with monkeypatch.context() as scoped:
        scoped.setattr(read_request.__globals__["os"], "fstat", root_owned_fstat)
        with pytest.raises(ValueError):
            read_request()


@pytest.mark.parametrize(
    ("encoding", "expected_exit"),
    (
        ("canonical", 0),
        ("missing-newline", 65),
        ("extra-newline", 65),
        ("pretty", 65),
    ),
)
def test_database_prepare_dispatcher_validates_canonical_child_receipt(
    monkeypatch: pytest.MonkeyPatch,
    encoding: str,
    expected_exit: int,
) -> None:
    request = DatabasePrepareRequest.create(
        operation="activate",
        database_mode="existing-live",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        prior_state_identity=SERVICE_IDENTITY,
        candidate_state_identity=THIRD_IDENTITY,
        action_receipt_identity=IDENTITY,
        backup_receipt_identity=OLD_PLATFORM_IDENTITY,
        target_schema_heads=("schema-v1",),
    )
    receipt = DatabasePrepareReceipt.create(
        request_identity=request.identity,
        database_before_identity=SERVICE_IDENTITY,
        database_after_identity=THIRD_IDENTITY,
        schema_heads=("schema-v1",),
    )
    if encoding == "canonical":
        content = canonical_json_bytes(receipt.to_dict())
    elif encoding == "missing-newline":
        content = canonical_json_bytes(receipt.to_dict())[:-1]
    elif encoding == "extra-newline":
        content = canonical_json_bytes(receipt.to_dict()) + b"\n"
    else:
        content = (
            json.dumps(receipt.to_dict(), indent=2, sort_keys=True) + "\n"
        ).encode()
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-db-prepare"))
    main = namespace["main"]
    written: list[bytes] = []

    def run(_argv, *, stdout, **_kwargs):
        stdout.write(content)
        return SimpleNamespace(returncode=0)

    with monkeypatch.context() as scoped:
        scoped.setattr(main.__globals__["os"], "environ", {})
        scoped.setattr(main.__globals__["subprocess"], "run", run)
        scoped.setitem(main.__globals__, "_read_request", request.to_dict)
        scoped.setitem(main.__globals__, "_launcher", lambda _identity: Path("/fixed"))
        scoped.setitem(main.__globals__, "_write_receipt", written.append)
        observed_exit = main([])

    assert observed_exit == expected_exit
    assert written == ([content] if expected_exit == 0 else [])


def test_database_prepare_dispatcher_canonical_renderer_matches_authority() -> None:
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-db-prepare"))
    render = namespace["_canonical_json_bytes"]
    value = {"unicode": "核", "nested": {"b": 2, "a": 1}}

    assert render(value) == canonical_json_bytes(value)
    with pytest.raises(ValueError):
        render({"invalid": float("nan")})


def test_database_prepare_dispatcher_loads_in_isolated_stdlib_python() -> None:
    program = (
        "import json,runpy,sys\n"
        "namespace=runpy.run_path(sys.argv[1])\n"
        "value={'unicode':'核','nested':{'b':2,'a':1}}\n"
        "expected=(json.dumps(value,allow_nan=False,ensure_ascii=False,"
        "separators=(',',':'),sort_keys=True)+'\\n').encode('utf-8')\n"
        "raise SystemExit(0 if namespace['_canonical_json_bytes'](value)==expected else 1)\n"
    )

    completed = subprocess.run(
        (
            "/usr/bin/python3",
            "-I",
            "-S",
            "-c",
            program,
            str(TEMPLATES / "helixweave-db-prepare"),
        ),
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        cwd="/",
        env={"LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "PATH": "/usr/bin"},
        timeout=10,
        check=False,
    )

    assert completed.returncode == 0
    assert completed.stdout == b""
    assert completed.stderr == b""


_CANONICAL_LAUNCHERS = (
    "helixweave-operator-action",
    "helixweave-encode-runtime-prepare",
)


def _canonical_launcher_documents(
    launcher: str,
) -> tuple[dict[str, object], dict[str, object]]:
    if launcher == "helixweave-operator-action":
        request = DeploymentActionRequest.create(
            phase="admit",
            operation="activate",
            component="platform",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            authority_platform_identity=IDENTITY,
            prior_state_identity=SERVICE_IDENTITY,
            candidate_state_identity=THIRD_IDENTITY,
            candidate_active={
                "platform": IDENTITY,
                "encode-runtime": SERVICE_IDENTITY,
                "bulk-rnaseq-runtime": THIRD_IDENTITY,
            },
        )
        receipt = DeploymentActionReceipt.create(
            request_identity=request.identity,
            status="admitted",
            compatibility="compatible",
            database_before_identity=IDENTITY,
            accepted_schema_heads=("head",),
            target_schema_heads=("head",),
            migration_inventory_identity=SERVICE_IDENTITY,
            known_schema_revisions=("ancestor",),
            migration_required=False,
            rollback_supported=True,
            api_contract_sha256="a" * 64,
            native_identities={
                "platform": IDENTITY,
                "encode-runtime": SERVICE_IDENTITY,
                "bulk-rnaseq-runtime": THIRD_IDENTITY,
            },
            frontend_identity=IDENTITY,
            reference_compatibility_identity=SERVICE_IDENTITY,
            readiness={
                check: ReadinessCheck("ready", "READY", IDENTITY)
                for check in VERIFICATION_CHECKS
            },
        )
        return request.to_dict(), receipt.to_dict()
    if launcher == "helixweave-encode-runtime-prepare":
        request = EncodeRuntimePrepareRequest.create(
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            authority_platform_identity=SERVICE_IDENTITY,
            prior_state_identity=IDENTITY,
            candidate_state_identity=SERVICE_IDENTITY,
        )
        receipt = EncodeRuntimePrepareReceipt.create(
            request_identity=request.identity,
            deployment_identity=IDENTITY,
            inventory=_encode_runtime_inventory(),
        )
        return request.to_dict(), receipt.to_dict()
    raise AssertionError(launcher)


def _document_encoding(value: dict[str, object], encoding: str) -> bytes:
    canonical = canonical_json_bytes(value)
    if encoding == "canonical":
        return canonical
    if encoding == "missing-newline":
        return canonical[:-1]
    if encoding == "extra-newline":
        return canonical + b"\n"
    if encoding == "pretty":
        return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()
    raise AssertionError(encoding)


@pytest.mark.parametrize("launcher", _CANONICAL_LAUNCHERS)
@pytest.mark.parametrize(
    "encoding", ("canonical", "missing-newline", "extra-newline", "pretty")
)
def test_candidate_launcher_validates_canonical_request_bytes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    launcher: str,
    encoding: str,
) -> None:
    request, _receipt = _canonical_launcher_documents(launcher)
    path = tmp_path / "request.json"
    path.write_bytes(_document_encoding(request, encoding))
    path.chmod(0o640)
    namespace = runpy.run_path(str(TEMPLATES / launcher))
    read_request = namespace["_request"]
    read_request.__globals__["REQUEST"] = path
    original_fstat = os.fstat

    def root_owned_fstat(descriptor: int):
        observed = original_fstat(descriptor)
        return SimpleNamespace(
            st_mode=observed.st_mode,
            st_nlink=observed.st_nlink,
            st_uid=0,
            st_gid=os.getegid(),
            st_size=observed.st_size,
            st_dev=observed.st_dev,
            st_ino=observed.st_ino,
            st_mtime_ns=observed.st_mtime_ns,
            st_ctime_ns=observed.st_ctime_ns,
        )

    with monkeypatch.context() as scoped:
        scoped.setattr(read_request.__globals__["os"], "fstat", root_owned_fstat)
        if encoding == "canonical":
            assert read_request() == request
        else:
            with pytest.raises(ValueError):
                read_request()


@pytest.mark.parametrize("launcher", _CANONICAL_LAUNCHERS)
@pytest.mark.parametrize(
    ("encoding", "expected_exit"),
    (
        ("canonical", 0),
        ("missing-newline", 65),
        ("extra-newline", 65),
        ("pretty", 65),
    ),
)
def test_candidate_launcher_validates_canonical_child_receipt_bytes(
    monkeypatch: pytest.MonkeyPatch,
    launcher: str,
    encoding: str,
    expected_exit: int,
) -> None:
    request, receipt = _canonical_launcher_documents(launcher)
    content = _document_encoding(receipt, encoding)
    namespace = runpy.run_path(str(TEMPLATES / launcher))
    main = namespace["main"]
    written: list[bytes] = []

    def run(_argv, *, stdout, **_kwargs):
        stdout.write(content)
        return SimpleNamespace(returncode=0)

    with monkeypatch.context() as scoped:
        scoped.setattr(main.__globals__["os"], "environ", {})
        scoped.setattr(main.__globals__["subprocess"], "run", run)
        scoped.setitem(main.__globals__, "_request", lambda: request)
        scoped.setitem(main.__globals__, "_launcher", lambda _identity: Path("/fixed"))
        scoped.setitem(main.__globals__, "_write_receipt", written.append)
        observed_exit = main([])

    assert observed_exit == expected_exit
    assert written == ([content] if expected_exit == 0 else [])


@pytest.mark.parametrize("launcher", _CANONICAL_LAUNCHERS)
def test_candidate_launcher_canonical_renderer_matches_authority(
    launcher: str,
) -> None:
    namespace = runpy.run_path(str(TEMPLATES / launcher))
    render = namespace["_canonical_json_bytes"]
    value = {"unicode": "核", "nested": {"b": 2, "a": 1}}

    assert render(value) == canonical_json_bytes(value)
    with pytest.raises(ValueError):
        render({"invalid": float("nan")})


@dataclass
class _FreshActionRunner:
    target_schema: str = "schema-v1"
    prior_schema: str | None = None
    known_schema_revisions: tuple[str, ...] = ()
    compatibility: str | None = None

    def run(self, request):
        target_schema = (
            self.prior_schema
            if request.phase == "observe" and self.prior_schema is not None
            else self.target_schema
        )
        known_schema_revisions = tuple(
            head for head in self.known_schema_revisions if head != target_schema
        )
        native = {
            component: request.candidate_active[component]
            for component in (
                "platform",
                "encode-runtime",
                "bulk-rnaseq-runtime",
            )
        }
        readiness = {
            name: ReadinessCheck("ready", "READY", IDENTITY)
            for name in VERIFICATION_CHECKS
        }
        for component, check in (
            ("platform", "platform-native"),
            ("encode-runtime", "encode-runtime-native"),
            ("bulk-rnaseq-runtime", "bulk-runtime-native"),
        ):
            evidence = native[component]
            readiness[check] = (
                ReadinessCheck("not-applicable", "COMPONENT_NOT_ACTIVE")
                if evidence is None
                else ReadinessCheck("ready", "READY", evidence)
            )
        readiness["database-schema"] = ReadinessCheck(
            "unavailable", "SCHEMA_INCOMPATIBLE"
        )
        return DeploymentActionReceipt.create(
            request_identity=request.identity,
            status=("observed" if request.phase == "observe" else "admitted"),
            compatibility=(
                self.compatibility
                or (
                    "compatible"
                    if all(
                        value is not None for value in request.candidate_active.values()
                    )
                    else "incomplete"
                )
            ),
            accepted_schema_heads=(),
            target_schema_heads=(target_schema,),
            migration_inventory_identity=IDENTITY,
            known_schema_revisions=known_schema_revisions,
            migration_required=True,
            rollback_supported=False,
            api_contract_sha256="a" * 64,
            native_identities=native,
            frontend_identity=native["platform"],
            reference_compatibility_identity=IDENTITY,
            readiness=readiness,
        )


class _FreshRuntimePreparer:
    def prepare(self, request):
        return EncodeRuntimePrepareReceipt.create(
            request_identity=request.identity,
            deployment_identity=request.deployment_identity,
            inventory=_encode_runtime_inventory(),
        )


@dataclass
class _FreshBulkRuntimePreparer:
    requests: list[object] | None = None

    def observe_boundary(self) -> BulkDockerBoundary:
        return BulkDockerBoundary(IDENTITY, SERVICE_IDENTITY, os.getuid(), os.getgid())

    def prepare(self, request):
        if self.requests is not None:
            self.requests.append(request)
        return BulkRuntimePrepareReceipt.create(
            request_identity=request.identity,
            candidate_bulk_identity=request.candidate_bulk_identity,
            runtime_identity=THIRD_IDENTITY,
            image_set_identity=SERVICE_IDENTITY,
            image_count=1,
        )


@dataclass
class _FreshDatabasePreparer:
    layout: DeploymentLayout
    owner_uid: int
    owner_gid: int
    requests: list[DatabasePrepareRequest] | None = None
    fail_after_write: bool = False

    def prepare(self, request) -> DatabasePrepareReceipt:
        database = (
            fresh_database_candidate_path(self.layout, request.task_identity)
            if request.database_mode == "fresh-candidate"
            else self.layout.database
        )
        database.parent.mkdir(parents=True, exist_ok=True)
        database.parent.chmod(0o2770)
        before_identity = None
        if request.database_mode == "existing-live":
            before_identity = database_content_identity(
                inspect_database(
                    database,
                    expected_owner_uid=self.owner_uid,
                    expected_owner_gid=self.owner_gid,
                )
            )
        with sqlite3.connect(database) as connection:
            if request.database_mode == "fresh-candidate":
                connection.execute(
                    "CREATE TABLE alembic_version (version_num VARCHAR(32) NOT NULL)"
                )
            else:
                connection.execute("DELETE FROM alembic_version")
            connection.execute(
                "INSERT INTO alembic_version (version_num) VALUES (?)",
                (request.target_schema_heads[0],),
            )
        database.chmod(0o660)
        if self.requests is not None:
            self.requests.append(request)
        if self.fail_after_write:
            raise fail(
                "TEST_DATABASE_PREPARE_FAILED",
                "Database preparation failed.",
                recoverable=True,
            )
        inspection = inspect_database(
            database,
            expected_owner_uid=self.owner_uid,
            expected_owner_gid=self.owner_gid,
        )
        return DatabasePrepareReceipt.create(
            request_identity=request.identity,
            database_before_identity=before_identity,
            database_after_identity=database_content_identity(inspection),
            schema_heads=inspection.schema_heads,
        )


@dataclass
class _FreshConfiguration:
    states: list[str]
    layout: DeploymentLayout
    failure_code: str | None = None

    def activate(self, *, state, api_contract_sha256):
        assert api_contract_sha256 == "a" * 64
        if self.failure_code is not None:
            raise fail(
                self.failure_code,
                "Test configuration failed.",
                recoverable=True,
            )
        self.states.append(state.identity)
        return render_platform_environment(
            self.layout,
            state,
            api_contract_sha256=api_contract_sha256,
        )


@dataclass
class _FreshServices:
    started: list[str]
    running: dict[str, object] | None = None

    def __post_init__(self) -> None:
        if self.running is None:
            self.running = {}

    def status(self, request):
        assert self.running is not None
        return self.running.get(request.unit)

    def prepare_redis_transfer(self, **kwargs):
        assert not self.running or "helixweave-redis.service" not in self.running
        return None

    def stop(self, request, *, cleanup):
        assert self.running is not None
        assert not cleanup
        service = self.running.get(request.unit)
        if service is None or service.identity != request.service_identity:
            raise AssertionError("fresh service identity mismatch")
        del self.running[request.unit]

    def start(self, request):
        assert self.running is not None
        self.started.append(request.unit)
        identity = _TrackingServices._identity(request)
        self.running[request.unit] = identity
        return identity


@dataclass
class _TrackingServices:
    running: dict[str, object]
    calls: list[tuple[str, str, str]]
    fail_start_once: str | None = None
    start_failed: bool = False

    def prepare_redis_transfer(self, **kwargs):
        assert "helixweave-redis.service" not in self.running
        return None

    @staticmethod
    def _identity(request: OperatorRequest):
        content = (
            f"{request.unit}:{request.deployment_identity}:{request.task_identity}"
        ).encode()
        return SimpleNamespace(
            identity=f"sha256-{hashlib.sha256(content).hexdigest()}",
            unit=request.unit,
            deployment_identity=request.deployment_identity,
            task_identity=request.task_identity,
        )

    def status(self, request: OperatorRequest):
        assert request.unit is not None
        self.calls.append(("status", request.unit, request.deployment_identity))
        service = self.running.get(request.unit)
        if service is None:
            return None
        if service.deployment_identity != request.deployment_identity:
            raise fail(
                "OPERATOR_SERVICE_IDENTITY_MISMATCH",
                "Service identity does not match this deployment.",
            )
        return service

    def stop(self, request: OperatorRequest, *, cleanup: bool):
        assert request.unit is not None and not cleanup
        self.calls.append(("stop", request.unit, request.deployment_identity))
        service = self.running.get(request.unit)
        if (
            service is None
            or service.deployment_identity != request.deployment_identity
            or service.identity != request.service_identity
        ):
            raise fail(
                "OPERATOR_SERVICE_IDENTITY_MISMATCH",
                "Service identity does not match this deployment.",
            )
        del self.running[request.unit]

    def start(self, request: OperatorRequest):
        assert request.unit is not None
        self.calls.append(("start", request.unit, request.deployment_identity))
        if self.fail_start_once == request.unit and not self.start_failed:
            self.start_failed = True
            raise fail(
                "TEST_SERVICE_START_FAILED",
                "Test service start failed.",
                recoverable=True,
            )
        if request.unit in self.running:
            raise fail("OPERATOR_SERVICE_ALREADY_RUNNING", "Service is running.")
        service = self._identity(request)
        self.running[request.unit] = service
        return service


class _RetainedRedisServices(SystemdServiceController):
    """Real status/atomic identity writer; task-only process and queue fixture."""

    unit = "helixweave-redis.service"

    def __init__(self, layout):
        self.live = True
        self.redis_starts = 0
        self.original_absent = True
        self.writers = _TrackingServices({}, [])
        self.queue = [b"task-only-queued-job", b"task-only-scheduled-job"]
        self.physical = ServiceIdentity.create(
            **{
                **{
                    key: value
                    for key, value in _worker_service_identity().to_dict().items()
                    if key != "identity"
                },
                "unit": self.unit,
                "deployment_identity": OLD_PLATFORM_IDENTITY,
                "sockets": (SocketWitness("redis-queue", 21, 22, 23),),
            }
        )
        super().__init__(
            layout,
            probe=self,
            systemctl=self,
            owner_uid=os.getuid(),
            owner_gid=os.getgid(),
        )
        layout.service_identities.mkdir(parents=True, mode=0o700)
        self._write_identity(self.physical)
        self.writes = 0
        self.incompatible = None
        for unit in WRITER_UNITS:
            request = OperatorRequest(
                operation="start",
                unit=unit,
                deployment_identity=OLD_PLATFORM_IDENTITY,
                task_identity=TASK_IDENTITY,
            )
            self.writers.running[unit] = self.writers._identity(request)

    def observe(self, *, unit, deployment_identity, task_identity):
        if unit in WRITER_UNITS:
            return self.writers.running.get(unit)
        assert unit == self.unit
        if not self.live:
            return None
        value = self._redis_bound_to(self.physical, deployment_identity)
        assert value.task_identity == task_identity
        return value

    def control(self, action, unit):
        assert action == "start" and unit == self.unit and not self.live
        assert not self.queue  # Explicit tests acknowledge already lost volatile data.
        self.redis_starts += 1
        raw = self.physical.to_dict()
        del raw["identity"]
        raw.update(
            main_pid=raw["main_pid"] + 1,
            process_start_ticks=raw["process_start_ticks"] + 1,
            invocation_identity="sha256-" + "9" * 64,
            deployment_identity=self.start_request.deployment_identity,
            task_identity=self.start_request.task_identity,
            sockets=self.physical.sockets,
        )
        self.physical = ServiceIdentity.create(**raw)
        self.live = True

    def require_process_absent(self, service):
        assert service.main_pid == self.physical.main_pid
        if not self.original_absent:
            raise fail("OPERATOR_SERVICE_IDENTITY_MISMATCH", "Original process exists.")

    def _redis_requirements(self, deployment):
        return (
            ("different" if deployment == self.incompatible else "same", 10, 0o444),
        )

    def _write_identity(self, service):
        super()._write_identity(service)
        if hasattr(self, "writes"):
            self.writes += 1

    def status(self, request):
        if request.unit == self.unit:
            return super().status(request)
        return self.writers.status(request)

    def start(self, request):
        if request.unit == self.unit:
            self.start_request = request
            return super().start(request)
        return self.writers.start(request)

    def stop(self, request, *, cleanup):
        assert request.unit != self.unit
        return self.writers.stop(request, cleanup=cleanup)


@pytest.mark.parametrize("drift", (None, "redis.conf", "helixweave-redis.service"))
def test_retained_redis_requires_manifest_bound_installed_configuration(
    tmp_path, monkeypatch, drift
):
    prefix = "payload/platform/lib/python3.12/site-packages/encode_pipeline/deployment/templates/"
    files = {}
    targets = {}
    for installed in (
        Path("/etc/helixweave/redis.conf"),
        Path("/usr/lib/systemd/system/helixweave-redis.service"),
    ):
        target = tmp_path / installed.name
        content = (TEMPLATES / installed.name).read_bytes()
        target.write_bytes(content)
        target.chmod(0o444)
        targets[installed] = target
        files[prefix + installed.name] = (
            content if drift != installed.name else content + b"# incompatible\n"
        )
    manifest, _ = manifest_for("platform", extra_payload=files)
    monkeypatch.setattr(
        BundleStore, "read_installed_manifest", lambda *a, **kw: manifest
    )
    monkeypatch.setattr(
        operator_module, "verify_stable_operator_boundary", lambda: IDENTITY
    )
    monkeypatch.setattr(operator_module, "UNINSTALL_LINKED_BOUNDARY_TARGETS", targets)
    lstat = Path.lstat
    readlink = os.readlink
    monkeypatch.setattr(
        Path,
        "lstat",
        lambda p: (
            SimpleNamespace(
                st_mode=stat.S_IFLNK | 0o777,
                st_uid=os.getuid(),
                st_gid=os.getgid(),
                st_nlink=1,
            )
            if p in targets
            else lstat(p)
        ),
    )
    monkeypatch.setattr(
        os,
        "readlink",
        lambda p, **kw: str(targets[p]) if p in targets else readlink(p, **kw),
    )
    services = SystemdServiceController(
        DeploymentLayout.isolated(tmp_path / "host"),
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    if drift:
        with pytest.raises(DeploymentError, match="DEPLOYMENT_COMPATIBILITY_FAILED"):
            services._redis_requirements(manifest.identity)
    else:
        signature = services._redis_requirements(manifest.identity)
        assert len(signature) == 2
        assert all(mode == 0o444 for _, _, mode in signature)


def _redis_platform_transaction_fixture(tmp_path):
    layout = DeploymentLayout.isolated(tmp_path / "host")
    states, prior = _state_with_active_components(
        layout,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        staged_component="platform",
        staged_identity=IDENTITY,
    )
    _write_operator_test_database(layout, heads=("schema-v1",), value="preserved")
    services = _RetainedRedisServices(layout)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, os.getuid(), os.getgid()),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=os.getuid(),
        root_gid=os.getgid(),
        service_uid=os.getuid(),
        service_gid=os.getgid(),
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        recovery_controller=controller,
    )
    return layout, states, prior, services, controller, journals


def _run_platform_transaction(
    controller, journals, *, operation="activate", identity=IDENTITY, task=TASK_IDENTITY
):
    with journals.operation(
        operation=operation,
        task_identity=task,
        deployment_identity=identity,
        component="platform",
        unit=None,
    ) as journal:
        controller.execute(
            OperatorRequest(
                operation=operation,
                component="platform",
                deployment_identity=identity,
                task_identity=task,
            ),
            journal=journal,
        )
        journal.complete()


def _assert_redis_status(services, identity):
    observed = services.status(
        OperatorRequest(
            operation="status",
            unit=services.unit,
            deployment_identity=identity,
            task_identity=TASK_IDENTITY,
        )
    )
    assert observed == services._redis_bound_to(services.physical, identity)
    assert services.queue == [b"task-only-queued-job", b"task-only-scheduled-job"]
    return observed


def test_platform_upgrade_rollback_and_status_preserve_retained_redis(tmp_path):
    layout, states, prior, services, controller, journals = (
        _redis_platform_transaction_fixture(tmp_path)
    )
    before = services.physical.to_dict()
    _run_platform_transaction(controller, journals)
    upgraded = _assert_redis_status(services, IDENTITY)
    assert upgraded.task_identity == services.physical.task_identity
    assert services.writes == 1
    _run_platform_transaction(
        controller,
        journals,
        operation="rollback",
        identity=OLD_PLATFORM_IDENTITY,
        task="task-" + "4" * 32,
    )
    _assert_redis_status(services, OLD_PLATFORM_IDENTITY)
    assert services.writes == 2
    assert services.physical.to_dict() == before
    assert _database_value(layout) == "preserved"
    for unit in WRITER_UNITS:
        assert (
            services.writers.running[unit].deployment_identity == OLD_PLATFORM_IDENTITY
        )
    assert (
        states.read().components["bulk-rnaseq-runtime"]
        == prior.components["bulk-rnaseq-runtime"]
    )
    assert (
        states.read().components["encode-runtime"] == prior.components["encode-runtime"]
    )


def test_new_platform_transaction_repairs_completed_legacy_redis_binding(tmp_path):
    layout, states, prior, services, controller, journals = (
        _redis_platform_transaction_fixture(tmp_path)
    )
    _run_platform_transaction(controller, journals)
    history = layout.operator_transaction_history / f"{TASK_IDENTITY}.json"
    completed_bytes = history.read_bytes()
    # Reproduce the old implementation's saved identity after completed upgrade.
    services._write_identity(services.physical)
    before = services._identity_path(services.unit).read_bytes()
    with pytest.raises(DeploymentError, match="OPERATOR_SERVICE_IDENTITY_MISMATCH"):
        _assert_redis_status(services, IDENTITY)
    assert services._identity_path(services.unit).read_bytes() == before
    with states.transaction(
        exclusive=True, expected_owner_uid=os.getuid(), expected_owner_gid=os.getgid()
    ) as transaction:
        current = transaction.read()
        transaction.commit(
            current.stage("platform", THIRD_IDENTITY),
            operation="stage-platform",
            expected_current_identity=current.identity,
        )
    _run_platform_transaction(
        controller, journals, identity=THIRD_IDENTITY, task="task-" + "5" * 32
    )
    _assert_redis_status(services, THIRD_IDENTITY)
    assert history.read_bytes() == completed_bytes
    assert json.loads(completed_bytes)["phase"] == "complete"


@pytest.mark.parametrize("mismatch", ("process", "configuration", "unknown-binding"))
def test_retained_redis_transfer_rejects_untrusted_process_or_configuration(
    tmp_path, mismatch
):
    layout, states, prior, services, controller, journals = (
        _redis_platform_transaction_fixture(tmp_path)
    )
    before = services._identity_path(services.unit).read_bytes()
    if mismatch == "process":
        raw = services.physical.to_dict()
        del raw["identity"]
        raw.update(main_pid=9999, sockets=services.physical.sockets)
        services.physical = ServiceIdentity.create(**raw)
    elif mismatch == "configuration":
        services.incompatible = IDENTITY
    else:
        services._write_identity(
            services._redis_bound_to(services.physical, THIRD_IDENTITY)
        )
        before = services._identity_path(services.unit).read_bytes()
    with pytest.raises(DeploymentError):
        _run_platform_transaction(controller, journals)
    assert states.read().identity == prior.identity
    assert services._identity_path(services.unit).read_bytes() == before
    assert services.queue == [b"task-only-queued-job", b"task-only-scheduled-job"]
    assert not any(call[0] in {"start", "stop"} for call in services.writers.calls)


@pytest.mark.parametrize(
    "interrupt", ("state-committed", "binding-written", "post-ponr")
)
def test_retained_redis_binding_interruption_recovers_idempotently(
    tmp_path, monkeypatch, interrupt
):
    layout, states, prior, services, controller, journals = (
        _redis_platform_transaction_fixture(tmp_path)
    )
    # Leave the journal in recovery-required, as an interrupted operator would.
    journals.recovery_controller = None
    with monkeypatch.context() as patch:
        if interrupt == "post-ponr":
            services.writers.fail_start_once = "helixweave-api.service"
        else:
            original = services._write_identity

            def interrupted_write(service):
                if interrupt == "binding-written":
                    original(service)
                raise fail("TEST_BINDING_WRITE_INTERRUPTED", "Interrupted write.")

            patch.setattr(services, "_write_identity", interrupted_write)
        with pytest.raises(DeploymentError):
            _run_platform_transaction(controller, journals)
    record = journals._read(layout.operator_transaction_active)
    assert record.evidence["retained_redis_identity"] == services.physical.identity
    recovered = controller.recover(record)
    assert controller.recover(record) == recovered
    expected = IDENTITY if interrupt == "post-ponr" else OLD_PLATFORM_IDENTITY
    _assert_redis_status(services, expected)
    assert states.read().components["platform"].active == expected
    assert _database_value(layout) == "preserved"
    assert services.writes <= 2
    if interrupt != "post-ponr":
        # Recovery must not adopt an unknown saved slot while searching for the
        # candidate/prior writer. The retained queue is still untouched.
        services.writers.running[WRITER_UNITS[0]] = services.writers._identity(
            OperatorRequest(
                operation="start",
                unit=WRITER_UNITS[0],
                deployment_identity=THIRD_IDENTITY,
                task_identity=TASK_IDENTITY,
            )
        )
        with pytest.raises(DeploymentError, match="OPERATOR_SERVICE_IDENTITY_MISMATCH"):
            controller._observe_recovery_service(record, WRITER_UNITS[0])
        _assert_redis_status(services, expected)


def _stopped_retained_recovery_fixture(tmp_path):
    layout, states, prior, services, controller, journals = (
        _redis_platform_transaction_fixture(tmp_path)
    )
    journals.recovery_controller = None
    services.writers.fail_start_once = WRITER_UNITS[0]
    with pytest.raises(DeploymentError):
        _run_platform_transaction(controller, journals)
    record = journals._read(layout.operator_transaction_active)
    assert record.point_of_no_return and record.phase == "recovery-required"
    services.live = False  # Model a previously stopped Redis, not a product restart.
    services.queue.clear()
    services.writers.running.clear()
    backend = HostOperatorBackend(
        layout=layout,
        service_controller=services,
        state_store=states,
        deployment_controller=controller,
        journal_store=journals,
        root_uid=os.getuid(),
        root_gid=os.getgid(),
        operator_group_gid=os.getgid(),
        service_uid=os.getuid(),
        service_gid=os.getgid(),
        api_uid=os.getuid() + 1,
        api_gid=os.getgid() + 1,
        candidate_uid=os.getuid() + 2,
        candidate_gid=os.getgid() + 2,
    )
    request = OperatorRequest(
        operation="start",
        unit=services.unit,
        deployment_identity=IDENTITY,
        task_identity=record.task_identity,
    )
    return layout, states, services, controller, journals, backend, request, record


@pytest.mark.parametrize(
    "interrupt", (None, "before-result-checkpoint", "after-result-checkpoint")
)
def test_explicit_stopped_retained_redis_recovery_is_checkpointed_and_idempotent(
    tmp_path, monkeypatch, interrupt
):
    layout, states, services, controller, journals, backend, request, record = (
        _stopped_retained_recovery_fixture(tmp_path)
    )
    original_witness = record.evidence["retained_redis_identity"]
    with pytest.raises(DeploymentError, match="OPERATOR_SERVICE_IDENTITY_MISMATCH"):
        controller.recover(record)  # Ordinary reconciliation must not opt in.
    assert services.redis_starts == 0
    if interrupt:
        replace_active = journals._replace_active

        def interrupted(value, **kwargs):
            if "retained_redis_replacement_identity" in value.evidence:
                if interrupt == "after-result-checkpoint":
                    replace_active(value, **kwargs)
                raise OSError(errno.EIO, "private checkpoint failure")
            return replace_active(value, **kwargs)

        with monkeypatch.context() as patch:
            patch.setattr(journals, "_replace_active", interrupted)
            with pytest.raises(OSError):
                backend.execute(request, bundle_path=None)
    result = backend.execute(request, bundle_path=None)
    assert result.state == "running" and services.redis_starts == 1
    assert backend.execute(request, bundle_path=None) == result
    checkpoint = journals._read(layout.operator_transaction_active)
    assert checkpoint.evidence["retained_redis_identity"] == original_witness
    assert (
        checkpoint.evidence["retained_redis_replacement_identity"]
        == result.service.identity
    )
    assert checkpoint.failure_phase == record.failure_phase
    assert checkpoint.task_identity == record.task_identity
    assert checkpoint.deployment_identity == record.deployment_identity
    assert checkpoint.phase == "recovery-required" and checkpoint.point_of_no_return
    recovered = controller.recover(checkpoint)
    assert recovered.phase == "complete"
    assert controller.recover(checkpoint) == recovered
    assert services.redis_starts == 1 and services.queue == []
    assert _database_value(layout) == "preserved"
    assert checkpoint.evidence.items() <= recovered.evidence.items()


def test_explicit_recovery_keeps_a_surviving_retained_redis(tmp_path):
    layout, states, services, controller, journals, backend, request, record = (
        _stopped_retained_recovery_fixture(tmp_path)
    )
    services.live = True
    services.queue = [b"task-only-retained-data"]
    before = layout.operator_transaction_active.read_bytes()
    result = backend.execute(request, bundle_path=None)
    assert result.service.main_pid == services.physical.main_pid
    assert services.redis_starts == 0
    assert services.queue == [b"task-only-retained-data"]
    assert layout.operator_transaction_active.read_bytes() == before


@pytest.mark.parametrize(
    "mismatch",
    (
        "unknown-process",
        "configuration",
        "original-still-present",
        "wrong-task",
        "wrong-candidate",
    ),
)
def test_stopped_retained_redis_recovery_rejects_untrusted_replacements(
    tmp_path, mismatch
):
    layout, states, services, controller, journals, backend, request, record = (
        _stopped_retained_recovery_fixture(tmp_path)
    )
    before = layout.operator_transaction_active.read_bytes()
    if mismatch == "unknown-process":
        services.live = True
        raw = services.physical.to_dict()
        del raw["identity"]
        raw.update(main_pid=9999, sockets=services.physical.sockets)
        services.physical = ServiceIdentity.create(**raw)
    elif mismatch == "configuration":
        services.incompatible = IDENTITY
    elif mismatch == "original-still-present":
        services.original_absent = False
    elif mismatch == "wrong-task":
        request = replace(request, task_identity="task-" + "9" * 32)
    else:
        request = replace(request, deployment_identity=THIRD_IDENTITY)
    with pytest.raises(DeploymentError):
        backend.execute(request, bundle_path=None)
    assert services.redis_starts == 0
    assert layout.operator_transaction_active.read_bytes() == before


@pytest.mark.parametrize("process", ("absent", "reused", "live", "denied"))
def test_retained_process_absence_uses_boot_and_start_ticks(
    tmp_path, monkeypatch, process
):
    service = _worker_service_identity()
    proc = tmp_path / "proc"
    boot = proc / "sys/kernel/random/boot_id"
    boot.parent.mkdir(parents=True)
    boot.write_bytes(b"test-boot\n")
    service = replace(
        service, boot_identity=operator_module._bytes_identity(b"test-boot")
    )
    target = proc / str(service.main_pid) / "stat"
    if process != "absent":
        target.parent.mkdir()
        target.write_bytes(
            b"1 (redis) S "
            + b"0 " * 18
            + str(service.process_start_ticks + (process == "reused")).encode()
        )
    if process == "denied":
        read = Path.read_bytes

        def denied(p):
            if p == target:
                raise PermissionError(errno.EACCES, "private")
            return read(p)

        monkeypatch.setattr(Path, "read_bytes", denied)
    probe = LinuxServiceProbe(SimpleNamespace(), proc_root=proc)
    if process in {"live", "denied"}:
        with pytest.raises(DeploymentError, match="OPERATOR_SERVICE_IDENTITY_MISMATCH"):
            probe.require_process_absent(service)
    else:
        probe.require_process_absent(service)


def _supported_state_store(
    layout: DeploymentLayout,
    owner_uid: int,
    owner_gid: int,
) -> StateStore:
    return StateStore(
        layout,
        reader_gid=owner_gid,
        service_gid=owner_gid,
    )


def _state_with_active_components(
    layout: DeploymentLayout,
    *,
    owner_uid: int,
    owner_gid: int,
    staged_component: str | None = None,
    staged_identity: str | None = None,
) -> tuple[StateStore, DeploymentState]:
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        state = transaction.initialize()
        for component, identity in (
            ("platform", OLD_PLATFORM_IDENTITY),
            ("encode-runtime", OLD_ENCODE_IDENTITY),
            ("bulk-rnaseq-runtime", OLD_BULK_IDENTITY),
        ):
            staged = state.stage(component, identity)
            transaction.commit(
                staged,
                operation=f"stage-{component}",
                expected_current_identity=state.identity,
            )
            state = staged
            active = state.activate(component)
            transaction.commit(
                active,
                operation=f"activate-{component}",
                expected_current_identity=state.identity,
                platform_environment=render_platform_environment(
                    layout,
                    active,
                    api_contract_sha256="a" * 64,
                ),
            )
            state = active
        if staged_component is not None:
            assert staged_identity is not None
            staged = state.stage(staged_component, staged_identity)
            transaction.commit(
                staged,
                operation=f"stage-{staged_component}",
                expected_current_identity=state.identity,
            )
            state = staged
    return states, state


def test_stage_state_commit_handoff_crash_is_reconciled_as_complete(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        prior = transaction.initialize()
        candidate = prior.stage("platform", IDENTITY)
        transaction.commit(
            candidate,
            operation="stage-platform",
            expected_current_identity=prior.identity,
        )
    active = {
        component: prior.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    seed = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    seed._directories(create=True)
    interrupted = OperatorTransaction.create(
        request_identity=THIRD_IDENTITY,
        operation="stage",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="platform",
        unit=None,
        phase="candidate-selected",
        prior_active=active,
        candidate_active=active,
        prior_state_identity=prior.identity,
        candidate_state_identity=candidate.identity,
    )
    seed._write_new(layout.operator_transaction_active, interrupted)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=FakeServiceController(),
        root_uid=owner_uid,
        root_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )
    next_task = "task-" + "8" * 32

    with journals.operation(
        operation="stage",
        task_identity=next_task,
        deployment_identity=THIRD_IDENTITY,
        component="encode-runtime",
        unit=None,
    ) as journal:
        journal.complete()

    recovered = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert recovered["phase"] == "complete"
    assert recovered["failure_phase"] == "candidate-selected"
    assert states.read().identity == candidate.identity
    assert states.read().components["platform"].staged == IDENTITY
    assert not layout.operator_transaction_active.exists()


def test_direct_start_recovery_idempotently_finishes_requested_service(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    services = _TrackingServices({}, [])
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="start",
        task_identity=TASK_IDENTITY,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        component=None,
        unit="helixweave-worker.service",
        phase="recovery-required",
        failure_phase="service-starting",
        point_of_no_return=True,
        restart_units=("helixweave-worker.service",),
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "complete"
    assert services.running["helixweave-worker.service"].deployment_identity == (
        OLD_PLATFORM_IDENTITY
    )
    assert [call[:2] for call in services.calls] == [
        ("status", "helixweave-worker.service"),
        ("start", "helixweave-worker.service"),
    ]


def test_direct_start_failure_after_side_effect_is_synchronously_recovered(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )

    class FailAfterStart(_TrackingServices):
        def start(self, request: OperatorRequest):
            super().start(request)
            raise fail(
                "TEST_AFTER_START_FAILED",
                "Test start failed.",
                recoverable=True,
            )

    services = FailAfterStart({}, [])
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }

    with pytest.raises(DeploymentError) as captured:
        with journals.operation(
            operation="start",
            task_identity=TASK_IDENTITY,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            component=None,
            unit="helixweave-worker.service",
        ) as journal:
            journal.advance(
                "service-starting",
                point_of_no_return=True,
                restart_units=("helixweave-worker.service",),
                prior_active=active,
                candidate_active=active,
                evidence={
                    "prior_state_identity": state.identity,
                    "candidate_state_identity": state.identity,
                },
            )
            services.start(
                OperatorRequest(
                    operation="start",
                    task_identity=TASK_IDENTITY,
                    deployment_identity=OLD_PLATFORM_IDENTITY,
                    unit="helixweave-worker.service",
                )
            )

    assert captured.value.issue.code == "TEST_AFTER_START_FAILED"
    assert services.running["helixweave-worker.service"].deployment_identity == (
        OLD_PLATFORM_IDENTITY
    )
    archived = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert archived["phase"] == "complete"
    assert archived["failure_phase"] == "service-starting"


def test_direct_stop_recovery_idempotently_finishes_requested_stop(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    services = _TrackingServices({}, [])
    request = OperatorRequest(
        operation="start",
        task_identity=TASK_IDENTITY,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        unit="helixweave-worker.service",
    )
    service = services._identity(request)
    services.running["helixweave-worker.service"] = service
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="stop",
        task_identity=TASK_IDENTITY,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        component=None,
        unit="helixweave-worker.service",
        phase="recovery-required",
        failure_phase="service-stopping",
        restart_units=("helixweave-worker.service",),
        prior_running_units=("helixweave-worker.service",),
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
        evidence={"service_identity": service.identity},
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "complete"
    assert "helixweave-worker.service" not in services.running
    assert [call[:2] for call in services.calls] == [
        ("status", "helixweave-worker.service"),
        ("stop", "helixweave-worker.service"),
    ]


def test_uninstall_recovery_restores_the_boundary_after_stopping_services(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    services = _TrackingServices({}, [])
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }

    @dataclass
    class Boundary:
        uninstall_calls: int = 0
        recover_calls: int = 0

        def uninstall(self, *, before_control_removal) -> None:
            self.uninstall_calls += 1
            before_control_removal()

        def recover(self) -> None:
            self.recover_calls += 1

    boundary = Boundary()
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="uninstall",
        task_identity=TASK_IDENTITY,
        deployment_identity=state.identity,
        component=None,
        unit=None,
        phase="recovery-required",
        failure_phase="writers-stopped",
        write_fence=True,
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        boundary_uninstaller=boundary,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "aborted"
    assert boundary.uninstall_calls == 0
    assert boundary.recover_calls == 1


def test_uninstall_failure_is_synchronously_restored_and_journal_aborted(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    services = _TrackingServices({}, [])

    @dataclass
    class FailOnceBoundary:
        uninstall_calls: int = 0
        recover_calls: int = 0

        def uninstall(self, *, before_control_removal) -> None:
            del before_control_removal
            self.uninstall_calls += 1
            raise fail(
                "TEST_UNINSTALL_FAILED",
                "Test uninstall failed.",
                recoverable=True,
            )

        def recover(self) -> None:
            self.recover_calls += 1

    boundary = FailOnceBoundary()
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        boundary_uninstaller=boundary,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )
    request = OperatorRequest(
        operation="uninstall",
        task_identity=TASK_IDENTITY,
        deployment_identity=state.identity,
    )

    with pytest.raises(DeploymentError) as captured:
        with journals.operation(
            operation="uninstall",
            task_identity=TASK_IDENTITY,
            deployment_identity=state.identity,
            component=None,
            unit=None,
        ) as journal:
            controller.execute(request, journal=journal)

    assert captured.value.issue.code == "TEST_UNINSTALL_FAILED"
    assert boundary.uninstall_calls == 1
    assert boundary.recover_calls == 1
    assert not layout.operator_transaction_active.exists()
    archived = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert archived["phase"] == "aborted"
    assert archived["failure_phase"] == "writers-stopped"


def _write_operator_test_database(
    layout: DeploymentLayout,
    *,
    heads: tuple[str, ...],
    value: str,
) -> None:
    layout.run_root.mkdir(parents=True, mode=0o755, exist_ok=True)
    layout.run_root.chmod(0o755)
    layout.database.parent.mkdir(parents=True, exist_ok=True)
    layout.database.parent.chmod(0o2770)
    with closing(sqlite3.connect(layout.database)) as connection, connection:
        connection.execute(
            "CREATE TABLE alembic_version (version_num VARCHAR(128) NOT NULL)"
        )
        connection.executemany(
            "INSERT INTO alembic_version (version_num) VALUES (?)",
            ((head,) for head in heads),
        )
        connection.execute("CREATE TABLE durable_state (value VARCHAR(128) NOT NULL)")
        connection.execute("INSERT INTO durable_state (value) VALUES (?)", (value,))
    layout.database.chmod(0o660)


def _database_value(layout: DeploymentLayout) -> str:
    with closing(
        sqlite3.connect(f"file:{layout.database}?mode=ro", uri=True)
    ) as connection:
        row = connection.execute("SELECT value FROM durable_state").fetchone()
    assert row is not None
    return str(row[0])


def test_observation_preserves_path_free_journal_summary_when_database_is_absent(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    state = StateStore(
        layout,
        reader_gid=owner_gid,
        service_gid=owner_gid,
    ).initialize(
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    provider = FixedObservationProvider(
        layout,
        _FreshServices([]),
        root_uid=owner_uid,
        root_gid=owner_gid,
        operator_group_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(layout, owner_uid=owner_uid, owner_gid=owner_gid)

    with journals.operation(
        operation="stage",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="platform",
        unit=None,
    ) as journal:
        observation = provider.observe(
            OperatorRequest(
                operation="observe",
                deployment_identity=state.identity,
                task_identity=TASK_IDENTITY,
            )
        ).with_operator_journal(journals.summary())
        journal.complete()

    assert observation.database_schema_identity is None
    assert observation.database_schema_heads == ()
    assert observation.operator_pending_count == 1
    assert observation.operator_recovery_required_count == 0


def test_fresh_three_component_assembly_commits_partial_state_without_starting(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states = StateStore(
        layout,
        reader_gid=owner_gid,
        service_gid=owner_gid,
    )
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        state = transaction.initialize()
        for component, identity in (
            ("platform", IDENTITY),
            ("encode-runtime", SERVICE_IDENTITY),
            ("bulk-rnaseq-runtime", THIRD_IDENTITY),
        ):
            staged = state.stage(component, identity)
            transaction.commit(
                staged,
                operation=f"stage-{component}",
                expected_current_identity=state.identity,
            )
            state = staged
    services = _FreshServices([])
    configuration = _FreshConfiguration([], layout)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        bulk_runtime_preparer=_FreshBulkRuntimePreparer(),
        configuration=configuration,
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(layout, owner_uid=owner_uid, owner_gid=owner_gid)

    for index, (component, identity) in enumerate(
        (
            ("platform", IDENTITY),
            ("encode-runtime", SERVICE_IDENTITY),
            ("bulk-rnaseq-runtime", THIRD_IDENTITY),
        ),
        start=1,
    ):
        task = f"task-{index:032x}"
        request = OperatorRequest(
            operation="activate",
            component=component,
            deployment_identity=identity,
            task_identity=task,
        )
        with journals.operation(
            operation="activate",
            task_identity=task,
            deployment_identity=identity,
            component=component,
            unit=None,
        ) as journal:
            outcome = controller.execute(request, journal=journal)
            journal.advance("complete")
        assert outcome.state == "activated"
        if index < 3:
            assert services.started == []

    assert services.started == list(SERVICE_UNITS)
    final = states.read(
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    assert all(
        final.components[component].active is not None for component in final.components
    )


@pytest.mark.parametrize(
    ("current_head", "migration_count"),
    (("schema-v0", 1), ("schema-v1", 0)),
)
def test_legacy_database_is_backed_up_before_adoption_or_forward_migration(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    current_head: str,
    migration_count: int,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        prior = transaction.initialize()
        staged = prior.stage("platform", IDENTITY)
        transaction.commit(
            staged,
            operation="stage-platform",
            expected_current_identity=prior.identity,
        )
    _write_operator_test_database(
        layout,
        heads=(current_head,),
        value="legacy-preserved",
    )
    prepare_requests: list[DatabasePrepareRequest] = []
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=_TrackingServices({}, []),
        action_runner=_FreshActionRunner(
            target_schema="schema-v1",
            prior_schema="schema-v0",
            known_schema_revisions=("schema-v0",),
        ),
        database_preparer=_FreshDatabasePreparer(
            layout,
            owner_uid,
            owner_gid,
            requests=prepare_requests,
        ),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )
    request = OperatorRequest(
        operation="activate",
        component="platform",
        deployment_identity=IDENTITY,
        task_identity=TASK_IDENTITY,
    )

    with journals.operation(
        operation="activate",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="platform",
        unit=None,
    ) as journal:
        outcome = controller.execute(request, journal=journal)
        journal.complete()

    assert outcome.state == "activated"
    assert len(prepare_requests) == migration_count
    assert inspect_database(
        layout.database,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ).schema_heads == ("schema-v1",)
    assert _database_value(layout) == "legacy-preserved"
    assert any(layout.database_backups.rglob("receipt.json"))


@pytest.mark.parametrize(
    "heads",
    (("unknown-head",), ("schema-v0", "schema-v1")),
)
def test_legacy_database_rejects_unknown_or_multiple_heads_without_mutation(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    heads: tuple[str, ...],
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        prior = transaction.initialize()
        staged = prior.stage("platform", IDENTITY)
        transaction.commit(
            staged,
            operation="stage-platform",
            expected_current_identity=prior.identity,
        )
    _write_operator_test_database(layout, heads=heads, value="untouched")
    before = database_content_identity(
        inspect_database(
            layout.database,
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        )
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=_TrackingServices({}, []),
        action_runner=_FreshActionRunner(
            target_schema="schema-v1",
            prior_schema="schema-v0",
            known_schema_revisions=("schema-v0",),
        ),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with pytest.raises(DeploymentError) as caught:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            component="platform",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="platform",
                    deployment_identity=IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert caught.value.issue.code == "DEPLOYMENT_SCHEMA_INCOMPATIBLE"
    assert (
        database_content_identity(
            inspect_database(
                layout.database,
                expected_owner_uid=owner_uid,
                expected_owner_gid=owner_gid,
            )
        )
        == before
    )
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
        == staged.identity
    )
    history = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert history["phase"] == "aborted"


def test_pre_ponr_failure_synchronously_restores_database_state_and_writers(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        staged_component="platform",
        staged_identity=IDENTITY,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v0",),
        value="prior-data",
    )
    services = _TrackingServices({}, [])
    for unit in ("helixweave-api.service", "helixweave-worker.service"):
        service_request = OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            task_identity=f"task-{'9' * 32}",
        )
        services.running[unit] = services._identity(service_request)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(
            target_schema="schema-v1",
            prior_schema="schema-v0",
            known_schema_revisions=("schema-v0",),
        ),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration(
            [], layout, failure_code="TEST_CONFIGURATION_FAILED"
        ),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with pytest.raises(DeploymentError) as caught:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            component="platform",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="platform",
                    deployment_identity=IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert caught.value.issue.code == "TEST_CONFIGURATION_FAILED"
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
        == prior.identity
    )
    database = inspect_database(
        layout.database,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    assert database.schema_heads == ("schema-v0",)
    assert _database_value(layout) == "prior-data"
    assert {
        unit: service.deployment_identity for unit, service in services.running.items()
    } == {
        "helixweave-api.service": OLD_PLATFORM_IDENTITY,
        "helixweave-worker.service": OLD_PLATFORM_IDENTITY,
    }
    assert [
        (action, unit)
        for action, unit, _deployment in services.calls
        if action in {"stop", "start"}
    ] == [
        ("stop", "helixweave-api.service"),
        ("stop", "helixweave-worker.service"),
        ("start", "helixweave-api.service"),
        ("start", "helixweave-worker.service"),
    ]
    history = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert history["phase"] == "aborted"
    assert history["failure_phase"] == "migration-verified"
    assert not layout.operator_transaction_active.exists()


def test_post_ponr_failure_finishes_candidate_without_restoring_prior(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        staged_component="platform",
        staged_identity=IDENTITY,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="candidate-data",
    )
    services = _TrackingServices({}, [], fail_start_once="helixweave-api.service")
    for unit in ("helixweave-api.service", "helixweave-worker.service"):
        service_request = OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            task_identity=f"task-{'8' * 32}",
        )
        services.running[unit] = services._identity(service_request)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with pytest.raises(DeploymentError) as caught:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            component="platform",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="platform",
                    deployment_identity=IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert caught.value.issue.code == "TEST_SERVICE_START_FAILED"
    recovered = states.read(
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    assert recovered.components["platform"].active == IDENTITY
    assert recovered.components["platform"].previous == OLD_PLATFORM_IDENTITY
    assert _database_value(layout) == "candidate-data"
    assert {
        unit: service.deployment_identity for unit, service in services.running.items()
    } == {
        "helixweave-api.service": IDENTITY,
        "helixweave-worker.service": IDENTITY,
    }
    assert [
        (action, unit)
        for action, unit, _deployment in services.calls
        if action == "start"
    ] == [
        ("start", "helixweave-api.service"),
        ("start", "helixweave-api.service"),
        ("start", "helixweave-worker.service"),
    ]
    history = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert history["phase"] == "complete"
    assert history["point_of_no_return"] is True
    assert history["failure_phase"] == "service-starting"


def test_failed_fresh_prepare_is_quarantined_before_returning_to_caller(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        initial = transaction.initialize()
        prior = initial.stage("platform", IDENTITY)
        transaction.commit(
            prior,
            operation="stage-platform",
            expected_current_identity=initial.identity,
        )
    services = _TrackingServices({}, [])
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(),
        database_preparer=_FreshDatabasePreparer(
            layout,
            owner_uid,
            owner_gid,
            fail_after_write=True,
        ),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with pytest.raises(DeploymentError) as caught:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            component="platform",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="platform",
                    deployment_identity=IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert caught.value.issue.code == "TEST_DATABASE_PREPARE_FAILED"
    assert not layout.database.exists()
    assert not fresh_database_candidate_path(layout, TASK_IDENTITY).exists()
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
        == prior.identity
    )
    assert any(
        (layout.data_root / "operator" / "database-recovery").rglob("receipt.json")
    )
    history = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert history["phase"] == "aborted"
    assert history["failure_phase"] == "migration-started"


def test_encode_upgrade_restarts_only_api_and_worker_in_dependency_order(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, _prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        staged_component="encode-runtime",
        staged_identity=IDENTITY,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="preserved",
    )
    services = _TrackingServices({}, [])
    deployments = {
        "helixweave-redis.service": OLD_PLATFORM_IDENTITY,
        "helixweave-docker-rootless.service": OLD_BULK_IDENTITY,
        "helixweave-api.service": OLD_PLATFORM_IDENTITY,
        "helixweave-worker.service": OLD_PLATFORM_IDENTITY,
    }
    for unit, deployment in deployments.items():
        service_request = OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=deployment,
            task_identity=f"task-{'7' * 32}",
        )
        services.running[unit] = services._identity(service_request)
    daemon_identities = {
        unit: services.running[unit].identity
        for unit in (
            "helixweave-redis.service",
            "helixweave-docker-rootless.service",
        )
    }
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with journals.operation(
        operation="activate",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="encode-runtime",
        unit=None,
    ) as journal:
        outcome = controller.execute(
            OperatorRequest(
                operation="activate",
                component="encode-runtime",
                deployment_identity=IDENTITY,
                task_identity=TASK_IDENTITY,
            ),
            journal=journal,
        )
        journal.complete()

    assert outcome.state == "activated"
    assert [
        (action, unit)
        for action, unit, _deployment in services.calls
        if action in {"stop", "start"}
    ] == [
        ("stop", "helixweave-api.service"),
        ("stop", "helixweave-worker.service"),
        ("start", "helixweave-api.service"),
        ("start", "helixweave-worker.service"),
    ]
    assert not any(
        unit in {"helixweave-redis.service", "helixweave-docker-rootless.service"}
        for _action, unit, _deployment in services.calls
    )
    assert {
        unit: services.running[unit].identity for unit in daemon_identities
    } == daemon_identities
    final = states.read(
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    assert final.components["encode-runtime"].active == IDENTITY


def test_bulk_upgrade_materializes_after_stop_and_restarts_docker_before_writers(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, _prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        staged_component="bulk-rnaseq-runtime",
        staged_identity=THIRD_IDENTITY,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="preserved",
    )
    services = _TrackingServices({}, [])
    for unit, deployment in {
        "helixweave-redis.service": OLD_PLATFORM_IDENTITY,
        "helixweave-docker-rootless.service": OLD_BULK_IDENTITY,
        "helixweave-api.service": OLD_PLATFORM_IDENTITY,
        "helixweave-worker.service": OLD_PLATFORM_IDENTITY,
    }.items():
        service_request = OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=deployment,
            task_identity=f"task-{'6' * 32}",
        )
        services.running[unit] = services._identity(service_request)
    bulk_requests: list[object] = []
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        bulk_runtime_preparer=_FreshBulkRuntimePreparer(bulk_requests),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with journals.operation(
        operation="activate",
        task_identity=TASK_IDENTITY,
        deployment_identity=THIRD_IDENTITY,
        component="bulk-rnaseq-runtime",
        unit=None,
    ) as journal:
        outcome = controller.execute(
            OperatorRequest(
                operation="activate",
                component="bulk-rnaseq-runtime",
                deployment_identity=THIRD_IDENTITY,
                task_identity=TASK_IDENTITY,
            ),
            journal=journal,
        )
        journal.complete()

    assert outcome.state == "activated"
    assert len(bulk_requests) == 1
    assert bulk_requests[0].operation == "activate"
    assert bulk_requests[0].candidate_bulk_identity == THIRD_IDENTITY
    assert [
        (action, unit)
        for action, unit, _deployment in services.calls
        if action in {"stop", "start"}
    ] == [
        ("stop", "helixweave-api.service"),
        ("stop", "helixweave-worker.service"),
        ("stop", "helixweave-docker-rootless.service"),
        ("start", "helixweave-docker-rootless.service"),
        ("start", "helixweave-api.service"),
        ("start", "helixweave-worker.service"),
    ]
    assert not any(unit == "helixweave-redis.service" for _, unit, _ in services.calls)
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        )
        .components["bulk-rnaseq-runtime"]
        .active
        == THIRD_IDENTITY
    )


def test_bulk_start_side_effect_is_synchronously_stopped_if_journal_update_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        staged_component="bulk-rnaseq-runtime",
        staged_identity=THIRD_IDENTITY,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="preserved",
    )

    class StartThenFailServices(_TrackingServices):
        def start(self, request):
            service = super().start(request)
            if request.unit == "helixweave-docker-rootless.service":
                raise fail(
                    "TEST_AFTER_DOCKER_START_FAILED",
                    "Test Docker start failed.",
                    recoverable=True,
                )
            return service

    services = StartThenFailServices({}, [])
    for unit in ("helixweave-api.service", "helixweave-worker.service"):
        service_request = OperatorRequest(
            operation="start",
            unit=unit,
            deployment_identity=OLD_PLATFORM_IDENTITY,
            task_identity=f"task-{'4' * 32}",
        )
        services.running[unit] = services._identity(service_request)
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        bulk_runtime_preparer=_FreshBulkRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        recovery_controller=controller,
    )

    with pytest.raises(DeploymentError) as captured:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=THIRD_IDENTITY,
            component="bulk-rnaseq-runtime",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="bulk-rnaseq-runtime",
                    deployment_identity=THIRD_IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert captured.value.issue.code == "TEST_AFTER_DOCKER_START_FAILED"
    assert "helixweave-docker-rootless.service" not in services.running
    assert {
        unit: service.deployment_identity for unit, service in services.running.items()
    } == {
        "helixweave-api.service": OLD_PLATFORM_IDENTITY,
        "helixweave-worker.service": OLD_PLATFORM_IDENTITY,
    }
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
        == prior.identity
    )
    history = json.loads(
        (layout.operator_transaction_history / f"{TASK_IDENTITY}.json").read_text()
    )
    assert history["phase"] == "aborted"
    assert history["failure_phase"] == "writers-stopped"


def test_incompatible_partial_assembly_is_rejected_without_side_effects(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states = _supported_state_store(layout, owner_uid, owner_gid)
    with states.transaction(
        exclusive=True,
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    ) as transaction:
        initial = transaction.initialize()
        prior = initial.stage("platform", IDENTITY)
        transaction.commit(
            prior,
            operation="stage-platform",
            expected_current_identity=initial.identity,
        )
    services = _TrackingServices({}, [])
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=_FreshActionRunner(compatibility="incompatible"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )
    journals = OperatorJournalStore(layout, owner_uid=owner_uid, owner_gid=owner_gid)

    with pytest.raises(DeploymentError) as caught:
        with journals.operation(
            operation="activate",
            task_identity=TASK_IDENTITY,
            deployment_identity=IDENTITY,
            component="platform",
            unit=None,
        ) as journal:
            controller.execute(
                OperatorRequest(
                    operation="activate",
                    component="platform",
                    deployment_identity=IDENTITY,
                    task_identity=TASK_IDENTITY,
                ),
                journal=journal,
            )

    assert caught.value.issue.code == "DEPLOYMENT_COMPATIBILITY_FAILED"
    assert services.calls == []
    assert not layout.database.exists()
    assert (
        states.read(
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
        == prior.identity
    )


@pytest.mark.parametrize(
    "case", ["compatible", "wrong-schema", "changed-bytes", "unsafe-parent"]
)
def test_online_observation_uses_only_active_admitted_inventory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    case: str,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    uid, gid = os.getuid(), os.getgid()
    from encode_pipeline.persistence.migration_admission import (
        verify_migration_execution_inventory,
    )

    inventory = verify_migration_execution_inventory().graph_bytes()
    target = tuple(json.loads(inventory)["heads"])
    original, payload = manifest_for("platform")
    binding = next(
        c
        for c in original.contracts
        if c.contract == "helixweave.platform.database-migrations"
    )
    digest = hashlib.sha256(inventory).hexdigest()
    payload[binding.path] = inventory
    manifest = BundleManifest.create(
        component="platform",
        contracts=[
            replace(c, identity=f"sha256-{digest}") if c == binding else c
            for c in original.contracts
        ],
        files=[
            replace(f, size_bytes=len(inventory), sha256=digest)
            if f.path == binding.path
            else f
            for f in original.files
        ],
    )
    store = BundleStore(layout)
    store.stage(
        write_bundle(tmp_path / "platform.tar", manifest, payload),
        installed_owner_uid=uid,
        installed_owner_gid=gid,
    )
    state = (
        DeploymentState.initial()
        .stage("platform", manifest.identity)
        .activate("platform")
    )
    _write_operator_test_database(
        layout, heads=target if case != "wrong-schema" else ("wrong",), value="retained"
    )
    provider = FixedObservationProvider(
        layout,
        _TrackingServices({}, []),
        root_uid=uid,
        root_gid=gid,
        operator_group_gid=gid,
        service_uid=uid,
        service_gid=gid,
    )
    monkeypatch.setattr(provider, "_read_state", lambda _: state)

    def forbidden(*_args, **_kwargs):
        raise AssertionError("status must not rehash all runtime bundles")

    monkeypatch.setattr(BundleStore, "verify_installed", forbidden)
    path = layout.component_store("platform") / manifest.identity / binding.path
    if case == "changed-bytes":
        path.chmod(0o644)
        path.write_bytes(inventory.replace(target[0].encode(), b"wrong-schema"))
        path.chmod(0o444)
    elif case == "unsafe-parent":
        path.parent.chmod(0o775)
    observed = provider.observe(
        OperatorRequest(
            operation="observe",
            deployment_identity=state.identity,
            task_identity=TASK_IDENTITY,
        )
    )
    assert observed.state_identity == state.identity
    assert observed.active["platform"] == manifest.identity
    assert (observed.database_schema_identity is not None) is (case == "compatible")
    assert observed.database_schema_heads == (target if case == "compatible" else ())
    assert _database_value(layout) == "retained"


@pytest.mark.parametrize("online_head", ("schema-v1", "wrong-head"))
def test_root_verify_replaces_candidate_unavailable_database_and_configuration(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    online_head: str,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="verified",
    )
    monkeypatch.setattr(
        BundleStore,
        "verify_installed",
        lambda _store, _component, identity, **_expected: SimpleNamespace(
            identity=identity
        ),
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=_TrackingServices({}, []),
        action_runner=_FreshActionRunner(target_schema="schema-v1"),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )

    with closing(sqlite3.connect(layout.database)) as writer:
        writer.execute("PRAGMA journal_mode=WAL")
        writer.execute("UPDATE alembic_version SET version_num = ?", (online_head,))
        writer.commit()
        provider = FixedObservationProvider(
            layout,
            _TrackingServices({}, []),
            root_uid=owner_uid,
            root_gid=owner_gid,
            operator_group_gid=owner_gid,
            service_uid=owner_uid,
            service_gid=owner_gid,
        )
        monkeypatch.setattr(provider, "_active_schema_target", lambda _: ("schema-v1",))
        observation = provider.observe(
            OperatorRequest(
                operation="observe",
                deployment_identity=state.identity,
                task_identity=TASK_IDENTITY,
            )
        )
        assert observation.database_schema_heads == (
            (online_head,) if online_head == "schema-v1" else ()
        )
        request = OperatorRequest(
            operation="verify",
            deployment_identity=state.identity,
            task_identity=TASK_IDENTITY,
        )
        if online_head != "schema-v1":
            with pytest.raises(DeploymentError, match="DEPLOYMENT_SCHEMA_INCOMPATIBLE"):
                controller.verify(request)
            return
        receipt = controller.verify(request)
        assert observation.database_schema_identity == receipt.database_after_identity
        with pytest.raises(DeploymentError, match="DATABASE_SIDECAR_NOT_QUIESCENT"):
            inspect_database(
                layout.database,
                expected_owner_uid=owner_uid,
                expected_owner_gid=owner_gid,
            )

    assert receipt.status == "observed"
    assert receipt.compatibility == "compatible"
    assert (
        receipt.database_after_identity
        == observe_online_database(
            layout.database,
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
        ).identity
    )
    assert (
        receipt.accepted_schema_heads == receipt.target_schema_heads == ("schema-v1",)
    )
    assert receipt.migration_required is False
    assert receipt.rollback_supported is True
    assert receipt.readiness["database-schema"].status == "ready"
    assert receipt.readiness["configuration"].status == "ready"
    assert receipt.readiness["permissions"].status == "ready"
    assert receipt.readiness["redis"].reason_code == "REDIS_UNAVAILABLE"
    assert receipt.readiness["docker"].reason_code == "DOCKER_UNAVAILABLE"


def test_root_verify_holds_state_lock_through_bulk_runtime_observation(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "host")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    monkeypatch.setattr(database_module, "_ROOT_UID", owner_uid)
    monkeypatch.setattr(database_module, "_ROOT_GID", owner_gid)
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    _write_operator_test_database(
        layout,
        heads=("schema-v1",),
        value="verified",
    )
    monkeypatch.setattr(
        BundleStore,
        "verify_installed",
        lambda _store, _component, identity, **_expected: SimpleNamespace(
            identity=identity
        ),
    )
    lock_failures: list[str] = []

    def assert_shared_lock_is_held() -> None:
        with pytest.raises(DeploymentError) as captured:
            with states.transaction(
                exclusive=True,
                expected_owner_uid=owner_uid,
                expected_owner_gid=owner_gid,
            ):
                pytest.fail("exclusive state lock unexpectedly acquired")
        lock_failures.append(captured.value.issue.code)

    class LockAssertingActionRunner:
        def run(self, request):
            assert_shared_lock_is_held()
            return _FreshActionRunner(target_schema="schema-v1").run(request)

    class LockAssertingBulkRuntimePreparer(_FreshBulkRuntimePreparer):
        def prepare(self, request):
            assert_shared_lock_is_held()
            return super().prepare(request)

    services = _TrackingServices({}, [])
    docker_request = OperatorRequest(
        operation="start",
        unit="helixweave-docker-rootless.service",
        deployment_identity=OLD_BULK_IDENTITY,
        task_identity=TASK_IDENTITY,
    )
    services.running[docker_request.unit] = services._identity(docker_request)
    bulk_requests: list[object] = []
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        action_runner=LockAssertingActionRunner(),
        database_preparer=_FreshDatabasePreparer(layout, owner_uid, owner_gid),
        encode_runtime_preparer=_FreshRuntimePreparer(),
        bulk_runtime_preparer=LockAssertingBulkRuntimePreparer(bulk_requests),
        configuration=_FreshConfiguration([], layout),
        root_uid=owner_uid,
        root_gid=owner_gid,
        service_uid=owner_uid,
        service_gid=owner_gid,
    )

    receipt = controller.verify(
        OperatorRequest(
            operation="verify",
            deployment_identity=state.identity,
            task_identity=TASK_IDENTITY,
        )
    )

    assert lock_failures == ["DEPLOYMENT_BUSY", "DEPLOYMENT_BUSY"]
    assert len(bulk_requests) == 1
    assert bulk_requests[0].operation == "verify"
    assert bulk_requests[0].candidate_bulk_identity == OLD_BULK_IDENTITY
    assert receipt.readiness["docker"].status == "ready"
    assert not any(action in {"start", "stop"} for action, _, _ in services.calls)


def test_root_reference_probe_consumes_only_bounded_public_api_documents() -> None:
    workflow_ids = (
        "bulk-rnaseq",
        "encode-style-chipseq-cuttag-atac-mnase",
    )
    documents: dict[str, object] = {
        "/api/v1/workflows/": {
            "ok": True,
            "workflows": [
                {"metadata": {"workflow_id": workflow_id}}
                for workflow_id in workflow_ids
            ],
            "issues": [],
        }
    }
    for index, workflow_id in enumerate(workflow_ids, start=1):
        documents[f"/api/v1/workflows/{workflow_id}/reference-profiles"] = {
            "ok": True,
            "workflow_id": workflow_id,
            "profiles": [
                {
                    "profile_id": f"refp_{index:032x}",
                    "revision_id": f"refpr_{index:032x}",
                    "revision_number": index,
                    "display_name": f"public reference {index}",
                    "organism": "Mus musculus",
                    "assembly": "mm10",
                    "identity_sha256": f"{index:064x}",
                }
            ],
            "issues": [],
        }

    observed = _reference_api_readiness(fetcher=documents.__getitem__)

    assert observed.status == "ready"
    assert observed.reason_code == "READY"
    assert observed.identity is not None
    assert "/" not in observed.identity
    documents["/api/v1/workflows/bulk-rnaseq/reference-profiles"] = {
        "private_path": "/references/private"
    }
    assert _reference_api_readiness(fetcher=documents.__getitem__) == ReadinessCheck(
        "not-ready", "REFERENCE_NOT_READY"
    )


def test_root_schema_plan_allows_only_fresh_platform_creation() -> None:
    assert _plan_schema_transition(
        operation="activate",
        component="platform",
        database_exists=False,
        current_schema_heads=(),
        target_schema_heads=("schema-v1",),
        prior_platform_schema_heads=None,
    )
    with pytest.raises(DeploymentError) as caught:
        _plan_schema_transition(
            operation="activate",
            component="encode-runtime",
            database_exists=False,
            current_schema_heads=(),
            target_schema_heads=("schema-v1",),
            prior_platform_schema_heads=None,
        )
    assert caught.value.issue.code == "DEPLOYMENT_SCHEMA_INCOMPATIBLE"


def test_root_rejects_candidate_database_observation_as_an_authority() -> None:
    readiness = {
        name: ReadinessCheck("ready", "READY", IDENTITY) for name in VERIFICATION_CHECKS
    }
    receipt = DeploymentActionReceipt.create(
        request_identity=IDENTITY,
        status="admitted",
        compatibility="compatible",
        database_before_identity=IDENTITY,
        accepted_schema_heads=("schema-v1",),
        target_schema_heads=("schema-v1",),
        migration_inventory_identity=IDENTITY,
        known_schema_revisions=(),
        migration_required=False,
        rollback_supported=True,
        api_contract_sha256="a" * 64,
        native_identities={
            component: IDENTITY
            for component in (
                "platform",
                "encode-runtime",
                "bulk-rnaseq-runtime",
            )
        },
        frontend_identity=IDENTITY,
        reference_compatibility_identity=IDENTITY,
        readiness=readiness,
    )

    with pytest.raises(DeploymentError) as caught:
        _candidate_schema_target(receipt)

    assert caught.value.issue.code == "OPERATOR_ACTION_RECEIPT_INVALID"


def test_root_schema_plan_never_migrates_for_runtime_only_activation() -> None:
    assert not _plan_schema_transition(
        operation="activate",
        component="bulk-rnaseq-runtime",
        database_exists=True,
        current_schema_heads=("schema-v1",),
        target_schema_heads=("schema-v1",),
        prior_platform_schema_heads=None,
    )
    with pytest.raises(DeploymentError) as caught:
        _plan_schema_transition(
            operation="activate",
            component="bulk-rnaseq-runtime",
            database_exists=True,
            current_schema_heads=("unknown-head",),
            target_schema_heads=("schema-v1",),
            prior_platform_schema_heads=None,
        )
    assert caught.value.issue.code == "DEPLOYMENT_SCHEMA_INCOMPATIBLE"


def test_root_schema_plan_migrates_only_from_the_active_platform_head() -> None:
    assert _plan_schema_transition(
        operation="activate",
        component="platform",
        database_exists=True,
        current_schema_heads=("schema-v1",),
        target_schema_heads=("schema-v2",),
        prior_platform_schema_heads=("schema-v1",),
    )
    with pytest.raises(DeploymentError) as caught:
        _plan_schema_transition(
            operation="activate",
            component="platform",
            database_exists=True,
            current_schema_heads=("unknown-head",),
            target_schema_heads=("schema-v2",),
            prior_platform_schema_heads=("schema-v1",),
        )
    assert caught.value.issue.code == "DEPLOYMENT_SCHEMA_INCOMPATIBLE"


def test_root_schema_plan_refuses_schema_changing_rollback() -> None:
    with pytest.raises(DeploymentError) as caught:
        _plan_schema_transition(
            operation="rollback",
            component="platform",
            database_exists=True,
            current_schema_heads=("schema-v2",),
            target_schema_heads=("schema-v1",),
            prior_platform_schema_heads=None,
        )
    assert caught.value.issue.code == "DEPLOYMENT_SCHEMA_INCOMPATIBLE"


def test_templates_encode_one_bounded_hybrid_topology() -> None:
    api = (TEMPLATES / "helixweave-api.service.in").read_text()
    worker = (TEMPLATES / "helixweave-worker.service.in").read_text()
    redis = (TEMPLATES / "helixweave-redis.service").read_text()
    docker = (TEMPLATES / "helixweave-docker-rootless.service").read_text()
    target = (TEMPLATES / "helixweave.target").read_text()

    for unit in (api, worker, redis, docker):
        assert "ExecStart=/bin/sh" not in unit
        assert "ExecStart=/bin/bash" not in unit
        assert "docker compose" not in unit.lower()
    assert "ExecStart=/usr/libexec/helixweave-active-service api" in api
    assert "ExecStart=/usr/libexec/helixweave-active-service worker" in worker
    assert "User=helixweave-api\nGroup=helixweave\n" in api
    assert "SupplementaryGroups=helixweave-api" in api
    assert "User=helixweave\nGroup=helixweave\n" in worker
    assert "UMask=0007" in api
    assert "UMask=0007" in worker
    assert "static frontend" in api
    assert "npm" not in api
    assert "vite" not in api.lower()
    assert "EnvironmentFile=-/etc/helixweave/secrets.env" in api
    assert "EnvironmentFile=/etc/helixweave/platform.env" not in api
    assert "EnvironmentFile=/etc/helixweave/platform.env" not in worker
    assert "InaccessiblePaths=/var/lib/helixweave/operator " in api
    assert (
        "InaccessiblePaths=/etc/helixweave/secrets.env /var/lib/helixweave/operator "
        in worker
    )
    active_service = (TEMPLATES / "helixweave-active-service").read_text()
    assert (
        'STATE_CURRENT = Path("/var/lib/helixweave/deployment/current")'
        in active_service
    )
    assert "InaccessiblePaths=/etc/helixweave/secrets.env" in worker
    assert "/run/helixweave/docker" in api
    assert "-/var/run/docker.sock" in api
    assert "port 0" in (TEMPLATES / "redis.conf").read_text()
    assert "dockerd-rootless.sh" in docker
    assert "Type=simple" in docker
    assert "Delegate=yes" in docker
    assert "unix:///run/helixweave/docker/docker.sock" in docker
    assert "--data-root=/var/lib/helixweave/docker-rootless" in docker
    docker_exec_start = next(
        line for line in docker.splitlines() if line.startswith("ExecStart=")
    )
    assert docker_exec_start == (
        "ExecStart=/usr/bin/dockerd-rootless.sh "
        "--host=unix:///run/helixweave/docker/docker.sock "
        "--data-root=/var/lib/helixweave/docker-rootless "
        "--exec-root=/run/helixweave/docker/exec "
        "--pidfile=/run/helixweave/docker/docker.pid "
        "--bridge=none --iptables=false --ip-forward=false --ip-masq=false "
        "--group=0"
    )
    assert docker.count("--group=0") == 1
    assert "/var/run/docker.sock" not in docker
    assert (
        "Requires=helixweave-redis.service helixweave-docker-rootless.service" in target
    )
    assert not any(
        path.name == "helixweave-frontend.service" for path in TEMPLATES.iterdir()
    )


def test_active_service_accepts_only_the_generation_bound_environment() -> None:
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-active-service"))
    state = DeploymentState.initial().stage("platform", IDENTITY).activate("platform")
    active = {
        component: state.components[component].active for component in state.components
    }
    environment = render_platform_environment(
        DeploymentLayout.supported(),
        state,
        api_contract_sha256="a" * 64,
    )

    assert (
        namespace["_parse_environment"](
            environment.content,
            state.identity,
            active,
        )["HELIXWEAVE_DEPLOYMENT_IDENTITY"]
        == state.identity
    )
    with pytest.raises(ValueError):
        namespace["_parse_environment"](
            environment.content.replace(
                b"ENCODE_PIPELINE_QUEUE_NAME=encode-runs\n",
                b"UNTRUSTED=value\n",
            ),
            state.identity,
            active,
        )
    with pytest.raises(ValueError):
        namespace["_parse_environment"](
            environment.content.replace(IDENTITY.encode(), SERVICE_IDENTITY.encode()),
            state.identity,
            active,
        )


@pytest.mark.parametrize(
    "error",
    (
        OSError(errno.ENOENT, "missing", "/private/release/bin/service"),
        OSError(errno.EACCES, "denied", "/private/release/bin/service"),
        OSError(errno.ENOMEM, "token=secret"),
    ),
)
def test_active_service_redacts_execve_errors(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    error: OSError,
) -> None:
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-active-service"))
    main = namespace["main"]
    binary = Path("/private/release/bin/helixweave-service")

    def fail_execve(*_args) -> None:
        raise error

    with monkeypatch.context() as scoped:
        scoped.setitem(
            main.__globals__,
            "_active_generation",
            lambda: (IDENTITY, {"PRIVATE_COORDINATE": "/private/value"}),
        )
        scoped.setitem(main.__globals__, "_launcher", lambda _identity: binary)
        scoped.setattr(main.__globals__["os"], "environ", {"PRIVATE_TOKEN": "secret"})
        scoped.setattr(main.__globals__["os"], "execve", fail_execve)
        observed = main(("api",))

    captured = capsys.readouterr()
    assert observed == 69
    assert captured.out == ""
    assert captured.err == ""


def test_active_service_retains_abnormal_execve_return_contract(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-active-service"))
    main = namespace["main"]
    binary = Path("/opt/helixweave/releases/platform/identity/bin/service")
    calls: list[tuple[object, ...]] = []

    with monkeypatch.context() as scoped:
        scoped.setitem(
            main.__globals__,
            "_active_generation",
            lambda: (IDENTITY, {"HELIXWEAVE_DEPLOYMENT_IDENTITY": IDENTITY}),
        )
        scoped.setitem(main.__globals__, "_launcher", lambda _identity: binary)
        scoped.setattr(main.__globals__["os"], "environ", {})
        scoped.setattr(
            main.__globals__["os"],
            "execve",
            lambda *arguments: calls.append(arguments),
        )

        observed = main(("worker",))

    assert observed == 70
    assert calls == [
        (
            binary,
            (str(binary), "worker"),
            {
                "HELIXWEAVE_DEPLOYMENT_IDENTITY": IDENTITY,
                "PYTHONNOUSERSITE": "1",
            },
        )
    ]


def test_sudoers_and_helper_templates_do_not_expose_a_shell_or_environment() -> None:
    policy = (TEMPLATES / "helixweave-operator.sudoers").read_text()
    helper = (TEMPLATES / "helixweave-operator").read_text()
    gate_cleanup = (TEMPLATES / "helixweave-gate-cleanup").read_text()
    gate_launcher = (TEMPLATES / "helixweave-gate-cleanup-launcher").read_text()
    launcher = (TEMPLATES / "helixweave-operator-launcher").read_text()

    assert policy.count("/usr/libexec/helixweave-operator") == 10
    assert "NOPASSWD: HELIXWEAVE_OPERATOR" in policy
    assert "!setenv" in policy
    assert "/bin/sh" not in policy
    assert "/bin/bash" not in policy
    assert "python" not in policy.lower()
    assert policy.count("/usr/libexec/helixweave-gate-cleanup") == 1
    assert (
        "cleanup --task-id * --plan-id * --executor-id * --closure-id * "
        "--backend-id *" in policy
    )
    assert helper.startswith("#!/usr/bin/python3 -I\n")
    assert "subprocess" not in helper
    assert "sys.path.insert(0, str(library))" in helper
    assert "from encode_pipeline.deployment.operator import main" in helper
    assert "os.execve(" in launcher
    assert "/opt/helixweave/operator/current/bin/helixweave-operator" in launcher
    assert "encode_pipeline" not in launcher
    assert gate_cleanup.startswith("#!/usr/bin/python3 -I\n")
    assert "subprocess" not in gate_cleanup
    assert "encode_pipeline" not in gate_cleanup
    assert "os.execve(" in gate_launcher
    assert 'BACKEND_ROOT = "/opt/helixweave/operator"' in gate_launcher
    assert 'sys.argv[8] != "--closure-id"' in gate_launcher
    assert "/current/" not in gate_launcher


def test_gate_cleanup_helper_accepts_only_the_fixed_identity_grammar() -> None:
    namespace = runpy.run_path(str(TEMPLATES / "helixweave-gate-cleanup"))
    valid = namespace["_valid"]

    assert valid(
        (
            "cleanup",
            "--task-id",
            TASK_IDENTITY,
            "--plan-id",
            IDENTITY,
            "--executor-id",
            SERVICE_IDENTITY,
            "--closure-id",
            IDENTITY,
            "--backend-id",
            SERVICE_IDENTITY,
        )
    )
    assert not valid(
        (
            "cleanup",
            "--task-id",
            TASK_IDENTITY,
            "--plan-id",
            IDENTITY,
            "--executor-id",
            SERVICE_IDENTITY,
            "--closure-id",
            IDENTITY,
            "--backend-id",
            SERVICE_IDENTITY,
            "--command=/bin/sh",
        )
    )


def test_gate_cleanup_launcher_execs_the_plan_bound_closure_not_current(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[tuple[object, ...]] = []
    values = (
        "cleanup",
        "--task-id",
        TASK_IDENTITY,
        "--plan-id",
        IDENTITY,
        "--executor-id",
        SERVICE_IDENTITY,
        "--closure-id",
        IDENTITY,
        "--backend-id",
        SERVICE_IDENTITY,
    )
    monkeypatch.setattr(sys, "argv", ["helixweave-gate-cleanup", *values])
    monkeypatch.setattr(os, "execve", lambda *arguments: calls.append(arguments))

    runpy.run_path(str(TEMPLATES / "helixweave-gate-cleanup-launcher"))

    assert len(calls) == 1
    _python, argv, environment = calls[0]
    assert argv[5] == (
        f"/opt/helixweave/operator/{IDENTITY}/bin/helixweave-gate-cleanup"
    )
    assert "/current/" not in argv[5]
    assert tuple(argv[6:]) == values
    assert set(environment) == {"LANG", "LC_ALL", "PATH"}


def test_deployed_operator_helper_loads_only_the_root_owned_closure(
    tmp_path: Path,
) -> None:
    root = tmp_path / "host"
    root.mkdir()
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=root,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda path: True,
    )
    result = backend.apply(operation="install", invoking_user="labadmin")
    script = (
        root
        / "opt/helixweave/operator"
        / result.closure_identity
        / "bin/helixweave-operator"
    )
    completed = subprocess.run(
        (sys.executable, "-I", "-S", "-E", "-B", str(script), "status"),
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 77
    receipt = json.loads(completed.stderr)
    assert receipt["issue"]["code"] == "OPERATOR_PRIVILEGE_REQUIRED"


def test_tmpfiles_separates_immutable_data_and_external_references() -> None:
    content = (TEMPLATES / "helixweave.tmpfiles.conf").read_text()

    assert "/var/lib/helixweave 0755 root root" in content
    assert "/run/helixweave 0755 root root" in content
    assert "/opt/helixweave/releases/platform 0555 root root" in content
    assert "/opt/helixweave/runtimes/bulk-rnaseq 0555 root root" in content
    assert "/etc/helixweave/secrets.env 0640 root helixweave-api" in content
    assert "z /etc/helixweave/secrets.env 0640 root helixweave-api" in content
    assert "/var/lib/helixweave/database/live 2770 helixweave helixweave" in content
    assert (
        "z /var/lib/helixweave/database/live/platform.db 0660 "
        "helixweave helixweave" in content
    )
    assert "/var/lib/helixweave/operator/database-backups 0700 root root" in content
    assert "/var/lib/helixweave/deployment 0755 root root" in content
    assert "/var/lib/helixweave/deployment/generations 0755 root root" in content
    assert "/var/lib/helixweave/operator 0710 root helixweave-operators" in content
    assert (
        "/var/lib/helixweave/operator/state 0750 root helixweave-operators" in content
    )
    assert "/operator/transactions/history 0700 root root" in content
    assert "/var/lib/helixweave/workspaces 2770 helixweave helixweave" in content
    assert "/var/lib/helixweave/artifacts 2770 helixweave helixweave" in content
    assert "/operator/action 0750 root helixweave-candidate" in content
    assert "/operator/encode-runtime 0750 root helixweave-candidate" in content
    for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime"):
        assert (
            f"/operator/ingress/{component} 2770 root helixweave-operators" in content
        )
    assert " 2730 root helixweave-operators" not in content
    assert "reference" not in content.lower()

    for unit_name in ("helixweave-api.service.in", "helixweave-worker.service.in"):
        unit = (TEMPLATES / unit_name).read_text()
        assert "ReadWritePaths=/var/lib/helixweave /run/helixweave" not in unit
        assert "/var/lib/helixweave/operator" in unit


def test_candidate_units_have_a_distinct_identity_and_no_secret_or_runtime_access() -> (
    None
):
    action = (TEMPLATES / "helixweave-operator-action.service").read_text()
    encode = (TEMPLATES / "helixweave-encode-runtime-prepare.service").read_text()
    database = (TEMPLATES / "helixweave-db-prepare.service.in").read_text()

    for unit in (action, encode):
        assert "User=helixweave-candidate\nGroup=helixweave-candidate\n" in unit
        assert "/etc/helixweave" in unit
        assert "/run/helixweave/redis" in unit
        assert "/run/helixweave/docker" in unit
        assert "-/var/run/docker.sock" in unit
        assert "/var/lib/helixweave/workspaces" in unit
        assert "/var/lib/helixweave/artifacts" in unit
    assert "SupplementaryGroups=" not in action
    assert "SupplementaryGroups=" not in encode
    assert "InaccessiblePaths=/etc/helixweave " in action
    assert "/var/lib/helixweave/database" in action
    assert "User=helixweave\nGroup=helixweave\n" in database
    assert "UMask=0007" in database
    assert "InaccessiblePaths=/etc/helixweave/secrets.env" in database


@dataclass
class RecordingBootstrapBackend:
    installed: int = 11
    closure_identity: str = IDENTITY
    operation: str | None = None
    invoking_user: str | None = None

    def apply(self, *, operation: str, invoking_user: str):
        self.operation = operation
        self.invoking_user = invoking_user
        return bootstrap.BootstrapResult(self.installed, self.closure_identity)


def test_bootstrap_requires_root_local_tty_and_verified_sudo_identity(
    monkeypatch,
) -> None:
    backend = RecordingBootstrapBackend()
    monkeypatch.setattr(
        bootstrap.pwd,
        "getpwnam",
        lambda name: SimpleNamespace(pw_uid=1001, pw_name=name),
    )

    receipt = bootstrap.run_bootstrap(
        ("install",),
        backend=backend,
        effective_uid=0,
        stdin_is_tty=True,
        stderr_is_tty=True,
        environ={"SUDO_USER": "labadmin", "SUDO_UID": "1001"},
    )

    assert receipt == {
        "schema_version": "helixweave-operator-bootstrap-receipt-v1",
        "operation": "install",
        "status": "complete",
        "installed_files": 11,
        "closure_identity": IDENTITY,
    }
    assert backend.operation == "install"
    assert backend.invoking_user == "labadmin"


@pytest.mark.parametrize(
    ("argv", "uid", "stdin_tty", "stderr_tty", "environment", "code"),
    [
        (("install", "/tmp/root"), 0, True, True, {}, "BOOTSTRAP_REQUEST_INVALID"),
        (("install",), 1001, True, True, {}, "BOOTSTRAP_PRIVILEGE_REQUIRED"),
        (("install",), 0, False, True, {}, "BOOTSTRAP_INTERACTIVE_REQUIRED"),
        (("update",), 0, True, False, {}, "BOOTSTRAP_INTERACTIVE_REQUIRED"),
        (
            ("install",),
            0,
            True,
            True,
            {"SUDO_USER": "root", "SUDO_UID": "0"},
            "BOOTSTRAP_CALLER_INVALID",
        ),
    ],
)
def test_bootstrap_rejects_noninteractive_or_caller_controlled_scope(
    argv,
    uid,
    stdin_tty,
    stderr_tty,
    environment,
    code,
) -> None:
    backend = RecordingBootstrapBackend()

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        bootstrap.run_bootstrap(
            argv,
            backend=backend,
            effective_uid=uid,
            stdin_is_tty=stdin_tty,
            stderr_is_tty=stderr_tty,
            environ=environment,
        )

    assert caught.value.code == code
    assert backend.operation is None


def test_bootstrap_installs_only_fixed_files_with_root_equivalent_modes(
    tmp_path: Path,
) -> None:
    validator_calls: list[Path] = []

    def validate(path: Path) -> bool:
        validator_calls.append(path)
        return path.read_text().startswith("User_Alias HELIXWEAVE_OPERATORS")

    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=validate,
    )

    installed = backend.apply(operation="install", invoking_user="labadmin")

    assert installed.installed_files == (
        len(bootstrap.CLOSURE_SPECS) + len(bootstrap.BOUNDARY_SPECS) + 1
    )
    helper = tmp_path / "usr" / "libexec" / "helixweave-operator"
    gate_cleanup = tmp_path / "usr" / "libexec" / "helixweave-gate-cleanup"
    sudoers = tmp_path / "etc" / "sudoers.d" / "helixweave-operator"
    operator_root = tmp_path / "opt" / "helixweave" / "operator"
    current = operator_root / "current"
    closure = operator_root / os.readlink(current)
    assert os.readlink(current) == installed.closure_identity
    assert stat.S_IMODE(helper.stat().st_mode) == 0o555
    assert stat.S_IMODE(gate_cleanup.stat().st_mode) == 0o555
    assert (
        gate_cleanup.read_text()
        == (TEMPLATES / "helixweave-gate-cleanup-launcher").read_text()
    )
    assert stat.S_IMODE(sudoers.stat().st_mode) == 0o440
    assert stat.S_IMODE(closure.stat().st_mode) == 0o555
    assert (
        stat.S_IMODE(
            (closure / "templates" / "helixweave-api.service.in").stat().st_mode
        )
        == 0o444
    )
    assert (closure / "bin" / "helixweave-operator").read_text() == (
        TEMPLATES / "helixweave-operator"
    ).read_text()
    assert (closure / "bin" / "helixweave-gate-cleanup").read_text() == (
        TEMPLATES / "helixweave-gate-cleanup"
    ).read_text()
    assert (closure / "boundary" / "helixweave-gate-cleanup-launcher").read_text() == (
        TEMPLATES / "helixweave-gate-cleanup-launcher"
    ).read_text()
    for spec in bootstrap.STABLE_BOUNDARY_SPECS:
        installed_path = tmp_path.joinpath(*spec.destination.parts[1:])
        snapshot = closure / "boundary" / spec.source_name
        assert installed_path.read_bytes() == snapshot.read_bytes()
    for spec in bootstrap.LINKED_BOUNDARY_SPECS:
        installed_path = tmp_path.joinpath(*spec.destination.parts[1:])
        assert installed_path.is_symlink()
        assert (
            os.readlink(installed_path)
            == (
                bootstrap.OPERATOR_ROOT
                / "current"
                / bootstrap.BOUNDARY_SNAPSHOT_PATHS[spec.source_name]
            ).as_posix()
        )
    assert (closure / "closure.json").is_file()
    assert backend.verify_selected_boundaries() == installed.closure_identity
    assert len(validator_calls) == 1
    assert not list(tmp_path.rglob("*.tmp"))
    assert not list(tmp_path.rglob(".partial-*"))


@dataclass(frozen=True)
class _StaticObservationProvider:
    observation: OperatorObservation

    def observe(self, _request: OperatorRequest) -> OperatorObservation:
        return self.observation


@dataclass(frozen=True)
class _StaticVerificationController:
    receipt: DeploymentActionReceipt

    def verify(self, _request: OperatorRequest) -> DeploymentActionReceipt:
        return self.receipt


def _static_verification_receipt() -> DeploymentActionReceipt:
    readiness = {
        name: ReadinessCheck("ready", "READY", IDENTITY) for name in VERIFICATION_CHECKS
    }
    return DeploymentActionReceipt.create(
        request_identity=IDENTITY,
        status="observed",
        compatibility="compatible",
        database_before_identity=IDENTITY,
        database_after_identity=IDENTITY,
        accepted_schema_heads=("schema-v1",),
        target_schema_heads=("schema-v1",),
        migration_inventory_identity=IDENTITY,
        known_schema_revisions=(),
        migration_required=False,
        rollback_supported=True,
        api_contract_sha256="a" * 64,
        native_identities={
            "platform": IDENTITY,
            "encode-runtime": SERVICE_IDENTITY,
            "bulk-rnaseq-runtime": THIRD_IDENTITY,
        },
        frontend_identity=IDENTITY,
        reference_compatibility_identity=IDENTITY,
        readiness=readiness,
    )


def test_host_observe_and_verify_recheck_all_selected_stable_boundary_bytes(
    tmp_path: Path,
) -> None:
    root = tmp_path / "host"
    root.mkdir()
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    bootstrap_backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=root,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: True,
    )
    installed = bootstrap_backend.apply(operation="install", invoking_user="labadmin")
    observer = HostOperatorBoundaryObserver(
        operator_root=root / "opt/helixweave/operator",
        host_root=root,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )
    healthy = observer.observe()
    assert healthy.status == "ready"
    assert healthy.identity == verify_stable_operator_boundary(
        operator_root=root / "opt/helixweave/operator",
        host_root=root,
        expected_uid=owner_uid,
        expected_gid=owner_gid,
    )
    assert installed.closure_identity == os.readlink(
        root / "opt/helixweave/operator/current"
    )

    observation = OperatorObservation.create(
        state_identity=IDENTITY,
        active={
            "platform": IDENTITY,
            "encode-runtime": SERVICE_IDENTITY,
            "bulk-rnaseq-runtime": THIRD_IDENTITY,
        },
        database_schema_identity=IDENTITY,
        database_schema_heads=("schema-v1",),
        services={unit: None for unit in SERVICE_UNITS},
    )
    backend = _host_backend(
        DeploymentLayout.isolated(tmp_path / "deployment"),
        observation_provider=_StaticObservationProvider(observation),
        verification_controller=_StaticVerificationController(
            _static_verification_receipt()
        ),
        boundary_observer=observer,
    )
    observed = backend.execute(
        parse_request(("observe", IDENTITY, TASK_IDENTITY)), bundle_path=None
    )
    verified = backend.execute(
        parse_request(("verify", IDENTITY, TASK_IDENTITY)), bundle_path=None
    )
    assert observed.observation is not None
    assert observed.observation.operator_boundary == healthy
    assert verified.verification is not None
    permission_evidence = verified.verification.readiness["permissions"]
    assert permission_evidence.status == "ready"
    assert permission_evidence.reason_code == "READY"
    assert permission_evidence.identity not in {None, healthy.identity, IDENTITY}

    for spec in bootstrap.STABLE_BOUNDARY_SPECS:
        installed_path = root.joinpath(*spec.destination.parts[1:])
        original = installed_path.read_bytes()
        installed_path.chmod(0o600)
        installed_path.write_bytes(original + b"\n# tampered\n")
        installed_path.chmod(spec.mode)
        try:
            with pytest.raises(StableBoundaryError):
                verify_stable_operator_boundary(
                    operator_root=root / "opt/helixweave/operator",
                    host_root=root,
                    expected_uid=owner_uid,
                    expected_gid=owner_gid,
                )
            observed = backend.execute(
                parse_request(("observe", IDENTITY, TASK_IDENTITY)), bundle_path=None
            )
            verified = backend.execute(
                parse_request(("verify", IDENTITY, TASK_IDENTITY)), bundle_path=None
            )
            assert observed.observation is not None
            assert observed.observation.operator_boundary == (
                OperatorBoundaryObservation.invalid()
            )
            assert verified.verification is not None
            assert verified.verification.readiness["permissions"] == ReadinessCheck(
                "not-ready", "PERMISSION_INVALID"
            )
            rendered = json.dumps(
                {
                    "observation": observed.observation.to_dict(),
                    "verification": verified.verification.to_dict(),
                }
            )
            assert "/usr/" not in rendered
            assert "/opt/" not in rendered
        finally:
            installed_path.chmod(0o600)
            installed_path.write_bytes(original)
            installed_path.chmod(spec.mode)


def test_bootstrap_refuses_symlinked_destination_ancestors(tmp_path: Path) -> None:
    outside = tmp_path / "outside"
    outside.mkdir()
    (tmp_path / "usr").mkdir()
    (tmp_path / "usr" / "libexec").symlink_to(outside, target_is_directory=True)
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        sudoers_validator=lambda path: True,
    )

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        backend.apply(operation="install", invoking_user="labadmin")

    assert caught.value.code == "BOOTSTRAP_DESTINATION_UNSAFE"
    assert list(outside.iterdir()) == []


def test_bootstrap_source_contains_no_password_or_sudo_invocation() -> None:
    source = BOOTSTRAP_SCRIPT.read_text()

    assert "getpass" not in source
    assert "input(" not in source
    assert 'Path("/usr/bin/sudo")' not in source
    assert 'subprocess.run(("sudo"' not in source
    assert "shell=True" not in source
    assert "stdin=subprocess.DEVNULL" in source


def test_bootstrap_creates_three_fixed_distinct_runtime_accounts(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    groups: dict[str, SimpleNamespace] = {}
    accounts: dict[str, SimpleNamespace] = {}
    commands: list[tuple[str, ...]] = []

    def get_group(name: str):
        if name not in groups:
            raise KeyError(name)
        return groups[name]

    def get_account(name: str):
        if name not in accounts:
            raise KeyError(name)
        return accounts[name]

    def run(command) -> bool:
        values = tuple(command)
        commands.append(values)
        if values[:2] == (str(bootstrap.GROUPADD), "--system"):
            name = values[2]
            groups[name] = SimpleNamespace(
                gr_name=name,
                gr_gid=3000 + len(groups),
                gr_mem=(),
            )
            return True
        if values[:2] == (str(bootstrap.USERADD), "--system"):
            name = values[-1]
            group = groups[values[3]]
            accounts[name] = SimpleNamespace(
                pw_name=name,
                pw_uid=4000 + len(accounts),
                pw_gid=group.gr_gid,
                pw_dir=values[5],
                pw_shell="/usr/sbin/nologin",
            )
            return True
        return False

    monkeypatch.setattr(bootstrap.grp, "getgrnam", get_group)
    monkeypatch.setattr(bootstrap.pwd, "getpwnam", get_account)
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=run,
        sudoers_validator=lambda _path: True,
    )

    backend._ensure_service_accounts()

    assert tuple(groups) == ("helixweave", "helixweave-api", "helixweave-candidate")
    assert tuple(accounts) == tuple(groups)
    assert len({account.pw_uid for account in accounts.values()}) == 3
    assert len({account.pw_gid for account in accounts.values()}) == 3
    assert all(
        "--no-create-home" in command for command in commands if "useradd" in command[0]
    )
    assert all("--groups" not in command for command in commands)


@pytest.mark.parametrize("unexpected_member", ("labadmin", "helixweave-candidate"))
def test_bootstrap_rejects_data_group_members_outside_fixed_service_boundary(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    unexpected_member: str,
) -> None:
    groups = {
        spec.group: SimpleNamespace(
            gr_name=spec.group,
            gr_gid=3100 + index,
            gr_mem=(unexpected_member,) if spec.group == "helixweave" else (),
        )
        for index, spec in enumerate(bootstrap.SYSTEM_ACCOUNTS)
    }
    accounts = {
        spec.user: SimpleNamespace(
            pw_name=spec.user,
            pw_uid=4100 + index,
            pw_gid=groups[spec.group].gr_gid,
            pw_dir=spec.home,
            pw_shell="/usr/sbin/nologin",
        )
        for index, spec in enumerate(bootstrap.SYSTEM_ACCOUNTS)
    }
    monkeypatch.setattr(bootstrap.grp, "getgrnam", groups.__getitem__)
    monkeypatch.setattr(bootstrap.pwd, "getpwnam", accounts.__getitem__)
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: True,
    )

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        backend._ensure_service_accounts()

    assert caught.value.code == "BOOTSTRAP_ACCOUNT_FAILED"


def test_bootstrap_rejects_reused_fixed_runtime_uid(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    groups = {
        spec.group: SimpleNamespace(
            gr_name=spec.group,
            gr_gid=3200 + index,
            gr_mem=(),
        )
        for index, spec in enumerate(bootstrap.SYSTEM_ACCOUNTS)
    }
    accounts = {
        spec.user: SimpleNamespace(
            pw_name=spec.user,
            pw_uid=4200 if index < 2 else 4202,
            pw_gid=groups[spec.group].gr_gid,
            pw_dir=spec.home,
            pw_shell="/usr/sbin/nologin",
        )
        for index, spec in enumerate(bootstrap.SYSTEM_ACCOUNTS)
    }
    monkeypatch.setattr(bootstrap.grp, "getgrnam", groups.__getitem__)
    monkeypatch.setattr(bootstrap.pwd, "getpwnam", accounts.__getitem__)
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: True,
    )

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        backend._ensure_service_accounts()

    assert caught.value.code == "BOOTSTRAP_ACCOUNT_FAILED"


def test_bootstrap_rejects_candidate_supplementary_group_membership(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    spec = next(
        item
        for item in bootstrap.SYSTEM_ACCOUNTS
        if item.user == "helixweave-candidate"
    )
    group = SimpleNamespace(gr_name=spec.group, gr_gid=3301, gr_mem=())
    account = SimpleNamespace(
        pw_name=spec.user,
        pw_uid=4301,
        pw_gid=group.gr_gid,
        pw_dir=spec.home,
        pw_shell="/usr/sbin/nologin",
    )
    monkeypatch.setattr(bootstrap.grp, "getgrnam", lambda _name: group)
    monkeypatch.setattr(bootstrap.pwd, "getpwnam", lambda _name: account)
    monkeypatch.setattr(
        bootstrap.os,
        "getgrouplist",
        lambda _user, primary: [primary, 9999],
    )
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=tmp_path,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: True,
    )

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        backend._ensure_system_account(spec)

    assert caught.value.code == "BOOTSTRAP_ACCOUNT_FAILED"


@pytest.mark.parametrize(
    "helper_name",
    (
        "helixweave-active-service",
        "helixweave-db-prepare-launcher",
        "helixweave-operator-action",
        "helixweave-encode-runtime-prepare",
    ),
)
def test_bootstrap_closure_identity_includes_every_execution_critical_helper(
    tmp_path: Path,
    helper_name: str,
) -> None:
    original_source = tmp_path / "original-source"
    changed_source = tmp_path / "changed-source"
    shutil.copytree(TEMPLATES, original_source)
    shutil.copytree(TEMPLATES, changed_source)
    target = changed_source / helper_name
    target.write_bytes(target.read_bytes() + b"\n# changed stable boundary\n")

    identities = []
    for name, source in (("original", original_source), ("changed", changed_source)):
        root = tmp_path / name
        root.mkdir()
        backend = bootstrap.HostBootstrapBackend(
            source_root=source,
            root_prefix=root,
            owner_uid=os.getuid(),
            owner_gid=os.getgid(),
            command_runner=lambda command: pytest.fail(
                f"unexpected command: {command}"
            ),
            sudoers_validator=lambda _path: True,
        )
        identities.append(
            backend.apply(
                operation="install", invoking_user="labadmin"
            ).closure_identity
        )

    assert identities[0] != identities[1]


def test_bootstrap_update_switches_only_after_a_complete_new_closure(
    tmp_path: Path,
    monkeypatch,
) -> None:
    source = tmp_path / "source"
    shutil.copytree(TEMPLATES, source)
    root = tmp_path / "host"
    root.mkdir()
    backend = bootstrap.HostBootstrapBackend(
        source_root=source,
        root_prefix=root,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda path: True,
    )
    backend.apply(operation="install", invoking_user="labadmin")
    current = root / "opt" / "helixweave" / "operator" / "current"
    first = os.readlink(current)
    stable_bytes = {
        spec.destination: root.joinpath(*spec.destination.parts[1:]).read_bytes()
        for spec in bootstrap.STABLE_BOUNDARY_SPECS
    }
    linked_targets = {
        spec.destination: os.readlink(root.joinpath(*spec.destination.parts[1:]))
        for spec in bootstrap.LINKED_BOUNDARY_SPECS
    }
    target = source / "helixweave.target"
    target.write_text(target.read_text() + "\n# revised\n")

    original_switch = backend._switch_closure

    def interrupted(identity: str) -> None:
        assert identity != first
        raise bootstrap.BootstrapFailure(
            "BOOTSTRAP_INSTALL_FAILED",
            "Operator boundary could not be installed.",
        )

    monkeypatch.setattr(backend, "_switch_closure", interrupted)
    with pytest.raises(bootstrap.BootstrapFailure):
        backend.apply(operation="update", invoking_user="labadmin")
    assert os.readlink(current) == first
    assert {
        spec.destination: root.joinpath(*spec.destination.parts[1:]).read_bytes()
        for spec in bootstrap.STABLE_BOUNDARY_SPECS
    } == stable_bytes
    assert {
        spec.destination: os.readlink(root.joinpath(*spec.destination.parts[1:]))
        for spec in bootstrap.LINKED_BOUNDARY_SPECS
    } == linked_targets

    monkeypatch.setattr(backend, "_switch_closure", original_switch)
    backend.apply(operation="update", invoking_user="labadmin")
    second = os.readlink(current)
    assert second != first
    assert (current.parent / second / "closure.json").is_file()


def test_bootstrap_update_refuses_to_mix_a_new_stable_boundary_with_old_bytes(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    shutil.copytree(TEMPLATES, source)
    root = tmp_path / "host"
    root.mkdir()
    backend = bootstrap.HostBootstrapBackend(
        source_root=source,
        root_prefix=root,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda path: True,
    )
    backend.apply(operation="install", invoking_user="labadmin")
    current = root / "opt" / "helixweave" / "operator" / "current"
    original = os.readlink(current)
    launcher = source / "helixweave-operator-launcher"
    launcher.write_text(launcher.read_text() + "\n# incompatible boundary\n")

    installed = root / "usr" / "libexec" / "helixweave-operator"
    original_bytes = installed.read_bytes()
    linked_targets = {
        spec.destination: os.readlink(root.joinpath(*spec.destination.parts[1:]))
        for spec in bootstrap.LINKED_BOUNDARY_SPECS
    }

    with pytest.raises(bootstrap.BootstrapFailure) as caught:
        backend.apply(operation="update", invoking_user="labadmin")

    assert caught.value.code == "BOOTSTRAP_BOUNDARY_UPDATE_REQUIRED"
    assert os.readlink(current) == original
    assert installed.read_bytes() == original_bytes
    assert {
        spec.destination: os.readlink(root.joinpath(*spec.destination.parts[1:]))
        for spec in bootstrap.LINKED_BOUNDARY_SPECS
    } == linked_targets
    with pytest.raises(bootstrap.BootstrapFailure) as reinstall:
        backend.apply(operation="install", invoking_user="labadmin")
    assert reinstall.value.code == "BOOTSTRAP_ALREADY_INSTALLED"


def _recovery_service_identity(
    *,
    deployment_identity: str,
    task_identity: str = TASK_IDENTITY,
    unit: str = "helixweave-worker.service",
) -> ServiceIdentity:
    return ServiceIdentity.create(
        unit=unit,
        deployment_identity=deployment_identity,
        task_identity=task_identity,
        main_pid=4321,
        process_start_ticks=8765,
        executable_device=31,
        executable_inode=41,
        cmdline_identity=IDENTITY,
        boot_identity=SERVICE_IDENTITY,
        invocation_identity=THIRD_IDENTITY,
        cgroup_identity=OLD_PLATFORM_IDENTITY,
        sockets=(),
    )


@dataclass
class _RecoveryProbe:
    service: ServiceIdentity
    running: bool
    calls: list[tuple[str, str, str]]

    def observe(
        self,
        *,
        unit: str,
        deployment_identity: str,
        task_identity: str,
    ) -> ServiceIdentity | None:
        self.calls.append((unit, deployment_identity, task_identity))
        if not self.running:
            return None
        assert unit == self.service.unit
        assert deployment_identity == self.service.deployment_identity
        assert task_identity == self.service.task_identity
        return self.service


@dataclass
class _RecoverySystemctl:
    probe: _RecoveryProbe
    calls: list[tuple[str, str]]

    def control(self, action: str, unit: str) -> None:
        self.calls.append((action, unit))
        if action == "start":
            self.probe.running = True
        elif action == "stop":
            self.probe.running = False
        else:
            assert action == "reset-failed"


def _systemd_recovery_controller(
    layout: DeploymentLayout,
    *,
    service: ServiceIdentity,
    running: bool,
) -> tuple[SystemdServiceController, _RecoveryProbe, _RecoverySystemctl]:
    layout.service_identities.mkdir(parents=True, mode=0o700)
    layout.service_identities.chmod(0o700)
    probe = _RecoveryProbe(service, running, [])
    systemctl = _RecoverySystemctl(probe, [])
    controller = SystemdServiceController(
        layout,
        systemctl=systemctl,
        probe=probe,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
    )
    return controller, probe, systemctl


@pytest.mark.parametrize("already_running", (False, True))
def test_direct_start_recovery_uses_systemd_identity_boundary_idempotently(
    tmp_path: Path,
    already_running: bool,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / str(already_running))
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    service = _recovery_service_identity(deployment_identity=OLD_PLATFORM_IDENTITY)
    services, probe, systemctl = _systemd_recovery_controller(
        layout,
        service=service,
        running=already_running,
    )
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="start",
        task_identity=TASK_IDENTITY,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        component=None,
        unit=service.unit,
        phase="recovery-required",
        failure_phase="service-starting",
        point_of_no_return=True,
        restart_units=(service.unit,),
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "complete"
    assert probe.running
    assert systemctl.calls == ([] if already_running else [("start", service.unit)])
    identity_path = layout.service_identities / f"{service.unit}.json"
    assert ServiceIdentity.from_dict(json.loads(identity_path.read_text())) == service
    assert stat.S_IMODE(identity_path.stat().st_mode) == 0o600


def test_direct_cleanup_recovery_finishes_a_live_systemd_stop(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "cleanup")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    service = _recovery_service_identity(deployment_identity=OLD_PLATFORM_IDENTITY)
    services, probe, systemctl = _systemd_recovery_controller(
        layout,
        service=service,
        running=True,
    )
    assert (
        services.recover_observe(
            OperatorRequest(
                operation="status",
                task_identity=TASK_IDENTITY,
                deployment_identity=OLD_PLATFORM_IDENTITY,
                unit=service.unit,
            )
        )
        == service
    )
    probe.calls.clear()
    systemctl.calls.clear()
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="cleanup",
        task_identity=TASK_IDENTITY,
        deployment_identity=OLD_PLATFORM_IDENTITY,
        component=None,
        unit=service.unit,
        phase="recovery-required",
        failure_phase="service-stopping",
        restart_units=(service.unit,),
        prior_running_units=(service.unit,),
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
        evidence={"service_identity": service.identity},
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "complete"
    assert not probe.running
    assert systemctl.calls == [
        ("stop", service.unit),
        ("reset-failed", service.unit),
    ]
    assert len(probe.calls) == 3


def test_pre_ponr_recovery_adopts_and_stops_unpersisted_candidate_service(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "candidate")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, prior = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    candidate = prior.stage("platform", IDENTITY).activate("platform")
    service = _recovery_service_identity(deployment_identity=IDENTITY)
    services, probe, systemctl = _systemd_recovery_controller(
        layout,
        service=service,
        running=True,
    )
    prior_active = {
        component: prior.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    candidate_active = {
        component: candidate.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=SERVICE_IDENTITY,
        operation="activate",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="platform",
        unit=None,
        phase="recovery-required",
        failure_phase="writers-stopped",
        write_fence=True,
        restart_units=(service.unit,),
        prior_active=prior_active,
        candidate_active=candidate_active,
        prior_state_identity=prior.identity,
        candidate_state_identity=candidate.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=services,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "aborted"
    assert states.read() == prior
    assert not probe.running
    assert systemctl.calls == [("stop", service.unit)]
    identity_path = layout.service_identities / f"{service.unit}.json"
    assert ServiceIdentity.from_dict(json.loads(identity_path.read_text())) == service


def test_stage_recovery_falls_back_when_candidate_generation_was_not_written(
    tmp_path: Path,
) -> None:
    layout = DeploymentLayout.isolated(tmp_path / "stage")
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states = _supported_state_store(layout, owner_uid, owner_gid)
    prior = states.initialize(
        expected_owner_uid=owner_uid,
        expected_owner_gid=owner_gid,
    )
    candidate = prior.stage("platform", IDENTITY)

    def interrupt(point: str) -> None:
        if point == "transaction-prepared":
            raise RuntimeError("candidate generation was not written")

    with pytest.raises(RuntimeError, match="candidate generation was not written"):
        states.commit(
            candidate,
            operation="stage-platform",
            expected_current_identity=prior.identity,
            expected_owner_uid=owner_uid,
            expected_owner_gid=owner_gid,
            fault=interrupt,
        )
    prior_active = {
        component: prior.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=THIRD_IDENTITY,
        operation="stage",
        task_identity=TASK_IDENTITY,
        deployment_identity=IDENTITY,
        component="platform",
        unit=None,
        phase="recovery-required",
        failure_phase="candidate-selected",
        prior_active=prior_active,
        candidate_active=prior_active,
        prior_state_identity=prior.identity,
        candidate_state_identity=candidate.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=FakeServiceController(),
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    recovered = controller.recover(record)

    assert recovered.phase == "aborted"
    assert states.read() == prior
    assert states.pending_transactions() == ()
    assert len(tuple(layout.state_transactions.glob("*.recovered.json"))) == 1
    assert not (layout.state_generations / candidate.identity).exists()


@pytest.mark.parametrize("daemon_reload_status", (0, 1))
def test_uninstall_recovery_restores_real_pending_boundary_before_reload(
    tmp_path: Path,
    daemon_reload_status: int,
) -> None:
    root = tmp_path / str(daemon_reload_status)
    layout = DeploymentLayout.isolated(root)
    owner_uid = os.getuid()
    owner_gid = os.getgid()
    states, state = _state_with_active_components(
        layout,
        owner_uid=owner_uid,
        owner_gid=owner_gid,
    )
    for logical in UNINSTALL_BOUNDARY_FILES:
        path = root / str(logical).lstrip("/")
        path.parent.mkdir(parents=True, exist_ok=True)
        linked_target = UNINSTALL_LINKED_BOUNDARY_TARGETS.get(logical)
        if linked_target is None:
            path.write_bytes(f"boundary:{logical}\n".encode())
            path.chmod(0o444)
        else:
            path.symlink_to(linked_target)
        if logical not in {
            Path("/usr/libexec/helixweave-operator"),
            Path("/etc/sudoers.d/helixweave-operator"),
        }:
            os.replace(
                path,
                path.with_name(f".{path.name}.helixweave-uninstall-pending"),
            )
    executor = RecordingCommandExecutor(CommandResult(daemon_reload_status), [])
    uninstaller = HostBoundaryUninstaller(
        owner_uid=owner_uid,
        owner_gid=owner_gid,
        executor=executor,
        root_prefix=root,
    )
    active = {
        component: state.components[component].active
        for component in ("platform", "encode-runtime", "bulk-rnaseq-runtime")
    }
    record = OperatorTransaction.create(
        request_identity=IDENTITY,
        operation="uninstall",
        task_identity=TASK_IDENTITY,
        deployment_identity=state.identity,
        component=None,
        unit=None,
        phase="recovery-required",
        failure_phase="writers-stopped",
        write_fence=True,
        prior_active=active,
        candidate_active=active,
        prior_state_identity=state.identity,
        candidate_state_identity=state.identity,
    )
    controller = HostDeploymentActionController(
        layout,
        states=states,
        services=_TrackingServices({}, []),
        boundary_uninstaller=uninstaller,
        root_uid=owner_uid,
        root_gid=owner_gid,
    )

    if daemon_reload_status == 0:
        assert controller.recover(record).phase == "aborted"
    else:
        with pytest.raises(DeploymentError) as captured:
            controller.recover(record)
        assert captured.value.issue.code == "OPERATOR_UNINSTALL_FAILED"

    assert executor.calls == [(("/usr/bin/systemctl", "daemon-reload"), 15.0)]
    for logical in UNINSTALL_BOUNDARY_FILES:
        path = root / str(logical).lstrip("/")
        assert path.exists() or path.is_symlink()
        assert not path.with_name(f".{path.name}.helixweave-uninstall-pending").exists()


def test_validate_sudoers_accepts_when_visudo_approves(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr(bootstrap, "VISUDO", Path("/bin/true"))

    assert bootstrap._validate_sudoers(tmp_path / "candidate") is True


def test_validate_sudoers_rejects_when_visudo_fails(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr(bootstrap, "VISUDO", Path("/bin/false"))

    assert bootstrap._validate_sudoers(tmp_path / "candidate") is False


def test_validate_sudoers_fails_closed_when_visudo_is_unavailable(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr(bootstrap, "VISUDO", Path("/nonexistent/visudo"))

    assert bootstrap._validate_sudoers(tmp_path / "candidate") is False


def test_bootstrap_install_rejects_sudoers_that_fail_validation(tmp_path: Path) -> None:
    root = tmp_path / "host"
    root.mkdir()
    backend = bootstrap.HostBootstrapBackend(
        source_root=TEMPLATES,
        root_prefix=root,
        owner_uid=os.getuid(),
        owner_gid=os.getgid(),
        command_runner=lambda command: pytest.fail(f"unexpected command: {command}"),
        sudoers_validator=lambda _path: False,
    )

    with pytest.raises(bootstrap.BootstrapFailure) as captured:
        backend.apply(operation="install", invoking_user="labadmin")

    assert captured.value.code == "BOOTSTRAP_SUDOERS_INVALID"
    sudoers_target = root / "etc" / "sudoers.d" / "helixweave-operator"
    assert not sudoers_target.exists()
    assert [str(path) for path in root.rglob("*.tmp")] == []


@pytest.mark.real_execution
def test_validate_sudoers_with_real_visudo(tmp_path: Path, monkeypatch) -> None:
    from _tool_resolver import require_external_tools

    candidate = os.environ.get("VISUDO", "") or shutil.which("visudo") or ""
    if not candidate and os.access("/usr/sbin/visudo", os.X_OK):
        candidate = "/usr/sbin/visudo"
    if not candidate:
        require_external_tools(["visudo"], "sudoers validation real execution")
    monkeypatch.setattr(bootstrap, "VISUDO", Path(candidate))

    template = TEMPLATES / "helixweave-operator.sudoers"
    assert bootstrap._validate_sudoers(template) is True
    broken = tmp_path / "broken.sudoers"
    broken.write_text("not valid sudoers syntax {{{\n", encoding="utf-8")
    assert bootstrap._validate_sudoers(broken) is False
