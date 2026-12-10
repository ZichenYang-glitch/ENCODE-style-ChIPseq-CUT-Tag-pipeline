"""Tests for content-addressed workflow build identities."""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timezone
from pathlib import Path

import pytest

from encode_pipeline.platform.adapters import (
    CommandSpec,
    WorkflowAvailability,
    WorkflowCapabilities,
    WorkflowMetadata,
)
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Issue, Result
from encode_pipeline.services import workflow_builds as build_module
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider


class _IdentityAdapter:
    metadata = WorkflowMetadata(
        workflow_id="identity-adapter",
        name="Identity adapter",
        version="2.0.0",
        engines=("opaque-engine",),
    )
    capabilities = WorkflowCapabilities(
        supports=("validation", "workspace_plan", "command")
    )

    def __init__(self, callback):
        self._callback = callback

    def schema(self): ...
    def validate(self, inputs): ...
    def preview_dag(self, inputs): ...
    def plan_workspace(self, inputs, workspace): ...

    def build_command(self, plan, workspace):
        return Result.success(CommandSpec(argv=("unused",)))

    def extract_artifacts(self, inputs, workspace): ...

    def execution_availability(self):
        return WorkflowAvailability()

    def capture_build_identity(self):
        return self._callback()


class _AvailabilityIdentityAdapter(_IdentityAdapter):
    def __init__(self, callback, *, execution: str) -> None:
        super().__init__(callback)
        self.capabilities = WorkflowCapabilities(
            supports=(
                "validation",
                "input_authoring",
                "workspace_plan",
                "command",
            )
        )
        self._execution = execution

    def execution_availability(self) -> WorkflowAvailability:
        reason_code = {
            "available": "WORKFLOW_EXECUTION_READY",
            "not_configured": "WORKFLOW_EXECUTION_NOT_CONFIGURED",
            "unavailable": "WORKFLOW_EXECUTION_UNAVAILABLE",
        }[self._execution]
        return WorkflowAvailability(
            execution=self._execution,
            reason_code=reason_code,
        )


class _SnakemakeAdapterWithoutIdentity:
    metadata = WorkflowMetadata(
        workflow_id="other-snakemake",
        name="Other Snakemake",
        version="1.0.0",
        engines=("snakemake",),
    )
    capabilities = WorkflowCapabilities(supports=("validation",))

    def schema(self): ...
    def validate(self, inputs): ...
    def preview_dag(self, inputs): ...
    def plan_workspace(self, inputs, workspace): ...
    def build_command(self, plan, workspace): ...
    def extract_artifacts(self, inputs, workspace): ...


def _adapter_identity(**overrides) -> WorkflowBuildIdentity:
    values = {
        "workflow_id": "identity-adapter",
        "adapter_version": "2.0.0",
        "scheme": "adapter-lock-v1",
        "logical_entrypoint": "main.nf",
        "digest": "a" * 64,
        "captured_at": datetime.now(timezone.utc),
    }
    values.update(overrides)
    return WorkflowBuildIdentity(**values)


def test_build_identity_delegates_to_adapter_without_reading_project_root(tmp_path):
    identity = _adapter_identity()
    adapter = _IdentityAdapter(lambda: Result.success(identity))
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=(tmp_path / "absent").resolve(),
    )

    result = provider.capture(adapter.metadata.workflow_id)

    assert result.is_success
    assert result.value is identity


def test_default_project_root_uses_cwd_outside_a_source_checkout(
    tmp_path,
    monkeypatch,
):
    monkeypatch.setattr(build_module, "SOURCE_CHECKOUT_ROOT", None)
    monkeypatch.chdir(tmp_path)

    provider = WorkflowBuildIdentityProvider(WorkflowRegistry())

    assert provider.project_root == tmp_path


def test_build_provider_requires_registry_and_absolute_root():
    with pytest.raises(ValueError, match="registry must be a WorkflowRegistry"):
        WorkflowBuildIdentityProvider(None)
    with pytest.raises(ValueError, match="project_root must be an absolute"):
        WorkflowBuildIdentityProvider(WorkflowRegistry(), project_root=Path("relative"))


def test_missing_workflow_identity_has_operation_specific_errors():
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry())
    lookup = provider.capture("missing")
    admission = provider.capture_executable("missing")
    assert (
        lookup.is_failure
        and lookup.issues[0].code == "WORKFLOW_BUILD_WORKFLOW_NOT_FOUND"
    )
    assert (
        admission.is_failure
        and admission.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


@pytest.mark.parametrize(
    "change",
    [
        {"workflow_id": "missing"},
        {"version": "2.1.0"},
        {"engines": ("different",)},
    ],
)
def test_resolved_build_requires_matching_registration(change):
    registered = _IdentityAdapter(pytest.fail)
    bound = _IdentityAdapter(pytest.fail)
    bound.metadata = replace(registered.metadata, **change)
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))

    result = provider.capture_resolved_executable(bound)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_resolved_build_rechecks_execution_availability():
    registered = _AvailabilityIdentityAdapter(pytest.fail, execution="available")
    bound = _AvailabilityIdentityAdapter(pytest.fail, execution="unavailable")
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))
    result = provider.capture_resolved_executable(bound)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_resolved_build_requires_adapter_and_identity_protocols():
    registered = _IdentityAdapter(pytest.fail)
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))
    bound = _SnakemakeAdapterWithoutIdentity()
    bound.metadata = registered.metadata
    bound.capabilities = registered.capabilities
    bound.execution_availability = registered.execution_availability
    for candidate in (object(), bound):
        result = provider.capture_resolved_executable(candidate)
        assert (
            result.is_failure
            and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
        )


def test_successful_capture_with_malformed_identity_is_refused():
    adapter = _IdentityAdapter(lambda: Result.success({"digest": "invalid"}))
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([adapter]))
    result = provider.capture_executable(adapter.metadata.workflow_id)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_executable_adapter_identity_requires_current_execution_availability(
    tmp_path,
):
    adapter = _AvailabilityIdentityAdapter(
        lambda: Result.success(_adapter_identity()),
        execution="unavailable",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_executable(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_executable_adapter_identity_accepts_available_adapter_owned_identity(
    tmp_path,
):
    identity = _adapter_identity()
    adapter = _AvailabilityIdentityAdapter(
        lambda: Result.success(identity),
        execution="available",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_executable(adapter.metadata.workflow_id)

    assert result.is_success
    assert result.value is identity


def test_resolved_adapter_capture_uses_bound_identity_not_registered_identity(
    tmp_path,
):
    registered_identity = _adapter_identity(digest="a" * 64)
    bound_identity = _adapter_identity(digest="b" * 64)
    registered = _AvailabilityIdentityAdapter(
        lambda: Result.success(registered_identity),
        execution="available",
    )
    bound = _AvailabilityIdentityAdapter(
        lambda: Result.success(bound_identity),
        execution="available",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([registered]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_resolved_executable(bound)

    assert result.is_success
    assert result.value is bound_identity


def test_non_encode_adapter_cannot_inherit_encode_source_identity():
    root = Path(__file__).resolve().parents[2]
    adapter = _SnakemakeAdapterWithoutIdentity()
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=root,
    )

    result = provider.capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_identity_rejects_mismatched_adapter_identity(tmp_path):
    adapter = _IdentityAdapter(
        lambda: Result.success(_adapter_identity(workflow_id="different"))
    )
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_identity_sanitizes_adapter_failure(tmp_path):
    secret = str(tmp_path / "private" / "asset-lock")
    adapter = _IdentityAdapter(
        lambda: Result.failure(
            [
                Issue(
                    code="PRIVATE_IDENTITY_FAILURE",
                    message=secret,
                    technical_message=secret,
                )
            ]
        )
    )
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert [issue.code for issue in result.issues] == [
        "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    ]
    assert secret not in str(result.issues[0].to_dict())


def test_build_identity_sanitizes_adapter_exception(tmp_path):
    secret = str(tmp_path / "private" / "asset-lock")

    def fail():
        raise RuntimeError(secret)

    adapter = _IdentityAdapter(fail)
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert [issue.code for issue in result.issues] == [
        "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    ]
    assert secret not in str(result.issues[0].to_dict())
