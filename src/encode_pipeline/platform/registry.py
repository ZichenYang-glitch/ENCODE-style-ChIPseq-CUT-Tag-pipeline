"""Workflow-platform adapter registration and capability admission."""

from __future__ import annotations

from collections.abc import Iterable
from types import MappingProxyType

from encode_pipeline.platform.adapters import (
    MANAGED_INPUT_BINDING_CAPABILITY,
    MANAGED_INPUT_VALIDATION_CAPABILITY,
    WorkflowAdapter,
    WorkflowCapabilities,
    WorkflowMetadata,
)


_CAPABILITY_METHODS = {
    "workspace_plan": ("plan_workspace",),
    "command": ("build_command",),
    "dag_preview": ("preview_dag",),
    "artifact_extract": ("extract_artifacts",),
    "qc_summary_extract": ("extract_qc_metrics", "qc_source_output_types"),
    "input_bundle_import": ("import_input_bundle",),
    MANAGED_INPUT_BINDING_CAPABILITY: (
        "declare_input_uses",
        "locate_managed_input_path",
    ),
    MANAGED_INPUT_VALIDATION_CAPABILITY: ("validate_managed_input_uses",),
    "reference_binding": ("verify_reference_profile_binding", "bind_reference_profile"),
    "workflow_sample_plan": (
        "normalize_workflow_sample_plans",
        "describe_workflow_sample_inputs",
        "materialize_workflow_sample_rows",
    ),
}


class WorkflowRegistry:
    """Immutable adapter lookup by workflow ID."""

    __slots__ = (
        "__adapters_by_workflow_id",
        "__metadata",
        "__trusted_command_adapters",
    )

    def __init__(
        self,
        adapters: Iterable[WorkflowAdapter] = (),
        *,
        trusted_command_adapters: Iterable[WorkflowAdapter] = (),
    ) -> None:
        admitted = {}
        for adapter in adapters:
            _validate_adapter(adapter)
            key = adapter.metadata.workflow_id
            if key in admitted:
                raise ValueError(f"Duplicate workflow_id: {key}")
            admitted[key] = adapter
        trusted = tuple(trusted_command_adapters)
        if any(
            not any(item is adapter for adapter in admitted.values())
            for item in trusted
        ):
            raise ValueError("command authority requires registered adapter instances")
        self.__adapters_by_workflow_id = MappingProxyType(admitted)
        self.__trusted_command_adapters = trusted
        self.__metadata = tuple(adapter.metadata for adapter in admitted.values())

    def get(self, workflow_id: str) -> WorkflowAdapter:
        return self.__adapters_by_workflow_id[_normalize_workflow_id(workflow_id)]

    def has(self, workflow_id: str) -> bool:
        return _normalize_workflow_id(workflow_id) in self.__adapters_by_workflow_id

    def list_metadata(self) -> tuple[WorkflowMetadata, ...]:
        return self.__metadata

    def trusts_command_adapter(self, adapter: WorkflowAdapter) -> bool:
        """Check the exact instance granted deployment-owned command authority."""
        return any(adapter is trusted for trusted in self.__trusted_command_adapters)


def _normalize_workflow_id(workflow_id: str) -> str:
    if not isinstance(workflow_id, str):
        raise ValueError("workflow_id must be a string")
    normalized = workflow_id.strip()
    if not normalized:
        raise ValueError("workflow_id must be non-empty")
    return normalized


def declares_workflow_execution(adapter: WorkflowAdapter) -> bool:
    return not {"execution", "command", "workspace_plan"}.isdisjoint(
        adapter.capabilities.supports
    )


def _validate_adapter(adapter: WorkflowAdapter) -> None:
    if not isinstance(getattr(adapter, "metadata", None), WorkflowMetadata):
        raise ValueError("WorkflowRegistry adapters require WorkflowMetadata")
    if not isinstance(getattr(adapter, "capabilities", None), WorkflowCapabilities):
        raise ValueError(
            "WorkflowRegistry adapter capabilities must be WorkflowCapabilities"
        )
    for name in ("schema", "validate"):
        if not callable(getattr(adapter, name, None)):
            raise ValueError(f"WorkflowAdapter requires {name}")
    supports = adapter.capabilities.supports
    for capability, methods in _CAPABILITY_METHODS.items():
        if capability not in supports:
            continue
        for name in methods:
            if not callable(getattr(adapter, name, None)):
                raise ValueError(f"{capability} requires {name} extractor or provider")
    for capability in ("qc_summary_extract", "input_bundle_import"):
        if capability not in supports and all(
            callable(getattr(adapter, name, None))
            for name in _CAPABILITY_METHODS[capability]
        ):
            raise ValueError(f"{capability} capability and protocol must agree")
    if not declares_workflow_execution(adapter):
        return
    if not {"workspace_plan", "command"}.issubset(supports):
        raise ValueError("execution requires both workspace_plan and command")
    if not callable(getattr(adapter, "execution_availability", None)):
        raise ValueError("execution requires an availability provider")
    if not callable(getattr(adapter, "capture_build_identity", None)):
        raise ValueError("execution requires a build identity provider")
