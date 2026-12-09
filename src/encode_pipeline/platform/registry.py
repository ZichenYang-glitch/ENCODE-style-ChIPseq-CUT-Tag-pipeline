"""Workflow-platform adapter registration and capability admission."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import replace
from types import MappingProxyType
import re

from encode_pipeline.platform.adapters import (
    AdapterDescriptor,
    MANAGED_INPUT_BINDING_CAPABILITY,
    MANAGED_INPUT_VALIDATION_CAPABILITY,
    WorkflowDescriptor,
    WorkflowAdapter,
    WorkflowCapabilities,
    WorkflowMetadata,
)


from encode_pipeline.platform.plugin_values import guarded_value_method
from encode_pipeline.platform.results import Issue, Result


# Names on the left are used by the M1 services. New plugins may implement
# the public spelling on the right. Only declared operations are bound.
_CAPABILITY_METHODS = {
    "workspace_plan": {"plan_workspace": ("plan_workspace",)},
    "command": {"build_command": ("build_command",)},
    "dag_preview": {"preview_dag": ("preview_dag",)},
    "artifact_extract": {"extract_artifacts": ("extract_artifacts",)},
    "qc_summary_extract": {
        "extract_qc_metrics": ("extract_qc", "extract_qc_metrics"),
        "qc_source_output_types": ("qc_source_output_types",),
    },
    "input_bundle_import": {"import_input_bundle": ("import_input_bundle",)},
    MANAGED_INPUT_BINDING_CAPABILITY: {
        "declare_input_uses": ("declare_input_uses",),
        "locate_managed_input_path": ("locate_managed_input_path",),
    },
    MANAGED_INPUT_VALIDATION_CAPABILITY: {
        "validate_managed_input_uses": ("validate_managed_input_uses",),
    },
    "reference_binding": {
        "verify_reference_profile_binding": ("verify_reference_profile_binding",),
        "bind_reference_profile": ("bind_reference_profile",),
    },
    "input_authoring": {"project_authoring_fields": ("project_authoring_fields",)},
    "workflow_sample_plan": {
        "normalize_workflow_sample_plans": (
            "normalize_sample_plans",
            "normalize_workflow_sample_plans",
        ),
        "describe_workflow_sample_inputs": ("describe_workflow_sample_inputs",),
        "materialize_workflow_sample_rows": ("materialize_workflow_sample_rows",),
    },
    "track_describe": {"track_descriptors": ("track_descriptors",)},
}
_EXECUTION_METHODS = {
    "execution_availability": ("availability", "execution_availability"),
    "capture_build_identity": ("capture_build_identity",),
}


def _require_method(plugin, names, capability):
    for name in names:
        method = getattr(plugin, name, None)
        if callable(method):
            return method
    raise ValueError(f"{capability} requires {names[0]}")


_RESULT_METHODS = {
    "validate",
    "plan_workspace",
    "build_command",
    "preview_dag",
    "extract_artifacts",
    "extract_qc_metrics",
    "verify_reference_profile_binding",
    "bind_reference_profile",
    "materialize_workflow_sample_rows",
    "declare_input_uses",
    "validate_managed_input_uses",
    "import_input_bundle",
    "capture_build_identity",
}


_INPUT_COORDINATE = re.compile(
    r"(?:config|samples|options)(?:\.[A-Za-z_][A-Za-z0-9_-]*|\[[0-9]+\])*"
)


def _public_input_coordinate(path):
    if isinstance(path, str) and len(path) <= 512 and _INPUT_COORDINATE.fullmatch(path):
        return path
    return None


def _sdk_method(plugin, name, aliases, capability):
    method = _require_method(plugin, aliases, capability)
    if name not in _RESULT_METHODS:
        return guarded_value_method(name, method)

    def invoke(*args, **kwargs):
        # SDK diagnostics cross the public API. Only standardized coordinates
        # survive the boundary; arbitrary exception text can contain local data.
        try:
            result = method(*args, **kwargs)
            if isinstance(result, Result) and all(
                re.fullmatch(r"[A-Z][A-Z0-9_]{0,127}", issue.code)
                for issue in result.issues
            ):
                issues = tuple(
                    Issue(
                        issue.code,
                        "Workflow adapter reported an issue.",
                        severity=issue.severity,
                        path=_public_input_coordinate(issue.path),
                        source="adapter",
                    )
                    for issue in result.issues
                )
                return Result(result.value, issues)
        except Exception:
            pass
        return Result.failure(
            [
                Issue(
                    "ADAPTER_OPERATION_FAILED",
                    "Workflow adapter operation failed.",
                    source="adapter",
                )
            ]
        )

    return invoke


class _RegisteredPlugin:
    """Expose admitted plugin operations in the internal adapter vocabulary."""

    def __init__(self, plugin, descriptor):
        if isinstance(descriptor, AdapterDescriptor):
            self.metadata = replace(
                descriptor.metadata,
                sdk_api_version=descriptor.sdk_api_version,
                capabilities=descriptor.capabilities,
            )
        elif isinstance(descriptor, WorkflowDescriptor):
            self.metadata = descriptor.metadata
        elif isinstance(descriptor, WorkflowMetadata):
            self.metadata = descriptor
        else:
            raise ValueError("describe() must return an SDK descriptor")
        # Validation is mandatory in SDK v1. Expand the execution group into
        # the two operations exposed by the existing service contract.
        supports = descriptor.capabilities.supports
        operations = ("workspace_plan", "command") if "execution" in supports else ()
        self.capabilities = WorkflowCapabilities(
            supports=tuple(dict.fromkeys((*supports, "validation", *operations)))
        )
        self.schema = _sdk_method(plugin, "schema", ("schema",), "adapter")
        self.validate = _sdk_method(plugin, "validate", ("validate",), "adapter")
        for capability in self.capabilities.supports:
            for internal_name, aliases in _CAPABILITY_METHODS.get(
                capability, {}
            ).items():
                setattr(
                    self,
                    internal_name,
                    _sdk_method(plugin, internal_name, aliases, capability),
                )
        if "workflow_sample_plan" in self.capabilities.supports:
            self.supports_workflow_sample_plan = guarded_value_method(
                "supports_workflow_sample_plan",
                getattr(plugin, "supports_workflow_sample_plan", lambda: True),
            )
        if declares_workflow_execution(self):
            for name, aliases in _EXECUTION_METHODS.items():
                setattr(self, name, _sdk_method(plugin, name, aliases, "execution"))


def normalize_adapter(candidate):
    """Bind one SDK declaration or validate an existing internal adapter."""
    describe = getattr(candidate, "describe", None)
    adapter = (
        _RegisteredPlugin(candidate, guarded_value_method("describe", describe)())
        if callable(describe)
        else candidate
    )
    _validate_contract(adapter)
    return adapter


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
        for candidate in adapters:
            adapter = normalize_adapter(candidate)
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


def _validate_contract(adapter):
    if not isinstance(getattr(adapter, "metadata", None), WorkflowMetadata):
        raise ValueError("WorkflowRegistry adapters require WorkflowMetadata")
    if not isinstance(getattr(adapter, "capabilities", None), WorkflowCapabilities):
        raise ValueError(
            "WorkflowRegistry adapter capabilities must be WorkflowCapabilities"
        )
    for name in ("schema", "validate"):
        _require_method(adapter, (name,), "WorkflowAdapter")
    supports = adapter.capabilities.supports
    for capability, methods in _CAPABILITY_METHODS.items():
        if capability not in supports:
            continue
        # Legacy input_authoring may expose just the workbench JSON schema.
        if capability == "input_authoring":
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
