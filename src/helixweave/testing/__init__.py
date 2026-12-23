"""Pytest-independent checks for SDK v1 plugins."""

from dataclasses import dataclass
from pathlib import Path
import json
import re

from helixweave._conformance import (
    AdapterConformanceError,
    _fail,
    _invoke,
    _require_failure,
    _require_success,
    _result,
    _verify_artifacts,
    _verify_command,
    _verify_dag,
    _verify_json_schema,
    _verify_qc,
    _verify_workspace,
)
from helixweave.sdk import (
    SDK_API_VERSION,
    AdapterDescriptor,
    WorkflowDescriptor,
    WorkflowMetadata,
    WorkflowCapabilities,
    WorkflowSchema,
    WorkflowAvailability,
    WorkflowBuildIdentity,
    WorkflowInputs,
    WorkflowAdapter,
    QcSourceDocument,
)
from helixweave.testing.imports import check_plugin_imports


@dataclass(frozen=True)
class AdapterConformanceCase:
    adapter: WorkflowAdapter
    valid_inputs: WorkflowInputs
    invalid_inputs: WorkflowInputs
    planning_workspace: Path | None = None
    artifact_workspace: Path | None = None
    qc_sources: tuple[QcSourceDocument, ...] = ()


def verify_adapter_conformance(case: AdapterConformanceCase) -> None:
    """Check required methods and exercise only declared optional capabilities."""
    adapter = case.adapter
    description = _invoke("adapter.describe", lambda: adapter.describe())
    if isinstance(description, (WorkflowDescriptor, AdapterDescriptor)):
        metadata = description.metadata
        capabilities = description.capabilities
    elif isinstance(description, WorkflowMetadata):
        metadata = description
        capabilities = description.capabilities
    else:
        _fail("adapter.describe", "must return a workflow declaration")
    version = (
        description.sdk_api_version
        if isinstance(description, AdapterDescriptor)
        else metadata.sdk_api_version
    )
    if (
        not isinstance(version, str)
        or not re.fullmatch(r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", version)
        or version.split(".")[0] != SDK_API_VERSION.split(".")[0]
    ):
        _fail("adapter.describe.sdk_api_version", "unsupported SDK version")
    if not isinstance(capabilities, WorkflowCapabilities):
        _fail("adapter.describe.capabilities", "must return WorkflowCapabilities")
    schema = _invoke("adapter.schema", lambda: adapter.schema())
    if not isinstance(schema, WorkflowSchema):
        _fail("adapter.schema", "must return WorkflowSchema")
    document = _invoke("adapter.schema", schema.to_dict)
    _invoke("adapter.schema", lambda: json.dumps(document, allow_nan=False))
    _verify_json_schema(document)
    valid = _result("adapter.validate", lambda: adapter.validate(case.valid_inputs))
    invalid = _result("adapter.validate", lambda: adapter.validate(case.invalid_inputs))
    _require_success(valid, "adapter.validate")
    _require_failure(invalid, "adapter.validate.invalid_inputs")
    for issue in valid.issues + invalid.issues:
        if not re.fullmatch("[A-Z][A-Z0-9_]{0,127}", issue.code):
            _fail("adapter.validate.issue.code", "invalid plugin issue code")

    from helixweave._registry import WorkflowRegistry

    registry = _invoke("adapter.capabilities", lambda: WorkflowRegistry((adapter,)))
    adapter = _invoke(
        "adapter.metadata.workflow_id", lambda: registry.get(metadata.workflow_id)
    )
    supports = adapter.capabilities.supports
    for capability, path in (
        ("workspace_plan", case.planning_workspace),
        ("artifact_extract", case.artifact_workspace),
    ):
        if capability in supports and (
            not isinstance(path, Path) or not path.is_absolute()
        ):
            _fail("capability." + capability, "requires an absolute fixture workspace")
    if "command" in supports:
        availability = _invoke("adapter.availability", adapter.execution_availability)
        if not isinstance(availability, WorkflowAvailability):
            _fail("adapter.availability", "must return WorkflowAvailability")
        identity = _result("adapter.build_identity", adapter.capture_build_identity)
        _require_success(identity, "adapter.build_identity")
        if not isinstance(identity.value, WorkflowBuildIdentity):
            _fail("adapter.build_identity", "must return WorkflowBuildIdentity")
    plan = _verify_workspace(
        adapter, supports, case.valid_inputs, case.planning_workspace
    )
    _verify_command(adapter, supports, plan, case.planning_workspace)
    _verify_dag(adapter, supports, case.valid_inputs)
    _verify_artifacts(adapter, supports, case.valid_inputs, case.artifact_workspace)
    _verify_qc(adapter, supports, case.valid_inputs, case.qc_sources)


class AdapterConformanceSuite:
    verify = staticmethod(verify_adapter_conformance)


__all__ = [
    "AdapterConformanceCase",
    "AdapterConformanceError",
    "AdapterConformanceSuite",
    "check_plugin_imports",
    "verify_adapter_conformance",
]
