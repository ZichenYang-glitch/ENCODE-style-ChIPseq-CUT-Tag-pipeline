"""Pytest-independent conformance assertions for workflow adapters."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import TYPE_CHECKING

from encode_pipeline.platform.adapters import (
    ARTIFACT_EXTRACT_CAPABILITY,
    COMMAND_CAPABILITY,
    QC_SUMMARY_EXTRACT_CAPABILITY,
    VALIDATION_CAPABILITY,
    WORKSPACE_PLAN_CAPABILITY,
    QcSourceDocument,
    WorkflowAdapter,
    WorkflowCapabilities,
    WorkflowInputs,
    WorkflowMetadata,
    WorkflowSchema,
)
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from helixweave.testing._checks import (
    AdapterConformanceError as AdapterConformanceError,
    _fail,
    _invoke,
    _require_failure,
    _require_success,
    _result,
    _result_value,
    _verify_artifacts,
    _verify_command,
    _verify_dag,
    _verify_json_schema,
    _verify_qc,
    _verify_workspace,
)


if TYPE_CHECKING:
    from encode_pipeline.platform.registry import WorkflowRegistry


@dataclass(frozen=True)
class AdapterConformanceCase:
    """Adapter-owned fixtures needed to exercise the neutral contract."""

    adapter: WorkflowAdapter
    valid_inputs: WorkflowInputs
    invalid_inputs: WorkflowInputs
    planning_workspace: Path
    artifact_workspace: Path
    qc_sources: tuple[QcSourceDocument, ...] = ()
    legacy_execution_fallback: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.valid_inputs, WorkflowInputs):
            raise ValueError("valid_inputs must be WorkflowInputs")
        if not isinstance(self.invalid_inputs, WorkflowInputs):
            raise ValueError("invalid_inputs must be WorkflowInputs")
        for name in ("planning_workspace", "artifact_workspace"):
            value = getattr(self, name)
            if not isinstance(value, Path) or not value.is_absolute():
                raise ValueError(f"{name} must be an absolute Path")
        if not isinstance(self.qc_sources, tuple) or not all(
            isinstance(source, QcSourceDocument) for source in self.qc_sources
        ):
            raise ValueError("qc_sources must be a tuple of QcSourceDocument")
        if not isinstance(self.legacy_execution_fallback, bool):
            raise ValueError("legacy_execution_fallback must be a bool")


def verify_adapter_conformance(case: AdapterConformanceCase) -> None:
    """Raise a bounded error when one adapter violates the current contract."""
    from encode_pipeline.platform.registry import WorkflowRegistry

    if not isinstance(case, AdapterConformanceCase):
        _fail("case", "must use AdapterConformanceCase")
    adapter = case.adapter
    if not _invoke(
        "adapter.protocol",
        lambda: isinstance(adapter, WorkflowAdapter),
    ):
        _fail("adapter.protocol", "does not satisfy WorkflowAdapter")
    metadata = _invoke("adapter.metadata", lambda: adapter.metadata)
    capabilities = _invoke("adapter.capabilities", lambda: adapter.capabilities)
    if not isinstance(metadata, WorkflowMetadata):
        _fail("adapter.metadata", "must use WorkflowMetadata")
    if not isinstance(capabilities, WorkflowCapabilities):
        _fail("adapter.capabilities", "must use WorkflowCapabilities")
    workflow_id = _invoke(
        "adapter.metadata.workflow_id",
        lambda: metadata.workflow_id,
    )
    engines = _invoke("adapter.metadata.engines", lambda: metadata.engines)
    tags = _invoke("adapter.metadata.tags", lambda: metadata.tags)
    supports = _invoke(
        "adapter.capabilities.supports",
        lambda: capabilities.supports,
    )

    registry = _invoke(
        "adapter.registry",
        lambda: WorkflowRegistry(
            (adapter,),
            trusted_command_adapters=(
                (adapter,) if case.legacy_execution_fallback else ()
            ),
        ),
        failure_message="rejected the adapter declaration",
    )
    registered = _invoke(
        "adapter.registry",
        lambda: registry.get(workflow_id),
        failure_message="rejected the adapter declaration",
    )
    if registered is not adapter:
        _fail("adapter.registry", "did not preserve adapter identity")
    _verify_execution_admission(adapter, capabilities, registry)

    if not _invoke(
        "adapter.metadata.engines",
        lambda: len(engines) == len(set(engines)),
    ):
        _fail("adapter.metadata.engines", "must be unique")
    if not _invoke(
        "adapter.metadata.tags",
        lambda: len(tags) == len(set(tags)),
    ):
        _fail("adapter.metadata.tags", "must be unique")

    first_schema = _invoke("adapter.schema", lambda: adapter.schema())
    second_schema = _invoke("adapter.schema", lambda: adapter.schema())
    if not isinstance(first_schema, WorkflowSchema) or not isinstance(
        second_schema, WorkflowSchema
    ):
        _fail("adapter.schema", "must return WorkflowSchema")
    if first_schema is second_schema:
        _fail("adapter.schema", "must return a fresh contract instance")
    first_document = _invoke("adapter.schema", lambda: first_schema.to_dict())
    second_document = _invoke("adapter.schema", lambda: second_schema.to_dict())
    if not isinstance(first_document, dict) or not isinstance(second_document, dict):
        _fail("adapter.schema", "must return JSON-safe data")
    first_serialized = _invoke(
        "adapter.schema",
        lambda: json.dumps(first_document, allow_nan=False, sort_keys=True),
        failure_message="must return JSON-safe data",
    )
    second_serialized = _invoke(
        "adapter.schema",
        lambda: json.dumps(second_document, allow_nan=False, sort_keys=True),
        failure_message="must return JSON-safe data",
    )
    if first_serialized != second_serialized:
        _fail("adapter.schema", "must be stable across calls")
    _verify_json_schema(first_document)
    _verify_validation(adapter, supports, case)
    workspace_plan = _verify_workspace(
        adapter, supports, case.valid_inputs, case.planning_workspace
    )
    _verify_dag(adapter, supports, case.valid_inputs)
    _verify_command(
        adapter,
        supports,
        workspace_plan,
        case.planning_workspace,
    )
    _verify_artifacts(adapter, supports, case.valid_inputs, case.artifact_workspace)
    _verify_qc(adapter, supports, case.valid_inputs, case.qc_sources)


def verify_registry_conformance(
    registry: WorkflowRegistry,
    cases: tuple[AdapterConformanceCase, ...],
) -> None:
    """Verify exact registered adapter instances in registration order."""
    from encode_pipeline.platform.registry import WorkflowRegistry

    if not isinstance(registry, WorkflowRegistry):
        _fail("registry", "must use WorkflowRegistry")
    if not isinstance(cases, tuple) or not all(
        isinstance(case, AdapterConformanceCase) for case in cases
    ):
        _fail("registry.cases", "must be a tuple of AdapterConformanceCase")
    registered_ids = tuple(
        metadata.workflow_id for metadata in registry.list_metadata()
    )
    case_ids = tuple(case.adapter.metadata.workflow_id for case in cases)
    if registered_ids != case_ids:
        _fail("registry.order", "must exactly match registered adapter order")
    for case in cases:
        workflow_id = case.adapter.metadata.workflow_id
        registered = _invoke(
            "registry.identity",
            lambda workflow_id=workflow_id: registry.get(workflow_id),
        )
        if registered is not case.adapter:
            _fail("registry.identity", "case must use the registered adapter instance")
        verify_adapter_conformance(case)


def _verify_execution_admission(
    adapter: WorkflowAdapter,
    capabilities: WorkflowCapabilities,
    registry: WorkflowRegistry,
) -> None:
    from encode_pipeline.platform.registry import declares_workflow_execution
    from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider
    from encode_pipeline.services.workflow_info import (
        effective_workflow_capabilities,
        resolve_workflow_availability,
    )

    availability = _invoke(
        "adapter.availability",
        lambda: resolve_workflow_availability(adapter, registry=registry),
    )
    effective = _invoke(
        "adapter.availability.capabilities",
        lambda: effective_workflow_capabilities(
            adapter,
            availability,
            registry=registry,
        ),
    )
    declares_execution = _invoke(
        "adapter.execution",
        lambda: declares_workflow_execution(adapter),
    )
    if not declares_execution:
        if availability.execution == "available":
            _fail(
                "adapter.availability", "authoring-only execution must be unavailable"
            )
        if set(effective.supports).intersection(
            {
                WORKSPACE_PLAN_CAPABILITY,
                COMMAND_CAPABILITY,
                ARTIFACT_EXTRACT_CAPABILITY,
                QC_SUMMARY_EXTRACT_CAPABILITY,
            }
        ):
            _fail(
                "adapter.availability.capabilities",
                "authoring-only execution capabilities must be hidden",
            )
        return
    if availability.execution != "available":
        _fail("adapter.availability", "declared execution must be available")
    if effective != capabilities:
        _fail(
            "adapter.availability.capabilities",
            "available execution must preserve declared capabilities",
        )
    identity_result = _result(
        "adapter.build_identity",
        lambda: WorkflowBuildIdentityProvider(registry).capture_executable(
            adapter.metadata.workflow_id
        ),
    )
    _require_success(identity_result, "adapter.build_identity")
    if not isinstance(
        _result_value(identity_result, "adapter.build_identity"),
        WorkflowBuildIdentity,
    ):
        _fail(
            "adapter.build_identity",
            "must return WorkflowBuildIdentity",
        )


def _verify_validation(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    case: AdapterConformanceCase,
) -> None:
    supported = VALIDATION_CAPABILITY in supports
    valid_result = _result(
        "capability.validation",
        lambda: adapter.validate(case.valid_inputs),
    )
    invalid_result = _result(
        "capability.validation",
        lambda: adapter.validate(case.invalid_inputs),
    )
    if supported:
        _require_success(valid_result, "capability.validation")
        _require_failure(invalid_result, "capability.validation.invalid_inputs")
    else:
        _require_failure(valid_result, "capability.validation")
        _require_failure(invalid_result, "capability.validation")
