"""Legacy host protocols and shared adapter types."""

from __future__ import annotations

from typing import TYPE_CHECKING, Protocol, runtime_checkable

from encode_pipeline.platform.results import Result
from helixweave import SDK_API_VERSION as SDK_API_VERSION
from helixweave._adapters import (
    SamplePayload as SamplePayload,
    JSON_SCHEMA_DIALECT as JSON_SCHEMA_DIALECT,
    MAX_AUTHORING_REQUEST_BYTES as MAX_AUTHORING_REQUEST_BYTES,
    MAX_SAMPLE_ROWS as MAX_SAMPLE_ROWS,
    MAX_SAMPLE_COLUMNS as MAX_SAMPLE_COLUMNS,
    MAX_SAMPLE_COLUMN_NAME_LENGTH as MAX_SAMPLE_COLUMN_NAME_LENGTH,
    MAX_SAMPLE_CELL_LENGTH as MAX_SAMPLE_CELL_LENGTH,
    TRACK_DESCRIBE_CAPABILITY as TRACK_DESCRIBE_CAPABILITY,
    REFERENCE_BINDING_CAPABILITY as REFERENCE_BINDING_CAPABILITY,
    WORKFLOW_SAMPLE_PLAN_CAPABILITY as WORKFLOW_SAMPLE_PLAN_CAPABILITY,
    EXECUTION_CAPABILITY as EXECUTION_CAPABILITY,
    VALIDATION_CAPABILITY as VALIDATION_CAPABILITY,
    DAG_PREVIEW_CAPABILITY as DAG_PREVIEW_CAPABILITY,
    WORKSPACE_PLAN_CAPABILITY as WORKSPACE_PLAN_CAPABILITY,
    COMMAND_CAPABILITY as COMMAND_CAPABILITY,
    INPUT_AUTHORING_CAPABILITY as INPUT_AUTHORING_CAPABILITY,
    INPUT_BUNDLE_IMPORT_CAPABILITY as INPUT_BUNDLE_IMPORT_CAPABILITY,
    MANAGED_INPUT_BINDING_CAPABILITY as MANAGED_INPUT_BINDING_CAPABILITY,
    MANAGED_INPUT_VALIDATION_CAPABILITY as MANAGED_INPUT_VALIDATION_CAPABILITY,
    ARTIFACT_EXTRACT_CAPABILITY as ARTIFACT_EXTRACT_CAPABILITY,
    QC_SUMMARY_EXTRACT_CAPABILITY as QC_SUMMARY_EXTRACT_CAPABILITY,
    WORKFLOW_CAPABILITY_NAMES as WORKFLOW_CAPABILITY_NAMES,
    EXECUTION_CAPABILITY_NAMES as EXECUTION_CAPABILITY_NAMES,
    WorkflowSchemaCoverage as WorkflowSchemaCoverage,
    WorkflowAuthoringModes as WorkflowAuthoringModes,
    WorkflowInputModes as WorkflowInputModes,
    WorkflowInputLimits as WorkflowInputLimits,
    WorkflowMetadata as WorkflowMetadata,
    WorkflowCapabilities as WorkflowCapabilities,
    AdapterDescriptor as AdapterDescriptor,
    WorkflowUpstreamIdentity as WorkflowUpstreamIdentity,
    WorkflowAvailability as WorkflowAvailability,
    WorkflowDescriptor as WorkflowDescriptor,
    WorkflowSchema as WorkflowSchema,
    WorkflowInputs as WorkflowInputs,
    ExtractedArtifactCandidate as ExtractedArtifactCandidate,
    QcSourceArtifact as QcSourceArtifact,
    QcSourceDocument as QcSourceDocument,
    ExtractedQcMetricCandidate as ExtractedQcMetricCandidate,
    DagNode as DagNode,
    DagEdge as DagEdge,
    DagPreview as DagPreview,
    WorkspacePlan as WorkspacePlan,
    CommandSpec as CommandSpec,
    WorkflowAdapter as WorkflowAdapter,
    ReferenceProfileBindingAdapter as ReferenceProfileBindingAdapter,
    QcSummaryExtractingAdapter as QcSummaryExtractingAdapter,
    InputUseDeclaringAdapter as InputUseDeclaringAdapter,
    ManagedInputBindingAdapter as ManagedInputBindingAdapter,
    ManagedInputUseValidatingAdapter as ManagedInputUseValidatingAdapter,
)

if TYPE_CHECKING:
    from encode_pipeline.platform.input_bundles import (
        InputBundleMapping,
        WorkflowInputBundle,
    )
    from encode_pipeline.platform.builds import WorkflowBuildIdentity
    from encode_pipeline.platform.planning import ExecutionPlan
    from encode_pipeline.platform.runs import RunRecord


def supports_capability(adapter: object, name: str) -> bool:
    capabilities = getattr(adapter, "capabilities", None)
    return (
        isinstance(capabilities, WorkflowCapabilities) and name in capabilities.supports
    )


def declares_reference_binding(adapter: object) -> bool:
    return supports_capability(adapter, REFERENCE_BINDING_CAPABILITY)


@runtime_checkable
class AtomicResultPublishingAdapter(Protocol):
    """Internal opt-in for adapters requiring one artifact/QC publication."""

    def requires_atomic_result_publication(self) -> bool:
        """Require complete artifact and QC candidates before any publication."""


@runtime_checkable
class WorkflowBuildIdentityProvidingAdapter(Protocol):
    """Optional adapter contract for immutable workflow build identities."""

    def capture_build_identity(self) -> "Result[WorkflowBuildIdentity]":
        """Return the immutable source/runtime identity selected by the adapter."""


@runtime_checkable
class WorkflowAvailabilityProvidingAdapter(Protocol):
    """Optional adapter contract for path-free dynamic execution readiness."""

    def execution_availability(self) -> WorkflowAvailability:
        """Return current authoring/execution availability without private detail."""


@runtime_checkable
class WorkflowUpstreamIdentityProvidingAdapter(Protocol):
    """Optional adapter contract for one safe public upstream identity."""

    upstream_identity: WorkflowUpstreamIdentity


@runtime_checkable
class InputBundleImportingAdapter(Protocol):
    """Optional adapter contract for mapping one verified public input Bundle."""

    def import_input_bundle(
        self,
        bundle: "WorkflowInputBundle",
    ) -> "Result[InputBundleMapping]":
        """Map verified public artifacts without mutating source or platform state."""


@runtime_checkable
class LocalRunDriver(Protocol):
    """Structural protocol for local workflow execution drivers."""

    def run(self, run_id: str, plan: "ExecutionPlan") -> "Result[RunRecord]":
        """Attempt to execute the planned run locally.

        Returns a Result wrapping the run record. Concrete drivers may return
        failures for unsupported plans, missing command specs, or runtime errors.
        """
