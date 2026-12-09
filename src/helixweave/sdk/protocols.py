"""Structural interfaces for independently installed adapters."""

from pathlib import Path
from collections.abc import Mapping, Sequence
from typing import Any, Protocol, runtime_checkable

from encode_pipeline.platform.adapters import (
    AdapterDescriptor,
    CommandSpec,
    DagPreview,
    ExtractedArtifactCandidate,
    ExtractedQcMetricCandidate,
    QcSourceDocument,
    WorkflowAvailability,
    WorkflowInputs,
    WorkflowMetadata,
    WorkflowSchema,
    WorkspacePlan,
)
from encode_pipeline.platform.input_registry import InputFileRevisionSelection
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.results import Result
from helixweave.sdk.tracks import TrackArtifact, TrackDescriptor


@runtime_checkable
class WorkflowAdapter(Protocol):
    def describe(self) -> WorkflowMetadata | AdapterDescriptor: ...
    def schema(self) -> WorkflowSchema: ...
    def validate(self, inputs: WorkflowInputs) -> Result[object]: ...


@runtime_checkable
class ExecutionAdapter(Protocol):
    def availability(self) -> WorkflowAvailability: ...
    def capture_build_identity(self) -> Result[WorkflowBuildIdentity]: ...
    def plan_workspace(
        self, inputs: WorkflowInputs, workspace: str | Path
    ) -> Result[WorkspacePlan]: ...
    def build_command(
        self, plan: WorkspacePlan, workspace: str | Path
    ) -> Result[CommandSpec]: ...


@runtime_checkable
class ArtifactExtractingAdapter(Protocol):
    def extract_artifacts(
        self, inputs: WorkflowInputs, workspace: str | Path
    ) -> Result[tuple[ExtractedArtifactCandidate, ...]]: ...


@runtime_checkable
class QcExtractingAdapter(Protocol):
    def qc_source_output_types(self) -> tuple[str, ...]: ...

    def extract_qc(
        self, inputs: WorkflowInputs, sources: tuple[QcSourceDocument, ...]
    ) -> Result[tuple[ExtractedQcMetricCandidate, ...]]: ...


@runtime_checkable
class DagPreviewAdapter(Protocol):
    def preview_dag(self, inputs: WorkflowInputs) -> Result[DagPreview]: ...


@runtime_checkable
class SamplePlanAdapter(Protocol):
    def normalize_sample_plans(
        self, plans: Sequence[Mapping[str, Any]]
    ) -> list[dict[str, Any]]: ...

    def describe_workflow_sample_inputs(
        self,
        plans: Sequence[Mapping[str, Any]],
        *,
        sample_names: Mapping[str, str],
    ) -> tuple[InputFileRevisionSelection, ...]: ...

    def materialize_workflow_sample_rows(
        self,
        plans: Sequence[Mapping[str, Any]],
        *,
        sample_names: Mapping[str, str],
        input_paths: Mapping[str, str],
    ) -> Result[list[dict[str, str]]]: ...


@runtime_checkable
class TrackDescribingAdapter(Protocol):
    def track_descriptors(
        self, artifacts: tuple[TrackArtifact, ...]
    ) -> tuple[TrackDescriptor, ...]: ...
