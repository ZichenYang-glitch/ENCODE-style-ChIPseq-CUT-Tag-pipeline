"""Checks shared by the public SDK suite and legacy host tests."""

from __future__ import annotations

from pathlib import Path
from typing import Callable, NoReturn, TypeVar, cast

from helixweave._adapters import (
    ARTIFACT_EXTRACT_CAPABILITY,
    COMMAND_CAPABILITY,
    DAG_PREVIEW_CAPABILITY,
    QC_SUMMARY_EXTRACT_CAPABILITY,
    WORKSPACE_PLAN_CAPABILITY,
    CommandSpec,
    DagPreview,
    ExtractedArtifactCandidate,
    ExtractedQcMetricCandidate,
    QcSourceDocument,
    QcSummaryExtractingAdapter,
    WorkflowAdapter,
    WorkflowInputs,
    WorkspacePlan,
)
from helixweave._results import Result


_T = TypeVar("_T")


class AdapterConformanceError(AssertionError):
    """Raised when an adapter violates a public contract coordinate."""


def _verify_workspace(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    inputs: WorkflowInputs,
    planning_workspace: Path,
) -> WorkspacePlan:
    if WORKSPACE_PLAN_CAPABILITY not in supports:
        return WorkspacePlan()
    if _invoke(
        "capability.workspace_plan.fixture",
        lambda: planning_workspace.exists(),
    ):
        _fail("capability.workspace_plan.fixture", "must start absent")
    result = _result(
        "capability.workspace_plan",
        lambda: adapter.plan_workspace(
            inputs,
            planning_workspace,
        ),
    )
    if _invoke(
        "capability.workspace_plan",
        lambda: planning_workspace.exists(),
    ):
        _fail("capability.workspace_plan", "must not materialize the workspace")
    _require_success(result, "capability.workspace_plan")
    value = _result_value(result, "capability.workspace_plan")
    if not isinstance(value, WorkspacePlan):
        _fail("capability.workspace_plan", "must return WorkspacePlan")
    return value


def _verify_dag(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    inputs: WorkflowInputs,
) -> None:
    if DAG_PREVIEW_CAPABILITY not in supports:
        return
    result = _result("capability.dag_preview", lambda: adapter.preview_dag(inputs))
    _require_success(result, "capability.dag_preview")
    if not isinstance(
        _result_value(result, "capability.dag_preview"),
        DagPreview,
    ):
        _fail("capability.dag_preview", "must return DagPreview")


def _verify_command(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    plan: WorkspacePlan,
    workspace: Path,
) -> None:
    if COMMAND_CAPABILITY not in supports:
        return
    result = _result(
        "capability.command",
        lambda: adapter.build_command(plan, workspace),
    )
    _require_success(result, "capability.command")
    if not isinstance(_result_value(result, "capability.command"), CommandSpec):
        _fail("capability.command", "must return CommandSpec")


def _verify_artifacts(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    inputs: WorkflowInputs,
    artifact_workspace: Path,
) -> None:
    if ARTIFACT_EXTRACT_CAPABILITY not in supports:
        return
    result = _result(
        "capability.artifact_extract",
        lambda: adapter.extract_artifacts(
            inputs,
            artifact_workspace,
        ),
    )
    _require_success(result, "capability.artifact_extract")
    value = _result_value(result, "capability.artifact_extract")
    candidates_valid = _invoke(
        "capability.artifact_extract",
        lambda: (
            isinstance(value, tuple)
            and all(
                isinstance(candidate, ExtractedArtifactCandidate) for candidate in value
            )
        ),
    )
    if not candidates_valid:
        _fail(
            "capability.artifact_extract",
            "must return a tuple of ExtractedArtifactCandidate",
        )


def _verify_qc(
    adapter: WorkflowAdapter,
    supports: tuple[str, ...],
    inputs: WorkflowInputs,
    qc_sources: tuple[QcSourceDocument, ...],
) -> None:
    if QC_SUMMARY_EXTRACT_CAPABILITY not in supports:
        return
    implements = _invoke(
        "capability.qc_summary_extract",
        lambda: isinstance(adapter, QcSummaryExtractingAdapter),
    )
    if not implements:
        _fail(
            "capability.qc_summary_extract",
            "declaration and optional protocol must agree",
        )
    qc_adapter = cast(QcSummaryExtractingAdapter, adapter)
    source_types = _invoke(
        "capability.qc_summary_extract.source_types",
        lambda: qc_adapter.qc_source_output_types(),
    )
    source_types_valid = _invoke(
        "capability.qc_summary_extract.source_types",
        lambda: (
            isinstance(source_types, tuple)
            and bool(source_types)
            and all(_safe_output_type(value) for value in source_types)
            and len(source_types) == len(set(source_types))
        ),
    )
    if not source_types_valid:
        _fail(
            "capability.qc_summary_extract.source_types",
            "must return unique non-empty string names",
        )
    result = _result(
        "capability.qc_summary_extract",
        lambda: qc_adapter.extract_qc_metrics(inputs, qc_sources),
    )
    _require_success(result, "capability.qc_summary_extract")
    value = _result_value(result, "capability.qc_summary_extract")
    candidates_valid = _invoke(
        "capability.qc_summary_extract",
        lambda: (
            isinstance(value, tuple)
            and all(
                isinstance(candidate, ExtractedQcMetricCandidate) for candidate in value
            )
        ),
    )
    if not candidates_valid:
        _fail(
            "capability.qc_summary_extract",
            "must return a tuple of ExtractedQcMetricCandidate",
        )


def _result(coordinate: str, callback: Callable[[], object]) -> Result:
    value = _invoke(coordinate, callback)
    if not isinstance(value, Result):
        _fail(coordinate, "must return Result")
    return value


def _verify_json_schema(document: dict[str, object]) -> None:
    validator = _invoke(
        "adapter.schema",
        _load_json_schema_validator,
        failure_message="must satisfy JSON Schema 2020-12",
    )
    for name in ("config_schema", "sample_schema", "option_schema"):
        value = _invoke(
            f"adapter.schema.{name}",
            lambda name=name: document.get(name),
        )
        if not isinstance(value, dict):
            _fail(f"adapter.schema.{name}", "must be a JSON Schema object")
        _invoke(
            "adapter.schema",
            lambda value=value: validator.check_schema(value),
            failure_message="must satisfy JSON Schema 2020-12",
        )


def _load_json_schema_validator():
    from jsonschema import Draft202012Validator

    return Draft202012Validator


def _safe_output_type(value: object) -> bool:
    if not isinstance(value, str) or not 1 <= len(value) <= 128:
        return False
    if not value[0].isalpha() or not value[0].isascii():
        return False
    return all(
        character.isascii() and (character.isalnum() or character in {"_", ".", "-"})
        for character in value
    )


def _require_success(result: Result, coordinate: str) -> None:
    if _invoke(coordinate, lambda: result.is_failure):
        _fail(coordinate, "declared support returned failure")


def _require_failure(result: Result, coordinate: str) -> None:
    if _invoke(coordinate, lambda: result.is_success):
        _fail(coordinate, "unsupported or invalid input returned success")


def _result_value(result: Result, coordinate: str) -> object:
    return _invoke(coordinate, lambda: result.value)


def _capture(callback: Callable[[], _T]) -> tuple[bool, _T | None]:
    try:
        value = callback()
    except Exception:
        return False, None
    return True, value


def _invoke(
    coordinate: str,
    callback: Callable[[], _T],
    *,
    failure_message: str = "raised an exception",
) -> _T:
    succeeded, value = _capture(callback)
    if not succeeded:
        _fail(coordinate, failure_message)
    return cast(_T, value)


def _fail(coordinate: str, message: str) -> NoReturn:
    raise AdapterConformanceError(f"{coordinate}: {message}") from None
