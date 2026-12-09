"""Validate non-Result values crossing the external SDK boundary."""

from dataclasses import replace
import json
from pathlib import Path
import re

from encode_pipeline.platform.adapters import (
    AdapterDescriptor,
    WorkflowAvailability,
    WorkflowDescriptor,
    WorkflowMetadata,
    WorkflowSchema,
)
from encode_pipeline.platform.authoring import (
    AuthoringFieldProjection,
    FieldConstraint,
    normalize_workflow_samples,
)
from encode_pipeline.platform.input_registry import InputFileRevisionSelection
from encode_pipeline.platform.public_text import (
    has_control_character,
    is_unsafe_public_text,
)
from helixweave.sdk.tracks import TrackDescriptor


_TOKEN = re.compile(r"[\w.-]{1,128}", re.ASCII)


class PluginOperationError(ValueError):
    """An external provider failed or returned an unusable value."""


def _public_label(value):
    return (
        isinstance(value, str)
        and bool(value.strip())
        and not is_unsafe_public_text(value)
    )


def _tracks(value, artifacts):
    offered = {item.artifact_id for item in artifacts}
    if not isinstance(value, tuple):
        return False
    for track in value:
        if not isinstance(track, TrackDescriptor) or track.artifact_id not in offered:
            return False
        offered.remove(track.artifact_id)
        if not (
            type(track.available) is bool
            and track.source_form in {"original", "display_derivative"}
            and all(
                _TOKEN.fullmatch(field)
                for field in (track.format, track.role, track.kind, track.score_meaning)
            )
            and (
                track.unavailable_reason is None
                or _TOKEN.fullmatch(track.unavailable_reason)
            )
            and all(_public_label(field) for field in (track.label, track.detail))
        ):
            return False
    return True


def _projection(value):
    if value is None:
        return True
    if not isinstance(value, AuthoringFieldProjection):
        return False
    for field in value.fields:
        constraint = field.constraint
        if not (
            field.document in {"config", "options"}
            and _TOKEN.fullmatch(field.key)
            and _TOKEN.fullmatch(field.token)
            and _public_label(field.label)
            and isinstance(constraint, FieldConstraint)
            and constraint.value_type == "integer"
            and all(
                bound is None or type(bound) is int
                for bound in (constraint.minimum, constraint.maximum)
            )
            and (
                constraint.minimum is None
                or constraint.maximum is None
                or constraint.minimum <= constraint.maximum
            )
        ):
            return False
    return all(
        re.fullmatch(r"[A-Z][A-Z0-9_]{0,127}", issue.code)
        and _public_label(issue.label)
        for issue in value.issues
    )


def _public_plan(value):
    if isinstance(value, str):
        return not is_unsafe_public_text(value)
    if isinstance(value, dict):
        return all(
            _public_plan(key) and _public_plan(item) for key, item in value.items()
        )
    if isinstance(value, list):
        return all(_public_plan(item) for item in value)
    return True  # normalize_workflow_samples has already round-tripped JSON scalars.


def _normalized_plans(method, plans):
    sample_ids = [row["sample_revision_id"] for row in plans]
    value = method(plans)
    if isinstance(value, list):
        rows = normalize_workflow_samples(value)
        if [row["sample_revision_id"] for row in rows] == sample_ids and _public_plan(
            rows
        ):
            return rows
    raise ValueError


def _qc_sources(value):
    return (
        isinstance(value, tuple)
        and value
        and len(set(value)) == len(value)
        and all(re.fullmatch(r"[a-zA-Z][a-zA-Z0-9_.-]{0,127}", item) for item in value)
    )


_VALUE_CHECKS = {
    "describe": lambda value: isinstance(
        value, (AdapterDescriptor, WorkflowDescriptor, WorkflowMetadata)
    ),
    "project_authoring_fields": _projection,
    "describe_workflow_sample_inputs": lambda value: (
        isinstance(value, tuple)
        and all(isinstance(item, InputFileRevisionSelection) for item in value)
    ),
    "locate_managed_input_path": lambda value: (
        type(value) is str
        and Path(value).is_absolute()
        and not has_control_character(value)
    ),
    "supports_workflow_sample_plan": lambda value: type(value) is bool,
    "execution_availability": lambda value: type(value) is WorkflowAvailability,
    "qc_source_output_types": _qc_sources,
}


def guarded_value_method(name, method):
    """Turn provider faults and unexpected shapes into a path-free exception."""

    def invoke(*args, **kwargs):
        try:
            if name == "normalize_workflow_sample_plans":
                return _normalized_plans(method, *args, **kwargs)
            value = method(*args, **kwargs)
            if name == "schema":
                if type(value) is WorkflowSchema:
                    schema = replace(value)
                    json.dumps(schema.to_dict(), allow_nan=False)
                    return schema
            elif name == "track_descriptors":
                artifacts = args[0] if args else kwargs["artifacts"]
                if _tracks(value, artifacts):
                    return value
            elif _VALUE_CHECKS[name](value):
                return value
        except Exception:
            pass
        # Raise outside the exception handler so logs cannot recover a private cause.
        raise PluginOperationError("ADAPTER_OPERATION_FAILED")

    return invoke
