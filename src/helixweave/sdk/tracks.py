"""Workflow-neutral track capability values."""

from dataclasses import dataclass


@dataclass(frozen=True)
class TrackArtifact:
    """Public artifact identity supplied to a track provider."""

    artifact_id: str
    output_type: str
    name: str


@dataclass(frozen=True)
class TrackDescriptor:
    """Scientific meaning and display representation of a result artifact."""

    artifact_id: str
    format: str
    role: str
    kind: str
    source_form: str
    label: str
    detail: str
    score_meaning: str
    available: bool
    unavailable_reason: str | None = None
