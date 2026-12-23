"""Public field projections and canonical workflow sample rows."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
import json
import re
from typing import Any, Protocol, runtime_checkable


@dataclass(frozen=True)
class FieldConstraint:
    """Approved scalar constraint. Schema defaults are intentionally absent."""

    value_type: str
    minimum: int | None = None
    maximum: int | None = None

    def public_dict(self) -> dict[str, object]:
        payload: dict[str, object] = {"type": self.value_type}
        if self.minimum is not None:
            payload["minimum"] = self.minimum
        if self.maximum is not None:
            payload["maximum"] = self.maximum
        return payload


@dataclass(frozen=True)
class AuthoringField:
    """One resource field the assistant may read and propose."""

    token: str
    label: str
    document: str
    key: str
    constraint: FieldConstraint

    def public_dict(self) -> dict[str, object]:
        return {
            "constraints": self.constraint.public_dict(),
            "label": self.label,
            "token": self.token,
            "type": self.constraint.value_type,
        }


@dataclass(frozen=True)
class IssueLabel:
    code: str
    label: str

    def public_dict(self) -> dict[str, str]:
        return {"code": self.code, "label": self.label}


@dataclass(frozen=True)
class AuthoringFieldProjection:
    """Adapter-owned suggestion catalog for one workflow schema document."""

    fields: tuple[AuthoringField, ...]
    issues: tuple[IssueLabel, ...]

    def __post_init__(self) -> None:
        if (
            not isinstance(self.fields, tuple)
            or not self.fields
            or any(not isinstance(field, AuthoringField) for field in self.fields)
        ):
            raise ValueError("authoring projection fields are invalid")
        tokens = [field.token for field in self.fields]
        if len(set(tokens)) != len(tokens):
            raise ValueError("authoring projection field tokens must be unique")
        if not isinstance(self.issues, tuple) or any(
            not isinstance(issue, IssueLabel) for issue in self.issues
        ):
            raise ValueError("authoring projection issues are invalid")
        codes = [issue.code for issue in self.issues]
        if len(set(codes)) != len(codes):
            raise ValueError("authoring projection issue codes must be unique")


@runtime_checkable
class AuthoringFieldProjectingAdapter(Protocol):
    """Optional adapter contract for suggestion fields.

    The authoring service keeps authorization, draft revision, adoption, and
    validation. The adapter names the fields, their bounds, and the issue
    labels a suggestion may cite.

    A class file already covered by a verified execution closure can omit this
    method. The service then calls ``project_authoring_fields`` exported by
    that package's ``authoring`` module.
    """

    def project_authoring_fields(
        self,
        schema_payload: Mapping[str, Any],
    ) -> AuthoringFieldProjection | None:
        """Project approved fields from the digested schema document."""


def canonical_json(value: object) -> str:
    """Serialize JSON with sorted keys and no insignificant whitespace."""

    return json.dumps(
        value,
        ensure_ascii=False,
        allow_nan=False,
        sort_keys=True,
        separators=(",", ":"),
    )


_SAMPLE_REVISION_ID = re.compile(r"^smpr_[0-9a-f]{32}$")
_MAX_WORKFLOW_SAMPLE_KEYS = 32


def normalize_workflow_samples(value: object) -> list[dict[str, Any]]:
    """Bound JSON plan rows and their sample identities across workflows."""

    if value is None:
        return []
    if not isinstance(value, list) or len(value) > 256:
        raise ValueError("workflow_samples must be a bounded list")
    normalized: list[dict[str, Any]] = []
    seen_samples: set[str] = set()
    for item in value:
        if not isinstance(item, Mapping) or len(item) > _MAX_WORKFLOW_SAMPLE_KEYS:
            raise ValueError("workflow sample plan has an unexpected shape")
        sample_revision_id = item.get("sample_revision_id")
        if (
            not isinstance(sample_revision_id, str)
            or _SAMPLE_REVISION_ID.fullmatch(sample_revision_id) is None
            or sample_revision_id in seen_samples
        ):
            raise ValueError("workflow sample revision is missing or repeated")
        seen_samples.add(sample_revision_id)
        try:
            normalized.append(json.loads(canonical_json(dict(item))))
        except (TypeError, ValueError):
            raise ValueError("workflow sample plan has an unexpected shape") from None
    return normalized
