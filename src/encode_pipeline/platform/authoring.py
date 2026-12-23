"""Stored draft identities, run authorizations and adapter field constraints."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
import hashlib
import json
from typing import Any, Literal

from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.snapshots import canonical_workflow_inputs_json
from helixweave._authoring import (
    FieldConstraint as FieldConstraint,
    AuthoringField as AuthoringField,
    IssueLabel as IssueLabel,
    AuthoringFieldProjection as AuthoringFieldProjection,
    canonical_json as canonical_json,
    normalize_workflow_samples as normalize_workflow_samples,
)


PROJECTION_VERSION = "hw-a1/1"
DRAFT_TTL = timedelta(days=7)
PROPOSAL_TTL = timedelta(minutes=30)
EXPIRED_RECORD_RETENTION = timedelta(days=7)

DRAFT_EXPIRED = "DRAFT_EXPIRED"
PROPOSAL_EXPIRED = "PROPOSAL_EXPIRED"
PROPOSAL_INVALIDATED = "PROPOSAL_INVALIDATED"
STALE_DRAFT = "STALE_DRAFT"
CONNECTION_OWNED_BY_OTHER_LOGIN = "CONNECTION_OWNED_BY_OTHER_LOGIN"
ADMISSION_FAILED = "ADMISSION_FAILED"
AUTHENTICATION_REQUIRED = "AUTHENTICATION_REQUIRED"
NOT_FOUND = "NOT_FOUND"
INVALID_REQUEST = "INVALID_REQUEST"
DECISION_CONFLICT = "DECISION_CONFLICT"
TURN_REQUEST_CONFLICT = "TURN_REQUEST_CONFLICT"
TURN_RESULT_CONFLICT = "TURN_RESULT_CONFLICT"
CONNECTION_NOT_READY = "CONNECTION_NOT_READY"
AUTH_SESSION_ENDED = "AUTH_SESSION_ENDED"
CLOSED_BY_OWNER = "CLOSED_BY_OWNER"
SAMPLE_SELECTION_REQUIRED = "SAMPLE_SELECTION_REQUIRED"
WORKFLOW_SAMPLE_PLAN_REQUIRED = "WORKFLOW_SAMPLE_PLAN_REQUIRED"
WORKFLOW_SAMPLE_PLAN_INVALID = "WORKFLOW_SAMPLE_PLAN_INVALID"
WORKFLOW_SAMPLE_INPUT_UNAVAILABLE = "WORKFLOW_SAMPLE_INPUT_UNAVAILABLE"
SCOPE_DENIED = "SCOPE_DENIED"
CAPABILITY_CHANGED = "CAPABILITY_CHANGED"
PERI_RUN_CONFIRMATION_INVALID = "PERI_RUN_CONFIRMATION_INVALID"
PERI_RUN_SNAPSHOT_CHANGED = "PERI_RUN_SNAPSHOT_CHANGED"

SAFE_DETAIL_KEYS = frozenset(
    {"proposal_state", "draft_state", "draft_revision", "connection_state"}
)

_MESSAGES = {
    DRAFT_EXPIRED: "The authoring draft has expired.",
    PROPOSAL_EXPIRED: "The proposal adoption window has expired.",
    PROPOSAL_INVALIDATED: "The proposal can no longer be adopted.",
    STALE_DRAFT: "The draft revision does not match the server.",
    CONNECTION_OWNED_BY_OTHER_LOGIN: "Another login owns the active connection.",
    ADMISSION_FAILED: "The authoring assistant did not pass admission.",
    AUTHENTICATION_REQUIRED: "Authentication is required.",
    NOT_FOUND: "The authoring record was not found.",
    INVALID_REQUEST: "The authoring request is invalid.",
    DECISION_CONFLICT: "The proposal decision conflicts with the stored state.",
    TURN_REQUEST_CONFLICT: "The turn id was already used with different content.",
    TURN_RESULT_CONFLICT: "The turn already has a different result.",
    CONNECTION_NOT_READY: "The authoring connection is not ready.",
    AUTH_SESSION_ENDED: "The login that owned the connection is no longer valid.",
    CLOSED_BY_OWNER: "The connection was closed.",
    SAMPLE_SELECTION_REQUIRED: (
        "Select at least one sample revision before validation."
    ),
    WORKFLOW_SAMPLE_PLAN_REQUIRED: (
        "Each selected sample revision needs an explicit workflow sample plan."
    ),
    WORKFLOW_SAMPLE_PLAN_INVALID: (
        "The workflow sample plan does not match the selected revisions."
    ),
    WORKFLOW_SAMPLE_INPUT_UNAVAILABLE: (
        "A selected input revision could not be verified."
    ),
    SCOPE_DENIED: "The assistant tool is outside the authorized scope.",
    CAPABILITY_CHANGED: "The authoring projection changed.",
    PERI_RUN_CONFIRMATION_INVALID: "Request a new confirmation for this run action.",
    PERI_RUN_SNAPSHOT_CHANGED: (
        "Validate this draft and request confirmation for its current snapshot."
    ),
}


class AuthoringRejected(Exception):
    """Stable authoring failure. ``detail`` is an allowlisted public hint."""

    def __init__(
        self,
        reason_code: str,
        *,
        detail: Mapping[str, object] | None = None,
    ) -> None:
        if reason_code not in _MESSAGES:
            raise ValueError("unknown authoring reason")
        safe: dict[str, object] = {}
        for key, value in dict(detail or {}).items():
            if key not in SAFE_DETAIL_KEYS:
                continue
            if isinstance(value, (str, int)) and not isinstance(value, bool):
                safe[key] = value
        self.reason_code = reason_code
        self.detail = safe
        super().__init__(reason_code)


@dataclass(frozen=True)
class AuthoringActor:
    """Current browser login. The digest never leaves the server."""

    user_id: str
    session_digest: str


@dataclass(frozen=True)
class PeriRunAuthorization:
    """A verified browser confirmation that SQLite must recheck before a write."""

    actor: AuthoringActor
    sid: str
    generation: int
    instance_id: str | None
    owner_epoch: str | None
    workflow_id: str
    action: Literal["create", "cancel"]
    target_id: str
    expires_at: int


def intersect_integer_constraint(
    schema: object,
    key: str,
    policy_min: int,
    policy_max: int | None,
) -> FieldConstraint | None:
    """Intersect an adapter integer policy with one live schema property.

    Schema defaults, descriptions, and examples are not part of the result.
    A bool is rejected even though it is an ``int`` subclass.
    """

    if not isinstance(schema, Mapping):
        return None
    properties = schema.get("properties")
    if not isinstance(properties, Mapping):
        return None
    prop = properties.get(key)
    if not isinstance(prop, Mapping) or prop.get("type") != "integer":
        return None
    minimum = policy_min
    schema_min = prop.get("minimum")
    if isinstance(schema_min, bool) or not isinstance(schema_min, int):
        if schema_min is not None:
            return None
    else:
        minimum = max(policy_min, schema_min)
    maximum = policy_max
    schema_max = prop.get("maximum")
    if schema_max is not None:
        if isinstance(schema_max, bool) or not isinstance(schema_max, int):
            return None
        maximum = schema_max if maximum is None else min(maximum, schema_max)
    if maximum is not None and minimum > maximum:
        return None
    return FieldConstraint(value_type="integer", minimum=minimum, maximum=maximum)


def utc_now(clock: Any | None = None) -> datetime:
    """Return a whole-second UTC timestamp from an injected or system clock."""

    value = datetime.now(timezone.utc) if clock is None else clock()
    if (
        not isinstance(value, datetime)
        or value.tzinfo is None
        or value.utcoffset() is None
    ):
        raise ValueError("clock must return a timezone-aware datetime")
    return value.astimezone(timezone.utc).replace(microsecond=0)


def sha256_text(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def normalize_draft_content(content: Mapping[str, Any]) -> dict[str, Any]:
    """Return the canonical draft document used for equality and digests."""

    inputs = WorkflowInputs(
        config=content["config"],
        samples=content["samples"],
        options=content["options"],
    )
    decoded = json.loads(canonical_workflow_inputs_json(inputs))
    selections = []
    for item in content["input_selections"]:
        selections.append(
            {
                "input_file_revision_ids": list(item["input_file_revision_ids"]),
                "input_use_key": item["input_use_key"],
                "occurrence": item["occurrence"],
            }
        )
    reference = content["reference_profile_revision_id"]
    workflow_samples = normalize_workflow_samples(content.get("workflow_samples", []))
    sample_revision_ids = list(content["sample_revision_ids"])
    if workflow_samples and sample_revision_ids != [
        item["sample_revision_id"] for item in workflow_samples
    ]:
        raise ValueError("workflow_samples must match sample_revision_ids")
    return {
        "config": decoded["config"],
        "input_selections": selections,
        "options": decoded["options"],
        "reference_profile_revision_id": reference,
        "sample_revision_ids": sample_revision_ids,
        "samples": decoded["samples"],
        "workflow_samples": workflow_samples,
    }


def empty_draft_content() -> dict[str, Any]:
    return normalize_draft_content(
        {
            "config": {},
            "input_selections": [],
            "options": {},
            "reference_profile_revision_id": None,
            "sample_revision_ids": [],
            "samples": None,
            "workflow_samples": [],
        }
    )


def draft_digest(content: Mapping[str, Any]) -> str:
    return sha256_text(canonical_json(normalize_draft_content(content)))


def projection_identity_digest(
    workflow_id: str,
    fields: tuple[AuthoringField, ...],
    issues: tuple[IssueLabel, ...],
) -> str:
    return sha256_text(
        canonical_json(
            {
                "contract_version": PROJECTION_VERSION,
                "fields": [field.public_dict() for field in fields],
                "intents": ["explain_issues", "suggest"],
                "issue_codes": [issue.public_dict() for issue in issues],
                "workflow_id": workflow_id,
            }
        )
    )


def proposal_digest(
    *,
    sid: str,
    base_revision: int,
    schema_digest: str,
    projection_digest: str,
    changes: list[dict[str, Any]],
    reason_codes: list[str],
) -> str:
    ordered = sorted(changes, key=lambda item: str(item["field_token"]))
    return sha256_text(
        canonical_json(
            {
                "base_revision": base_revision,
                "changes": ordered,
                "projection_digest": projection_digest,
                "reason_codes": sorted(reason_codes),
                "schema_digest": schema_digest,
                "sid": sid,
            }
        )
    )
