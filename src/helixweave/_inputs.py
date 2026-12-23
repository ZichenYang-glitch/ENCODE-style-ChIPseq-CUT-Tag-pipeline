"""Shared input selections, declarations and immutable binding values."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from hashlib import sha256
import json
import re


INPUT_CLOSURE_DIGEST_SCHEME = "sha256-framed-input-closure-v1"
INPUT_USE_BINDING_DIGEST_SCHEME = "sha256-framed-input-use-binding-envelope-v1"

_PROJECT_ID = re.compile(r"^prj_[0-9a-f]{32}$")
_INPUT_FILE_ID = re.compile(r"^inpf_[0-9a-f]{32}$")
_INPUT_FILE_REVISION_ID = re.compile(r"^inpfr_[0-9a-f]{32}$")
_SAFE_KEY = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:-]{0,254}$")
_CONTRACT_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:+/-]{0,254}$")
_DIGEST = re.compile(r"^[0-9a-f]{64}$")
_MAX_INPUT_COLLECTION_ITEMS = 256


class InputProvenanceMode(str, Enum):
    """Per-input-use provenance classification frozen into a snapshot."""

    MANAGED_REVISION_V1 = "managed_revision_v1"
    TRANSITIONAL_UNMANAGED_V1 = "transitional_unmanaged_v1"


class InputBindingContractMode(str, Enum):
    """Top-level compatibility mode for input provenance evidence."""

    COMPATIBILITY_UNRESOLVED_V1 = "compatibility_unresolved_v1"
    DECLARED_INPUT_USES_V1 = "declared_input_uses_v1"


def _validate_id(value: str, pattern: re.Pattern[str], name: str) -> str:
    if not isinstance(value, str) or pattern.fullmatch(value) is None:
        raise ValueError(f"{name} must be an opaque {name.replace('_', ' ')}")
    return value


def _validate_digest(value: str, name: str) -> str:
    if not isinstance(value, str) or _DIGEST.fullmatch(value) is None:
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _safe_key(value: str, name: str) -> str:
    if not isinstance(value, str) or _SAFE_KEY.fullmatch(value) is None:
        raise ValueError(f"{name} must be a safe opaque key")
    return value


def _workflow_id(value: str) -> str:
    if not isinstance(value, str):
        raise ValueError("workflow_id must be a string")
    normalized = value.strip()
    if not normalized:
        raise ValueError("workflow_id must be non-empty")
    return normalized


def _contract_token(value: str, name: str) -> str:
    if not isinstance(value, str) or _CONTRACT_TOKEN.fullmatch(value) is None:
        raise ValueError(f"{name} must be a safe versioned contract token")
    return value


def _non_negative_integer(value: int, name: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < 0:
        raise ValueError(f"{name} must be a non-negative integer")
    return value


def _framed_sha256(*parts: str) -> str:
    digest = sha256()
    for part in parts:
        encoded = part.encode("utf-8")
        digest.update(len(encoded).to_bytes(8, "big"))
        digest.update(encoded)
    return digest.hexdigest()


@dataclass(frozen=True)
class InputFileRevisionSelection:
    """Safe public selection of opaque revisions for one declared input use."""

    input_use_key: str
    occurrence: int
    input_file_revision_ids: tuple[str, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "input_use_key",
            _safe_key(self.input_use_key, "input_use_key"),
        )
        object.__setattr__(
            self,
            "occurrence",
            _non_negative_integer(self.occurrence, "occurrence"),
        )
        revisions = tuple(self.input_file_revision_ids)
        if not revisions:
            raise ValueError("selection must contain at least one input file revision")
        if len(revisions) > _MAX_INPUT_COLLECTION_ITEMS:
            raise ValueError("selection must contain at most 256 input file revisions")
        for revision_id in revisions:
            _validate_id(
                revision_id,
                _INPUT_FILE_REVISION_ID,
                "input_file_revision_id",
            )
        if len(set(revisions)) != len(revisions):
            raise ValueError("selection contains duplicate input file revisions")
        object.__setattr__(self, "input_file_revision_ids", revisions)


@dataclass(frozen=True)
class InputUseDeclaration:
    """Adapter-owned declaration for one exact execution input use."""

    key: str
    occurrence: int
    capability_version: str
    closure_contract_version: str
    allowed_provenance_modes: tuple[InputProvenanceMode | str, ...]

    def __post_init__(self) -> None:
        object.__setattr__(self, "key", _safe_key(self.key, "input use key"))
        object.__setattr__(
            self,
            "occurrence",
            _non_negative_integer(self.occurrence, "occurrence"),
        )
        object.__setattr__(
            self,
            "capability_version",
            _contract_token(self.capability_version, "capability_version"),
        )
        object.__setattr__(
            self,
            "closure_contract_version",
            _contract_token(
                self.closure_contract_version,
                "closure_contract_version",
            ),
        )
        try:
            modes = tuple(
                mode
                if isinstance(mode, InputProvenanceMode)
                else InputProvenanceMode(mode)
                for mode in self.allowed_provenance_modes
            )
        except (TypeError, ValueError):
            raise ValueError("allowed provenance mode is unsupported") from None
        if not modes:
            raise ValueError("at least one provenance mode must be allowed")
        if len(set(modes)) != len(modes):
            raise ValueError("allowed provenance modes contain a duplicate")
        object.__setattr__(self, "allowed_provenance_modes", modes)


@dataclass(frozen=True)
class AdapterInputUseContract:
    """Exact adapter contract for its ordered execution-required input uses."""

    adapter_contract_version: str
    declarations: tuple[InputUseDeclaration, ...]
    allows_mixed: bool

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "adapter_contract_version",
            _contract_token(
                self.adapter_contract_version,
                "adapter_contract_version",
            ),
        )
        declarations = tuple(self.declarations)
        if len(declarations) > _MAX_INPUT_COLLECTION_ITEMS:
            raise ValueError("declarations must contain at most 256 input uses")
        if any(not isinstance(item, InputUseDeclaration) for item in declarations):
            raise ValueError("declarations must contain InputUseDeclaration values")
        coordinates = tuple((item.key, item.occurrence) for item in declarations)
        if len(set(coordinates)) != len(coordinates):
            raise ValueError("input use declarations contain a duplicate coordinate")
        if not isinstance(self.allows_mixed, bool):
            raise ValueError("allows_mixed must be a boolean")
        object.__setattr__(self, "declarations", declarations)


@dataclass(frozen=True)
class InputFileRevisionBindingRef:
    """Path-free immutable member evidence for a managed input closure."""

    logical_member_key: str
    input_file_id: str
    input_file_revision_id: str
    revision_digest: str
    size_bytes: int
    content_sha256: str

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "logical_member_key",
            _safe_key(self.logical_member_key, "logical_member_key"),
        )
        _validate_id(self.input_file_id, _INPUT_FILE_ID, "input_file_id")
        _validate_id(
            self.input_file_revision_id,
            _INPUT_FILE_REVISION_ID,
            "input_file_revision_id",
        )
        _validate_digest(self.revision_digest, "revision_digest")
        _non_negative_integer(self.size_bytes, "size_bytes")
        _validate_digest(self.content_sha256, "content_sha256")


def build_input_closure_digest(
    *,
    closure_contract_version: str,
    members: tuple[InputFileRevisionBindingRef, ...],
) -> str:
    """Build generic ordered closure evidence without interpreting its science."""
    closure_contract_version = _contract_token(
        closure_contract_version,
        "closure_contract_version",
    )
    normalized = tuple(members)
    if len(normalized) > _MAX_INPUT_COLLECTION_ITEMS:
        raise ValueError("members must contain at most 256 input file revisions")
    if any(not isinstance(item, InputFileRevisionBindingRef) for item in normalized):
        raise ValueError("members must contain InputFileRevisionBindingRef values")
    canonical = json.dumps(
        [
            {
                "content_sha256": member.content_sha256,
                "input_file_id": member.input_file_id,
                "input_file_revision_id": member.input_file_revision_id,
                "logical_member_key": member.logical_member_key,
                "revision_digest": member.revision_digest,
                "size_bytes": member.size_bytes,
            }
            for member in normalized
        ],
        sort_keys=True,
        separators=(",", ":"),
    )
    return _framed_sha256(
        INPUT_CLOSURE_DIGEST_SCHEME,
        closure_contract_version,
        canonical,
    )


@dataclass(frozen=True)
class InputUseBinding:
    """Resolved path-free evidence for one exact adapter input use."""

    key: str
    occurrence: int
    capability_version: str
    closure_contract_version: str
    provenance_mode: InputProvenanceMode | str
    members: tuple[InputFileRevisionBindingRef, ...]
    closure_digest_scheme: str | None
    closure_digest: str | None

    def __post_init__(self) -> None:
        object.__setattr__(self, "key", _safe_key(self.key, "input use key"))
        object.__setattr__(
            self,
            "occurrence",
            _non_negative_integer(self.occurrence, "occurrence"),
        )
        object.__setattr__(
            self,
            "capability_version",
            _contract_token(self.capability_version, "capability_version"),
        )
        closure_contract_version = _contract_token(
            self.closure_contract_version,
            "closure_contract_version",
        )
        object.__setattr__(
            self,
            "closure_contract_version",
            closure_contract_version,
        )
        try:
            mode = (
                self.provenance_mode
                if isinstance(self.provenance_mode, InputProvenanceMode)
                else InputProvenanceMode(self.provenance_mode)
            )
        except (TypeError, ValueError):
            raise ValueError("input provenance mode is unsupported") from None
        members = tuple(self.members)
        if len(members) > _MAX_INPUT_COLLECTION_ITEMS:
            raise ValueError("members must contain at most 256 input file revisions")
        if any(not isinstance(item, InputFileRevisionBindingRef) for item in members):
            raise ValueError("members must contain InputFileRevisionBindingRef values")
        coordinates = tuple(item.logical_member_key for item in members)
        revision_ids = tuple(item.input_file_revision_id for item in members)
        if len(set(coordinates)) != len(coordinates):
            raise ValueError("input closure contains a duplicate logical member")
        if len(set(revision_ids)) != len(revision_ids):
            raise ValueError("input closure contains a duplicate revision")

        if mode is InputProvenanceMode.TRANSITIONAL_UNMANAGED_V1:
            if (
                members
                or self.closure_digest_scheme is not None
                or self.closure_digest is not None
            ):
                raise ValueError(
                    "transitional input use cannot contain members or closure evidence"
                )
        else:
            if closure_contract_version == "regular_file_v1" and len(members) != 1:
                raise ValueError(
                    "managed regular_file_v1 use requires exactly one member"
                )
            if self.closure_digest_scheme != INPUT_CLOSURE_DIGEST_SCHEME:
                raise ValueError("input closure digest scheme is unsupported")
            digest = _validate_digest(self.closure_digest, "closure_digest")  # type: ignore[arg-type]
            expected = build_input_closure_digest(
                closure_contract_version=closure_contract_version,
                members=members,
            )
            if digest != expected:
                raise ValueError("closure digest does not match ordered members")
        object.__setattr__(self, "provenance_mode", mode)
        object.__setattr__(self, "members", members)


def _canonical_input_binding(
    *,
    project_id: str,
    project_sample_binding_digest: str,
    workflow_id: str,
    adapter_contract_version: str | None,
    workflow_inputs_digest: str,
    contract_mode: InputBindingContractMode,
    input_uses: tuple[InputUseBinding, ...],
) -> str:
    return json.dumps(
        {
            "adapter_contract_version": adapter_contract_version,
            "contract_mode": contract_mode.value,
            "input_uses": [
                {
                    "capability_version": item.capability_version,
                    "closure_contract_version": item.closure_contract_version,
                    "closure_digest": item.closure_digest,
                    "closure_digest_scheme": item.closure_digest_scheme,
                    "key": item.key,
                    "members": [
                        {
                            "content_sha256": member.content_sha256,
                            "input_file_id": member.input_file_id,
                            "input_file_revision_id": member.input_file_revision_id,
                            "logical_member_key": member.logical_member_key,
                            "revision_digest": member.revision_digest,
                            "size_bytes": member.size_bytes,
                        }
                        for member in item.members
                    ],
                    "occurrence": item.occurrence,
                    "provenance_mode": InputProvenanceMode(item.provenance_mode).value,
                }
                for item in input_uses
            ],
            "project_id": project_id,
            "project_sample_binding_digest": project_sample_binding_digest,
            "workflow_id": workflow_id,
            "workflow_inputs_digest": workflow_inputs_digest,
        },
        sort_keys=True,
        separators=(",", ":"),
    )


@dataclass(frozen=True)
class InputUseBindingEnvelope:
    """Immutable digest-pinned input provenance copied from snapshot to run."""

    project_id: str
    project_sample_binding_digest: str
    workflow_id: str
    adapter_contract_version: str | None
    workflow_inputs_digest: str
    contract_mode: InputBindingContractMode | str
    input_uses: tuple[InputUseBinding, ...]
    digest_scheme: str
    digest: str

    def __post_init__(self) -> None:
        project_id = _validate_id(self.project_id, _PROJECT_ID, "project_id")
        project_sample_binding_digest = _validate_digest(
            self.project_sample_binding_digest,
            "project_sample_binding_digest",
        )
        workflow_id = _workflow_id(self.workflow_id)
        workflow_inputs_digest = _validate_digest(
            self.workflow_inputs_digest,
            "workflow_inputs_digest",
        )
        try:
            mode = (
                self.contract_mode
                if isinstance(self.contract_mode, InputBindingContractMode)
                else InputBindingContractMode(self.contract_mode)
            )
        except (TypeError, ValueError):
            raise ValueError("input binding contract mode is unsupported") from None
        uses = tuple(self.input_uses)
        if len(uses) > _MAX_INPUT_COLLECTION_ITEMS:
            raise ValueError("input_uses must contain at most 256 input uses")
        if any(not isinstance(item, InputUseBinding) for item in uses):
            raise ValueError("input_uses must contain InputUseBinding values")
        coordinates = tuple((item.key, item.occurrence) for item in uses)
        if len(set(coordinates)) != len(coordinates):
            raise ValueError("input binding contains a duplicate input use")

        adapter_contract_version = self.adapter_contract_version
        if mode is InputBindingContractMode.COMPATIBILITY_UNRESOLVED_V1:
            if uses:
                raise ValueError("compatibility input binding cannot contain uses")
            if adapter_contract_version is not None:
                adapter_contract_version = _contract_token(
                    adapter_contract_version,
                    "adapter_contract_version",
                )
        else:
            if adapter_contract_version is None:
                raise ValueError("declared input binding requires adapter contract")
            adapter_contract_version = _contract_token(
                adapter_contract_version,
                "adapter_contract_version",
            )
        if self.digest_scheme != INPUT_USE_BINDING_DIGEST_SCHEME:
            raise ValueError("input binding digest scheme is unsupported")
        digest = _validate_digest(self.digest, "digest")
        canonical = _canonical_input_binding(
            project_id=project_id,
            project_sample_binding_digest=project_sample_binding_digest,
            workflow_id=workflow_id,
            adapter_contract_version=adapter_contract_version,
            workflow_inputs_digest=workflow_inputs_digest,
            contract_mode=mode,
            input_uses=uses,
        )
        expected = _framed_sha256(INPUT_USE_BINDING_DIGEST_SCHEME, canonical)
        if digest != expected:
            raise ValueError("input binding digest does not match canonical evidence")
        object.__setattr__(self, "project_id", project_id)
        object.__setattr__(
            self,
            "project_sample_binding_digest",
            project_sample_binding_digest,
        )
        object.__setattr__(self, "workflow_id", workflow_id)
        object.__setattr__(
            self,
            "adapter_contract_version",
            adapter_contract_version,
        )
        object.__setattr__(
            self,
            "workflow_inputs_digest",
            workflow_inputs_digest,
        )
        object.__setattr__(self, "contract_mode", mode)
        object.__setattr__(self, "input_uses", uses)

    @property
    def fully_managed(self) -> bool:
        """Whether this declared envelope has no transitional required use."""
        return (
            self.contract_mode is InputBindingContractMode.DECLARED_INPUT_USES_V1
            and bool(self.input_uses)
            and all(
                item.provenance_mode is InputProvenanceMode.MANAGED_REVISION_V1
                for item in self.input_uses
            )
        )
