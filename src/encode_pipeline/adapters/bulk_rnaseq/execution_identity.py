"""Installed implementation identity for the bulk RNA-seq execution boundary."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from importlib import resources
import json
from pathlib import Path
import re
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from importlib.abc import Traversable

from encode_pipeline.adapters.bulk_rnaseq.persistence_projection import (
    PersistenceProjectionError,
    SchemaProjectionSpec,
    parse_schema_projection_spec,
)
from encode_pipeline.adapters.bulk_rnaseq.resource_closure import (
    safe_regular_file_bytes,
)
from encode_pipeline.platform.results import Issue, Result


EXECUTION_PERSISTENCE_CONTRACT_FILE = "execution-persistence-contract-1.5.0.json"
EXECUTION_PERSISTENCE_CONTRACT_PATH = (
    f"src/encode_pipeline/contracts/nfcore_rnaseq/{EXECUTION_PERSISTENCE_CONTRACT_FILE}"
)
EXECUTION_PERSISTENCE_CONTRACT_SCHEMA_VERSION = "1.5.0"
EXECUTION_PERSISTENCE_CONTRACT_ID = "bulk-rnaseq-execution-persistence"

EXECUTION_PERSISTENCE_REQUIRED_REVISIONS = (
    "20260711_01",
    "20260711_02",
    "20260712_03",
    "20260712_04",
    "20260712_05",
    "20260714_06",
    "20260717_08",
    "20260726_09",
    "20260726_10",
    "20260803_11",
    "20260807_12",
    "20260809_13",
    "20261209_41",
)
EXECUTION_PERSISTENCE_CAPABILITIES = (
    "sqlite.run-aggregate/v1",
    "sqlite.validated-snapshot-atomic-consume/v1",
    "sqlite.durable-assignment-cancellation/v1",
    "sqlite.artifact-qc-generation/v1",
    "sqlite.project-sample-binding/v1",
    "sqlite.compatibility-input-binding/v1",
    "sqlite.reference-profile-revision-binding/v1",
    "sqlite.artifact-publication/v1",
    "sqlite.run-recovery-administration/v1",
    "sqlite.structured-build-identity/v1",
)

_MAXIMUM_CONTRACT_BYTES = 8 * 1024 * 1024
_SHA256 = re.compile(r"^[0-9a-f]{64}$")
_CONTRACT_VERSION = re.compile(r"^[1-9][0-9]*\.[0-9]+\.[0-9]+$")
_REVISION = re.compile(r"^[0-9]{8}_[0-9]{2}$")
_CAPABILITY = re.compile(r"^[a-z][a-z0-9.-]+/[a-z0-9.-]+$")


@dataclass(frozen=True)
class ExecutionPersistenceContract:
    """Explicit Bulk-owned persistence compatibility coordinate."""

    contract_id: str
    contract_version: str
    minimum_supported_revision: str
    capabilities: tuple[str, ...]
    required_revisions: tuple[str, ...]
    schema_projection: SchemaProjectionSpec
    sha256: str


@dataclass(frozen=True)
class VerifiedExecutionImplementation:
    """Persistence capability contract used by the qualified adapter."""

    persistence_contract: ExecutionPersistenceContract


@dataclass(frozen=True)
class ExecutionImplementationQualification:
    """Source-owned exact implementation identity admitted for execution."""

    persistence_contract_version: str
    persistence_contract_sha256: str

    def __post_init__(self) -> None:
        if (
            not isinstance(self.persistence_contract_version, str)
            or _CONTRACT_VERSION.fullmatch(self.persistence_contract_version) is None
            or not isinstance(self.persistence_contract_sha256, str)
            or _SHA256.fullmatch(self.persistence_contract_sha256) is None
        ):
            raise ValueError("execution implementation qualification is invalid")

    @classmethod
    def from_verified(
        cls,
        value: VerifiedExecutionImplementation,
    ) -> ExecutionImplementationQualification:
        """Capture every implementation coordinate from one verified closure."""
        if not isinstance(value, VerifiedExecutionImplementation):
            raise ValueError("verified execution implementation is required")
        return cls(
            persistence_contract_version=value.persistence_contract.contract_version,
            persistence_contract_sha256=value.persistence_contract.sha256,
        )

    def matches(self, value: object) -> bool:
        """Return whether one verified closure is this exact candidate."""
        return (
            isinstance(value, VerifiedExecutionImplementation)
            and value.persistence_contract.contract_version
            == self.persistence_contract_version
            and value.persistence_contract.sha256 == self.persistence_contract_sha256
        )


class _ImplementationFailure(Exception):
    pass


class _DuplicateJsonKey(ValueError):
    pass


def qualify_execution_implementation(
    value: object,
    qualification: object,
) -> Result[VerifiedExecutionImplementation]:
    """Require a verified closure to match one exact source candidate."""
    if not isinstance(qualification, ExecutionImplementationQualification):
        return _failure()
    if not qualification.matches(value):
        return _failure()
    return Result.success(value)


def verify_execution_implementation(
    *,
    package_root: Traversable | None = None,
) -> Result[VerifiedExecutionImplementation]:
    """Read the Bulk persistence capability contract from the selected package."""
    try:
        root = (
            resources.files("encode_pipeline") if package_root is None else package_root
        )
        resource = (
            root.joinpath("contracts")
            .joinpath("nfcore_rnaseq")
            .joinpath(EXECUTION_PERSISTENCE_CONTRACT_FILE)
        )
        if isinstance(resource, Path):
            observed = safe_regular_file_bytes(
                resource, maximum_bytes=_MAXIMUM_CONTRACT_BYTES
            )
            if observed.is_failure:
                return _failure()
            content = observed.value.content
        else:
            with resource.open("rb") as stream:
                content = stream.read(_MAXIMUM_CONTRACT_BYTES + 1)
            if len(content) > _MAXIMUM_CONTRACT_BYTES:
                return _failure()
        return Result.success(
            VerifiedExecutionImplementation(_parse_persistence_contract(content))
        )
    except (
        _ImplementationFailure,
        OSError,
        TypeError,
        ValueError,
        UnicodeError,
    ):
        return _failure()


def _parse_persistence_contract(content: bytes) -> ExecutionPersistenceContract:
    try:
        value = json.loads(content.decode("utf-8"), object_pairs_hook=_unique_object)
    except (UnicodeDecodeError, json.JSONDecodeError, _DuplicateJsonKey) as error:
        raise _ImplementationFailure from error
    expected_fields = {
        "schema_version",
        "contract_id",
        "contract_version",
        "minimum_supported_revision",
        "capabilities",
        "required_revisions",
        "schema_projection",
    }
    if not isinstance(value, dict) or set(value) != expected_fields:
        raise _ImplementationFailure
    contract_version = value["contract_version"]
    minimum_revision = value["minimum_supported_revision"]
    capabilities = value["capabilities"]
    required_revisions = value["required_revisions"]
    schema_projection_value = value["schema_projection"]
    if (
        value["schema_version"] != EXECUTION_PERSISTENCE_CONTRACT_SCHEMA_VERSION
        or value["contract_id"] != EXECUTION_PERSISTENCE_CONTRACT_ID
        or not isinstance(contract_version, str)
        or _CONTRACT_VERSION.fullmatch(contract_version) is None
        or not isinstance(minimum_revision, str)
        or _REVISION.fullmatch(minimum_revision) is None
        or not isinstance(capabilities, list)
        or not capabilities
        or any(
            not isinstance(item, str) or _CAPABILITY.fullmatch(item) is None
            for item in capabilities
        )
        or tuple(capabilities) != EXECUTION_PERSISTENCE_CAPABILITIES
        or not isinstance(required_revisions, list)
        or tuple(required_revisions) != EXECUTION_PERSISTENCE_REQUIRED_REVISIONS
    ):
        raise _ImplementationFailure
    try:
        schema_projection = parse_schema_projection_spec(schema_projection_value)
    except PersistenceProjectionError as error:
        raise _ImplementationFailure from error
    return ExecutionPersistenceContract(
        contract_id=EXECUTION_PERSISTENCE_CONTRACT_ID,
        contract_version=contract_version,
        minimum_supported_revision=minimum_revision,
        capabilities=tuple(capabilities),
        required_revisions=tuple(required_revisions),
        schema_projection=schema_projection,
        sha256=hashlib.sha256(content).hexdigest(),
    )


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise _DuplicateJsonKey
        result[key] = value
    return result


def _failure() -> Result[VerifiedExecutionImplementation]:
    return Result.failure(
        [
            Issue(
                code="BULK_RNASEQ_EXECUTION_IMPLEMENTATION_INVALID",
                message="The bulk RNA-seq execution implementation could not be verified.",
                severity="error",
                path="runtime.implementation",
                source="adapter",
                context={},
            )
        ]
    )
