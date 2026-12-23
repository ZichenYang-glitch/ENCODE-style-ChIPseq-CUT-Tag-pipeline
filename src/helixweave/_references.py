"""Adapter reference identities and bound inputs."""

from __future__ import annotations

from dataclasses import dataclass, field
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from helixweave._adapters import WorkflowInputs


ADAPTER_REFERENCE_BINDING_IDENTITY_SCHEME = "sha256-framed-adapter-reference-binding-v1"
_CONTRACT = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:+/-]{0,254}$")
_DIGEST = re.compile(r"^[0-9a-f]{64}$")


def _contract(value: str, name: str) -> str:
    if not isinstance(value, str) or _CONTRACT.fullmatch(value) is None:
        raise ValueError(f"{name} must be a safe versioned contract token")
    return value


def _digest(value: str, name: str) -> str:
    if not isinstance(value, str) or _DIGEST.fullmatch(value) is None:
        raise ValueError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _workflow_id(value: str) -> str:
    return _contract(value.strip() if isinstance(value, str) else value, "workflow_id")


@dataclass(frozen=True)
class AdapterReferenceBindingIdentity:
    """Adapter-owned identity for one verified private reference binding."""

    workflow_id: str
    contract_version: str
    identity_sha256: str
    identity_scheme: str = ADAPTER_REFERENCE_BINDING_IDENTITY_SCHEME

    def __post_init__(self) -> None:
        object.__setattr__(self, "workflow_id", _workflow_id(self.workflow_id))
        object.__setattr__(
            self,
            "contract_version",
            _contract(self.contract_version, "contract_version"),
        )
        if self.identity_scheme != ADAPTER_REFERENCE_BINDING_IDENTITY_SCHEME:
            raise ValueError("identity_scheme is unsupported")
        object.__setattr__(
            self,
            "identity_sha256",
            _digest(self.identity_sha256, "identity_sha256"),
        )


@dataclass(frozen=True)
class BoundWorkflowReference:
    """Private, process-local adapter binding paired with its public identity."""

    inputs: WorkflowInputs = field(repr=False)
    adapter: object = field(repr=False)
    identity: AdapterReferenceBindingIdentity

    def __post_init__(self) -> None:
        if self.adapter is None:
            raise ValueError("adapter must not be None")
        if not isinstance(self.identity, AdapterReferenceBindingIdentity):
            raise ValueError("identity must be an AdapterReferenceBindingIdentity")
