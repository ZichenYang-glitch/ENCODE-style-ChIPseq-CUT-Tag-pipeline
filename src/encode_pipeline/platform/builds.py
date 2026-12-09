"""Durable workflow build identity primitives."""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from datetime import datetime
from pathlib import PurePosixPath
import re


IDENTITY_SCHEME = "helixweave-identity-v1"
# A bare digest or digest-qualified image, optionally bound to a process in a manifest.
_PINNED_IMAGE = r"(?:[^@=\s]+@)?sha256:[0-9a-f]{64}"
_MANIFEST_IMAGE = re.compile(r"(?:[^@=\s]+=)?" + _PINNED_IMAGE)
REQUIRED_FIELDS = (
    "sdk_api_version",
    "authoring_schema_version",
    "workspace_schema_version",
    "persistence_capability",
    "plugin_name",
    "upstream_release",
    "engine_version",
)
STRUCTURED_FIELDS = (
    *REQUIRED_FIELDS,
    "upstream_commit",
    "conda_lock_id",
    "container_digest",
    "runtime_variant",
    "engine_runtime",
    "container_images",
)


@dataclass(frozen=True)
class WorkflowBuildIdentity:
    """Versioned identity of a workflow build, independent of run inputs."""

    workflow_id: str
    adapter_version: str
    scheme: str
    logical_entrypoint: str
    digest: str | None
    captured_at: datetime
    sdk_api_version: str | None = None
    authoring_schema_version: str | None = None
    workspace_schema_version: str | None = None
    persistence_capability: str | None = None
    plugin_name: str | None = None
    upstream_release: str | None = None
    engine_version: str | None = None
    upstream_commit: str | None = None
    conda_lock_id: str | None = None
    container_digest: str | None = None
    runtime_variant: str | None = None
    engine_runtime: str | None = None
    container_images: tuple[str, ...] | None = None

    def __post_init__(self) -> None:
        for field_name in ("workflow_id", "adapter_version", "scheme"):
            value = getattr(self, field_name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{field_name} must be a non-empty string")
            object.__setattr__(self, field_name, value.strip())

        entrypoint = self.logical_entrypoint
        if not isinstance(entrypoint, str) or not entrypoint.strip():
            raise ValueError("logical_entrypoint must be a non-empty string")
        entrypoint = entrypoint.strip()
        path = PurePosixPath(entrypoint)
        if (
            path.is_absolute()
            or entrypoint.startswith("~")
            or "\\" in entrypoint
            or any(part in {"", ".", ".."} for part in path.parts)
        ):
            raise ValueError("logical_entrypoint must be a safe relative POSIX path")
        object.__setattr__(self, "logical_entrypoint", entrypoint)

        digest = self.digest
        if self.scheme == IDENTITY_SCHEME:
            if digest is not None:
                raise ValueError("structured identities must omit the build digest")
            for name in STRUCTURED_FIELDS:
                value = getattr(self, name)
                if value is None and name not in REQUIRED_FIELDS:
                    continue
                if name == "container_images":
                    if not isinstance(value, (list, tuple)) or not all(
                        isinstance(item, str) and _MANIFEST_IMAGE.fullmatch(item)
                        for item in value
                    ):
                        raise ValueError(
                            "each container image must include a SHA-256 digest"
                        )
                    object.__setattr__(self, name, tuple(value))
                    continue
                if not isinstance(value, str) or not value.strip():
                    raise ValueError(f"{name} must be a non-empty string")
                if name == "container_digest" and not re.fullmatch(
                    _PINNED_IMAGE, value
                ):
                    raise ValueError("container_digest must include a SHA-256 digest")
            if not (
                self.conda_lock_id or self.container_digest or self.container_images
            ):
                raise ValueError(
                    "structured identities require a Conda lock or container image digest"
                )
        elif any(getattr(self, name) is not None for name in STRUCTURED_FIELDS):
            raise ValueError("legacy identities cannot contain structured fields")
        elif (
            not isinstance(digest, str)
            or len(digest) != 64
            or digest.lower() != digest
            or any(character not in "0123456789abcdef" for character in digest)
        ):
            raise ValueError("digest must be a lowercase SHA-256 hex digest")
        if not isinstance(self.captured_at, datetime):
            raise ValueError("captured_at must be a datetime")

    def structured_fields(self) -> dict[str, object] | None:
        if self.scheme != IDENTITY_SCHEME:
            return None
        return {
            name: getattr(self, name)
            for name in STRUCTURED_FIELDS
            if getattr(self, name) is not None
        }

    def to_dict(self) -> dict[str, object]:
        """Return a serialization-ready representation."""
        fields = asdict(self)
        if self.scheme != IDENTITY_SCHEME:
            for name in STRUCTURED_FIELDS:
                fields.pop(name)
        return fields

    def matches(self, other: object) -> bool:
        """Compare every identity coordinate except the capture time."""
        return isinstance(other, WorkflowBuildIdentity) and self == replace(
            other, captured_at=self.captured_at
        )
