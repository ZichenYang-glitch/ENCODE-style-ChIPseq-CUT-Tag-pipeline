"""Tests for durable workflow build identity primitives."""

from datetime import datetime, timezone

import pytest

from encode_pipeline.platform.builds import WorkflowBuildIdentity


def _identity(**changes) -> WorkflowBuildIdentity:
    values = {
        "workflow_id": "workflow",
        "adapter_version": "1.0.0",
        "scheme": "sha256-tree-v1",
        "logical_entrypoint": "workflow/Snakefile",
        "digest": "a" * 64,
        "captured_at": datetime.now(timezone.utc),
    }
    values.update(changes)
    return WorkflowBuildIdentity(**values)


def test_workflow_build_identity_matches_without_timestamp_identity():
    first = _identity(captured_at=datetime(2026, 1, 1, tzinfo=timezone.utc))
    second = _identity(captured_at=datetime(2026, 1, 2, tzinfo=timezone.utc))

    assert first != second
    assert first.matches(second)


@pytest.mark.parametrize(
    ("field_name", "value"),
    [
        ("workflow_id", " "),
        ("adapter_version", ""),
        ("scheme", ""),
        ("logical_entrypoint", "/workflow/Snakefile"),
        ("logical_entrypoint", "workflow/../Snakefile"),
        ("digest", "A" * 64),
        ("digest", "a" * 63),
    ],
)
def test_workflow_build_identity_rejects_invalid_fields(field_name, value):
    with pytest.raises(ValueError):
        _identity(**{field_name: value})


@pytest.mark.parametrize(
    "changes",
    [
        {"digest": "a" * 64},
        {"sdk_api_version": None},
        {"engine_version": ""},
        {"scheme": "sha256-tree-v1", "digest": "a" * 64},
    ],
)
def test_structured_and_historical_identity_encodings_are_disjoint(changes):
    with pytest.raises(ValueError):
        _structured_identity(**changes)


def _structured_identity(**changes):
    fields = dict(
        scheme="helixweave-identity-v1",
        digest=None,
        sdk_api_version="1.0.0",
        authoring_schema_version="1",
        workspace_schema_version="1",
        persistence_capability="sqlite/v1",
        plugin_name="example",
        upstream_release="1",
        engine_version="2",
        conda_lock_id="runner-v1",
    )
    return _identity(**(fields | changes))


@pytest.mark.parametrize("images", [None, (), []])
def test_execution_identity_requires_an_environment_coordinate(images):
    with pytest.raises(ValueError, match="Conda lock or container image digest"):
        _structured_identity(conda_lock_id=None, container_images=images)


@pytest.mark.parametrize(
    "coordinates",
    [
        {"conda_lock_id": "runner-v1"},
        {"container_digest": "sha256:" + "ab" * 32},
        {"container_images": ["process=sha256:" + "cd" * 32]},
    ],
)
def test_execution_identity_accepts_each_environment_coordinate(coordinates):
    identity = _structured_identity(**({"conda_lock_id": None} | coordinates))
    ((field, value),) = coordinates.items()
    assert identity.structured_fields()[field] == (
        tuple(value) if isinstance(value, list) else value
    )


@pytest.mark.parametrize("lock", [None, "runner-v1"])
@pytest.mark.parametrize(
    "coordinate",
    [
        {"container_digest": "registry.example/image:latest"},
        {"container_digest": "sha256:" + "a" * 63},
        {"container_digest": "sha256:" + "z" * 64},
        {"container_images": ["step=sha256:" + "a" * 64, "other=image:latest"]},
        {"container_images": ["image@sha256:" + "a" * 65]},
        {"container_images": ["step=image@sha256:" + "A" * 64]},
    ],
)
def test_each_supplied_image_requires_a_complete_digest(lock, coordinate):
    with pytest.raises(ValueError, match="SHA-256 digest"):
        _structured_identity(conda_lock_id=lock, **coordinate)
