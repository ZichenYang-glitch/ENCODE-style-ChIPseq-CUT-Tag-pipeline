"""Track lookup for workflows that cannot describe the requested artifacts."""

from unittest.mock import Mock

import pytest

from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.services.track_descriptions import describe_tracks
from helixweave.sdk import TrackArtifact, WorkflowCapabilities, WorkflowMetadata


ARTIFACT = TrackArtifact("peak-1", "peaks", "sample.bed")


@pytest.mark.parametrize(
    "workflow_id, artifacts", [("peaks", ()), ("   ", (ARTIFACT,))]
)
def test_empty_track_request_skips_registry_lookup(workflow_id, artifacts):
    registry = Mock(spec=WorkflowRegistry)
    assert describe_tracks(registry, workflow_id, artifacts) == {}
    registry.has.assert_not_called()
    registry.get.assert_not_called()


def test_unregistered_workflow_has_no_tracks():
    assert describe_tracks(WorkflowRegistry(), "unknown", (ARTIFACT,)) == {}


def test_track_provider_requires_declared_capability():
    adapter = Mock(
        spec=["metadata", "capabilities", "schema", "validate", "track_descriptors"],
        metadata=WorkflowMetadata(workflow_id="peaks", name="Peaks", version="1"),
        capabilities=WorkflowCapabilities(("validation",)),
    )
    assert describe_tracks(WorkflowRegistry([adapter]), "peaks", (ARTIFACT,)) == {}
    adapter.track_descriptors.assert_not_called()
