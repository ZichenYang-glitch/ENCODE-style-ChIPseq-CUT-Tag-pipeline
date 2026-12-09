"""Resolve scientific track metadata from the registered workflow adapter."""

from helixweave.sdk import TrackArtifact, TrackDescriptor
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.plugin_values import PluginOperationError


def describe_browser_artifact(
    registry: WorkflowRegistry,
    *,
    workflow_id: str,
    artifact_id: str,
    output_type: str,
    name: str,
) -> TrackDescriptor | None:
    artifact = TrackArtifact(artifact_id, output_type, name)
    return describe_tracks(registry, workflow_id, (artifact,)).get(artifact_id)


def describe_tracks(
    registry: WorkflowRegistry,
    workflow_id: str,
    artifacts: tuple[TrackArtifact, ...],
) -> dict[str, TrackDescriptor]:
    if not artifacts or not isinstance(workflow_id, str) or not workflow_id.strip():
        return {}
    if not registry.has(workflow_id):
        return {}
    adapter = registry.get(workflow_id)
    if "track_describe" not in adapter.capabilities.supports:
        return {}
    try:
        return {
            track.artifact_id: track for track in adapter.track_descriptors(artifacts)
        }
    except PluginOperationError:
        return {}


def viewer_type(track: TrackDescriptor) -> str:
    return {"bedpe": "longrange", "cool": "hic", "mcool": "hic"}.get(
        track.format, track.format
    )
