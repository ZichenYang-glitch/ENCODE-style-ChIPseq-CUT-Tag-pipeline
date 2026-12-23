"""The native tools share the packaged artifact catalog and its inventory."""

from dataclasses import asdict
from pathlib import Path

from encode_pipeline import artifacts as workflow_artifacts


REPO_ROOT = Path(__file__).resolve().parents[2]
INVENTORY = (
    REPO_ROOT / "src" / "encode_pipeline" / "artifacts" / "artifact-inventory.yaml"
)
WORKFLOW_EXPORTS = {
    "Artifact",
    "VALID_ASSAY_GATES",
    "VALID_LEVELS",
    "VALID_SCOPES",
    "artifacts_by_id",
    "artifacts_by_manifest_output_type",
    "filter_artifacts",
    "load_artifacts",
    "validate_artifact",
}


def test_workflow_artifact_seam_reexports_package_catalog_objects():
    from encode_pipeline.artifacts import models

    assert WORKFLOW_EXPORTS <= set(workflow_artifacts.__all__)
    for name in WORKFLOW_EXPORTS:
        assert getattr(workflow_artifacts, name) is getattr(models, name)


def test_workflow_artifact_seam_loads_and_indexes_the_real_inventory():
    artifacts = workflow_artifacts.load_artifacts(str(INVENTORY))

    assert artifacts
    assert all(
        isinstance(artifact, workflow_artifacts.Artifact) for artifact in artifacts
    )
    assert all(
        workflow_artifacts.validate_artifact(asdict(artifact)) == []
        for artifact in artifacts
    )
    assert len(workflow_artifacts.artifacts_by_id(artifacts)) == len(artifacts)
    assert workflow_artifacts.load_catalog() == artifacts
