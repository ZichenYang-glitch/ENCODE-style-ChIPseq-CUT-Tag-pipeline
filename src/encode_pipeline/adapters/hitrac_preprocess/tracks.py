"""Hi-TrAC compressed BEDPE rows carry paired-end tag semantics."""

from helixweave.sdk import TrackArtifact, TrackDescriptor
from encode_pipeline.adapters.browser.formats import (
    describe as describe_format,
    pet_records,
)


def describe(artifact: TrackArtifact) -> TrackDescriptor | None:
    if not artifact.output_type.endswith("_summary") and artifact.name.lower().endswith(
        ".bedpe.gz"
    ):
        return pet_records(artifact.artifact_id)
    return describe_format(artifact)
