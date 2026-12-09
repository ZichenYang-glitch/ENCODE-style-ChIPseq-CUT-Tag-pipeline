"""Track classification for published genomic artifacts."""

from helixweave.sdk import TrackArtifact, TrackDescriptor
from encode_pipeline.adapters.browser.formats import (
    _derivative,
    describe as describe_format,
)


_IDR_PEAK_OUTPUTS = frozenset(
    {
        "idr_conservative",
        "idr_optimal",
        "cuttag_macs3_narrow_idr_final_peak",
        "atac_macs3_narrow_idr_final_peak",
        "chipseq_macs3_broad_idr_final_peak",
        "cuttag_macs3_broad_idr_final_peak",
    }
)
_CONSENSUS_PEAK_OUTPUTS = frozenset(
    {
        "chipseq_macs3_narrow_consensus_peak",
        "chipseq_macs3_broad_consensus_peak",
        "cuttag_macs3_narrow_consensus_peak",
        "cuttag_macs3_broad_consensus_peak",
        "atac_macs3_narrow_consensus_peak",
        "cuttag_seacr_consensus_peak",
        "chipseq_macs3_narrow_consensus_final_peak",
        "atac_macs3_narrow_consensus_final_peak",
        "chipseq_macs3_broad_consensus_final_peak",
        "cuttag_macs3_narrow_consensus_final_peak",
        "cuttag_macs3_broad_consensus_final_peak",
        "cuttag_seacr_consensus_final_peak",
    }
)
_INTERVAL_OUTPUTS = frozenset(
    {
        "macs3_peak",
        "pooled_macs3_peak",
        "pooled_filtered_peak",
    }
)


def describe(artifact: TrackArtifact) -> TrackDescriptor | None:
    output_type = artifact.output_type
    if output_type in _IDR_PEAK_OUTPUTS:
        return _derivative(
            artifact.artifact_id,
            "bed",
            "interval",
            "peak_intervals",
            "IDR peaks",
            "Column 5 contains the scaled IDR score from the peak file. A higher "
            "score indicates a lower estimated irreproducible discovery rate.",
            "idr_scaled_score",
        )
    if output_type in _CONSENSUS_PEAK_OUTPUTS:
        return _derivative(
            artifact.artifact_id,
            "bed",
            "interval",
            "peak_intervals",
            "Consensus peaks",
            "Column 5 gives biological-replicate support as a fraction of the "
            "group's replicates, multiplied by 1000 and rounded.",
            "consensus_biorep_support",
        )
    if output_type in _INTERVAL_OUTPUTS:
        return _derivative(
            artifact.artifact_id,
            "bed",
            "interval",
            "peak_intervals",
            "Peaks",
            "Intervals from the peak or BED artifact. A copied score is that "
            "file's own score, not a contact count.",
            "source_interval_score",
        )
    return describe_format(artifact)
