"""Track classification for published genomic artifacts."""

from helixweave.sdk import TrackArtifact, TrackDescriptor


_SIGNAL_OUTPUTS = frozenset(
    {
        "cpm_bigwig",
        "fragment_cpm_bigwig",
        "mnase_fragment_cpm_bigwig",
        "mnase_dyad_bigwig",
        "mnase_mono_bigwig",
        "pooled_mnase_dyad_bigwig",
        "pooled_mnase_mono_bigwig",
        "macs3_fe_bw",
        "macs3_ppois_bw",
        "pooled_fe_bw",
        "pooled_ppois_bw",
    }
)
_PET_OUTPUTS = frozenset({"hitrac_bedpe_all", "hitrac_bedpe_no_bg"})
_ANNOTATION_OUTPUTS = frozenset({"gene_annotation_bed", "refbed"})


def describe(artifact: TrackArtifact) -> TrackDescriptor | None:
    output_type = artifact.output_type
    name = artifact.name
    if not isinstance(output_type, str) or not isinstance(name, str):
        return None
    lowered = name.lower()
    if output_type.endswith("_summary"):
        return None
    if lowered.endswith((".cool", ".mcool")) or output_type in {"cool", "mcool"}:
        return _unavailable(
            artifact.artifact_id,
            "mcool" if lowered.endswith(".mcool") or output_type == "mcool" else "cool",
            "interaction",
            "contact_matrix",
            "Cooler matrices are not loaded. This view does not run HiGlass.",
            "unsupported_contact_matrix",
        )
    if lowered.endswith(".hic") or output_type in {"hic", "contact_matrix_hic"}:
        return _original(
            artifact.artifact_id,
            "hic",
            "interaction",
            "contact_matrix",
            "Contact matrix",
            "Values are matrix contacts from the .hic file.",
            "matrix_contact",
        )
    if output_type in _PET_OUTPUTS:
        return pet_records(artifact.artifact_id)
    if lowered.endswith((".bedpe", ".bedpe.gz")):
        return _derivative(
            artifact.artifact_id,
            "bedpe",
            "interaction",
            "paired_intervals",
            "Paired intervals",
            "These are paired genomic intervals. Source score and MAPQ "
            "columns are not treated as interaction strength.",
            "display_flag",
        )
    if output_type in _SIGNAL_OUTPUTS or lowered.endswith(
        (".bw", ".bigwig", ".bigbed")
    ):
        if lowered.endswith(".bigbed"):
            return _original(
                artifact.artifact_id,
                "bigbed",
                "interval",
                "interval",
                "Intervals",
                "Intervals from the original bigBed file.",
                "source_interval",
            )
        return _original(
            artifact.artifact_id,
            "bigwig",
            "signal",
            "signal",
            "Signal",
            "Numeric values are signal from the original bigWig, including zeros.",
            "signal_value",
        )
    if output_type in _ANNOTATION_OUTPUTS or lowered.endswith(
        (".refbed.gz", ".genes.bed.gz")
    ):
        return _derivative(
            artifact.artifact_id,
            "bed",
            "annotation",
            "annotation",
            "Annotation",
            "Intervals from an annotation artifact for this run.",
            "annotation_label",
        )
    if _is_interval_name(lowered):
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
    return None


def pet_records(artifact_id: str) -> TrackDescriptor:
    return _derivative(
        artifact_id,
        "bedpe",
        "interaction",
        "pet_records",
        "PET records",
        "Each source row is one paired-end tag, not a significant loop "
        "and not a contact count. The display score is a flag on each "
        "anchor and must not be added.",
        "display_flag",
    )


def _is_interval_name(name: str) -> bool:
    if ".bedpe" in name:
        return False
    return name.endswith(
        (
            ".bed",
            ".bed.gz",
            ".narrowpeak",
            ".narrowpeak.gz",
            ".broadpeak",
            ".broadpeak.gz",
        )
    )


def _original(
    artifact_id: str,
    format: str,
    role: str,
    kind: str,
    label: str,
    detail: str,
    score_meaning: str,
) -> TrackDescriptor:
    return TrackDescriptor(
        artifact_id=artifact_id,
        format=format,
        role=role,
        kind=kind,
        source_form="original",
        label=label,
        detail=detail,
        score_meaning=score_meaning,
        available=True,
    )


def _derivative(
    artifact_id: str,
    format: str,
    role: str,
    kind: str,
    label: str,
    detail: str,
    score_meaning: str,
) -> TrackDescriptor:
    return TrackDescriptor(
        artifact_id=artifact_id,
        format=format,
        role=role,
        kind=kind,
        source_form="display_derivative",
        label=label,
        detail=detail,
        score_meaning=score_meaning,
        available=True,
    )


def _unavailable(
    artifact_id: str,
    format: str,
    role: str,
    kind: str,
    detail: str,
    reason: str,
) -> TrackDescriptor:
    return TrackDescriptor(
        artifact_id=artifact_id,
        format=format,
        role=role,
        kind=kind,
        source_form="original",
        label="Unsupported",
        detail=detail,
        score_meaning="not_applicable",
        available=False,
        unavailable_reason=reason,
    )
