"""QC sample labels preserve ASCII spaces without widening other identifiers."""

from dataclasses import replace
from decimal import Decimal

import pytest

from encode_pipeline.platform.adapters import ExtractedQcMetricCandidate
from encode_pipeline.platform.runs import (
    build_qc_metric_id,
    validate_qc_identifier_token,
)
from encode_pipeline.services.qc_summary_indexing import QcSummaryIndexingService
from test_atomic_result_bundle import (
    candidates,
    publish,
    service_for,
    store as shared_store,
)

store = shared_store


VALID = ("ab", "a b", "a  b", "a b ", " a b", "A._-9", "a" + " " * 254)
INVALID = (
    "",
    " ",
    "  ",
    ".",
    "..",
    "a/b",
    "a\\b",
    "a:b",
    "a\tb",
    "a\nb",
    "a\rb",
    "a\x00b",
    "a\u00a0b",
    "汉字",
    "x" * 256,
)


def metric_for(sample_id, **changes):
    _artifacts, metrics = candidates()
    return replace(
        metrics[0],
        sample_id=sample_id,
        metric_id=build_qc_metric_id("pets", "sample", sample_id, None),
        **changes,
    )


def candidate_for(sample_id, **changes):
    return ExtractedQcMetricCandidate(
        metric_key="pets",
        display_name="PETs",
        value=Decimal(8),
        unit="count",
        scope="sample",
        sample_id=sample_id,
        source_artifact_id="summary",
        **changes,
    )


@pytest.mark.parametrize("sample_id", VALID)
def test_sample_label_candidate_and_source_metadata_preserve_bytes(sample_id):
    candidate = candidate_for(sample_id)
    QcSummaryIndexingService._validate_candidate(candidate, {"summary"})
    assert QcSummaryIndexingService._validated_source_metadata(
        {"sample_id": sample_id, "assay": "Hi-TrAC", "scope": "sample"}
    ) == {"sample_id": sample_id, "assay": "Hi-TrAC", "scope": "sample"}


@pytest.mark.parametrize("sample_id", INVALID)
def test_sample_label_invalid_characters_rejected_at_each_shared_boundary(sample_id):
    with pytest.raises(ValueError):
        QcSummaryIndexingService._validate_candidate(
            candidate_for(sample_id), {"summary"}
        )
    with pytest.raises(ValueError):
        QcSummaryIndexingService._validated_source_metadata({"sample_id": sample_id})


@pytest.mark.parametrize("field", ("experiment_id", "assay"))
def test_other_qc_identifiers_still_reject_spaces(field):
    with pytest.raises(ValueError):
        validate_qc_identifier_token("a b")
    with pytest.raises(ValueError):
        QcSummaryIndexingService._validate_candidate(
            candidate_for("sample", **{field: "a b"}), {"summary"}
        )
    with pytest.raises(ValueError):
        QcSummaryIndexingService._validated_source_metadata({field: "a b"})


def test_repositories_keep_sample_label_identity_and_trailing_spaces(store):
    service = service_for(store)
    artifacts, _metrics = candidates()
    metrics = tuple(
        metric_for(sample_id) for sample_id in ("ab", "a b", "a  b", "a b ")
    )
    state = publish(service, artifacts, metrics)
    observed = service.list_qc_metrics("run-1")
    assert {m.sample_id for m in observed} == {"ab", "a b", "a  b", "a b "}
    assert len({m.metric_id for m in observed}) == 4
    assert {m.metric_id: m.sample_id.encode() for m in observed} == {
        m.metric_id: m.sample_id.encode() for m in metrics
    }
    assert state.qc_artifact_generation == state.artifact_generation


@pytest.mark.parametrize("sample_id", INVALID)
def test_repositories_reject_invalid_sample_labels_without_publication(
    store, sample_id
):
    service = service_for(store)
    artifacts, _metrics = candidates()
    with pytest.raises(ValueError):
        publish(service, artifacts, (metric_for(sample_id),))
    assert service.list_qc_metrics("run-1") == ()
    assert service.list_artifacts("run-1") == ()
