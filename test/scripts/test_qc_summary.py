"""Producer contracts for versioned per-sample and aggregate QC summaries."""

from __future__ import annotations

import csv
from decimal import Decimal
import json
from pathlib import Path
import sys

import pytest

from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
from encode_pipeline.adapters.encode_qc import (
    _QC_V2_HEADER as ADAPTER_QC_V2_HEADER,
)
from encode_pipeline.platform.adapters import (
    QcSourceArtifact,
    QcSourceDocument,
    WorkflowInputs,
)
from encode_pipeline.qc.contract import (
    CROSS_CORRELATION_QC_V1_COLUMNS,
    FRAGMENT_QC_V1_COLUMNS,
    MITO_QC_V2_COLUMNS,
    MNASE_QC_V2_COLUMNS,
    SAMPLE_QC_V1_COLUMNS,
    SAMPLE_QC_V2_COLUMNS,
)
from scripts import aggregate_qc_summary, assemble_qc_summary


PEAK_HEADER = ("sample", "peak_mode", "peaks", "blacklist_filtered_peaks")
FRIP_HEADER = ("sample", "total_reads", "reads_in_peaks", "frip", "bam", "peaks")
ANALYSIS_BAM = "results/S1/02_align/S1.analysis.bam"
PRIMARY_PEAKS = "results/S1/04_peaks/S1/S1_peaks.narrowPeak"
FILTERED_PEAKS = "results/S1/04_peaks/S1.blacklist_filtered.narrowPeak"
LIBRARY_HEADER = (
    "sample",
    "metrics_source",
    "unpaired_reads_examined",
    "read_pairs_examined",
    "secondary_or_supplementary_reads",
    "unmapped_reads",
    "unpaired_read_duplicates",
    "read_pair_duplicates",
    "read_pair_optical_duplicates",
    "percent_duplication",
    "estimated_library_size",
    "total_reads_examined",
    "duplicate_reads_estimate",
)
NRF_HEADER = (
    "sample",
    "total_fragments",
    "distinct_fragments",
    "one_read_fragments",
    "two_read_fragments",
    "nrf",
    "pbc1",
    "pbc2",
)


def _write_tsv(path: Path, header, rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
            quotechar=None if header == FRIP_HEADER else '"',
        )
        writer.writerow(header)
        writer.writerows(rows)


def _frip_row(
    total=100,
    hits=25,
    ratio="0.250000",
    *,
    sample="S1",
    bam=ANALYSIS_BAM,
    peaks=FILTERED_PEAKS,
):
    return (sample, total, hits, ratio, bam, peaks)


def _policy(
    *,
    sample="S1",
    assay="chipseq",
    blacklist_mode="analysis",
    blacklist_applied=True,
    organelle_status="ok",
    duplicate="exclude",
    max_insert=2000,
    kept_alignments=100,
) -> dict:
    return {
        "schema_version": 1,
        "scientific_policy_revision": 5,
        "sample": sample,
        "assay": assay,
        "profile": "legacy",
        "resolved_duplicate_analysis": duplicate,
        "resolved_max_insert": max_insert,
        "organelle_mode": "report",
        "organelle_status": organelle_status,
        "matched_organelle_contigs": ["chrM"] if organelle_status == "ok" else [],
        "blacklist_mode": blacklist_mode,
        "blacklist_applied": blacklist_applied,
        "input_stages": {
            "fragment_size": "analysis_bam",
            "mnase_classification": "not_applicable",
            "duplicate_metrics": "pre_duplicate_markdup_bam",
            "nrf_pbc": "pre_duplicate_mapq_bam",
            "organelle": "pre_duplicate_mapq_bam",
            "blacklist": (
                "final_bam_to_analysis_bam" if blacklist_applied else "not_applicable"
            ),
            "peaks": "analysis_bam",
        },
        "stage_counts": {
            "analysis_input_alignments": 120,
            "analysis_kept_alignments": kept_alignments,
            "analysis_valid_templates": 45,
            "analysis_invalid_templates": 5,
            "upstream_dropped_templates": 10,
            "upstream_dropped_alignments": 20,
            "blacklist_dropped_templates": 2,
            "blacklist_dropped_alignments": 4,
            "organelle_reads": 3 if organelle_status == "ok" else None,
            "organelle_total_mapped_reads": 100,
        },
        "reference_summary": {
            "genome": "hs",
            "organelle_chroms_explicit": False,
        },
        "qc_schema_versions": {
            "sample": "2",
            "mnase": "2",
            "fragment": "2",
            "mito": "2",
        },
    }


def _write_policy(path: Path, **overrides) -> None:
    path.write_text(
        json.dumps(_policy(**overrides), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _write_mito(path: Path, *, status="ok") -> None:
    row = {
        "schema_version": "2",
        "sample": "S1",
        "organelle_reads": "3" if status == "ok" else "NA",
        "total_mapped_reads": "100",
        "fraction": "0.030000" if status == "ok" else "NA",
        "mode": "report",
        "status": status,
        "input_stage": "pre_duplicate_mapq_bam",
        "matched_contigs": "chrM" if status == "ok" else "NA",
        "organelle_chroms_explicit": "false",
    }
    _write_tsv(
        path, MITO_QC_V2_COLUMNS, [[row[column] for column in MITO_QC_V2_COLUMNS]]
    )


def _write_fragment_qc(path: Path) -> None:
    columns = (
        "schema_version",
        "sample",
        "layout",
        "fragment_count",
        "fragment_mean",
        "fragment_median",
        "fragment_mode",
        "fragment_min",
        "fragment_max",
        "fraction_lt_150",
        "fraction_150_300",
        "fraction_300_500",
        "fraction_ge_500",
        "fraction_lt_120",
        "status",
        "input_stage",
        "duplicate_analysis",
        "blacklist_applied",
        "templates_total",
        "templates_valid",
        "templates_invalid",
        "invalid_tlen_zero",
        "invalid_orphan",
        "invalid_cross_contig",
        "invalid_inconsistent",
        "alignments_total",
        "upstream_dropped_templates",
        "upstream_dropped_alignments",
        "upstream_alignments_total",
        "upstream_alignments_kept",
    )
    row = {
        "schema_version": "2",
        "sample": "S1",
        "layout": "PE",
        "fragment_count": "45",
        "status": "ok",
        "input_stage": "analysis_bam",
        "duplicate_analysis": "exclude",
        "blacklist_applied": "true",
        "templates_total": "50",
        "templates_valid": "45",
        "templates_invalid": "5",
        "invalid_tlen_zero": "1",
        "invalid_orphan": "2",
        "invalid_cross_contig": "1",
        "invalid_inconsistent": "1",
        "alignments_total": "100",
        "upstream_dropped_templates": "10",
        "upstream_dropped_alignments": "20",
        "upstream_alignments_total": "120",
        "upstream_alignments_kept": "100",
    }
    _write_tsv(path, columns, [[row.get(column, "NA") for column in columns]])


@pytest.fixture
def component_files(tmp_path):
    paths = {
        "peak_counts": tmp_path / "peak_counts.tsv",
        "frip": tmp_path / "frip.tsv",
        "library_complexity": tmp_path / "library_complexity.tsv",
        "nrf_pbc": tmp_path / "nrf_pbc.tsv",
        "mito": tmp_path / "mito.tsv",
        "policy": tmp_path / "analysis_policy.json",
        "fragment": tmp_path / "fragment.tsv",
    }
    _write_tsv(paths["peak_counts"], PEAK_HEADER, [["S1", "narrow", "15000", "12000"]])
    _write_tsv(paths["frip"], FRIP_HEADER, [_frip_row()])
    _write_tsv(
        paths["library_complexity"],
        LIBRARY_HEADER,
        [
            [
                "S1",
                "picard_markduplicates",
                "1000",
                "4500000",
                "50000",
                "200000",
                "50000",
                "400000",
                "5000",
                "0.100000",
                "8500000",
                "9001000",
                "450000",
            ]
        ],
    )
    _write_tsv(
        paths["nrf_pbc"],
        NRF_HEADER,
        [
            [
                "S1",
                "9000000",
                "7500000",
                "6000000",
                "1500000",
                "0.833333",
                "0.800000",
                "4.000000",
            ]
        ],
    )
    _write_mito(paths["mito"])
    _write_policy(paths["policy"])
    _write_fragment_qc(paths["fragment"])
    return paths


def _invoke(monkeypatch, program: str, main, args: list[str]) -> None:
    monkeypatch.setattr(sys, "argv", [program, *args])
    main()


def _assemble(
    tmp_path: Path,
    monkeypatch,
    component_files,
    *,
    has_blacklist: str = "yes",
    analysis_bam: str = ANALYSIS_BAM,
    peaks_file: str = FILTERED_PEAKS,
    input_overrides: dict[str, Path] | None = None,
    include_fragment: bool = True,
    cross_correlation_detail: Path | None = None,
) -> Path:
    inputs = {**component_files, **(input_overrides or {})}
    output = tmp_path / "qc_summary.tsv"
    args = [
        "--sample",
        "S1",
        "--assay",
        "chipseq",
        "--target",
        "CTCF",
        "--genome",
        "hs",
        "--layout",
        "PE",
        "--peak-mode",
        "narrow",
        "--use-control",
        "False",
        "--control-type",
        "none",
        "--final-bam",
        "results/S1/02_align/S1.final.bam",
        "--analysis-bam",
        analysis_bam,
        "--peaks-file",
        peaks_file,
        "--has-blacklist",
        has_blacklist,
        "--blacklist",
        "/opt/genomes/blacklist.bed",
        "--bl-bam",
        "results/S1/02_align/S1.blacklist_filtered.bam",
        "--bl-peaks",
        FILTERED_PEAKS,
        "--peak-counts",
        str(inputs["peak_counts"]),
        "--frip",
        str(inputs["frip"]),
        "--library-complexity",
        str(inputs["library_complexity"]),
        "--nrf-pbc",
        str(inputs["nrf_pbc"]),
        "--mito-tsv",
        str(inputs["mito"]),
        "--analysis-policy",
        str(inputs["policy"]),
        "--fragment-qc",
        str(inputs["fragment"]) if include_fragment else "",
        "--output",
        str(output),
    ]
    if cross_correlation_detail is not None:
        args.extend(
            [
                "--cross-correlation-enabled",
                "true",
                "--cross-correlation-detail",
                str(cross_correlation_detail),
            ]
        )
    _invoke(monkeypatch, "assemble_qc_summary.py", assemble_qc_summary.main, args)
    return output


def _read_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def test_complete_inputs_write_locked_v2_contract_with_v1_prefix(
    tmp_path,
    monkeypatch,
    component_files,
):
    output = _assemble(tmp_path, monkeypatch, component_files)
    header, rows = _read_rows(output)

    assert tuple(assemble_qc_summary._QC_SUMMARY_COLUMNS) == ADAPTER_QC_V2_HEADER
    assert header == list(SAMPLE_QC_V2_COLUMNS)
    assert tuple(header[1 : 1 + len(SAMPLE_QC_V1_COLUMNS)]) == SAMPLE_QC_V1_COLUMNS
    assert len(header) == 64
    assert len(rows) == 1
    row = rows[0]
    assert row["schema_version"] == "2"
    assert row["final_bam"] == "results/S1/02_align/S1.final.bam"
    assert row["analysis_bam"] == "results/S1/02_align/S1.analysis.bam"
    assert row["peaks"] == FILTERED_PEAKS
    assert (row["total_reads"], row["reads_in_peaks"], row["frip"]) == (
        "100",
        "25",
        "0.250000",
    )
    assert row["analysis_valid_fragments"] == "45"
    assert row["analysis_invalid_templates"] == "5"
    assert row["raw_peak_count"] == "15000"
    assert row["delivered_peak_count"] == "12000"
    assert row["organelle_reads"] == "3"
    assert row["organelle_total_mapped_reads"] == "100"
    assert row["organelle_fraction"] == "0.030000"
    assert row["duplicate_analysis"] == "exclude"
    assert row["resolved_max_insert"] == "2000"
    assert row["blacklist_applied"] == "true"
    assert row["cross_correlation_status"] == "not_enabled"
    assert row["scientific_policy_revision"] == "5"
    assert b"\r\n" not in output.read_bytes()


@pytest.mark.parametrize(
    ("nsc", "rsc", "status"),
    [
        ("NA", "NA", "missing_values"),
        ("1.25", "NA", "missing_values"),
        ("NA", "-0.5", "missing_values"),
        ("1.25", "-0.5", "reported"),
    ],
)
def test_historical_cross_correlation_summary_is_readable(
    tmp_path, monkeypatch, component_files, nsc, rsc, status
):
    detail = tmp_path / "S1.cross_correlation_qc.tsv"
    _write_tsv(
        detail,
        CROSS_CORRELATION_QC_V1_COLUMNS,
        [["S1", "S1.cc.qc", "NA", "NA", nsc, rsc, "NA"]],
    )
    output = _assemble(
        tmp_path, monkeypatch, component_files, cross_correlation_detail=detail
    )
    _, (row,) = _read_rows(output)
    source = QcSourceArtifact(
        artifact_id="summary",
        output_type="qc_summary",
        relative_path="results/S1/01_qc/S1.qc_summary.tsv",
        metadata={"scope": "sample", "sample_id": "S1", "assay": "chipseq"},
    )
    result = EncodeStyleWorkflowAdapter().extract_qc_metrics(
        WorkflowInputs(config={}),
        (QcSourceDocument(source=source, content=output.read_bytes()),),
    )
    assert result.is_success, (row["cross_correlation_status"], result.issues)
    assert row["cross_correlation_status"] == status
    assert (row["cross_correlation_nsc"], row["cross_correlation_rsc"]) == (nsc, rsc)
    metrics = {m.metric_key: m.value for m in result.value}
    assert metrics["peaks.frip"] == Decimal("0.25")
    assert metrics["sequencing.total_reads"] == 100
    for key, value in (("cross_correlation.nsc", nsc), ("cross_correlation.rsc", rsc)):
        if value == "NA":
            assert key not in metrics
        else:
            assert metrics[key] == Decimal(value)


def test_missing_fragment_component_uses_policy_general_counts(
    tmp_path,
    monkeypatch,
    component_files,
):
    output = _assemble(
        tmp_path,
        monkeypatch,
        component_files,
        include_fragment=False,
    )
    _, rows = _read_rows(output)

    assert len(rows) == 1
    row = rows[0]
    assert row["analysis_valid_fragments"] == "45"
    assert row["analysis_invalid_templates"] == "5"
    for column in (
        "analysis_tlen_zero_templates",
        "analysis_orphan_templates",
        "analysis_cross_contig_templates",
        "analysis_inconsistent_templates",
        "analysis_upstream_dropped_templates",
        "analysis_upstream_dropped_alignments",
    ):
        assert row[column] == "NA"


def test_missing_fragment_component_without_general_counts_stays_na(
    tmp_path,
    monkeypatch,
    component_files,
):
    policy = _policy()
    policy["stage_counts"]["analysis_valid_templates"] = None
    policy["stage_counts"]["analysis_invalid_templates"] = None
    component_files["policy"].write_text(
        json.dumps(policy, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    output = _assemble(
        tmp_path,
        monkeypatch,
        component_files,
        include_fragment=False,
    )
    _, rows = _read_rows(output)

    assert len(rows) == 1
    assert rows[0]["analysis_valid_fragments"] == "NA"
    assert rows[0]["analysis_invalid_templates"] == "NA"


def test_v1_fragment_component_sets_only_the_fragment_count(
    tmp_path,
    monkeypatch,
    component_files,
):
    row = {column: "NA" for column in FRAGMENT_QC_V1_COLUMNS}
    row.update(
        {
            "sample": "S1",
            "layout": "PE",
            "fragment_count": "45",
            "status": "ok",
        }
    )
    _write_tsv(
        component_files["fragment"],
        FRAGMENT_QC_V1_COLUMNS,
        [[row.get(column, "NA") for column in FRAGMENT_QC_V1_COLUMNS]],
    )

    output = _assemble(tmp_path, monkeypatch, component_files)
    _, rows = _read_rows(output)

    assert len(rows) == 1
    row = rows[0]
    assert row["analysis_valid_fragments"] == "45"
    for column in (
        "analysis_invalid_templates",
        "analysis_tlen_zero_templates",
        "analysis_orphan_templates",
        "analysis_cross_contig_templates",
        "analysis_inconsistent_templates",
        "analysis_upstream_dropped_templates",
        "analysis_upstream_dropped_alignments",
    ):
        assert row[column] == "NA"


def test_no_blacklist_forces_all_blacklist_fields_to_na(
    tmp_path,
    monkeypatch,
    component_files,
):
    _write_policy(
        component_files["policy"],
        blacklist_mode="off",
        blacklist_applied=False,
    )
    _write_tsv(component_files["frip"], FRIP_HEADER, [_frip_row(peaks=PRIMARY_PEAKS)])
    output = _assemble(
        tmp_path,
        monkeypatch,
        component_files,
        has_blacklist="no",
        peaks_file=PRIMARY_PEAKS,
    )
    _, rows = _read_rows(output)

    assert {
        column: rows[0][column]
        for column in (
            "blacklist",
            "blacklist_filtered_bam",
            "blacklist_filtered_peaks",
            "blacklist_filtered_peak_count",
        )
    } == {
        "blacklist": "NA",
        "blacklist_filtered_bam": "NA",
        "blacklist_filtered_peaks": "NA",
        "blacklist_filtered_peak_count": "NA",
    }
    assert rows[0]["delivered_peak_count"] == "15000"
    assert rows[0]["blacklist_applied"] == "false"


def test_fallback_library_complexity_preserves_na_values(
    tmp_path,
    monkeypatch,
    component_files,
):
    _write_tsv(
        component_files["library_complexity"],
        LIBRARY_HEADER,
        [["S1", "fallback", *(["NA"] * 11)]],
    )
    output = _assemble(tmp_path, monkeypatch, component_files)
    _, rows = _read_rows(output)

    assert rows[0]["metrics_source"] == "fallback"
    assert rows[0]["unpaired_reads_examined"] == "NA"
    assert rows[0]["estimated_library_size"] == "NA"


@pytest.mark.parametrize(("total", "ratio"), [(0, "NA"), (2, "0.000000")])
def test_zero_peaks_preserve_zero_hits_and_distinguish_undefined_frip(
    tmp_path,
    monkeypatch,
    component_files,
    total,
    ratio,
):
    _write_policy(
        component_files["policy"],
        blacklist_mode="off",
        blacklist_applied=False,
        kept_alignments=total,
    )
    _write_tsv(
        component_files["peak_counts"], PEAK_HEADER, [["S1", "narrow", "0", "NA"]]
    )
    _write_tsv(
        component_files["frip"],
        FRIP_HEADER,
        [_frip_row(total, 0, ratio, peaks=PRIMARY_PEAKS)],
    )
    output = _assemble(
        tmp_path,
        monkeypatch,
        component_files,
        has_blacklist="no",
        peaks_file=PRIMARY_PEAKS,
        include_fragment=False,
    )
    _, rows = _read_rows(output)

    assert rows[0]["peak_count"] == "0"
    assert rows[0]["total_reads"] == str(total)
    assert rows[0]["reads_in_peaks"] == "0"
    assert rows[0]["frip"] == ratio


@pytest.mark.parametrize(
    ("bam_root", "peaks_root", "mismatch"),
    [
        ('"results"', '"results"', None),
        ("results", "results", "bam"),
        ("results", '"results"', "bam"),
        ('"results"', "results", "peaks"),
    ],
)
def test_frip_preserves_literal_quotes_in_source_paths(
    tmp_path, monkeypatch, component_files, capsys, bam_root, peaks_root, mismatch
):
    bam = "analysis_filtered/S1/02_align/S1.analysis.bam"
    peaks = (
        "analysis_filtered/S1/04_peaks/S1_blacklist_filtered/"
        "S1_peaks.blacklist_filtered.narrowPeak"
    )
    # Raw calc_frip output. The two quotes belong to the directory name.
    component_files["frip"].write_text(
        "\t".join(FRIP_HEADER)
        + f'\nS1\t100\t90\t0.900000\t"results"/{bam}\t"results"/{peaks}\n',
        encoding="utf-8",
    )
    sources = {
        "analysis_bam": f"{bam_root}/{bam}",
        "peaks_file": f"{peaks_root}/{peaks}",
    }
    if mismatch:
        with pytest.raises(SystemExit) as raised:
            _assemble(tmp_path, monkeypatch, component_files, **sources)
        assert raised.value.code == 1
        assert f"{mismatch} does not match" in capsys.readouterr().err
        assert not (tmp_path / "qc_summary.tsv").exists()
        return

    output = _assemble(tmp_path, monkeypatch, component_files, **sources)
    _, (row,) = _read_rows(output)
    assert row["analysis_bam"] == sources["analysis_bam"]
    assert row["peaks"] == sources["peaks_file"]
    assert row["frip"] == "0.900000"


def test_frip_uses_primary_peaks_in_copies_mode_with_unknown_policy_count(
    tmp_path, monkeypatch, component_files
):
    _write_policy(
        component_files["policy"],
        blacklist_mode="copies",
        blacklist_applied=False,
        kept_alignments=None,
    )
    _write_tsv(
        component_files["frip"],
        FRIP_HEADER,
        [_frip_row(3, 2, "0.666667", peaks=PRIMARY_PEAKS)],
    )
    output = _assemble(tmp_path, monkeypatch, component_files, peaks_file=PRIMARY_PEAKS)
    _, (row,) = _read_rows(output)
    assert row["peaks"] == PRIMARY_PEAKS
    assert row["frip"] == "0.666667"


@pytest.mark.parametrize(
    ("rows", "reason"),
    [
        ([], "exactly one row"),
        ([_frip_row(sample="S2"), _frip_row()], "exactly one row"),
        ([_frip_row(), _frip_row()], "exactly one row"),
        ([_frip_row()[:-1]], "row width"),
        ([_frip_row() + ("extra",)], "row width"),
        ([_frip_row(100, 90, "0.900000", sample="S2")], "sample"),
        ([_frip_row(bam="results/S1/02_align/S1.final.bam")], "bam"),
        ([_frip_row(peaks=PRIMARY_PEAKS)], "peaks"),
        ([_frip_row(total="NA")], "total_reads"),
        ([_frip_row(total='"100"')], "total_reads"),
        ([_frip_row(hits=-1)], "reads_in_peaks"),
        ([_frip_row(hits="2.5")], "reads_in_peaks"),
        ([_frip_row(100, 101, "1.010000")], "exceeds"),
        ([_frip_row(80, 20, "0.250000")], "analysis_kept_alignments"),
        ([_frip_row(100, 50, "0.900000")], "frip does not match"),
        ([_frip_row(100, 0, "NA")], "frip does not match"),
    ],
)
def test_invalid_frip_stops_before_writing_summary(
    tmp_path, monkeypatch, component_files, capsys, rows, reason
):
    _write_tsv(component_files["frip"], FRIP_HEADER, rows)
    with pytest.raises(SystemExit) as raised:
        _assemble(tmp_path, monkeypatch, component_files)
    assert raised.value.code == 1
    error = capsys.readouterr().err
    assert "FRiP" in error and reason in error
    assert not (tmp_path / "qc_summary.tsv").exists()


def test_mito_status_na_is_not_zero(
    tmp_path,
    monkeypatch,
    component_files,
):
    _write_mito(component_files["mito"], status="no_mapped_reads")
    _write_policy(component_files["policy"], organelle_status="no_mapped_reads")
    output = _assemble(tmp_path, monkeypatch, component_files)
    _, rows = _read_rows(output)

    assert rows[0]["organelle_status"] == "no_mapped_reads"
    assert rows[0]["organelle_reads"] == "NA"
    assert rows[0]["organelle_fraction"] == "NA"


def test_missing_component_file_fails_with_clear_error(
    tmp_path,
    monkeypatch,
    component_files,
    capsys,
):
    missing = tmp_path / "missing-frip.tsv"

    with pytest.raises(SystemExit) as raised:
        _assemble(
            tmp_path,
            monkeypatch,
            component_files,
            input_overrides={"frip": missing},
        )

    assert raised.value.code == 1
    assert f"QC source is missing: {missing}" in capsys.readouterr().err


def test_aggregate_without_inputs_writes_header_only_lf_file(tmp_path, monkeypatch):
    output = tmp_path / "aggregate.tsv"
    _invoke(
        monkeypatch,
        "aggregate_qc_summary.py",
        aggregate_qc_summary.main,
        ["--output", str(output)],
    )

    header, rows = _read_rows(output)
    assert header == list(SAMPLE_QC_V2_COLUMNS)
    assert rows == []
    assert b"\r\n" not in output.read_bytes()


def test_aggregate_preserves_all_v1_inputs_as_v1(tmp_path, monkeypatch):
    source = tmp_path / "v1.tsv"
    output = tmp_path / "aggregate.tsv"
    values = {column: "NA" for column in SAMPLE_QC_V1_COLUMNS}
    values["sample"] = "S1"
    _write_tsv(
        source, SAMPLE_QC_V1_COLUMNS, [[values[c] for c in SAMPLE_QC_V1_COLUMNS]]
    )

    _invoke(
        monkeypatch,
        "aggregate_qc_summary.py",
        aggregate_qc_summary.main,
        ["--output", str(output), str(source)],
    )

    header, rows = _read_rows(output)
    assert header == list(SAMPLE_QC_V1_COLUMNS)
    assert rows[0]["sample"] == "S1"


def test_aggregate_mixed_versions_pads_v1_rows_to_v2(
    tmp_path, monkeypatch, component_files
):
    v1 = tmp_path / "v1.tsv"
    v2 = _assemble(tmp_path, monkeypatch, component_files)
    output = tmp_path / "aggregate.tsv"
    v1_values = {column: "NA" for column in SAMPLE_QC_V1_COLUMNS}
    v1_values.update(sample="S2", total_reads="123")
    _write_tsv(v1, SAMPLE_QC_V1_COLUMNS, [[v1_values[c] for c in SAMPLE_QC_V1_COLUMNS]])
    _invoke(
        monkeypatch,
        "aggregate_qc_summary.py",
        aggregate_qc_summary.main,
        ["--output", str(output), str(v1), str(v2)],
    )

    header, rows = _read_rows(output)
    assert header == list(SAMPLE_QC_V2_COLUMNS)
    assert [row["sample"] for row in rows] == ["S2", "S1"]
    assert rows[0]["schema_version"] == "NA"
    assert rows[0]["total_reads"] == "123"
    assert rows[0]["cross_correlation_status"] == "NA"
    assert rows[1]["schema_version"] == "2"
    assert rows[1]["frip"] == "0.250000"


def test_aggregate_rejects_mismatched_header(tmp_path, monkeypatch, capsys):
    bad = tmp_path / "bad.tsv"
    output = tmp_path / "aggregate.tsv"
    _write_tsv(bad, ["wrong", "header"], [["x", "y"]])

    with pytest.raises(SystemExit) as raised:
        _invoke(
            monkeypatch,
            "aggregate_qc_summary.py",
            aggregate_qc_summary.main,
            ["--output", str(output), str(bad)],
        )

    assert raised.value.code == 1
    assert "header mismatch" in capsys.readouterr().err.lower()


def test_aggregate_concatenates_inputs_in_order_without_duplicate_headers(
    tmp_path,
    monkeypatch,
):
    first = tmp_path / "first.tsv"
    second = tmp_path / "second.tsv"
    output = tmp_path / "aggregate.tsv"
    for path, sample in ((first, "S1"), (second, "S2")):
        empty_values = {column: "NA" for column in ADAPTER_QC_V2_HEADER}
        empty_values.update({"schema_version": "2", "sample": sample})
        _write_tsv(
            path,
            ADAPTER_QC_V2_HEADER,
            [[empty_values[column] for column in ADAPTER_QC_V2_HEADER]],
        )

    _invoke(
        monkeypatch,
        "aggregate_qc_summary.py",
        aggregate_qc_summary.main,
        ["--output", str(output), str(first), str(second)],
    )

    header, rows = _read_rows(output)
    assert header == list(ADAPTER_QC_V2_HEADER)
    assert [row["sample"] for row in rows] == ["S1", "S2"]
    assert output.read_text(encoding="utf-8").count("sample\tassay\t") == 1


def test_mnase_v2_header_preserves_v1_prefix_and_adds_union_fields():
    from encode_pipeline.qc.contract import MNASE_QC_V1_COLUMNS

    assert tuple(MNASE_QC_V2_COLUMNS[:1]) == ("schema_version",)
    assert MNASE_QC_V2_COLUMNS[1 : 1 + len(MNASE_QC_V1_COLUMNS)] == MNASE_QC_V1_COLUMNS
    assert "analysis_unclassified_templates" in MNASE_QC_V2_COLUMNS
    assert "analysis_fraction_classified" in MNASE_QC_V2_COLUMNS
    assert "window_overlap" in MNASE_QC_V2_COLUMNS
