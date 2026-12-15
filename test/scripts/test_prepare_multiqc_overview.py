"""Unit tests for scripts/prepare_multiqc_overview.py."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path
import subprocess
import sys

import pytest

from encode_pipeline.qc.contract import SAMPLE_QC_V1_COLUMNS, SAMPLE_QC_V2_COLUMNS
from scripts.prepare_multiqc_overview import (
    V1_OVERVIEW_COLUMNS,
    V2_OVERVIEW_COLUMNS,
    build_overview,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "prepare_multiqc_overview.py"


def _write_summary(path: Path, columns: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n",
            restval="NA",
        )
        writer.writeheader()
        for row in rows:
            record = dict(row)
            if "schema_version" in columns and "schema_version" not in record:
                record["schema_version"] = "2"
            writer.writerow(record)


def test_v2_overview_preserves_sample_identity_zero_missing_untested_and_original(
    tmp_path: Path,
) -> None:
    src = tmp_path / "project_qc_summary.tsv"
    out = tmp_path / "display" / "project_qc_overview.tsv"
    _write_summary(
        src,
        SAMPLE_QC_V2_COLUMNS,
        [
            {
                "sample": "S1",
                "assay": "chipseq",
                "target": "H3K27ac",
                "control_type": "control_sample",
                "total_reads": "200",
                "frip": "0.250000",
                "raw_peak_count": "120",
                "delivered_peak_count": "115",
                "nrf": "0.850000",
                "cross_correlation_status": "ok",
            },
            {
                "sample": "2",
                "assay": "chipseq",
                "target": "CTCF",
                "control_type": "none",
                "total_reads": "100",
                "frip": "0.000000",
                "raw_peak_count": "5",
                "delivered_peak_count": "0",
                "nrf": "0.000000",
                "cross_correlation_status": "not_enabled",
            },
            {
                "sample": "S_missing",
                "assay": "cuttag",
                "target": "H3K27me3",
                "control_type": "none",
                "total_reads": "0",
                "frip": "NA",
                "raw_peak_count": "12",
                "delivered_peak_count": "NA",
                "nrf": "NA",
                "cross_correlation_status": "missing",
            },
            {
                "sample": "S_blank",
                "assay": "atac",
                "target": "ATAC",
                "control_type": "none",
                "total_reads": "50",
                "frip": "",
                "raw_peak_count": "3",
                "delivered_peak_count": "",
                "nrf": "",
                "cross_correlation_status": "",
            },
        ],
    )
    original_bytes = src.read_bytes()
    original_sha256 = hashlib.sha256(original_bytes).hexdigest()

    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--input", str(src), "--output", str(out)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert src.read_bytes() == original_bytes
    assert hashlib.sha256(src.read_bytes()).hexdigest() == original_sha256

    with out.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = tuple(next(reader))
        rows = [dict(zip(header, row, strict=True)) for row in reader]

    assert header == V2_OVERVIEW_COLUMNS
    assert header[0] == "sample"
    assert [row["sample"] for row in rows] == ["S1", "2", "S_missing", "S_blank"]

    by_sample = {row["sample"]: row for row in rows}
    assert by_sample["S1"] == {
        "sample": "S1",
        "assay": "chipseq",
        "target": "H3K27ac",
        "control_type": "control_sample",
        "total_reads": "200",
        "frip": "0.250000",
        "raw_peak_count": "120",
        "delivered_peak_count": "115",
        "nrf": "0.850000",
        "cross_correlation_status": "ok",
    }
    assert by_sample["2"] == {
        "sample": "2",
        "assay": "chipseq",
        "target": "CTCF",
        "control_type": "none",
        "total_reads": "100",
        "frip": "0.000000",
        "raw_peak_count": "5",
        "delivered_peak_count": "0",
        "nrf": "0.000000",
        "cross_correlation_status": "not_enabled",
    }
    # Pre-filter raw_peak_count=12 must never backfill missing delivered_peak_count.
    assert by_sample["S_missing"]["raw_peak_count"] == "12"
    assert by_sample["S_missing"]["delivered_peak_count"] == "NA"
    assert by_sample["S_missing"]["total_reads"] == "0"
    assert by_sample["S_missing"]["frip"] == "NA"
    assert by_sample["S_missing"]["cross_correlation_status"] == "missing"

    # Blank cells stay blank rather than becoming 0 or NA.
    assert by_sample["S_blank"]["frip"] == ""
    assert by_sample["S_blank"]["delivered_peak_count"] == ""
    assert by_sample["S_blank"]["nrf"] == ""
    assert by_sample["S_blank"]["cross_correlation_status"] == ""


def test_v1_overview_keeps_v1_columns_without_fabricating_v2_fields(
    tmp_path: Path,
) -> None:
    src = tmp_path / "project_qc_summary.tsv"
    out = tmp_path / "project_qc_overview.tsv"
    _write_summary(
        src,
        SAMPLE_QC_V1_COLUMNS,
        [
            {
                "sample": "2",
                "assay": "chipseq",
                "target": "H3K4me3",
                "control_type": "control_bam",
                "total_reads": "120",
                "frip": "0.100000",
                "peak_count": "7",
                "nrf": "0.900000",
            },
        ],
    )
    before = src.read_bytes()

    count = build_overview(str(src), str(out))
    assert count == 1
    assert src.read_bytes() == before

    with out.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = tuple(next(reader))
        rows = list(reader)
    assert header == V1_OVERVIEW_COLUMNS
    assert rows == [["2", "chipseq", "H3K4me3", "control_bam", "120", "0.100000", "7", "0.900000"]]


def test_header_only_summary_removes_stale_output_and_emits_nothing(
    tmp_path: Path,
) -> None:
    src = tmp_path / "project_qc_summary.tsv"
    out = tmp_path / "project_qc_overview.tsv"
    _write_summary(src, SAMPLE_QC_V2_COLUMNS, [])
    out.write_text("stale\n", encoding="utf-8")

    count = build_overview(str(src), str(out))
    assert count == 0
    assert not out.exists()


@pytest.mark.parametrize(
    "case,rows,columns,expected_error",
    [
        (
            "duplicate_sample",
            [{"sample": "2"}, {"sample": "2"}],
            SAMPLE_QC_V2_COLUMNS,
            "duplicate sample",
        ),
        (
            "unsupported_version",
            [{"schema_version": "3", "sample": "S1"}],
            SAMPLE_QC_V2_COLUMNS,
            "unsupported schema_version",
        ),
        (
            "empty_sample",
            [{"sample": "  "}],
            SAMPLE_QC_V2_COLUMNS,
            "missing sample name",
        ),
        (
            "unknown_header",
            [{"sample": "S1"}],
            ("sample", "unexpected_col"),
            "header is invalid",
        ),
    ],
)
def test_invalid_project_summary_fails_loudly(
    tmp_path: Path,
    case: str,
    rows: list[dict[str, str]],
    columns: tuple[str, ...],
    expected_error: str,
) -> None:
    src = tmp_path / f"{case}.tsv"
    out = tmp_path / f"{case}.out.tsv"
    _write_summary(src, columns, rows)

    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--input", str(src), "--output", str(out)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 1
    assert expected_error in result.stderr
    assert not out.exists()
