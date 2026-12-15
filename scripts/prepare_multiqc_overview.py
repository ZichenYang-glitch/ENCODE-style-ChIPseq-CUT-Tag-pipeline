#!/usr/bin/env python3
"""Build a display-only, sample-first compact TSV for MultiQC from project_qc_summary.tsv.

MultiQC 1.35 keys custom table rows by column one. Formal v2 project QC
summaries start with ``schema_version``, so feeding them directly would collapse
all rows onto sample ``2``. This helper reads the formal summary strictly
read-only, leaves it untouched, and writes a compact display-only TSV keyed by
``sample`` using existing columns without recomputing values or inferring
delivered peak status from pre-filter metrics.
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import sys
import tempfile

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from qc_common import SAMPLE_QC_V1_COLUMNS, SAMPLE_QC_V2_COLUMNS  # noqa: E402

V2_OVERVIEW_COLUMNS = (
    "sample",
    "assay",
    "target",
    "control_type",
    "total_reads",
    "frip",
    "raw_peak_count",
    "delivered_peak_count",
    "nrf",
    "cross_correlation_status",
)

V1_OVERVIEW_COLUMNS = (
    "sample",
    "assay",
    "target",
    "control_type",
    "total_reads",
    "frip",
    "peak_count",
    "nrf",
)


def _read_project_summary(filepath: str) -> tuple[str, list[dict[str, str]]]:
    if not os.path.isfile(filepath):
        raise ValueError(f"project QC summary not found: {filepath}")
    with open(filepath, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = tuple(next(reader))
        except StopIteration as exc:
            raise ValueError(f"project QC summary is empty: {filepath}") from exc
        if len(set(header)) != len(header):
            raise ValueError(f"project QC summary has duplicate columns: {filepath}")
        if header == SAMPLE_QC_V2_COLUMNS:
            version = "2"
        elif header == SAMPLE_QC_V1_COLUMNS:
            version = "1"
        else:
            raise ValueError(f"project QC summary header is invalid: {filepath}")

        rows: list[dict[str, str]] = []
        seen_samples: set[str] = set()
        for row_index, raw_row in enumerate(reader, start=2):
            if not raw_row:
                continue
            if len(raw_row) != len(header):
                raise ValueError(
                    f"project QC summary row {row_index} width mismatch: {filepath}"
                )
            parsed = dict(zip(header, raw_row, strict=True))
            if version == "2" and parsed.get("schema_version") != "2":
                raise ValueError(
                    f"unsupported schema_version at row {row_index} in {filepath}"
                )
            sample = parsed.get("sample", "").strip()
            if not sample:
                raise ValueError(f"missing sample name at row {row_index} in {filepath}")
            if sample in seen_samples:
                raise ValueError(
                    f"duplicate sample {sample!r} at row {row_index} in {filepath}"
                )
            seen_samples.add(sample)
            parsed["sample"] = sample
            rows.append(parsed)
    return version, rows


def build_overview(input_path: str, output_path: str) -> int:
    """Write the compact sample-first display TSV and return the number of rows."""
    version, rows = _read_project_summary(input_path)
    out = Path(output_path)
    if not rows:
        if out.exists():
            out.unlink()
        return 0

    columns = V2_OVERVIEW_COLUMNS if version == "2" else V1_OVERVIEW_COLUMNS
    out.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".overview.", suffix=".tsv", dir=out.parent)
    try:
        with os.fdopen(fd, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=columns,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            writer.writeheader()
            for row in rows:
                writer.writerow({col: row[col] for col in columns})
        os.replace(tmp_name, out)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise
    return len(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Formal project_qc_summary.tsv")
    parser.add_argument(
        "--output", required=True, help="Display-only sample-first overview TSV"
    )
    args = parser.parse_args(argv)
    try:
        build_overview(args.input, args.output)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
