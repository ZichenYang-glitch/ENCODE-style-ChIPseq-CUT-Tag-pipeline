#!/usr/bin/env python3
"""Project a formal QC summary into a private, sample-first MultiQC table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

# The workflow runs this script directly. Tests also import it as a module.
if __package__:
    from .qc_common import NA, SAMPLE_QC_V1_COLUMNS, SAMPLE_QC_V2_COLUMNS
else:
    from qc_common import NA, SAMPLE_QC_V1_COLUMNS, SAMPLE_QC_V2_COLUMNS


_COMMON_COLUMNS = ("sample", "assay", "target", "control_type", "total_reads", "frip")
V1_OVERVIEW_COLUMNS = _COMMON_COLUMNS + ("peak_count", "nrf")
V2_OVERVIEW_COLUMNS = _COMMON_COLUMNS + (
    "raw_peak_count",
    "delivered_peak_count",
    "nrf",
    "cross_correlation_status",
)
_V2_ONLY = set(SAMPLE_QC_V2_COLUMNS) - set(SAMPLE_QC_V1_COLUMNS)


def build_overview(input_path: str, output_path: str) -> int:
    """Write only the selected values. An empty summary has no overview."""
    out = Path(output_path)
    if out.exists() and out.samefile(input_path):
        raise ValueError("display output must differ from the project QC summary")

    with open(input_path, newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        if header == SAMPLE_QC_V2_COLUMNS:
            columns = V2_OVERVIEW_COLUMNS
        elif header == SAMPLE_QC_V1_COLUMNS:
            columns = V1_OVERVIEW_COLUMNS
        else:
            raise ValueError("project QC summary header is invalid")

        rows = []
        seen = set()
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(
                    f"project QC summary row {reader.line_num} width mismatch"
                )
            # aggregate_qc_summary pads every v2-only field of a legacy row
            # with NA, including schema_version. Never infer its final counts.
            if header == SAMPLE_QC_V2_COLUMNS and row["schema_version"] != "2":
                if any(row[key] != NA for key in _V2_ONLY):
                    raise ValueError(
                        f"unsupported schema_version at row {reader.line_num}"
                    )
            sample = row["sample"].strip()
            if not sample:
                raise ValueError(f"missing sample name at row {reader.line_num}")
            if sample in seen:
                raise ValueError(
                    f"duplicate sample {sample!r} at row {reader.line_num}"
                )
            seen.add(sample)
            row["sample"] = sample
            # MultiQC splits on tabs and unquotes strings before display.
            # Quoting target keeps labels such as 002 from becoming numbers.
            row["target"] = f'"{row["target"]}"'
            rows.append([row[key] for key in columns])

    if not rows:
        out.unlink(missing_ok=True)
        return 0

    # The rule supplies a unique temporary file and consumes it only on success.
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quotechar=None)
        writer.writerow(columns)
        writer.writerows(rows)
    return len(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Formal project_qc_summary.tsv")
    parser.add_argument("--output", required=True, help="Temporary display TSV")
    args = parser.parse_args()
    try:
        build_overview(args.input, args.output)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
