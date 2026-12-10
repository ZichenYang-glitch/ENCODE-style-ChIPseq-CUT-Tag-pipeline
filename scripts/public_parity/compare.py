"""Compare scientific content from two independent workflow result directories."""

import csv
import hashlib
import json
import re
from decimal import Decimal, InvalidOperation


class Invalid(ValueError):
    """A path-free diagnostic suitable for the public report."""


def digest(rows):
    h = hashlib.sha256()
    for row in rows:
        h.update(json.dumps(row, ensure_ascii=False, separators=(",", ":")).encode())
        h.update(b"\n")
    return h.hexdigest()


def records(path):
    if not path.is_file():
        raise Invalid(f"missing {path.name}")
    with path.open(encoding="utf-8", newline="") as stream:
        for line in stream:
            if line.strip() and not line.startswith(("#", "track ", "browser ")):
                yield line


def table(path):
    rows = csv.DictReader(records(path), delimiter="\t", strict=True)
    fields = rows.fieldnames or []
    if not fields or len(set(fields)) != len(fields):
        raise Invalid(f"invalid header in {path.name}")
    data = {}
    for row in rows:
        key = row[fields[0]]
        if None in row or None in row.values() or not key or key in data:
            raise Invalid(f"invalid or duplicate row in {path.name}")
        data[key] = row
    if not data:
        raise Invalid(f"empty table in {path.name}")
    return fields, data


def peaks(path, chromosomes):
    intervals = []
    rows = []
    for line in records(path):
        fields = line.rstrip("\r\n").split("\t")
        try:
            chrom, start, stop = fields[0], int(fields[1]), int(fields[2])
        except (IndexError, ValueError):
            raise Invalid("invalid BED record") from None
        if start < 0 or stop <= start:
            raise Invalid("invalid BED interval")
        rows.append(fields)
        if chrom in chromosomes:
            intervals.append((chrom, start, stop))
    merged = []
    for chrom, start, stop in sorted(intervals):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(stop, merged[-1][2])
        else:
            merged.append([chrom, start, stop])
    return merged, {
        "primary_peak_count": len(intervals),
        "sha256": digest(sorted(rows)),
    }


def peak_metrics(a, b, chromosomes, limits):
    left, details_a = peaks(a, chromosomes)
    right, details_b = peaks(b, chromosomes)
    size_a, size_b = (
        sum(end - start for _, start, end in arm) for arm in (left, right)
    )
    i = j = intersection = 0
    while i < len(left) and j < len(right):
        chrom_a, start_a, end_a = left[i]
        chrom_b, start_b, end_b = right[j]
        if chrom_a == chrom_b:
            intersection += max(0, min(end_a, end_b) - max(start_a, start_b))
        if (chrom_a, end_a) <= (chrom_b, end_b):
            i += 1
        else:
            j += 1
    union = size_a + size_b - intersection
    coverage = [intersection / size if size else 0.0 for size in (size_a, size_b)]
    jaccard = intersection / union if union else 0.0
    return {
        "platform": {**details_a, "bp": size_a},
        "native": {**details_b, "bp": size_b},
        "intersection_bp": intersection,
        "union_bp": union,
        "jaccard": jaccard,
        "overlap_platform_to_native": coverage[0],
        "overlap_native_to_platform": coverage[1],
        "passed": bool(
            size_a
            and size_b
            and intersection >= Decimal(str(limits["jaccard_min"])) * union
            and all(
                intersection >= Decimal(str(limits["coverage_min"])) * size
                for size in (size_a, size_b)
            )
        ),
    }


def number(value):
    try:
        parsed = Decimal(value)
    except (TypeError, ValueError, InvalidOperation):
        raise Invalid("invalid numeric value") from None
    if not parsed.is_finite() or parsed < 0:
        raise Invalid("nonfinite or negative measurement")
    return parsed


def scalar(a, b, relative_limit, *, integer=False):
    a, b = number(a), number(b)
    if integer and any(x != x.to_integral_value() for x in (a, b)):
        raise Invalid("noninteger read count")
    difference = abs(a - b)
    return {
        "platform": str(a),
        "native": str(b),
        "platform_sha256": digest([[str(a)]]),
        "native_sha256": digest([[str(b)]]),
        "absolute_difference": str(difference),
        "relative_error": str(difference / b)
        if b
        else ("0" if not difference else None),
        "passed": difference <= b * Decimal(str(relative_limit)),
    }


def matrix(path, samples):
    fields, data = table(path)
    annotation = {"gene_name"} & set(fields)
    if fields[0] != "gene_id" or set(fields) != {"gene_id", *annotation, *samples}:
        raise Invalid("matrix sample or gene_id columns mismatch")
    values = {gene: [number(row[s]) for s in samples] for gene, row in data.items()}
    sha = digest(
        [
            [*sorted(fields)],
            *([row[k] for k in sorted(fields)] for _, row in sorted(data.items())),
        ]
    )
    return values, sha


def matrix_metrics(a, b, samples, limits):
    samples = sorted(set(samples))
    left, sha_a = matrix(a, samples)
    right, sha_b = matrix(b, samples)
    missing = left.keys() ^ right.keys()
    integral = all(v == v.to_integral_value() for row in right.values() for v in row)
    relative, absolute, near = (
        Decimal(str(limits[k]))
        for k in ("counts_relative_max", "counts_absolute_max", "near_zero_max")
    )
    failures = []
    failed = 0
    max_abs = max_rel = Decimal(0)
    for gene in sorted(left.keys() & right.keys()):
        for sample, x, y in zip(samples, left[gene], right[gene], strict=True):
            diff = abs(x - y)
            max_abs = max(max_abs, diff)
            if y:
                max_rel = max(max_rel, diff / y)
            ok = (
                x == y
                if integral
                else diff <= y * relative or (max(x, y) <= near and diff <= absolute)
            )
            if not ok:
                failed += 1
                if len(failures) < 10:
                    failures.append(
                        {
                            "gene_id": gene,
                            "sample": sample,
                            "platform": str(x),
                            "native": str(y),
                        }
                    )
    return {
        "platform": {"genes": len(left), "sha256": sha_a},
        "native": {"genes": len(right), "sha256": sha_b},
        "gene_set_symmetric_difference": len(missing),
        "samples": samples,
        "integer_matrix": integral,
        "max_absolute_error": str(max_abs),
        "max_relative_error_nonzero_native": str(max_rel),
        "failed_cells": failed,
        "examples": failures,
        "passed": not missing and not failed,
    }


def mapped(path):
    matches = [
        m
        for line in records(path)
        if (m := re.match(r"^(\d+) \+ (\d+) mapped \(", line))
    ]
    if len(matches) != 1:
        raise Invalid("missing or ambiguous mapped flagstat line")
    return str(sum(map(int, matches[0].groups())))


def selected_rows(paths, key):
    rows = []
    for path in paths:
        _, data = table(path)
        if key not in data:
            raise Invalid(f"missing expected sample in {path.name}")
        rows.append(data[key])
    return rows


def qc_metric(report, name, paths, sample, field, limit, *, integer=False):
    rows = selected_rows(paths, sample)
    if any(field not in row for row in rows):
        raise Invalid(f"missing QC column {field}")
    report[name] = scalar(*(row[field] for row in rows), limit, integer=integer)


def compare(case, roots, manifest, report):
    limits = manifest["thresholds"]

    def paths(name):
        return [root / name for root in roots]

    if case["workflow"] == "bulk-rnaseq":
        if (
            case["parameters"]["aligner"] != "star_salmon"
            or case["parameters"]["execution_mode"] != "standard-v1"
        ):
            raise Invalid("standard STAR+Salmon evidence required")
        samples = {row["sample"]: row["layout"].lower() for row in case["samples"]}
        report["gene_counts"] = matrix_metrics(
            *paths("star_salmon/salmon.merged.gene_counts.tsv"), samples, limits
        )
        for sample, layout in samples.items():
            fields = {
                "star": ["uniquely_mapped_percent"],
                "picard_dups": ["PERCENT_DUPLICATION"],
                "rseqc_infer_experiment": [
                    layout + "_sense",
                    layout + "_antisense",
                    "failed",
                ],
            }
            for module, columns in fields.items():
                for field in columns:
                    qc_metric(
                        report,
                        f"{sample}/{field}",
                        paths(
                            "multiqc/star_salmon/multiqc_report_data/multiqc_"
                            + module
                            + ".txt"
                        ),
                        sample,
                        field,
                        limits["multiqc_relative_max"],
                    )
        return
    experiment = case["experiments"][0]
    analysis = "analysis_filtered/"
    exp = analysis + f"experiments/{experiment}/"
    stages = {
        "pooled": exp
        + f"04_peaks/pooled/{experiment}_pooled_peaks/{experiment}_pooled_peaks.narrowPeak",
        **{
            "idr_" + stage: exp + f"06_idr/final/{stage}.narrowPeak"
            for stage in ("conservative", "optimal")
        },
    }
    for row in case["samples"]:
        sample = row["sample"]
        if row["role"] == "treatment":
            stages[sample + "/macs3_peak"] = (
                analysis + f"{sample}/04_peaks/{sample}/{sample}_peaks.narrowPeak"
            )
    for stage, filename in stages.items():
        report[stage] = peak_metrics(*paths(filename), manifest["chromosomes"], limits)
    for row in case["samples"]:
        sample = row["sample"]
        if row["role"] == "treatment":
            frip_paths = paths(analysis + f"{sample}/01_qc/{sample}.frip.tsv")
            for record in selected_rows(frip_paths, sample):
                if not (
                    0
                    <= number(record["reads_in_peaks"])
                    <= number(record["total_reads"])
                    and number(record["total_reads"]) > 0
                ):
                    raise Invalid("invalid FRiP read-record counts")
            for key in ("reads_in_peaks", "total_reads"):
                qc_metric(
                    report,
                    f"{sample}/{key}",
                    frip_paths,
                    sample,
                    key,
                    limits["frip_relative_max"],
                    integer=True,
                )
        counts = [mapped(p) for p in paths(f"{sample}/01_qc/{sample}.flagstat.txt")]
        report[sample + "/mapped_reads"] = scalar(*counts, 0, integer=True)
        for module, field in (
            ("bowtie2", "overall_alignment_rate"),
            ("picard_dups", "PERCENT_DUPLICATION"),
        ):
            qc_metric(
                report,
                f"{sample}/{field}",
                paths(
                    analysis + "multiqc/multiqc_report_data/multiqc_" + module + ".txt"
                ),
                sample,
                field,
                limits["multiqc_relative_max"],
            )
