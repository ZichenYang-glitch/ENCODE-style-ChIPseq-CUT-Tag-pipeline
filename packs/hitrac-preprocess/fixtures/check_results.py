"""Display and check just the bundled synthetic example, outside the runner."""

import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GOLDEN = HERE / "golden"
PETS = {"hitrac_bedpe_all": "all_pets", "hitrac_bedpe_no_bg": "no_bg_pets"}
SUMMARY = "hitrac_summary"


class PetCountMismatch(ValueError):
    """The summary row disagrees with this token's independent files."""


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read_tsv(path):
    with path.open(encoding="ascii", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def match_rows(rows, counts, metrics):
    matched = {}
    for token, *values in rows:
        require(token in counts and token not in matched, "unknown or duplicate token")
        require(len(values) == 15, "expected 15 metrics")
        cells = dict(zip(metrics, values))
        for key, count in counts[token].items():
            if cells[key] != str(count):
                raise PetCountMismatch(f"{token}: {key} differs from BEDPE")
        for key, metric in metrics.items():
            require(cells[key] == metric[token], f"{token}: unexpected {key}")
        matched[token] = cells
    require(matched.keys() == counts.keys(), "missing summary row")
    return matched


def main(compiled):
    lock = json.loads((HERE.parent / "pack.lock.json").read_text())
    require(compiled["ok"] and compiled["lock"] == lock, "wrong compiled Pack")
    roles = compiled["result_contract"]["roles"]
    require(set(roles) == {*PETS, SUMMARY}, "unexpected output roles")

    (case,) = json.loads((HERE / "conformance.json").read_text())
    sheet = HERE / "samples.tsv"
    digest = hashlib.sha256(sheet.read_bytes()).hexdigest()
    require(digest == case["samplesheet_sha256"], "sample sheet differs from conformance")
    header, *pairs = read_tsv(sheet)
    require(header == ["sample", "fastq_1", "fastq_2"], "unexpected sample sheet")
    inputs = case["inputs"]
    samples = inputs["samples"]
    require([s["sample_id"] for s in samples] == ["A B", "A B "], "display ID changed")
    require([r[0] for r in pairs] == ["s000001", "s000002"], "token order changed")

    owners, counts = {}, {}
    files = {str(p.relative_to(GOLDEN)) for p in GOLDEN.rglob("*") if p.is_file()}
    summary = roles[SUMMARY]["glob"]
    require(roles[SUMMARY]["scope"] == "run" and summary in files, "missing run summary")
    files.remove(summary)
    for sample, (token, r1, r2) in zip(samples, pairs):
        require([r1, r2] == [sample["fastq_1"], sample["fastq_2"]], "wrong read pair")
        owners[token] = {**sample, "source_artifact_id": SUMMARY}
        counts[token] = {}
        for role, key in PETS.items():
            rule = roles[role]
            name = rule["glob"].replace("{sample}", token)
            require(rule["scope"] == "sample" and name in files, f"missing {role}.{token}")
            files.remove(name)
            owners[token][role] = name
            with gzip.open(GOLDEN / name, "rt", encoding="ascii") as stream:
                counts[token][key] = sum(1 for _ in stream)
    require(not files, "unexpected result files")

    with (HERE / "expected.tsv").open(encoding="ascii", newline="") as stream:
        metrics = {m["metric_key"]: m for m in csv.DictReader(stream, delimiter="\t")}
    header, *rows = read_tsv(GOLDEN / summary)
    columns = [m["column"] for m in metrics.values()]
    require(len(metrics) == 15 and header == [""] + columns, "unexpected summary header")
    mapped = f"total mapped PETs (mapq>={inputs['config']['mapq']})"
    require(metrics["all_pets"]["column"] == mapped, "MAPQ differs from configuration")
    for token, cells in match_rows(rows, counts, metrics).items():
        owners[token]["metrics"] = cells

    # Exchange just the indices. Both tokens are still present exactly once.
    first, second = rows
    swapped = [[second[0], *first[1:]], [first[0], *second[1:]]]
    try:
        match_rows(swapped, counts, metrics)
    except PetCountMismatch:
        pass
    else:
        raise ValueError("accepted swapped summary tokens")

    print(json.dumps({
        "synthetic": True,
        "config": inputs["config"],
        "summary": summary,
        "owners": owners,
        "checked_cells": len(rows) * len(metrics),
        "swapped_tokens": "rejected",
    }, indent=2))


if __name__ == "__main__":
    main(json.load(sys.stdin))
