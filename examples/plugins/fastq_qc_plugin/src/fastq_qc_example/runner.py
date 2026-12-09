"""Compute run-wide QC for a small, unwrapped Phred+33 FASTQ file."""

import argparse
import json
from decimal import Decimal
from pathlib import Path
import re


OUTPUT = "results/fastq_qc.json"
MAX_FASTQ_BYTES = 65536


def statistics(content: bytes) -> dict:
    if not 0 < len(content) <= MAX_FASTQ_BYTES:
        raise ValueError("FASTQ size outside example limits")
    lines = content.splitlines()
    if len(lines) % 4:
        raise ValueError("Incomplete FASTQ record")
    bases = gc = total_q = 0
    for index in range(0, len(lines), 4):
        name, seq, plus, qualities = lines[index : index + 4]
        if not (
            name.startswith(b"@")
            and name[1:].strip()
            and plus.startswith(b"+")
            and plus[1:] in (b"", name[1:])
            and re.fullmatch(b"[ACGTNacgtn]+", seq)
            and len(seq) == len(qualities)
            and all(33 <= quality <= 126 for quality in qualities)
        ):
            raise ValueError("Invalid four-line Phred+33 FASTQ record")
        bases += len(seq)
        gc += seq.upper().count(b"G") + seq.upper().count(b"C")
        total_q += sum(quality - 33 for quality in qualities)
    return {
        "reads": len(lines) // 4,
        "bases": bases,
        "gc_percent": float(round(Decimal(100 * gc) / bases, 6)),
        "mean_q": float(round(Decimal(total_q) / bases, 6)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Validate the staged FASTQ"
    )
    args = parser.parse_args()
    with Path("input.fastq").open("rb") as stream:
        metrics = statistics(stream.read(MAX_FASTQ_BYTES + 1))
    if not args.check:
        Path(OUTPUT).write_text(
            json.dumps(metrics, sort_keys=True) + "\n", encoding="ascii"
        )
