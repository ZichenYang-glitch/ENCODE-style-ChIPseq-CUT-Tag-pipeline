"""Use distinct bytes per owner to exercise ZIP delivery, without biological data."""
import csv
import sys
from pathlib import Path

root = Path("results")
root.mkdir()
total = 0
for row in csv.DictReader(sys.stdin, delimiter="\t"):
    total += int(row["fragments"])
    sample = root / row["sample"]
    sample.mkdir()
    (sample / "coverage.bw").write_bytes(f"synthetic:{sample.name}".encode())
(root / "counts.tsv").write_text(f"fragments\n{total}\n")
