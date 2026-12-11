"""Sum the observed counts in a validated sample sheet (stdin -> TSV stdout)."""
import csv
import sys

rows = csv.DictReader(sys.stdin, delimiter="\t")
print("fragments")
print(sum(int(row["fragments"]) for row in rows))
