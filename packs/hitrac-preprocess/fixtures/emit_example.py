"""Reproduce the two artificial PET sets without reading golden or recording."""

import gzip
import json
import sys
from pathlib import Path


def emit(dest):
    here = Path(__file__).resolve().parent
    columns = json.loads((here.parent / "dictionary.json").read_text())["formats"]["native-summary"]["columns"]
    header = [col["name"] for col in columns]
    header[0], header[4] = "", "total mapped PETs (mapq>=17)"
    lines = ["\t".join(header)]
    for sample, pairs, selected, row in (
        ("s000002", [(20, "A", 1120, -1, 42)] * 2 + [(50, "B", 10, 10, 31)] * 2,
         [0, 2], "4 4 1 4 0.5 0.5 0 1 0 2 0.5 0.5 0 1 0"),
        ("s000001", [(10, "A", 60, -1, 42), (10, "A", 1010, -1, 17)],
         [1], "2 2 1 2 0 1 1 0 0 1 0.5 1 1 0 0"),
    ):
        (dest / sample).mkdir(parents=True)
        reads = [f"chrA\t{x}\t{x+10}\tchr{chrom}\t{y}\t{y+10}\t{i}_{offset}_-1\t{score}\t+\t-\n"
                 for i, (x, chrom, y, offset, score) in enumerate(pairs, 1)]
        for part, which in (("all", range(len(reads))), ("unique", selected)):
            path = dest / sample / f"{sample}_{part}.bedpe.gz"
            with path.open("xb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
                out.write("".join(reads[i] for i in which).encode())
        lines.append(sample + "\t" + row.replace(" ", "\t"))
    (dest / "tracPre_summary.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    emit(Path(sys.argv[1]))
