"""Exercise the audit on copies only. Arguments: isolated work directory and alpha.5 entry."""

import gzip
import hashlib
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory

from collections import Counter
from audit import TOKENS, alignments, audit, check_pets, qc, qc_add, table, verify_trim


def rejected(name, verify):
    try:
        verify()
    except (AssertionError, KeyError, FileNotFoundError):
        print(name, "rejected")
        return
    raise AssertionError(name)


def replay(work):
    expected = audit(work)["computed"]
    output = work / "output"
    h, a, b = (output / "tracPre_summary.txt").read_text().splitlines()

    def parse(*rows):
        return table("\n".join((h, *rows)), expected)

    assert parse(b, a) == parse(a, b)
    print("reversed two rows accepted")
    rejected("token swap", lambda: parse(b[:7] + a[7:], a[:7] + b[7:]))
    rejected("missing owner", lambda: parse(a))
    rejected("duplicate owner", lambda: parse(a, b, b))
    fields = b.split("\t")
    fields[11] = a.split("\t")[11]
    rejected("borrowed yield", lambda: parse(a, "\t".join(fields)))
    one, two = TOKENS
    stats = Counter()
    kept, terminal = verify_trim(work, one, output / one, stats)
    pairs = alignments(output / one / f"{one}.bam", kept, stats)
    with TemporaryDirectory() as tmp:
        d = Path(tmp)

        def verify():
            check_pets(d, one, pairs.copy(), terminal, Counter())

        all_name = f"{one}_all.bedpe.gz"
        nb_name = f"{one}_unique.bedpe.gz"
        (d / all_name).write_bytes((output / one / all_name).read_bytes())
        rejected("missing noBg", verify)
        (d / nb_name).write_bytes(
            (output / two / f"{two}_unique.bedpe.gz").read_bytes()
        )
        rejected("borrowed noBg", verify)
        (d / nb_name).write_bytes((output / one / nb_name).read_bytes())
        verify()
        rows = gzip.decompress((d / all_name).read_bytes()).splitlines(keepends=True)
        with gzip.open(output / two / f"{two}_all.bedpe.gz") as other:
            rows[0] = other.readline()
        (d / all_name).write_bytes(gzip.compress(b"".join(rows)))
        rejected("one borrowed PET, unchanged row count", verify)
        rows[0] = rows[1]
        (d / all_name).write_bytes(gzip.compress(b"".join(rows)))
        rejected("one duplicated PET, unchanged row count", verify)


def boundaries(entry):
    assert (
        hashlib.sha256(entry.read_bytes()).hexdigest()
        == "1757c6f6c8e7ea405378d51fdef4ec90f8b07cea62eff2886d259d00ab82781d"
    )
    select = runpy.run_path(str(entry))["getUniqueBedpe"]
    with TemporaryDirectory() as tmp:
        source, dest = Path(tmp) / "all", Path(tmp) / "nb"
        # First eligible coordinates win even when the later strand differs.
        rows = [
            "a 0 10 a 999 1010 1_-1_-1 42 + -",
            "a 0 10 a 1000 1010 2_-1_-1 42 + -",
            "a 0 10 a 1000 1010 3_15_-1 42 - -",
            "a 0 10 b 1000 1010 4_-1_-1 42 + -",
            "a 0 10 b 1000 1010 5_-1_17 42 + -",
            "a 0 10 a 999 1010 6_13_-1 42 + -",
        ]
        text = [r.replace(" ", "\t") + "\n" for r in rows]
        source.write_text("".join(text))
        select(str(source), str(dest))
        assert dest.read_text() == "".join(text[i] for i in [1, 4, 5])
        seen = set()
        for row in rows:
            c, s, e, d, t, f, _, _, x, y = row.split()
            qc_add(seen, (c, int(s), int(e), x), (d, int(t), int(f), y))
        assert qc(seen)[0] == dict(
            unique=4, cis=3, trans=1, close=3, middle=0, distal=0
        )
        print(
            "999.5 / 1000 bp, linked and unlinked trans, first eligible and strand-aware keys passed"
        )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        sys.exit(__doc__)
    replay(Path(sys.argv[1]))
    boundaries(Path(sys.argv[2]))
