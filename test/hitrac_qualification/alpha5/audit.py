"""Offline IRENE-538 check. Run with Python 3.11 and the audited samtools in PATH.

Arguments are the direct and isolated working directories containing reads/ and
output/, followed by the verified generation directory. Only for the two fixed ENA prefixes. Nothing is imported from cLoops2.
"""

from collections import Counter
import csv
import gzip
import hashlib
from itertools import zip_longest
import json
from math import isclose
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TOKENS = ("s000001", "s000002")
SEEDS = ("CTGTCTCTT", "AGATGTGTA")  # forward and reverse complement, first 9 bp
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reads(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        for name in stream:
            seq, plus, quality = (next(stream).removesuffix("\n") for _ in range(3))
            assert name.startswith("@") and plus == "+" and len(seq) == len(quality)
            yield name[1:].rstrip(), seq, quality


def trim(sequence):
    # tracPre2.py stops one position before the final possible 9-mer.
    pos = min((p for seed in SEEDS if (p := sequence[:-1].find(seed)) >= 0), default=-1)
    return pos, pos < 0 and sequence.endswith(SEEDS)


def verify_trim(work, token, directory, stats):
    raw = [work / "reads" / f"{token}_R{m}.fastq.gz" for m in (1, 2)]
    pins = [
        line.split()
        for line in (HERE / "inputs.txt").read_text().splitlines()
        if line.startswith(token + " ")
    ]
    assert len(pins) == 2
    for m, (path, pin) in enumerate(zip(raw, pins), 1):
        with gzip.open(path) as stream:
            assert (
                int(pin[3]) == m
                and hashlib.file_digest(stream, "sha256").hexdigest() == pin[4]
            )
    trimmed = [reads(directory / f"{token}_R{m}.fastq.gz") for m in (1, 2)]
    kept, terminal = {}, set()
    for i, pair in enumerate(zip_longest(*map(reads, raw)), 1):
        stats["raw"] += 1
        ends, positions = [], []
        for m, (name, seq, qual) in enumerate(pair, 1):
            assert name.split()[0] == f"{pins[m - 1][1]}.{i}" and name.endswith(f"/{m}")
            pos, last = trim(seq)
            positions.append(pos)
            if last:
                terminal.add(i)
                stats["terminal_only_ends"] += 1
            stop = None if pos < 0 else pos
            ends.append((seq[:stop], qual[:stop]))
        if min(len(seq) for seq, _ in ends) >= 10:
            rid = f"{i}_{positions[0]}_{positions[1]}"
            for stream, end in zip(trimmed, ends):
                assert next(stream) == (rid, *end)
            kept[rid] = ends
    assert all(next(stream, None) is None for stream in trimmed)
    assert stats["raw"] == int(pins[0][2]) == int(pins[1][2])
    stats["trimmed"] = len(kept)
    return kept, terminal


def alignments(path, kept, stats):
    # Index by full identifier and role, independent of BAM record order.
    groups = {}
    with subprocess.Popen(
        ["samtools", "view", path], stdout=subprocess.PIPE, text=True
    ) as proc:
        for line in proc.stdout:
            rid, flag, chrom, pos, score, cigar, _, _, _, seq, qual, *_ = line.split(
                "\t"
            )
            flag, score, start = int(flag), int(score), int(pos) - 1
            assert flag & 1 and not flag & 4 and flag & 192 in (64, 128)
            assert start >= 0 and 10 <= score <= 255 and chrom != "*"
            role = int(bool(flag & 128))
            strand = "-" if flag & 16 else "+"
            if strand == "-":
                seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
            assert (seq, qual) == kept[rid][role]
            assert re.fullmatch(r"(?:[0-9]+[MIDNSHP=X])+", cigar)
            span = sum(int(n) for n in re.findall(r"([0-9]+)[MDN=X]", cigar))
            group = groups.setdefault(rid, {})
            assert role not in group and span > 0
            group[role] = ((chrom, start, start + span, strand), score)
            stats["bam_records"] += 1
    assert proc.returncode == 0
    stats["singletons"] = sum(len(g) == 1 for g in groups.values())
    return {rid: g for rid, g in groups.items() if len(g) == 2}


def midpoint2(end):
    return end[1] + end[2]


def qc_add(seen, a, b):
    if (a[0], midpoint2(a)) > (b[0], midpoint2(b)):
        a, b = b, a
    seen.add((a, b))


def qc(seen):
    distances = [midpoint2(b) // 2 - midpoint2(a) // 2 for a, b in seen if a[0] == b[0]]
    cis = len(distances)
    close = sum(d <= 1000 for d in distances)
    far = sum(d > 10000 for d in distances)
    middle = cis - close - far
    assert cis > 0
    counts = dict(
        unique=len(seen),
        cis=cis,
        trans=len(seen) - cis,
        close=close,
        middle=middle,
        distal=far,
    )
    return counts, [cis / len(seen), close / cis, middle / cis, far / cis]


def eligible(linked, cis, twice_distance):
    return linked or (cis and twice_distance >= 2000)


def check_pets(directory, token, pairs, terminal, stats):
    all_qc, nb_qc, coordinates = set(), set(), {}
    with (
        gzip.open(directory / f"{token}_all.bedpe.gz", "rt") as every,
        gzip.open(directory / f"{token}_unique.bedpe.gz", "rt") as selected,
    ):
        for line in every:
            fields = line.rstrip("\n").split("\t")
            ca, sa, ea, cb, sb, eb, rid, score, xa, xb = fields
            a, b = (ca, int(sa), int(ea), xa), (cb, int(sb), int(eb), xb)
            group = pairs.pop(rid)
            assert sorted([a, b]) == sorted([group[0][0], group[1][0]])
            assert int(score) == min(group[0][1], group[1][1])
            stats["all"] += 1
            qc_add(all_qc, a, b)
            i, first, second = map(int, rid.split("_"))
            linked, cis = first >= 0 or second >= 0, ca == cb
            delta = abs(midpoint2(a) - midpoint2(b))
            category = "trans" if not cis else "short" if delta < 2000 else "long"
            stats[("linked_" if linked else "unlinked_") + category] += 1
            if cis and delta in (1999, 2000):
                stats[f"cis_{delta / 2}"] += 1
                if not linked:
                    stats[f"unlinked_cis_{delta / 2}"] += 1
            if not eligible(linked, cis, delta):
                if i in terminal:
                    stats["excluded_with_terminal_seed"] += 1
                    stats[f"terminal_{category}"] += 1
                continue
            key = tuple(fields[:6])
            if key in coordinates:
                stats["eligible_duplicates"] += 1
                if coordinates[key] != (xa, xb):
                    stats["different_strand_duplicate"] += 1
                continue
            coordinates[key] = (xa, xb)
            assert next(selected, None) == line
            stats["no_bg"] += 1
            qc_add(nb_qc, a, b)
        assert not pairs and next(selected, None) is None
    return qc(all_qc), qc(nb_qc)


def mapping(log, token, stats):
    (block,) = re.findall(r"FLAG_A:" + token + r"\n(.*?)\nFLAG_A\n", log, re.S)
    assert block.startswith(f"{stats['trimmed']} reads;")
    (unaligned,) = re.findall(r"^\s*(\d+) \([^)]*\) aligned 0 times$", block, re.M)
    stats["unaligned_mates"] = int(unaligned)
    (percent,) = re.findall(r"^([0-9.]+)% overall alignment rate$", block, re.M)
    exact = 100 * (1 - int(unaligned) / (2 * stats["trimmed"]))
    assert percent == f"{exact:.2f}"
    return float(percent) / 100


def table(text, expected):
    header, *rows = csv.reader(text.splitlines(), delimiter="\t")
    with (
        HERE.parents[2] / "packs/hitrac-preprocess/fixtures/expected.tsv"
    ).open() as stream:
        columns = [
            r["column"].replace("mapq>=17", "mapq>=10")
            for r in csv.DictReader(stream, delimiter="\t")
        ]
    assert header == ["", *columns] and len(columns) == 15
    found = {}
    for token, *values in rows:
        assert token in expected and token not in found and len(values) == 15
        for actual, target in zip(values, expected[token], strict=True):
            if isinstance(target, int):
                assert actual == str(target)
            else:
                assert isclose(float(actual), target, rel_tol=0, abs_tol=1e-15)
        found[token] = values
    assert found.keys() == expected.keys()
    return found


def audit(work):
    output = work / "output"
    (log,) = output.glob("*tracPre2.py.log")
    expected, report = {}, {}
    for token in TOKENS:
        directory, stats = output / token, Counter()
        kept, terminal = verify_trim(work, token, directory, stats)
        groups = alignments(directory / f"{token}.bam", kept, stats)
        del kept
        (all_counts, ratios), (nb_counts, nb_ratios) = check_pets(
            directory, token, groups, terminal, stats
        )
        rate = mapping(log.read_text(), token, stats)
        total, nb = stats["all"], stats["no_bg"]
        expected[token] = [
            stats["raw"],
            stats["trimmed"],
            rate,
            total,
            1 - all_counts["unique"] / total,
            *ratios,
            nb,
            nb / stats["raw"],
            *nb_ratios,
        ]
        digests = {}
        for kind in ("all", "unique"):
            with gzip.open(directory / f"{token}_{kind}.bedpe.gz") as stream:
                digests[kind] = hashlib.file_digest(stream, "sha256").hexdigest()
        report[token] = dict(
            counts=stats, all_qc=all_counts, no_bg_qc=nb_counts, bedpe_sha256=digests
        )
    rows = table((output / "tracPre_summary.txt").read_text(), expected)
    return dict(samples=report, observed=rows, computed=expected)


def handoff(site, generation, result):
    # Check these two owners against the frozen intake, independently of row order.
    def read(name):
        return json.loads((generation / name).read_bytes())

    bundle = read("bundle.json")
    assert (
        bundle["pack"]["lock_sha256"]
        == "0bc9fb6046dcaa370c55ac9d041b124a2ed72343f9c3112ecd99451faceb047d"
    )
    assert (
        bundle["reference"]["closure_sha256"]
        == "4aa928bee1dd3035525563b2b59c396cd375bcb294ee85776be1cd5c8ef8f157"
    )
    (loop,) = bundle["handoffs"]
    assert loop["status"] == "blocked" and set(loop["reason_codes"]) == {
        "MISSING_ROLE.balanced_contact_matrix",
        "MISSING_ROLE.called_loop_anchors",
        "MISSING_ROLE.cloops2_ixy",
    }
    owners = dict(zip(TOKENS, ("A B", "A B ")))
    actual = read("samples.json")["owners"]
    assert (
        len(actual) == 2
        and {r["execution_token"]: r["sample_id"] for r in actual} == owners
    )
    paths = {"hitrac_summary": ("tracPre_summary.txt", {"kind": "run"})}
    values = {}
    for token, sample in owners.items():
        for role, suffix, col in (("all", "all", 3), ("no_bg", "unique", 9)):
            paths[f"hitrac_bedpe_{role}.{token}"] = (
                f"{token}/{token}_{suffix}.bedpe.gz",
                {"kind": "sample", "id": sample},
            )
            values[sample, role + "_pets"] = result["observed"][token][col]
    for artifact in read("artifacts.json")["artifacts"]:
        path, scope = paths.pop(artifact["id"])
        assert artifact["scope"] == scope and artifact["path"] == "results/" + path
        assert (site / "output" / path).read_bytes() == (
            generation / "results" / path
        ).read_bytes()
    assert not paths
    for metric in read("qc.json")["metrics"]:
        assert (
            metric["source_artifact_ids"] == ["hitrac_summary"]
            and metric["unit"] == "count"
        )
        assert (
            values.pop((metric["scope"]["id"], metric["metric_key"]))
            == metric["value_decimal"]
        )
    assert not values
    return dict(
        manifest_sha256=hashlib.sha256(
            (generation / "manifest.json").read_bytes()
        ).hexdigest(),
        owners=owners,
        loop=loop,
        artifacts=5,
        projected_metrics=4,
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        sys.exit(__doc__)
    direct, site, generation = map(Path, sys.argv[1:])
    result = audit(direct)
    assert audit(site) == result
    result["handoff"] = handoff(site, generation, result)
    print(json.dumps(result, sort_keys=True, indent=2))
