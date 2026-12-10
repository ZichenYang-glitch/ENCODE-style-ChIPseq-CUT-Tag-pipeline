import json

import pytest

from scripts.public_parity import __main__ as cli
from scripts.public_parity.compare import Invalid, matrix_metrics, peak_metrics, scalar
from scripts.public_parity.manifest import MANIFEST, THRESHOLDS, checksum, registration
from scripts.public_parity.prepare import dump


from .helpers import put, make_outputs


def test_merged_bases(tmp_path):
    a = put(
        tmp_path / "a", "chr1\t5\t10\nchr2\t10\t12\nchr1\t0\t7\nchr1_alt\t0\t1000\n"
    )
    b = put(tmp_path / "b", "chr1\t2\t12\nchr3\t0\t1\n")
    r = peak_metrics(a, b, ["chr1", "chr2", "chr3"], THRESHOLDS)
    assert [
        r[k]
        for k in (
            "intersection_bp",
            "union_bp",
            "jaccard",
            "overlap_platform_to_native",
            "overlap_native_to_platform",
        )
    ] == [8, 15, 8 / 15, 8 / 12, 8 / 11]
    assert not r["passed"]


def test_peak_boundary_and_digest(tmp_path):
    a = put(tmp_path / "a", "# /private/a 2026\nchr1\t0\t999\n")
    b = put(tmp_path / "b", "track name=elsewhere\nchr1\t0\t1000\n")
    assert peak_metrics(a, b, ["chr1"], THRESHOLDS)["passed"]
    b.write_text("#different run\nchr1\t0\t999\n")
    r = peak_metrics(a, b, ["chr1"], THRESHOLDS)
    assert r["platform"]["sha256"] == r["native"]["sha256"]
    b.write_text("chr1\t0\t1001\n")
    assert not peak_metrics(a, b, ["chr1"], THRESHOLDS)["passed"]


def test_matrix_order_and_sha(tmp_path):
    a = put(
        tmp_path / "a",
        "# host path A\ngene_id\tgene_name\tB\tA\nZ.2\tX\t1.3\t2\nA.1\tY\t3\t4\n",
    )
    b = put(
        tmp_path / "b",
        "# host path B\ngene_id\tgene_name\tA\tB\nA.1\tY\t4\t3\nZ.2\tX\t2\t1.3\n",
    )
    r = matrix_metrics(a, b, ["A", "B"], THRESHOLDS)
    assert r["passed"] and r["platform"]["sha256"] == r["native"]["sha256"]
    b.write_text(b.read_text().replace("Z.2", "Z.1"))
    r = matrix_metrics(a, b, ["A", "B"], THRESHOLDS)
    assert not r["passed"] and r["gene_set_symmetric_difference"] == 2


@pytest.mark.parametrize(
    ("platform", "native", "ok"),
    [
        ("1.00020001", "1.0001", True),
        ("1.00020002", "1.0001", False),
        ("0.015", "0.005", True),
        ("0.01501", "0.005", False),
        ("100001", "100000", False),
        ("10000000000000001", "10000000000000000", False),
    ],
)
def test_count_tolerances(tmp_path, platform, native, ok):
    files = [
        put(tmp_path / name, "gene_id\tS\ng.12\t" + v + "\n")
        for name, v in (("a", platform), ("b", native))
    ]
    assert matrix_metrics(*files, ["S"], THRESHOLDS)["passed"] is ok


@pytest.mark.parametrize(
    "body",
    [
        "gene_id\tS\ng\tNaN",
        "gene_id\tS\ng\tInf",
        "gene_id\tA\ng\t1",
        "gene_id\tS\tT\ng\t1\t0",
        "gene_id\tS\ng\t3\ng\t3",
        "gene_id\tS\tS\ng\t1\t1",
        "gene_id\tS",
    ],
)
def test_invalid_matrix(tmp_path, body):
    p = put(tmp_path / "file", body)
    with pytest.raises(Invalid):
        matrix_metrics(p, p, ["S"], THRESHOLDS)


@pytest.mark.parametrize(
    ("limit", "count", "at", "past"),
    [
        (1e-6, "1000000", "1000001", "1000002"),
        (0, "9007199254740993", "9007199254740993", "9007199254740994"),
        (1e-4, "50", "50.005", "50.00501"),
    ],
)
def test_qc_boundaries(limit, count, at, past):
    assert scalar(at, count, limit, integer=limit != 1e-4)["passed"]
    assert not scalar(past, count, limit, integer=limit != 1e-4)["passed"]
    assert not scalar("0.1", "0", limit)["passed"]
    with pytest.raises(Invalid):
        scalar("0.5", "1", limit, integer=True)


@pytest.mark.parametrize(
    "problem",
    [
        "none",
        "both_empty",
        "one_empty",
        "missing",
        "failed_arm",
        "changed_registration",
        "gene_set",
        "nonfinite",
        "qc",
        "frip",
        "mapped",
        "extra_sample",
    ],
)
def test_cli_reports_and_exit(tmp_path, problem):
    name = (
        "GSE52778"
        if problem in ("gene_set", "nonfinite", "extra_sample")
        else "ENCSR000DRZ"
    )
    case = registration()["datasets"][name]
    work = tmp_path / "work"
    native = work / "native/results"
    hw = work / "execution/workspaces/run_a/results"
    for root in (native, hw):
        make_outputs(root, case)
    (work / "native/config").mkdir()
    for filename in ("config", "options", "reference", "samples"):
        dump(work / (filename + ".json"), {})
    sha = checksum(MANIFEST)
    dump(
        work / "registration.json",
        {
            "dataset": name,
            "cache": str(tmp_path / "cache"),
            "manifest_sha256": sha,
            "files": cli.frozen_files(work),
        },
    )
    arms = {
        "platform": {"status": "succeeded", "run_id": "run_a", "seconds": 2},
        "native": {"status": "succeeded", "seconds": 1},
    }
    if problem == "failed_arm":
        arms["native"]["status"] = "failed"
    dump(
        work / "execution/completed.json",
        {
            "manifest_sha256": "bad" if problem == "changed_registration" else sha,
            "arms": arms,
            "workflow": case["workflow"],
        },
    )
    if problem in ("both_empty", "one_empty", "missing"):
        for root in (hw, native) if problem == "both_empty" else (hw,):
            path = next(root.rglob("optimal.narrowPeak"))
            if problem == "missing":
                path.unlink()
            else:
                path.write_text("")
    if name == "GSE52778":
        p = next(hw.rglob("*gene_counts.tsv"))
        old, new = {
            "gene_set": ("g.1", "g.2"),
            "nonfinite": ("1.5", "NaN"),
            "extra_sample": ("SRR1039509", "other"),
        }[problem]
        p.write_text(p.read_text().replace(old, new))
    if problem in ("qc", "frip", "mapped"):
        glob, old, new = {
            "qc": ("multiqc_bowtie2.txt", "0.5", "0.51"),
            "frip": ("*.frip.tsv", "\t5\t", "\t6\t"),
            "mapped": ("*.flagstat.txt", "500", "499"),
        }[problem]
        p = next(hw.rglob(glob))
        p.write_text(p.read_text().replace(old, new))
    report = tmp_path / "report"
    rc = cli.main(
        [
            "compare",
            name,
            "--work",
            str(work),
            "--cache",
            str(tmp_path / "cache"),
            "--report",
            str(report),
        ]
    )
    doc = json.loads((report / "report.json").read_text())
    assert (rc == 0) == (problem == "none")
    assert doc["status"] == ("passed" if rc == 0 else "failed")
    assert name in (report / "report.md").read_text() and str(
        tmp_path
    ) not in json.dumps(doc)
    if problem in ("both_empty", "one_empty"):
        assert doc["metrics"]["idr_optimal"]["jaccard"] == 0
