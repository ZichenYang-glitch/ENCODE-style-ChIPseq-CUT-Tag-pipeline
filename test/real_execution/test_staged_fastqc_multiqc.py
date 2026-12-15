"""Real FastQC / MultiQC 1.35 contract checks for staged read QC."""

import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import zipfile

import pytest

from _tool_resolver import require_external_tools, resolve_tool
from conftest import seed_run_identity
from test_fastqc_multiqc_stages import (
    REPO_ROOT,
    SNAKEFILE,
    SNAKEMAKE,
    TSV_HEADER,
    _fingerprint,
    _run_snakemake,
    _write_config,
    _write_fastq,
)


MULTIQC_CONFIG = REPO_ROOT / "workflow" / "multiqc_config.yaml"
FASTQC = resolve_tool("fastqc", "FASTQC")
TRIM_GALORE = resolve_tool("trim_galore", "TRIM_GALORE")
MULTIQC = resolve_tool("multiqc", "MULTIQC")

pytestmark = pytest.mark.real_execution


def _render_multiqc_tables(tmp_path):
    require_external_tools(
        [] if Path(MULTIQC).is_file() else ["multiqc"], "MultiQC custom tables"
    )
    subprocess.run(
        [
            MULTIQC,
            ".",
            "--config",
            str(MULTIQC_CONFIG),
            "--cl-config",
            "no_version_check: true",
        ],
        cwd=tmp_path,
        check=True,
    )
    report = (tmp_path / "multiqc_report.html").read_text(encoding="utf-8")
    note = report.split('<blockquote class="report_comment">', 1)[1].split(
        "</blockquote>"
    )[0]
    return report, note


def test_multiqc_project_table_requires_sample_first(tmp_path):
    """A schema version must never appear as the owner of the last sample's FRiP."""
    from encode_pipeline.qc.contract import SAMPLE_QC_V1_COLUMNS, SAMPLE_QC_V2_COLUMNS

    for columns, samples in (
        (SAMPLE_QC_V1_COLUMNS, ("A", "B")),
        (SAMPLE_QC_V2_COLUMNS, ("C", "D")),
    ):
        path = tmp_path / f"{columns[0]}.project_qc_summary.tsv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, columns, delimiter="\t", restval="NA")
            writer.writeheader()
            for sample, hits in zip(samples, (0, 25), strict=True):
                row = dict(
                    sample=sample,
                    assay="chipseq",
                    use_control="True",
                    control_type="none",
                    total_reads=100,
                    reads_in_peaks=hits,
                    frip=f"{hits / 100:.6f}",
                )
                if "schema_version" in columns:
                    row["schema_version"] = "2"
                writer.writerow(row)

    report, note = _render_multiqc_tables(tmp_path)
    assert "project_qc_summary.tsv" in note and "schema_version" in note
    assert "IDR pass precedes final blacklist filtering" in note
    assert "SEACR 1.3" in note and "on hold" in note
    assert "FRiP input records" in report and "Sample control binding" in report
    table = tmp_path / "multiqc_data" / "multiqc_project_qc_summary.txt"
    with table.open(encoding="utf-8") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        assert {r["Sample"]: float(r["frip"]) for r in rows} == {"A": 0, "B": 0.25}


@pytest.mark.parametrize("include_v1", [False, True], ids=["v2", "mixed"])
def test_multiqc_assay_tables_require_sample_first(tmp_path, include_v1):
    """A real sample named 2 survives, but schema_version=2 never owns a row."""
    from scripts import qc_common as qc

    def fragment(columns, sample, count):
        qc.write_exact_tsv(
            tmp_path / f"{sample}.cuttag_fragment_size.tsv",
            columns,
            dict(schema_version=2, sample=sample, layout="PE", fragment_count=count),
        )

    def mnase(columns, sample, reads):
        qc.write_exact_tsv(
            tmp_path / f"{sample}.mnase_qc_summary.tsv",
            columns,
            dict(schema_version=2, sample=sample, assay="mnase", sub_reads=reads),
        )

    for n in (1, 2, 3):
        fragment(qc.FRAGMENT_QC_V2_COLUMNS, f"C{n}", n)
        mnase(qc.MNASE_QC_V2_COLUMNS, f"M{n}", 2 * n)
    if include_v1:
        fragment(qc.FRAGMENT_QC_V1_COLUMNS, "2", 1)
        fragment(qc.FRAGMENT_QC_V1_COLUMNS, "C4", 2)
        mnase(qc.MNASE_QC_V1_COLUMNS, "M4", 4)
        mnase(qc.MNASE_QC_V1_COLUMNS, "M5", 2)

    samples = ("C1", "C2", "C3", "M1", "M2", "M3")
    (tmp_path / "cross_correlation_summary.tsv").write_text(
        "sample\texecution_status\n" + "".join(f"{s}\tno_data\n" for s in samples),
        encoding="utf-8",
    )
    report, note = _render_multiqc_tables(tmp_path)
    for section, metric, expected in (
        ("cuttag_fragment_size", "fragment_count", {"2": "1", "C4": "2"}),
        ("mnase_qc", "sub_reads", {"M4": "4", "M5": "2"}),
        ("cross_correlation_qc", "execution_status", dict.fromkeys(samples, "no_data")),
    ):
        table = tmp_path / "multiqc_data" / f"multiqc_{section}.txt"
        marker = f'<table id="{section}-plot_table"'
        if not include_v1 and section != "cross_correlation_qc":
            assert marker not in report
            assert not table.exists()
            continue
        html = report.split(marker, 1)[1].split("</table>", 1)[0]
        assert sorted(re.findall('data-original-sn="([^"]+)"', html)) == sorted(
            expected
        )
        with table.open(encoding="utf-8") as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            assert {r["Sample"]: r[metric] for r in rows} == expected
    assert "cuttag_fragment_size.tsv" in note and "mnase_qc_summary.tsv" in note


def test_staged_fastqc_and_multiqc_135_report_contract(tmp_path):
    tools = {
        "snakemake": SNAKEMAKE,
        "fastqc": FASTQC,
        "trim_galore": TRIM_GALORE,
        "multiqc": MULTIQC,
    }
    env = os.environ.copy()
    tool_dirs = dict.fromkeys(
        str(Path(path).resolve().parent) for path in tools.values()
    )
    env["PATH"] = os.pathsep.join((*tool_dirs, env.get("PATH", "")))
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    missing = [
        name
        for name, path in tools.items()
        if not (Path(path).is_file() and os.access(path, os.X_OK))
    ]
    require_external_tools(missing, "staged FastQC / MultiQC real execution")

    samples = []
    raw_inputs = []
    for index, sample in enumerate(("sample.one", "sample.two"), start=1):
        input_dir = tmp_path / "inputs" / sample
        r1 = input_dir / "shared_R1.fastq.gz"
        r2 = input_dir / "shared_R2.fastq.gz"
        _write_fastq(r1, mate=1)
        _write_fastq(r2, mate=2)
        raw_inputs.extend((r1, r2))
        samples.append(
            f"{sample}\t{r1}\t{r2}\tPE\tchipseq\tH3K27ac\tnarrow\ths\t"
            f"unused\texp{index}\tcondition\t1\t1\t1\ttreatment\t\t"
        )

    samples_path = tmp_path / "samples.tsv"
    samples_path.write_text(
        TSV_HEADER + "\n" + "\n".join(samples) + "\n",
        encoding="utf-8",
    )
    config = _write_config(tmp_path, samples_path, trim=True)
    fingerprints_before = {path: _fingerprint(path) for path in raw_inputs}
    sentinels = [
        f"results/{sample}/logs/{sample}.fastqc.done"
        for sample in ("sample.one", "sample.two")
    ]

    result = _run_snakemake(tmp_path, config, sentinels, env=env)
    assert result.returncode == 0, result.stdout + result.stderr

    for sample in ("sample.one", "sample.two"):
        assert (tmp_path / f"results/{sample}/logs/{sample}.fastqc.done").is_file()
        for stage in ("raw", "trimmed"):
            for read in ("R1", "R2"):
                for extension in ("html", "zip"):
                    report = tmp_path / (
                        f"results/{sample}/01_qc/fastqc/{stage}/"
                        f"{sample}.{stage}.{read}_fastqc.{extension}"
                    )
                    assert report.is_file()
                    assert report.stat().st_size > 0
    assert {path: _fingerprint(path) for path in raw_inputs} == fingerprints_before

    # Concrete reports remain independently rebuildable after the sentinel exists.
    missing_report = tmp_path / (
        "results/sample.one/01_qc/fastqc/raw/sample.one.raw.R1_fastqc.html"
    )
    missing_report.unlink()
    rebuild = _run_snakemake(
        tmp_path,
        config,
        [str(missing_report.relative_to(tmp_path))],
        env=env,
    )
    assert rebuild.returncode == 0, rebuild.stdout + rebuild.stderr
    assert missing_report.stat().st_size > 0

    flagstat = (
        "100 + 0 in total (QC-passed reads + QC-failed reads)\n"
        "0 + 0 secondary\n"
        "0 + 0 supplementary\n"
        "10 + 0 duplicates\n"
        "90 + 0 mapped (90.00% : N/A)\n"
        "100 + 0 paired in sequencing\n"
        "50 + 0 read1\n"
        "50 + 0 read2\n"
        "80 + 0 properly paired (80.00% : N/A)\n"
        "80 + 0 with itself and mate mapped\n"
        "10 + 0 singletons (10.00% : N/A)\n"
        "0 + 0 with mate mapped to a different chr\n"
        "0 + 0 with mate mapped to a different chr (mapQ>=5)\n"
    )
    for sample in ("sample.one", "sample.two"):
        qc_dir = tmp_path / f"results/{sample}/01_qc"
        (qc_dir / f"{sample}.flagstat.txt").write_text(flagstat, encoding="utf-8")
        (qc_dir / f"{sample}.final.flagstat.txt").write_text(
            flagstat.replace("100 + 0 in total", "80 + 0 in total").replace(
                "90 + 0 mapped", "75 + 0 mapped"
            ),
            encoding="utf-8",
        )
        (qc_dir / f"{sample}.idxstats.txt").write_text(
            "chr1\t1000\t90\t0\n*\t0\t0\t0\n",
            encoding="utf-8",
        )

    multiqc_dir = tmp_path / "multiqc"
    multiqc = subprocess.run(
        [
            MULTIQC,
            str(tmp_path / "results/sample.one"),
            str(tmp_path / "results/sample.two"),
            "--config",
            str(MULTIQC_CONFIG),
            "--outdir",
            str(multiqc_dir),
            "--filename",
            "multiqc_report.html",
            "--data-dir",
            "--force",
        ],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )
    assert multiqc.returncode == 0, multiqc.stdout + multiqc.stderr

    report_html = (multiqc_dir / "multiqc_report.html").read_text(encoding="utf-8")
    assert 'id="fastqc_raw"' in report_html
    assert 'id="fastqc_trimmed"' in report_html
    assert 'id="samtools_pre_filter"' in report_html
    assert 'id="samtools_final"' in report_html
    assert "fastqc_filtered" not in report_html
    assert "Seqs (raw)" in report_html
    assert "Seqs (trimmed)" in report_html

    data_dir = next(
        path for path in multiqc_dir.iterdir() if path.name.endswith("_data")
    )
    for stage in ("raw", "trimmed"):
        with (data_dir / f"multiqc_fastqc_fastqc_{stage}.txt").open(
            encoding="utf-8"
        ) as table:
            counts = {
                row["Sample"]: float(row["Total Sequences"])
                for row in csv.DictReader(table, delimiter="\t")
            }
        assert counts == {
            f"{sample}.{stage}.{read}": 20
            for sample in ("sample.one", "sample.two")
            for read in ("R1", "R2")
        }

    pre_filter = (
        data_dir / "multiqc_samtools_flagstat_samtools_pre_filter.txt"
    ).read_text(encoding="utf-8")
    final = (data_dir / "multiqc_samtools_flagstat_samtools_final.txt").read_text(
        encoding="utf-8"
    )
    pre_idxstats = (
        data_dir / "multiqc_samtools_idxstats_samtools_pre_filter.txt"
    ).read_text(encoding="utf-8")
    for sample in ("sample.one", "sample.two"):
        assert sample in pre_filter
        assert sample in final
        assert sample in pre_idxstats
    assert not (data_dir / "multiqc_samtools_idxstats_samtools_final.txt").exists()


def _write_synthetic_fastqc_zip(
    zip_path: Path, sample_label: str, total_seqs: int
) -> None:
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    stem = zip_path.name[:-4]
    fastqc_data = (
        "##FastQC\t0.12.1\n"
        ">>Basic Statistics\tpass\n"
        "#Measure\tValue\n"
        f"Filename\t{sample_label}.fastq.gz\n"
        "File type\tConventional base calls\n"
        "Encoding\tSanger / Illumina 1.9\n"
        f"Total Sequences\t{total_seqs}\n"
        "Total Bases\t50 kbp\n"
        "Sequences flagged as poor quality\t0\n"
        "Sequence length\t50\n"
        "%GC\t48\n"
        ">>END_MODULE\n"
        ">>Sequence Duplication Levels\tpass\n"
        "#Total Deduplicated Percentage\t88.5\n"
        "#Duplication Level\tPercentage of deduplicated\tPercentage of total\n"
        "1\t100.0\t88.5\n"
        ">>END_MODULE\n"
    )
    with zipfile.ZipFile(zip_path, "w") as zf:
        zf.writestr(f"{stem}/", "")
        zf.writestr(f"{stem}/fastqc_data.txt", fastqc_data)


def _extract_html_table_rows(
    html: str, table_id: str
) -> tuple[list[str], dict[str, dict[str, str]]]:
    marker = f'<table id="{table_id}"'
    assert marker in html, f"missing table {table_id}"
    table_html = html.split(marker, 1)[1].split("</table>", 1)[0]
    thead = table_html.split("<thead>", 1)[1].split("</thead>", 1)[0]
    headers = [
        re.sub(r"<[^>]+>", "", th).strip()
        for th in re.findall(r"<th\b[^>]*>.*?</th>", thead, re.S)
    ]
    tbody = table_html.split("<tbody>", 1)[1].split("</tbody>", 1)[0]
    rows: dict[str, dict[str, str]] = {}
    for tr in re.findall(r"<tr\b[^>]*>.*?</tr>", tbody, re.S):
        sn_match = re.search(r'data-original-sn="([^"]+)"', tr)
        assert sn_match is not None, tr
        sample = sn_match.group(1)
        assert sample not in rows
        cells = [
            re.sub(r"<[^>]+>", "", cell).strip()
            for cell in re.findall(r"<t[hd]\b[^>]*>.*?</t[hd]>", tr, re.S)
        ]
        assert len(cells) == len(headers), (headers, cells)
        rows[sample] = dict(zip(headers, cells, strict=True))
    return headers, rows


def test_multiqc_v2_sample_overview_renders_first_and_keeps_original_unchanged(
    tmp_path,
):
    """MultiQC 1.35 renders compact v2 overview per real sample while leaving raw TSVs untouched."""
    require_external_tools(
        [] if Path(MULTIQC).is_file() else ["multiqc"], "MultiQC v2 overview rendering"
    )
    from encode_pipeline.qc.contract import SAMPLE_QC_V2_COLUMNS
    from scripts import qc_common as qc

    flagstat = (
        "1000 + 0 in total (QC-passed reads + QC-failed reads)\n"
        "0 + 0 secondary\n"
        "0 + 0 supplementary\n"
        "100 + 0 duplicates\n"
        "900 + 0 mapped (90.00% : N/A)\n"
        "1000 + 0 paired in sequencing\n"
        "500 + 0 read1\n"
        "500 + 0 read2\n"
        "800 + 0 properly paired (80.00% : N/A)\n"
        "800 + 0 with itself and mate mapped\n"
        "100 + 0 singletons (10.00% : N/A)\n"
        "0 + 0 with mate mapped to a different chr\n"
        "0 + 0 with mate mapped to a different chr (mapQ>=5)\n"
    )

    sample_ids = ("S1", "2", "S_missing", "S_blank")
    for idx, sid in enumerate(sample_ids, start=1):
        for stage, seqs in (("raw", 1000 * idx), ("trimmed", 900 * idx)):
            for mate in ("R1", "R2"):
                _write_synthetic_fastqc_zip(
                    tmp_path
                    / "results"
                    / sid
                    / "01_qc"
                    / "fastqc"
                    / stage
                    / f"{sid}.{stage}.{mate}_fastqc.zip",
                    f"{sid}.{stage}.{mate}",
                    seqs,
                )
        qc_dir = tmp_path / "results" / sid / "01_qc"
        (qc_dir / f"{sid}.flagstat.txt").write_text(flagstat, encoding="utf-8")
        (qc_dir / f"{sid}.final.flagstat.txt").write_text(
            flagstat.replace("1000 + 0 in total", "800 + 0 in total").replace(
                "900 + 0 mapped", "750 + 0 mapped"
            ),
            encoding="utf-8",
        )

    # Version 2 CUT&Tag and MNase tables must stay blocked from direct ingestion.
    qc.write_exact_tsv(
        tmp_path
        / "results"
        / "S_missing"
        / "01_qc"
        / "S_missing.cuttag_fragment_size.tsv",
        qc.FRAGMENT_QC_V2_COLUMNS,
        dict(schema_version=2, sample="S_missing", layout="PE", fragment_count=42),
    )
    qc.write_exact_tsv(
        tmp_path / "results" / "S1" / "01_qc" / "S1.mnase_qc_summary.tsv",
        qc.MNASE_QC_V2_COLUMNS,
        dict(schema_version=2, sample="S1", assay="mnase", sub_reads=7),
    )

    project_summary = tmp_path / "results" / "multiqc" / "project_qc_summary.tsv"
    project_summary.parent.mkdir(parents=True, exist_ok=True)
    fixture = REPO_ROOT / "test/fixtures/multiqc_project_rows.csv"
    with fixture.open(newline="", encoding="utf-8") as handle:
        data = list(csv.DictReader(handle))
    with project_summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=SAMPLE_QC_V2_COLUMNS,
            delimiter="\t",
            lineterminator="\n",
            restval="NA",
        )
        writer.writeheader()
        writer.writerows(dict(row, schema_version="2") for row in data)

    original_bytes = project_summary.read_bytes()
    original_sha256 = hashlib.sha256(original_bytes).hexdigest()

    # Build display-only sample-first overview TSV, then render MultiQC 1.35.
    staging_dir = tmp_path / "staging"
    overview_tsv = staging_dir / "project_qc_overview.tsv"
    prep = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "scripts" / "prepare_multiqc_overview.py"),
            "--input",
            str(project_summary),
            "--output",
            str(overview_tsv),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert prep.returncode == 0, prep.stderr

    out_with_summary = tmp_path / "out_with_summary"
    sample_dirs = [str(tmp_path / "results" / sid) for sid in sample_ids]
    mqc_with = subprocess.run(
        [
            MULTIQC,
            str(overview_tsv),
            str(project_summary),
            *sample_dirs,
            "--config",
            str(MULTIQC_CONFIG),
            "--cl-config",
            "skip_generalstats: true",
            "--cl-config",
            "no_version_check: true",
            "-o",
            str(out_with_summary),
            "--filename",
            "multiqc_report.html",
            "--force",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert mqc_with.returncode == 0, mqc_with.stdout + mqc_with.stderr

    # Formal project_qc_summary.tsv must remain byte-for-byte unchanged.
    assert project_summary.read_bytes() == original_bytes
    assert hashlib.sha256(project_summary.read_bytes()).hexdigest() == original_sha256

    html = (out_with_summary / "multiqc_report.html").read_text(encoding="utf-8")
    headings = re.findall(r"<h2[^>]*>(.*?)</h2>", html)
    assert headings[:5] == [
        "Sample QC Overview",
        "FastQC (raw input)",
        "FastQC (trimmed reads)",
        "Samtools (aligned, pre-filter)",
        "Samtools (final alignment)",
    ]
    assert "General Statistics" not in headings

    # Version 2 raw project, CUT&Tag, and MNase tables must stay omitted.
    assert '<table id="project_qc_summary-plot_table"' not in html
    assert '<table id="cuttag_fragment_size-plot_table"' not in html
    assert '<table id="mnase_qc-plot_table"' not in html

    headers, rendered_rows = _extract_html_table_rows(
        html, "sample_qc_overview-plot_table"
    )
    assert headers == [
        "Sample",
        "Assay",
        "Target",
        "Sample control binding",
        "FRiP input records",
        "FRiP",
        "Raw peaks",
        "Delivered peaks",
        "NRF",
        "Cross-corr",
    ]
    assert set(rendered_rows) == set(sample_ids)
    # Compare every cell in the verified header order, including hidden columns.
    for row in data:
        row.pop("reads_in_peaks")
        row.pop("peak_count")
        assert rendered_rows[row["sample"]] == dict(
            zip(headers, row.values(), strict=True)
        )

    data_dir = out_with_summary / "multiqc_report_data"
    with (data_dir / "multiqc_sample_qc_overview.txt").open(encoding="utf-8") as handle:
        exported = {
            row["Sample"]: row for row in csv.DictReader(handle, delimiter="\t")
        }
    assert set(exported) == set(sample_ids)
    assert exported["2"]["delivered_peak_count"] == "0"
    assert exported["2"]["frip"] == "0.0"
    assert exported["2"]["cross_correlation_status"] == "not_enabled"
    assert exported["S_missing"]["raw_peak_count"] == "12"
    assert exported["S_missing"]["delivered_peak_count"] == "NA"
    assert exported["S_missing"]["frip"] == "NA"
    assert exported["S_blank"]["delivered_peak_count"] == ""

    # Raw/Trimmed R1/R2 and pre-filter/final Samtools exports remain intact.
    for stage in ("raw", "trimmed"):
        with (data_dir / f"multiqc_fastqc_fastqc_{stage}.txt").open(
            encoding="utf-8"
        ) as handle:
            fastqc_samples = {
                row["Sample"] for row in csv.DictReader(handle, delimiter="\t")
            }
        assert fastqc_samples == {
            f"{sid}.{stage}.{mate}" for sid in sample_ids for mate in ("R1", "R2")
        }
    for stage in ("samtools_pre_filter", "samtools_final"):
        with (data_dir / f"multiqc_samtools_flagstat_{stage}.txt").open(
            encoding="utf-8"
        ) as handle:
            samtools_samples = {
                row["Sample"] for row in csv.DictReader(handle, delimiter="\t")
            }
        assert samtools_samples == set(sample_ids)

    # Without a summary overview, the existing General Statistics viewing path remains intact.
    out_no_summary = tmp_path / "out_no_summary"
    mqc_without = subprocess.run(
        [
            MULTIQC,
            *sample_dirs,
            "--config",
            str(MULTIQC_CONFIG),
            "--cl-config",
            "no_version_check: true",
            "-o",
            str(out_no_summary),
            "--filename",
            "multiqc_report.html",
            "--force",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert mqc_without.returncode == 0, mqc_without.stdout + mqc_without.stderr
    html_no_summary = (out_no_summary / "multiqc_report.html").read_text(
        encoding="utf-8"
    )
    assert re.findall(r"<h2[^>]*>(.*?)</h2>", html_no_summary)[:5] == [
        "General Statistics",
        "FastQC (raw input)",
        "FastQC (trimmed reads)",
        "Samtools (aligned, pre-filter)",
        "Samtools (final alignment)",
    ]
    assert "Seqs (raw)" in html_no_summary
    assert "Seqs (trimmed)" in html_no_summary
    assert "Mapped (pre-filter)" in html_no_summary
    assert "Mapped (final)" in html_no_summary
    assert '<table id="sample_qc_overview-plot_table"' not in html_no_summary


@pytest.mark.parametrize("mode", ["mixed", "disabled", "header-only"])
def test_multiqc_rule_uses_only_current_overview(tmp_path, mode):
    """Exercise the report rule over synthetic files, including a stale copy."""
    from scripts import qc_common as qc

    tools = {"snakemake": SNAKEMAKE, "multiqc": MULTIQC}
    require_external_tools(
        [name for name, path in tools.items() if not Path(path).is_file()],
        "MultiQC report rule",
    )
    targets = {"2": "002", "02": "H2A.Z,isoformB"}
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        TSV_HEADER
        + "\n"
        + "".join(
            f"{sid}\t{sid}.fq\t\tSE\tchipseq\t{target}\tnarrow\ths\tidx\te{sid}\tC\t"
            "1\t1\t1\ttreatment\t\t\n"
            for sid, target in targets.items()
        )
    )
    config = tmp_path / "config.yaml"
    config.write_text(
        json.dumps(
            {
                "samples": str(samples),
                "outdir": "results",
                "threads": 1,
                "multiqc": True,
                "use_control": False,
                "replicate_analysis": False,
                "trim": False,
                "blacklist_mode": "off",
                "genome_resources": {"hs": {"effective_genome_size": "hs"}},
                "qc": {"summary": mode != "disabled"},
            }
        )
    )
    seed_run_identity(tmp_path, SNAKEMAKE, SNAKEFILE, config)
    results = tmp_path / "results"
    for sid, columns in (
        ("2", qc.SAMPLE_QC_V2_COLUMNS),
        ("02", qc.SAMPLE_QC_V1_COLUMNS),
    ):
        folder = results / sid
        (folder / "logs").mkdir(parents=True)
        (folder / "logs" / f"{sid}.pipeline.done").touch()
        raw = folder / "01_qc/fastqc/raw" / f"{sid}.raw.R1_fastqc.zip"
        _write_synthetic_fastqc_zip(raw, f"{sid}.raw.R1", 100)
        raw.with_suffix(".html").touch()
        qc.write_exact_tsv(
            folder / "01_qc" / f"{sid}.qc_summary.tsv",
            columns,
            dict(
                sample=sid,
                assay="chipseq",
                target=targets[sid],
                schema_version=2,
                peak_count=9 if sid == "02" else 0,
                raw_peak_count=5,
                delivered_peak_count=0,
                total_reads=1000000,
                frip="0.000001",
            ),
        )

    stale = results / "2/01_qc/project_qc_overview.tsv"
    stale.write_text("sample\tassay\ttarget\nOLD\tchipseq\tCTCF\n")
    (stale.parent / "project_qc_summary.tsv").write_bytes(stale.read_bytes())
    out = results / "multiqc"
    out.mkdir()
    project = out / "project_qc_summary.tsv"
    rules = ["multiqc"]
    if mode == "mixed":
        rules.append("project_qc_summary")
    elif mode == "header-only":
        project.write_text("\t".join(qc.SAMPLE_QC_V2_COLUMNS) + "\n")
    else:
        project.write_bytes(stale.read_bytes())

    env = dict(os.environ, MULTIQC_NO_VERSION_CHECK="true")
    env["PATH"] = str(Path(MULTIQC).resolve().parent) + os.pathsep + env["PATH"]
    run = _run_snakemake(
        tmp_path,
        config,
        [
            "--workflow-profile",
            "none",
            "--allowed-rules",
            *rules,
            "--",
            "results/multiqc/multiqc_report.html",
        ],
        env=env,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    assert not list(out.glob("project_qc_overview*"))
    log = (results / "logs/multiqc.log").read_text()
    assert (
        "Error validating config" not in log and "Config validation warning" not in log
    )
    html = (out / "multiqc_report.html").read_text()
    headings = re.findall(r"<h2[^>]*>(.*?)</h2>", html)
    assert "Project QC Summary" not in headings
    if mode == "mixed":
        assert headings[0] == "Sample QC Overview"
        _, rows = _extract_html_table_rows(html, "sample_qc_overview-plot_table")
        assert set(rows) == {"2", "02"}
        assert rows["2"]["Target"] == "002"
        assert rows["02"]["Target"] == "H2A.Z,isoformB"
        assert rows["2"]["FRiP input records"] == "1,000,000"
        assert rows["2"]["FRiP"] == "0.000001"
        assert rows["2"]["Delivered peaks"] == "0"
        assert rows["02"]["Delivered peaks"] == rows["02"]["Raw peaks"] == "NA"
    else:
        assert headings[0] == "General Statistics"
        assert "Sample QC Overview" not in headings
