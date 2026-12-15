"""Real FastQC / MultiQC 1.35 contract checks for staged read QC."""

import csv
import os
from pathlib import Path
import re
import subprocess

import pytest

from _tool_resolver import require_external_tools, resolve_tool
from test_fastqc_multiqc_stages import (
    REPO_ROOT,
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
