#!/usr/bin/env python3
"""Validate optional QC rule gates and MultiQC wiring.

Tests validation acceptance/rejection and DAG scheduling for:
- cross_correlation (phantompeakqualtools)
- preseq_complexity (preseq lc_extrap)
- picard_metrics (Picard CollectMultipleMetrics)

Uses real validate_samples.py calls and isolated Snakemake dry-runs.
"""

import os
import sys
import shutil
import tempfile
import subprocess

import pytest

# --- Tool resolution --------------------------------------------------------
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_REPO, "test"))
from _tool_resolver import resolve_tool  # noqa: E402

pytestmark = pytest.mark.full_main

SNAKEMAKE = resolve_tool("snakemake", "SNAKEMAKE")

# --- Helpers ----------------------------------------------------------------


def _write_yaml(path, data):
    """Write a minimal YAML dict to *path*."""
    with open(path, "w") as fh:
        for key, value in data.items():
            if isinstance(value, bool):
                value = str(value).lower()
            elif isinstance(value, dict):
                _write_nested_yaml(fh, key, value)
                continue
            elif isinstance(value, str):
                fh.write(f'{key}: "{value}"\n')
                continue
            fh.write(f"{key}: {value}\n")


def _write_nested_yaml(fh, key, data, indent=0):
    """Recursively write a nested YAML mapping."""
    prefix = "  " * indent
    fh.write(f"{prefix}{key}:\n")
    for k, v in data.items():
        if isinstance(v, dict):
            _write_nested_yaml(fh, k, v, indent + 1)
        elif isinstance(v, bool):
            fh.write(f"{prefix}  {k}: {str(v).lower()}\n")
        elif isinstance(v, str):
            if v:
                fh.write(f'{prefix}  {k}: "{v}"\n')
            else:
                fh.write(f'{prefix}  {k}: ""\n')
        else:
            fh.write(f"{prefix}  {k}: {v}\n")


def _write_samples_tsv(path, rows):
    """Write a sample sheet TSV with header line."""
    with open(path, "w") as fh:
        fh.write("\t".join(rows[0].keys()) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row.values()) + "\n")


def _write_picard_reference(td):
    """Create FASTA plus the .fai/.dict sidecars required by Picard."""
    fake_ref = os.path.join(td, "fake_ref.fa")
    with open(fake_ref, "w") as fh:
        fh.write(">chr1\nACGT\n")
    with open(f"{fake_ref}.fai", "w") as fh:
        fh.write("chr1\t4\t6\t4\t5\n")
    with open(os.path.join(td, "fake_ref.dict"), "w") as fh:
        fh.write("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n")
    return fake_ref


def _make_config(qc_block=None, genome_resources=None):
    """Return a baseline config dict with optional qc and genome_resources."""
    cfg = {
        "samples": "config/samples.tsv",
        "outdir": "results",
        "threads": 4,
        "mapq": 30,
        "binsize": 10,
        "duplicate_analysis": "auto",
        "trim": "true",
        "extend_reads": "auto",
        "use_control": "false",
        "multiqc": "false",
        "replicate_analysis": "false",
        "chipseq_idr": "false",
        "blacklist_mode": "off",
    }
    if qc_block is not None:
        cfg["qc"] = qc_block
    if genome_resources is not None:
        cfg["genome_resources"] = genome_resources
    return cfg


def _chipseq_sample(sid="s1"):
    """Return a minimal ChIP-seq treatment sample row."""
    return {
        "sample": sid,
        "fastq_1": f"/tmp/fake_{sid}_1.fq.gz",
        "fastq_2": "",
        "layout": "SE",
        "assay": "chipseq",
        "target": "CTCF",
        "peak_mode": "narrow",
        "genome": "hg38",
        "bowtie2_index": "/tmp/fake_hg38",
    }


def _run_validate(config_path):
    """Run validate_samples.py on *config_path*. Returns (rc, stdout, stderr)."""
    script = os.path.join(_REPO, "scripts", "validate_samples.py")
    workdir = os.path.dirname(os.path.abspath(config_path))
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["XDG_CACHE_HOME"] = os.path.join(workdir, ".cache")
    p = subprocess.run(
        [sys.executable, script, "--config", config_path],
        cwd=workdir,
        capture_output=True,
        text=True,
        env=env,
    )
    return p.returncode, p.stdout, p.stderr


def _run_snakemake_dryrun(config_path, samples_path, extra_args=None, quiet=True):
    """Run snakemake --dry-run. Returns (rc, stdout, stderr).

    When *quiet* is True, uses --quiet (shows warnings but no job list).
    When False, shows full job list for DAG inspection.
    When *extra_args* is provided, --quiet is forced off to avoid
    Snakemake CLI argument collision (--quiet expects mode not target).
    """
    if extra_args:
        quiet = False
    cmd = [
        SNAKEMAKE,
        "-s",
        os.path.join(_REPO, "workflow", "Snakefile"),
        "--configfile",
        config_path,
        "--dry-run",
        "--use-conda",
    ]
    if quiet:
        cmd.append("--quiet")
    if extra_args:
        cmd.extend(extra_args)
    workdir = os.path.dirname(os.path.abspath(config_path))
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["XDG_CACHE_HOME"] = os.path.join(workdir, ".cache")
    p = subprocess.run(
        cmd,
        cwd=workdir,
        capture_output=True,
        text=True,
        env=env,
    )
    return p.returncode, p.stdout, p.stderr


# --- Validation tests -------------------------------------------------------


def test_missing_qc_block_defaults_new_keys_false():
    """Missing qc block → new keys default false, validation passes."""
    td = tempfile.mkdtemp(prefix="optional_qc_defaults_")
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config()  # no qc block
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc == 0, f"Expected pass, got rc={rc}\nstderr: {stderr}"
        assert "OK:" in stdout, f"Expected OK in stdout, got: {stdout}"
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_all_new_keys_true_validates():
    """All 3 new qc keys set to true → validation passes."""
    td = tempfile.mkdtemp(prefix="optional_qc_enabled_")
    try:
        # Create a real reference FASTA file so path validation passes
        fake_ref = _write_picard_reference(td)

        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config(
            qc_block={
                "cross_correlation": "true",
                "preseq_complexity": "true",
                "picard_metrics": "true",
            }
        )
        config["samples"] = samples_tsv
        config["genome_resources"] = {
            "hg38": {
                "effective_genome_size": 2913022398,
                "reference_fasta": fake_ref,
            },
        }
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc == 0, f"Expected pass, got rc={rc}\nstderr: {stderr}"
        assert "OK:" in stdout
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_all_new_keys_false_validates():
    """All 3 new qc keys set to false → validation passes."""
    td = tempfile.mkdtemp(prefix="optional_qc_disabled_")
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config(
            qc_block={
                "cross_correlation": "false",
                "preseq_complexity": "false",
                "picard_metrics": "false",
            }
        )
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc == 0, f"Expected pass, got rc={rc}\nstderr: {stderr}"
        assert "OK:" in stdout
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_invalid_boolean_cross_correlation_rejected():
    """Invalid boolean value for cross_correlation → rejected."""
    td = tempfile.mkdtemp(prefix="optional_qc_invalid_")
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config(qc_block={"cross_correlation": "maybe"})
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc != 0, f"Expected failure, got rc={rc}"
        assert "cross_correlation" in stderr, (
            f"Expected 'cross_correlation' in error, got: {stderr}"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_picard_metrics_true_missing_ref_fails():
    """picard_metrics: true + empty reference_fasta → validation error."""
    td = tempfile.mkdtemp(prefix="optional_qc_reference_")
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config(
            qc_block={"picard_metrics": "true"},
            genome_resources={
                "hg38": {
                    "effective_genome_size": 2913022398,
                    "reference_fasta": "",
                },
            },
        )
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc != 0, f"Expected failure, got rc={rc}"
        assert "reference_fasta" in stderr.lower(), (
            f"Expected 'reference_fasta' in error, got: {stderr}"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_picard_metrics_false_missing_ref_passes():
    """picard_metrics: false + empty reference_fasta → validation passes."""
    td = tempfile.mkdtemp(prefix="optional_qc_reference_")
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        _write_samples_tsv(samples_tsv, [_chipseq_sample()])
        config_yml = os.path.join(td, "config.yaml")
        config = _make_config(
            qc_block={"picard_metrics": "false"},
            genome_resources={
                "hg38": {
                    "effective_genome_size": 2913022398,
                    "reference_fasta": "",
                },
            },
        )
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_validate(config_yml)
        assert rc == 0, f"Expected pass, got rc={rc}\nstderr: {stderr}"
        assert "OK:" in stdout
    finally:
        shutil.rmtree(td, ignore_errors=True)


# --- DAG scheduling tests ---------------------------------------------------

_DISABLED_QC = {
    "blacklist_filter": "false",
    "frip": "false",
    "library_complexity": "false",
    "nrf_pbc": "false",
    "signal_tracks": "false",
    "summary": "false",
    "cuttag_fragment_size": "false",
}


def _create_dryrun_env():
    """Create a temp dir with samples.tsv, config.yaml, and placeholder files.
    Returns (td, config_yml, samples_tsv). Caller must cleanup with rmtree.
    """
    td = tempfile.mkdtemp(prefix="optional_qc_dag_")
    samples_tsv = os.path.join(td, "samples.tsv")
    s1 = _chipseq_sample("s1")
    s1["fastq_1"] = os.path.join(td, "s1_R1.fq.gz")
    s1["bowtie2_index"] = os.path.join(td, "index", "hg38")
    _write_samples_tsv(samples_tsv, [s1])

    # Create placeholder file paths so validate_samples passes
    for fpath in [s1["fastq_1"], s1["bowtie2_index"] + ".1.bt2"]:
        d = os.path.dirname(fpath)
        if d and not os.path.isdir(d):
            os.makedirs(d, exist_ok=True)
        if not os.path.exists(fpath):
            with open(fpath, "w") as fh:
                fh.write("")

    return td


def test_cross_correlation_true_in_dag():
    """cross_correlation: true → cross_correlation rule in DAG job list."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "true"
        config = _make_config(qc_block=qc)
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "cross_correlation" in output, (
            "Expected cross_correlation rule in dry-run jobs list"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_preseq_complexity_true_in_dag():
    """preseq_complexity: true → preseq_complexity rule in DAG job list."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["preseq_complexity"] = "true"
        config = _make_config(qc_block=qc)
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "preseq_complexity" in output, (
            "Expected preseq_complexity rule in dry-run jobs list"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_picard_metrics_true_in_dag():
    """picard_metrics: true + reference_fasta → picard rule in DAG job list."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        fake_ref = _write_picard_reference(td)
        qc = dict(_DISABLED_QC)
        qc["picard_metrics"] = "true"
        config = _make_config(
            qc_block=qc,
            genome_resources={
                "hg38": {
                    "effective_genome_size": 2913022398,
                    "reference_fasta": fake_ref,
                },
            },
        )
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "picard_collect_multiple_metrics_se" in output, (
            "Expected picard_collect_multiple_metrics_se rule in dry-run jobs list"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_picard_metrics_pe_keeps_insert_outputs():
    """PE samples keep the insert-size rule and outputs."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        sample = _chipseq_sample("s1")
        sample["fastq_1"] = os.path.join(td, "s1_R1.fq.gz")
        sample["fastq_2"] = os.path.join(td, "s1_R2.fq.gz")
        sample["layout"] = "PE"
        sample["bowtie2_index"] = os.path.join(td, "index", "hg38")
        for fpath in (
            sample["fastq_1"],
            sample["fastq_2"],
            sample["bowtie2_index"] + ".1.bt2",
        ):
            d = os.path.dirname(fpath)
            if d and not os.path.isdir(d):
                os.makedirs(d, exist_ok=True)
            with open(fpath, "w") as fh:
                fh.write("")
        _write_samples_tsv(samples_tsv, [sample])
        qc = dict(_DISABLED_QC)
        qc["picard_metrics"] = "true"
        config = _make_config(
            qc_block=qc,
            genome_resources={
                "hg38": {
                    "effective_genome_size": 2913022398,
                    "reference_fasta": _write_picard_reference(td),
                },
            },
        )
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"
        output = stdout + stderr
        assert "picard_collect_multiple_metrics" in output
        assert "picard_collect_multiple_metrics_se" not in output
        assert "insert_size_metrics" in output
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_all_three_enabled_all_in_dag():
    """All 3 modules enabled → all rules in DAG, dry-run succeeds."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        fake_ref = _write_picard_reference(td)
        qc = dict(_DISABLED_QC)
        qc.update(
            {
                "cross_correlation": "true",
                "preseq_complexity": "true",
                "picard_metrics": "true",
            }
        )
        config = _make_config(
            qc_block=qc,
            genome_resources={
                "hg38": {
                    "effective_genome_size": 2913022398,
                    "reference_fasta": fake_ref,
                },
            },
        )
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "cross_correlation" in output
        assert "preseq_complexity" in output
        assert "picard_collect_multiple_metrics_se" in output
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_all_disabled_dag_unchanged():
    """Disabled optional QC modules do not enter the DAG."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc.update(
            {
                "cross_correlation": "false",
                "preseq_complexity": "false",
                "picard_metrics": "false",
            }
        )
        config = _make_config(qc_block=qc)
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "cross_correlation" not in output, (
            "Should not see cross_correlation in DAG when disabled"
        )
        assert "preseq_complexity" not in output, (
            "Should not see preseq_complexity in DAG when disabled"
        )
        assert "picard_collect_multiple_metrics" not in output, (
            "Should not see picard_collect_multiple_metrics in DAG when disabled"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_explicit_cross_correlation_target_resolves():
    """Explicit concrete target for cross_correlation resolves successfully."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "true"
        config = _make_config(qc_block=qc)
        config["outdir"] = os.path.join(td, "results")
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        # Explicit concrete output path (not wildcard rule name)
        target = os.path.join(
            td,
            "results",
            "s1",
            "05_qc",
            "cross_correlation",
            "s1.cross_correlation_qc.tsv",
        )
        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            extra_args=[target],
        )
        assert rc == 0, f"Explicit target failed: rc={rc}\nstderr: {stderr}"
    finally:
        shutil.rmtree(td, ignore_errors=True)


# --- Cross-correlation summary DAG tests ---------------------------------


def test_cross_corr_summary_in_dag():
    """cross_correlation: true → cross_correlation_summary.tsv in DAG."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "true"
        config = _make_config(qc_block=qc)
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "cross_correlation_summary" in output, (
            "Expected cross_correlation_summary rule in DAG when enabled"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_cross_corr_summary_not_in_dag_when_disabled():
    """cross_correlation: false → cross_correlation_summary NOT in DAG."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "false"
        config = _make_config(qc_block=qc)
        config["samples"] = samples_tsv
        config["outdir"] = os.path.join(td, "results")
        _write_yaml(config_yml, config)

        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            quiet=False,
        )
        assert rc == 0, f"Dry-run failed: rc={rc}\nstderr: {stderr}"

        output = stdout + stderr
        assert "cross_correlation_summary" not in output, (
            "Should not see cross_correlation_summary in DAG when disabled"
        )
    finally:
        shutil.rmtree(td, ignore_errors=True)


def test_cross_corr_summary_explicit_target():
    """Explicit target cross_correlation_summary.tsv resolves."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "true"
        config = _make_config(qc_block=qc)
        config["outdir"] = os.path.join(td, "results")
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        target = os.path.join(td, "results", "multiqc", "cross_correlation_summary.tsv")
        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            extra_args=[target],
        )
        assert rc == 0, f"Explicit target failed: rc={rc}\nstderr: {stderr}"
    finally:
        shutil.rmtree(td, ignore_errors=True)


# --- MultiQC custom content tests ----------------------------------------


def test_multiqc_config_declares_cross_corr_custom_content():
    """workflow/multiqc_config.yaml declares cross-correlation custom data."""
    config_path = os.path.join(_REPO, "workflow", "multiqc_config.yaml")
    with open(config_path) as fh:
        text = fh.read()

    assert "custom_data:" in text
    assert "cross_correlation_qc:" in text
    assert "mnase_qc:" in text
    assert "project_qc_summary:" in text
    assert "cuttag_fragment_size:" in text
    assert "*mnase_qc_summary.tsv" in text
    assert "*project_qc_summary.tsv" in text
    assert "*cuttag_fragment_size.tsv" in text
    assert 'plot_type: "table"' in text
    assert "cross_correlation_summary.tsv" in text


def test_multiqc_rule_uses_custom_config_and_summary_search_path():
    """multiqc rule passes the custom config and summary TSV to MultiQC."""
    rule_path = os.path.join(_REPO, "workflow", "rules", "report.smk")
    with open(rule_path) as fh:
        text = fh.read()

    assert "multiqc_config.yaml" in text
    assert "--config {params.multiqc_config:q}" in text
    assert "--filename multiqc_report.html" in text
    assert "--force" in text
    assert "params.search_paths:q" in text
    assert "cross_correlation_summary.tsv" in text
    assert "project_qc_summary.tsv" in text


def test_multiqc_report_target_with_cross_corr_resolves():
    """MultiQC report target resolves with cross-correlation custom content."""
    td = _create_dryrun_env()
    try:
        samples_tsv = os.path.join(td, "samples.tsv")
        config_yml = os.path.join(td, "config.yaml")
        qc = dict(_DISABLED_QC)
        qc["cross_correlation"] = "true"
        config = _make_config(qc_block=qc)
        config["multiqc"] = "true"
        config["outdir"] = os.path.join(td, "results")
        config["samples"] = samples_tsv
        _write_yaml(config_yml, config)

        target = os.path.join(td, "results", "multiqc", "multiqc_report.html")
        rc, stdout, stderr = _run_snakemake_dryrun(
            config_yml,
            samples_tsv,
            extra_args=[target],
        )
        assert rc == 0, f"MultiQC report target failed: rc={rc}\nstderr: {stderr}"
        output = stdout + stderr
        assert "cross_correlation_summary" in output
        assert "multiqc" in output
    finally:
        shutil.rmtree(td, ignore_errors=True)


@pytest.mark.parametrize("enabled", [None, False, True], ids=["omitted", "off", "on"])
def test_cross_correlation_default_targets_keep_treatment_gate(
    tmp_path, tmp_config, run_snakemake, enabled
):
    reads = tmp_path / "input.fastq"
    reads.write_text("@r\nACGTACGT\n+\nIIIIIIII\n")
    samples = [_chipseq_sample("S1"), _chipseq_sample("C1")]
    for sample, role in zip(samples, ("treatment", "control")):
        sample.update(
            fastq_1=str(reads),
            bowtie2_index=str(tmp_path / "index"),
            role=role,
            control_sample="C1" if role == "treatment" else "",
        )
    rows = ["\t".join(samples[0])] + ["\t".join(s.values()) for s in samples]
    qc = dict(_DISABLED_QC)
    if enabled is not None:
        qc["cross_correlation"] = enabled
    config = _make_config(qc)
    config.pop("samples")
    config["use_control"] = True
    _, config_path, _ = tmp_config(config=config, samples="\n".join(rows) + "\n")
    result = run_snakemake(
        config_path, extra_args=["--workflow-profile", "none", "--printshellcmds"]
    )
    assert result.returncode == 0, result.stdout + result.stderr
    text = result.stdout + result.stderr
    import re

    jobs = re.findall(r"(?m)^rule cross_correlation:\n((?:[ \t]+[^\n]*\n)+)", text)
    assert len(jobs) == (1 if enabled else 0), text
    if enabled:
        assert "sample=S1" in jobs[0]
        assert "sample=C1" not in jobs[0]
        assert "rule cross_correlation_summary:" in text
        assert '-x="$WINDOW" -rf -p=' in text
        assert "--target-type auto" in text
        assert "-speak=" not in text
    else:
        assert "rule cross_correlation_summary:" not in text


def test_multiqc_config_declares_sample_overview_and_order():
    """workflow/multiqc_config.yaml orders Sample QC Overview first and guards v2 tables."""
    import yaml

    config_path = os.path.join(_REPO, "workflow", "multiqc_config.yaml")
    with open(config_path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    assert "sample_qc_overview" in cfg["custom_data"]
    overview = cfg["custom_data"]["sample_qc_overview"]
    assert overview["plot_type"] == "table"
    assert overview["pconfig"]["col1_header"] == "Sample"
    assert overview["pconfig"]["no_violin"] is True
    assert {key for key, meta in overview["headers"].items() if meta.get("hidden")} == {
        "control_type",
        "total_reads",
    }

    order = cfg["report_section_order"]
    assert order["sample_qc_overview"]["order"] > order["fastqc_raw"]["order"]
    assert order["fastqc_raw"]["order"] > order["fastqc_trimmed"]["order"]
    assert order["fastqc_trimmed"]["order"] > order["samtools_pre_filter"]["order"]
    assert order["samtools_pre_filter"]["order"] > order["samtools_final"]["order"]

    # Every versioned summary table must stay guarded on a sample-first line 1.
    for sp_key, prefix in (
        ("sample_qc_overview", r"^sample\tassay\t"),
        ("project_qc_summary", r"^sample\tassay\t"),
        ("mnase_qc", r"^sample\tassay\t"),
        ("cuttag_fragment_size", r"^sample\tlayout\t"),
    ):
        assert cfg["sp"][sp_key]["contents_re"] == prefix
        assert cfg["sp"][sp_key]["num_lines"] == 1


@pytest.mark.parametrize(
    "assay,summary,blacklist_mode,expect_summary",
    [
        pytest.param("chipseq", True, "off", True, id="peak-summary-on"),
        pytest.param("chipseq", True, "analysis", True, id="peak-analysis-filtered"),
        pytest.param("chipseq", False, "off", False, id="peak-summary-off"),
        pytest.param("mnase", True, "off", False, id="mnase-only-summary-on"),
    ],
)
def test_multiqc_dag_orders_project_qc_summary_before_multiqc(
    tmp_path,
    tmp_config,
    run_snakemake,
    assay,
    summary,
    blacklist_mode,
    expect_summary,
):
    """MultiQC explicitly depends on project_qc_summary only when peak summaries exist."""
    import re

    reads1 = tmp_path / "r1.fastq"
    reads2 = tmp_path / "r2.fastq"
    reads1.write_text("@r/1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    reads2.write_text("@r/2\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")
    blacklist = tmp_path / "blacklist.bed"
    blacklist.write_text("chr1\t10\t20\n", encoding="utf-8")
    chrom_sizes = tmp_path / "chrom.sizes"
    chrom_sizes.write_text("chr1\t1000\n", encoding="utf-8")

    sample = _chipseq_sample("S1")
    sample.update(
        fastq_1=str(reads1),
        fastq_2=str(reads2),
        layout="PE",
        assay=assay,
        target="H3" if assay == "mnase" else "H3K27ac",
        peak_mode="nucleosome" if assay == "mnase" else "narrow",
        bowtie2_index=str(tmp_path / "index"),
        role="treatment",
    )
    rows = ["\t".join(sample.keys()), "\t".join(sample.values())]

    qc = dict(_DISABLED_QC)
    qc["summary"] = summary
    if summary and assay != "mnase":
        qc["frip"] = True
        qc["library_complexity"] = True
        qc["nrf_pbc"] = True
    config = _make_config(qc)
    config.pop("samples")
    config["multiqc"] = True
    config["use_control"] = False
    config["blacklist_mode"] = blacklist_mode
    config["genome_resources"] = {
        "hg38": {
            "effective_genome_size": "hs",
            "chrom_sizes": str(chrom_sizes),
            "blacklist": str(blacklist) if blacklist_mode == "analysis" else "",
        }
    }

    _, config_path, _ = tmp_config(config=config, samples="\n".join(rows) + "\n")
    outdir = "results/analysis_filtered" if blacklist_mode == "analysis" else "results"
    target = f"{outdir}/multiqc/multiqc_report.html"
    expected_summary = f"{outdir}/multiqc/project_qc_summary.tsv"

    result = run_snakemake(
        config_path,
        extra_args=["--workflow-profile", "none", "--printshellcmds", target],
    )
    assert result.returncode == 0, result.stdout + result.stderr
    text = result.stdout + result.stderr

    mqc_jobs = re.findall(r"(?m)^rule multiqc:\n((?:[ \t]+[^\n]*\n)+)", text)
    assert len(mqc_jobs) == 1, text
    mqc_inputs = re.search(r"^    input: (.+)$", mqc_jobs[0], re.MULTILINE).group(1)
    mqc_input_set = set(mqc_inputs.split(", "))

    if expect_summary:
        assert "rule project_qc_summary:" in text
        assert expected_summary in mqc_input_set
        assert "prepare_multiqc_overview.py" in text
        assert f"PROJECT_QC={expected_summary}" in text
        # Project summary must precede multiqc in dry-run job plan.
        assert text.index("rule project_qc_summary:") < text.index("rule multiqc:")
    else:
        assert "rule project_qc_summary:" not in text
        assert expected_summary not in mqc_input_set
        assert f"PROJECT_QC={expected_summary}" not in text
