"""Cross-check just the Pack's synthetic plans against the checkout's native rules."""

import csv
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

PACK = Path(__file__).resolve().parents[1]
NATIVE = Path(os.environ.get("ENCODE_PIPELINE_REPO_ROOT") or PACK.parents[1]).resolve(strict=True)
FIXTURES = PACK / "fixtures"
sys.path[:0] = [str(NATIVE / "src"), str(NATIVE / "scripts")]

# Check the actual import origins, including helpers loaded as top-level scripts.
helpers = ("calc_organelle_metrics", "qc_common", "chipseq_idr_summary", "blacklist_filter")
for name in ("encode_pipeline", *helpers):
    expected = NATIVE / ("src/encode_pipeline/__init__.py" if name == "encode_pipeline"
                         else f"scripts/{name}.py")
    spec = importlib.util.find_spec(name)
    if not spec or not spec.origin or Path(spec.origin).resolve() != expected:
        raise ImportError(f"Missing or foreign ENCODE module: {expected}")

import calc_organelle_metrics  # noqa: E402
from encode_pipeline.config.reference_policy import resolve_organelle_mode  # noqa: E402
from encode_pipeline.qc.contract import MITO_QC_V2_COLUMNS  # noqa: E402
from chipseq_idr_summary import count_peaks  # noqa: E402
from encode_pipeline.config.validate import validate_config  # noqa: E402
from encode_pipeline.errors import ValidationError  # noqa: E402
from encode_pipeline.manifest.make import (  # noqa: E402
    MANIFEST_COLUMNS,
    build_manifest_rows,
    write_manifest_tsv,
)
from encode_pipeline.samples.admission import validate_reference_control_admission  # noqa: E402
from encode_pipeline.samples.load import load_and_validate_samples  # noqa: E402


def fixture_plan(name):
    """Supply the missing native bindings only in a temporary synthetic directory."""
    params = json.loads((FIXTURES / f"{name}.json").read_text())
    return bind_plan(params, FIXTURES / f"{name}.tsv")


def stage_fixture_tree(folder):
    """Populate a temp cwd, or reuse the host's read-only staged inputs.

    Delivery runs start from an Attempt directory where the host already
    staged declared inputs read-only. Never overwrite that tree or ignore a
    conflict: reuse it only when each staged file matches the fixture bytes.
    """
    source = FIXTURES / folder
    target = Path(folder)
    if target.is_symlink():
        raise FileExistsError(f"staged input is a symlink: {target}")
    if not target.exists():
        shutil.copytree(source, target)
        return
    if not target.is_dir():
        raise FileExistsError(f"staged input is not a directory: {target}")
    for path in target.rglob("*"):
        if path.is_symlink():
            raise ValueError(f"staged input is a symlink: {path}")
        if path.is_dir():
            continue
        expected = source / path.relative_to(target)
        if not expected.is_file() or path.read_bytes() != expected.read_bytes():
            raise ValueError(f"staged input differs from fixture: {path}")


def bind_plan(params, sheet):
    prefix = params.pop("bowtie2_index")
    for folder in ("reads", "index"):
        stage_fixture_tree(folder)
    with sheet.open() as src, open("samples.tsv", "w") as dst:
        rows = csv.reader(src, delimiter="\t")
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow([*next(rows), "bowtie2_index"])
        for row in rows:
            writer.writerow([*row, prefix])
    Path("toy.bed").write_text("toy\t20\t25\n")
    cfg = validate_config(
        dict(
            params,
            samples="samples.tsv",
            genome_resources={
                "toy1": {"effective_genome_size": 100, "blacklist": "toy.bed"}
            },
        )
    )
    samples = load_and_validate_samples(
        cfg["samples"],
        strict_inputs=True,
        use_control=cfg["use_control"],
        chipseq_idr_enabled=cfg["chipseq_idr"],
    )
    validate_reference_control_admission(
        samples,
        cfg,
        reference_mode=cfg["reference_mode"],
        external_control_policy=cfg["external_control_policy"],
    )
    return cfg, samples


def synthetic_native(params, sheet, manifest, reports, fault):
    """Use native validation, TSV writer and manifest with synthetic idxstats."""
    cfg, samples = bind_plan(dict(params, outdir="native"), Path(sheet))
    by_id = {s["id"]: s for s in samples}
    treatments = [s["id"] for s in samples if s["role"] == "treatment"]
    for i, (sid, path) in enumerate(reports.items()):
        mode = resolve_organelle_mode(
            by_id[sid],
            config_mode=cfg["organelle_mode"],
            sample_map=by_id,
            treatment_ids=treatments,
        )
        counts = {"toy": 18 + i, "chrM": 2} if i != 1 else {"toy": 0, "chrM": 0}
        owner = "s000002" if fault == "wrong-row" and i == 0 else sid
        with patch.object(calc_organelle_metrics, "run_idxstats", return_value=counts):
            status = calc_organelle_metrics.main(
                [
                    "--sample",
                    owner,
                    "--mode",
                    mode,
                    "--bam",
                    "synthetic",
                    "--chroms",
                    "chrM",
                    "--output",
                    path,
                ]
            )
        if status:
            raise ValueError("synthetic report failed")
    if fault == "wrong-stage":
        report = Path(reports["s000001"])
        report.write_text(
            report.read_text().replace("pre_duplicate_mapq_bam", "final_bam")
        )
    rows, _, _ = build_manifest_rows(cfg)
    if fault in ("wrong-branch", "wrong-manifest"):
        row = next(r for r in rows if r["output_type"].endswith("mito_fraction"))
        if fault == "wrong-branch":
            row["path"] = row["path"].replace("analysis_filtered/", "")
        else:
            row["sample_id"] = "s000001"
    write_manifest_tsv(rows, manifest)


def roles(cfg):
    rows, _, _ = build_manifest_rows(cfg)
    return {(r["sample_id"], r["experiment_id"], r["output_type"]): r for r in rows}


class Preview(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(folder.name)

    def test_projection(self):
        native = json.loads((NATIVE / "workflow/schemas/config.schema.json").read_text())
        declaration = yaml.safe_load((PACK / "workflow.yaml").read_text())
        for group in declaration["schema"]["sections"]:
            for key in group["expose"]:
                schema = native["properties"][key]
                if "default" in schema:
                    self.assertEqual(group["defaults"][key], schema["default"], key)
        formats = json.loads((PACK / "dictionary.json").read_text())["formats"]
        self.assertEqual(
            [c["name"] for c in formats["manifest"]["columns"]], MANIFEST_COLUMNS
        )

        self.assertEqual(
            [c["name"] for c in formats["mito_v2"]["columns"]], list(MITO_QC_V2_COLUMNS)
        )
        self.assertEqual(
            {k for k, f in formats.items() if f["visibility"] == "public"}, {"mito_v2"}
        )

    def test_chip_idr(self):
        cfg, samples = fixture_plan("chip-idr")
        self.assertEqual(
            (cfg["trim"], cfg["mapq"], cfg["multiqc"]), ("false", 0, False)
        )
        self.assertEqual(
            cfg["idr"], {"seed": 17, "threshold": 0.01, "rank": "signal.value"}
        )
        self.assertEqual(
            [
                (
                    s["id"],
                    s["biological_replicate"],
                    s["technical_replicate"],
                    s["control_sample"],
                )
                for s in samples
                if s["role"] == "treatment"
            ],
            [
                ("s000001", 1, 1, "s000004"),
                ("s000002", 2, 1, "s000004"),
                ("s000003", 1, 2, "s000004"),
            ],
        )
        # Model already filtered files. No quality judgement is inferred from them.
        final = Path("results/analysis_filtered/experiments/E1/06_idr/final")
        final.mkdir(parents=True)
        (final / "conservative.narrowPeak").write_text(
            "toy\t1\t5\tx\t0\t.\t1\t1\t1\t2\n"
        )
        empty = final / "optimal.narrowPeak"
        empty.touch()
        outputs = roles(cfg)
        self.assertEqual(
            {sample for sample, exp, key in outputs if key == "final_bam" and not exp},
            {"s000001", "s000002", "s000003"},
        )
        self.assertEqual(
            outputs["s000001", "", "final_bam"]["path"],
            "results/s000001/02_align/s000001.final.bam",
        )
        self.assertEqual(
            outputs["s000001", "", "analysis_filtered_bam"]["path"],
            "results/analysis_filtered/s000001/02_align/s000001.analysis.bam",
        )
        self.assertIn(("", "E1", "pooled_final_bam"), outputs)
        self.assertEqual(outputs["", "", "multiqc_report"]["status"], "not_applicable")
        for role, count in (("idr_conservative", 1), ("idr_optimal", 0)):
            row = outputs["", "E1", role]
            self.assertEqual(row["status"], "present")
            self.assertEqual(count_peaks(row["path"]), count)
        empty.unlink()
        self.assertEqual(roles(cfg)["", "E1", "idr_optimal"]["status"], "missing")
        self.assertNotIn(("", "E1", "idr_optimal"), roles(dict(cfg, chipseq_idr=False)))

    def test_cuttag(self):
        cfg, samples = fixture_plan("cuttag")
        self.assertTrue(cfg["use_control"])
        self.assertEqual(
            (samples[0]["id"], samples[0]["control_sample"]), ("s000001", "")
        )
        self.assertFalse(cfg["cuttag"]["seacr"]["enabled"])
        self.assertEqual(cfg["tool_parameters"]["macs3"]["qvalue"], 0.02)
        outputs = roles(cfg)
        self.assertIn(("s000001", "", "analysis_bam"), outputs)
        self.assertNotIn(("s000001", "", "analysis_filtered_bam"), outputs)
        self.assertIn(("s000001", "", "macs3_peak"), outputs)
        self.assertIn(("s000001", "", "fragment_cpm_bigwig"), outputs)
        self.assertNotIn(
            ("s000001", "", "fragment_cpm_bigwig"), roles(dict(cfg, fragment_cpm="off"))
        )
        self.assertFalse(
            any("seacr" in role or role.startswith("idr_") for _, _, role in outputs)
        )
        with self.assertRaisesRegex(ValidationError, "requires replicate_analysis"):
            validate_config(dict(cfg, chipseq_idr=True))


if __name__ == "__main__":
    unittest.main()
