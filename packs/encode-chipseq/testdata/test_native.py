"""Cross-check just the Pack's synthetic plans against the checkout's native rules."""

import csv
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import yaml

PACK = Path(__file__).resolve().parents[1]
REPO = PACK.parents[1]
FIXTURES = PACK / "fixtures"
sys.path[:0] = [str(REPO / "src"), str(REPO / "scripts")]

from chipseq_idr_summary import count_peaks  # noqa: E402
from encode_pipeline.config.validate import validate_config  # noqa: E402
from encode_pipeline.errors import ValidationError  # noqa: E402
from encode_pipeline.manifest.make import MANIFEST_COLUMNS, build_manifest_rows  # noqa: E402
from encode_pipeline.samples.admission import validate_reference_control_admission  # noqa: E402
from encode_pipeline.samples.load import load_and_validate_samples  # noqa: E402


def fixture_plan(name):
    """Supply the missing native bindings only in a temporary synthetic directory."""
    params = json.loads((FIXTURES / f"{name}.json").read_text())
    prefix = params.pop("bowtie2_index")
    for folder in ("reads", "index"):
        shutil.copytree(FIXTURES / folder, folder)
    with (FIXTURES / f"{name}.tsv").open() as src, open("samples.tsv", "w") as dst:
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
        native = json.loads((REPO / "workflow/schemas/config.schema.json").read_text())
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
            [("S", 1, 1, "Input"), ("S1", 2, 1, "Input"), ("S2", 1, 2, "Input")],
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
            {"S", "S1", "S2"},
        )
        self.assertEqual(
            outputs["S", "", "final_bam"]["path"], "results/S/02_align/S.final.bam"
        )
        self.assertEqual(
            outputs["S", "", "analysis_filtered_bam"]["path"],
            "results/analysis_filtered/S/02_align/S.analysis.bam",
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
        self.assertEqual((samples[0]["id"], samples[0]["control_sample"]), ("2", ""))
        self.assertFalse(cfg["cuttag"]["seacr"]["enabled"])
        self.assertEqual(cfg["tool_parameters"]["macs3"]["qvalue"], 0.02)
        outputs = roles(cfg)
        self.assertIn(("2", "", "analysis_bam"), outputs)
        self.assertNotIn(("2", "", "analysis_filtered_bam"), outputs)
        self.assertIn(("2", "", "macs3_peak"), outputs)
        self.assertIn(("2", "", "fragment_cpm_bigwig"), outputs)
        self.assertNotIn(
            ("2", "", "fragment_cpm_bigwig"), roles(dict(cfg, fragment_cpm="off"))
        )
        self.assertFalse(
            any("seacr" in role or role.startswith("idr_") for _, _, role in outputs)
        )
        with self.assertRaisesRegex(ValidationError, "requires replicate_analysis"):
            validate_config(dict(cfg, chipseq_idr=True))


if __name__ == "__main__":
    unittest.main()
