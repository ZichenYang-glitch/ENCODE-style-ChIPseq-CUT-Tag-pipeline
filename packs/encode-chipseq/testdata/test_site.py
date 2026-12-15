"""Exercise the site Pack with a tiny native stand-in and the real manifest CLI."""

import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

PACK = Path(__file__).resolve().parents[1]
REPO = PACK.parents[1]
FIXTURES = PACK / "fixtures"
SNAKEMAKE = os.environ.get("HELIXWEAVE_TEST_SNAKEMAKE", "snakemake")


class Site(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.checkout = self.root / "approved checkout"
        self.pack = self.root / "pack"
        (self.checkout / "workflow").mkdir(parents=True)
        (self.checkout / "scripts").mkdir()
        (self.checkout / "src").symlink_to(REPO / "src")
        script = "scripts/make_manifest.py"
        shutil.copyfile(REPO / script, self.checkout / script)
        self.entry = self.checkout / "workflow/Snakefile"
        shutil.copyfile(PACK / "testdata/site.smk", self.entry)
        (self.checkout / "toy.bed").write_text("toy\t20\t25\n")
        settings = self.root / "resources.yaml"
        settings.write_text(
            "genome_resources: {toy1: {effective_genome_size: 100, blacklist: toy.bed}}\n"
            "mapq: 42\ntrim: true\ncuttag: {seacr: {enabled: true}}\n"
        )
        self.prepare = [
            sys.executable, PACK / "site/prepare.py",
            "--helixweave", os.environ["HELIXWEAVE_BIN"],
            "--native", self.checkout, "--config", settings,
            "--reference", "toy1", self.pack,
        ]
        self.attempt = self.root / "attempt"
        plan = self.attempt / "plan"
        plan.mkdir(parents=True)
        shutil.copyfile(FIXTURES / "chip-idr.json", plan / "params.json")
        shutil.copyfile(FIXTURES / "chip-idr.tsv", plan / "samples.tsv")
        self.engine = [
            SNAKEMAKE, "--snakefile", self.pack / "workflow/Snakefile",
            "--directory", self.attempt, "--configfile", plan / "params.json", "--cores", "1",
        ]

    def call(self, argv, failure=None, cwd=None):
        process = subprocess.run(
            argv, cwd=cwd or self.attempt, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        )
        if failure:
            self.assertNotEqual(process.returncode, 0, process.stdout)
            self.assertIn(failure, process.stdout)
        else:
            self.assertEqual(process.returncode, 0, process.stdout)
        return process.stdout

    def test_delivery(self):
        candidate = json.loads(self.call(self.prepare))
        digest = hashlib.sha256((self.pack / "pack.lock.json").read_bytes()).hexdigest()
        self.assertEqual(candidate["PackLockSHA256"], digest)
        self.assertFalse((self.pack / "testdata").exists())
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        # Upstream and public leftovers from another attempt cannot satisfy this one.
        name = "s000001.mito_fraction.tsv"
        for rel in ("native/analysis_filtered/s000001/05_qc", "results/qc"):
            old = self.root / rel / name
            old.parent.mkdir(parents=True)
            old.write_text(
                "schema_version\tsample\torganelle_reads\ttotal_mapped_reads\tfraction\t"
                "mode\tstatus\tinput_stage\tmatched_contigs\torganelle_chroms_explicit\n"
                "2\ts000001\t0\t99\t0.000000\texclude\tok\tpre_duplicate_mapq_bam\tchrM\tfalse\n"
            )
        self.call(self.engine)
        job = self.attempt / ".encode"
        cfg = json.loads((job / "config.json").read_text())
        params = json.loads((FIXTURES / "chip-idr.json").read_text())
        prefix = params.pop("bowtie2_index")
        resource = {"effective_genome_size": 100, "blacklist": str(self.checkout / "toy.bed")}
        self.assertEqual(cfg.pop("genome_resources"), {"toy1": resource})
        self.assertEqual(cfg, dict(params, samples="samples.tsv", outdir="native"))
        with (job / "samples.tsv").open() as sheet, (FIXTURES / "chip-idr.tsv").open() as plan:
            original = list(csv.DictReader(plan, delimiter="\t"))
            rows = list(csv.DictReader(sheet, delimiter="\t"))
        for row in original:
            row["bowtie2_index"] = str(self.attempt / prefix)
            row["fastq_1"] = str(self.attempt / row["fastq_1"])
        self.assertEqual(rows, original)
        files = set()
        targets = []
        for row in rows:
            token = row["sample"]
            filename = f"{token}.mito_fraction.tsv"
            report = self.attempt / "native/analysis_filtered" / token / "05_qc" / filename
            targets.append(report.relative_to(self.attempt))
            public = self.attempt / "results/qc" / filename
            self.assertIn(f"\n2\t{token}\t2\t20\t", report.read_text())
            self.assertEqual(public.read_bytes(), report.read_bytes())
            files.add(public)
        public_tree = (self.attempt / "results").rglob("*")
        self.assertEqual(files, {p for p in public_tree if p.is_file()})
        self.call(self.engine, "ENCODE requires a fresh Attempt")

        # The unmodified checkout validates the same projection, including
        # the control and IDR settings. Only build the DAG in a fresh cwd.
        dry = self.root / "dry"
        dry.mkdir()
        for name in ("samples.tsv", "config.json"):
            shutil.copyfile(job / name, dry / name)
        self.call([
            SNAKEMAKE, "--dry-run", "--snakefile", REPO / "workflow/Snakefile",
            "--workflow-profile", "none", "--configfile", "config.json",
            "--cores", "1", *targets,
        ], cwd=dry)
        self.assertFalse(any((dry / target).exists() for target in targets))

    def test_missing_or_changed_entry(self):
        self.entry.unlink()
        self.call(self.prepare, "missing regular native entry")
        self.assertFalse(self.pack.exists())
        shutil.copyfile(PACK / "testdata/site.smk", self.entry)
        self.call(self.prepare)
        self.entry.write_text("raise RuntimeError('changed')\n")
        self.call(self.engine, "changed ENCODE site file")
        self.assertFalse((self.attempt / ".encode").exists())

    def test_unstaged(self):
        self.call(self.prepare)
        self.call(self.engine, "missing staged ENCODE index")
        self.assertFalse((self.attempt / "results").exists())


if __name__ == "__main__":
    unittest.main()
