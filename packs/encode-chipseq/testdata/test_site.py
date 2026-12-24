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
from unittest.mock import patch

PACK = Path(__file__).resolve().parents[1]
NATIVE = Path(os.environ.get("ENCODE_PIPELINE_REPO_ROOT") or PACK.parents[1]).resolve(strict=True)
FIXTURES = PACK / "fixtures"
INVENTORY = Path("src/encode_pipeline/artifacts/artifact-inventory.yaml")
SNAKEMAKE = os.environ.get("HELIXWEAVE_TEST_SNAKEMAKE", "snakemake")


def stage_checkout(root):
    (root / "workflow").mkdir(parents=True)
    (root / "scripts").mkdir()
    for script in ("make_manifest.py", "qc_common.py"):
        shutil.copyfile(NATIVE / "scripts" / script, root / "scripts" / script)
    (root / INVENTORY).parent.mkdir(parents=True)
    shutil.copyfile(NATIVE / INVENTORY, root / INVENTORY)
    shutil.copyfile(PACK / "testdata/site.smk", root / "workflow/Snakefile")
    (root / "toy.bed").write_text("toy\t20\t25\n")
    return root


class CheckoutIsolation(unittest.TestCase):
    def test_incomplete_checkout_cannot_use_another_tree_on_pythonpath(self):
        with tempfile.TemporaryDirectory() as tmp:
            partial = stage_checkout(Path(tmp) / "partial")
            env = dict(os.environ, ENCODE_PIPELINE_REPO_ROOT=str(partial),
                       PYTHONPATH=os.pathsep.join(str(NATIVE / d) for d in ("scripts", "src")))
            for script, case, message in (
                ("test_site.py", "Site.test_cuttag_unfiltered", "Missing ENCODE package"),
                ("test_native.py", "--help", "Missing or foreign ENCODE module"),
            ):
                with self.subTest(script=script):
                    if script == "test_native.py":
                        init = "src/encode_pipeline/__init__.py"
                        shutil.copyfile(NATIVE / init, partial / init)
                    probe = subprocess.run([sys.executable, "-B", PACK / "testdata" / script, case],
                                           cwd=tmp, env=env, text=True, capture_output=True)
                    self.assertNotEqual(probe.returncode, 0)
                    self.assertIn(f"ImportError: {message}", probe.stderr)


class Site(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.checkout = stage_checkout(self.root / "approved checkout")
        self.pack = self.root / "pack"
        # Without a regular package Python can silently use a different checkout.
        if not (NATIVE / "src/encode_pipeline/__init__.py").is_file():
            raise ImportError(f"Missing ENCODE package under {NATIVE}")
        shutil.copytree(NATIVE / "src/encode_pipeline", self.checkout / "src/encode_pipeline",
                        dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__"))
        self.entry = self.checkout / "workflow/Snakefile"
        settings = self.root / "resources.yaml"
        settings.write_text(
            "genome_resources: {toy1: {effective_genome_size: 100, blacklist: toy.bed}}\n"
            "mapq: 42\ntrim: true\ncuttag: {seacr: {enabled: true}}\n"
        )
        # These sentinels must never run. The stand-in checks the PATH
        # passed to the inner process independently of installed tools.
        self.tools = [self.root / "first bin", self.root / "second bin"]
        for folder, name in zip(self.tools, ("bowtie2", "samtools")):
            folder.mkdir()
            (folder / name).symlink_to("/usr/bin/false")
        for name in ("picard", "bedtools", "macs3", "bamCoverage", "trim_galore", "idr"):
            (self.tools[0] / name).symlink_to("/usr/bin/false")
        self.prepare = [
            sys.executable, PACK / "site/prepare.py",
            "--helixweave", os.environ["HELIXWEAVE_BIN"],
            "--native", self.checkout, "--config", settings,
            "--tool-dir", self.tools[0], "--tool-dir", self.tools[1],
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

    def call(self, argv, failure=None, cwd=None, *, native_preview=False):
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        if native_preview:
            # The engine may have an older wheel. Only the selected checkout belongs here.
            env["PYTHONPATH"] = str(NATIVE / "src")
        else:
            env.pop("PYTHONPATH", None)
        process = subprocess.run(
            argv, cwd=cwd or self.attempt, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            env=env,
        )
        if failure:
            self.assertNotEqual(process.returncode, 0, process.stdout + process.stderr)
            self.assertIn(failure, process.stdout + process.stderr)
        else:
            self.assertEqual(process.returncode, 0, process.stdout + process.stderr)
            if argv == self.prepare:
                self.assertIn("Missing: SiteProfile", process.stderr)
        return process.stdout

    def test_native_preview_uses_selected_source_even_with_another_install(self):
        other = self.checkout / "src"
        # A second copy at the end of sys.path stands in for an installed wheel.
        probe = [sys.executable, "-S", "-c",
                 "import sys; sys.path.append(sys.argv[1]); "
                 "import encode_pipeline; print(encode_pipeline.__file__)", other]
        with patch.dict(os.environ, PYTHONPATH=str(other)):
            self.assertEqual(Path(self.call(probe, native_preview=True).strip()),
                             NATIVE / "src/encode_pipeline/__init__.py")
            self.assertEqual(self.call([sys.executable, "-S", "-c",
                                        "import os; print(os.getenv('PYTHONPATH', ''))"]).strip(), "")

    def test_delivery(self):
        candidate = json.loads(self.call(self.prepare))
        digest = hashlib.sha256((self.pack / "pack.lock.json").read_bytes()).hexdigest()
        self.assertEqual(candidate["PackLockSHA256"], digest)
        self.assertEqual(candidate["SiteProfile"], "<approved-snakemake-profile>")
        self.assertNotIn("Missing", candidate)
        self.assertFalse((self.pack.parent / f"{self.pack.name}.profile.json").exists())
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
            track = self.attempt / "results/analysis" / f"{token}.CPM.bw"
            self.assertEqual(track.read_text(), token)
            files.add(track)
            targets.append(Path(f"native/analysis_filtered/{token}/03_bigwig/{track.name}"))
            if row["role"] == "control":
                continue
            targets.append(Path(f"native/analysis_filtered/{token}/01_qc/{token}.qc_summary.tsv"))
            peak = track.parent / f"{token}_peaks.blacklist_filtered.narrowPeak"
            self.assertEqual(peak.read_bytes(), b"")
            table = track.parent / f"{token}.analysis.tsv"
            with table.open() as src:
                qc, = csv.DictReader(src, delimiter="\t")
            self.assertEqual(qc["sample"], token)
            self.assertEqual(qc["frip"], "0.000000")
            self.assertEqual(qc["control_type"], "control_sample")
            self.assertNotIn("/private/", table.read_text())
            files.update([peak, table])
        final = Path("native/analysis_filtered/experiments/E1/06_idr/final")
        for name in ("conservative.narrowPeak", "optimal.narrowPeak", "reproducibility_summary.tsv"):
            dest = self.attempt / "results/idr" / ("E1." + name)
            self.assertEqual(dest.read_bytes(), (self.attempt / final / name).read_bytes())
            files.add(dest)
            targets.append(final / name)
        self.assertEqual((self.attempt / "results/idr/E1.optimal.narrowPeak").stat().st_size, 0)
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
            SNAKEMAKE, "--dry-run", "--snakefile", NATIVE / "workflow/Snakefile",
            "--workflow-profile", "none", "--configfile", "config.json",
            "--cores", "1", *targets,
        ], cwd=dry, native_preview=True)
        self.assertFalse(any((dry / target).exists() for target in targets))

    def test_native_layout_can_change_without_renaming_public_results(self):
        # Only the synthetic producer and the upstream inventory change.
        for path in (self.entry, self.checkout / INVENTORY):
            text = path.read_text()
            path.write_text(text.replace("/03_bigwig/", "/tracks/")
                            .replace(".CPM.bw", ".signal.bw")
                            .replace("/final/optimal.narrowPeak", "/final/choice.narrowPeak"))
        self.call(self.prepare)
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        self.call(self.engine)
        upstream = self.attempt / "native/analysis_filtered"
        results = self.attempt / "results"
        for token in ("s000001", "s000002", "s000003", "s000004"):
            source = upstream / token / "tracks" / f"{token}.signal.bw"
            public = results / "analysis" / f"{token}.CPM.bw"
            self.assertEqual(source.read_bytes(), token.encode())
            self.assertEqual(public.read_bytes(), source.read_bytes())
        self.assertFalse(list(results.rglob("*.signal.bw")))
        self.assertEqual((upstream / "experiments/E1/06_idr/final/choice.narrowPeak").read_bytes(),
                         (results / "idr/E1.optimal.narrowPeak").read_bytes())
        self.assertFalse((results / "idr/E1.choice.narrowPeak").exists())

    def idr_error(self, fault, reason):
        self.call(self.prepare)
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        (self.root / "fault").write_text(fault)
        self.call(self.engine, reason)
        self.assertFalse(any(p.is_file() for p in (self.attempt / "results").rglob("*")))

    def test_missing_true_threshold_despite_final(self):
        self.idr_error("idr_missing", "missing private ENCODE output")

    def test_idr_wrong_experiment(self):
        self.idr_error("idr_owner", "unexpected ENCODE IDR experiment")

    def test_idr_final_count_used_as_threshold(self):
        self.idr_error("idr_count", "unexpected ENCODE IDR count")

    def test_idr_disabled_for_the_same_group(self):
        self.call(self.prepare)
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        params = self.attempt / "plan/params.json"
        cfg = json.loads(params.read_text())
        cfg["chipseq_idr"] = False
        del cfg["idr"]
        params.write_text(json.dumps(cfg))
        self.call(self.engine)
        self.assertTrue((self.attempt / "results/analysis/s000001.analysis.tsv").is_file())
        self.assertFalse((self.attempt / "results/idr").exists())

    def test_technical_repeats_and_control_do_not_make_two_bioreps(self):
        self.call(self.prepare)
        sheet = self.attempt / "plan/samples.tsv"
        with sheet.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        # Leave two technical replicates of biorep 1 and the Input.
        with sheet.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(row for row in rows if row["biological_replicate"] != "2")
        self.call(self.engine, "expected exactly two biological replicates for IDR")

    def cuttag(self, mode="off", fault=None, fragment_source="s000001.cuttag_fragment_size.tsv"):
        self.call(self.prepare)
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        params = json.loads((FIXTURES / "cuttag.json").read_text())
        params["blacklist_mode"] = mode
        (self.attempt / "plan/params.json").write_text(json.dumps(params))
        shutil.copyfile(FIXTURES / "cuttag.tsv", self.attempt / "plan/samples.tsv")
        if fault:
            (self.root / "fault").write_text(fault)
            reason = {"missing": "missing private ENCODE output",
                      "fragment": "unexpected ENCODE fragment source",
                      "delivered_peak_count": "unexpected ENCODE peak count"}.get(
                          fault, "unexpected ENCODE summary source")
            self.call(self.engine, reason)
            self.assertFalse(any(p.is_file() for p in (self.attempt / "results").rglob("*")))
            return
        self.call(self.engine)
        folder = self.attempt / "results/analysis"
        self.assertEqual({p.name for p in folder.iterdir()}, {
            "s000001.CPM.bw", "s000001_peaks.broadPeak", "s000001.analysis.tsv",
            "s000001.cuttag_fragment_size.tsv",
        })
        self.assertEqual((folder / "s000001.cuttag_fragment_size.tsv").read_bytes(),
                         (self.attempt / "native/s000001/01_qc" / fragment_source).read_bytes())
        self.assertEqual((folder / "s000001_peaks.broadPeak").read_bytes(), b"toy\t0\t4\n")
        with (folder / "s000001.analysis.tsv").open() as stream:
            row, = csv.DictReader(stream, delimiter="\t")
        self.assertEqual((row["control_type"], row["delivered_peak_count"]), ("none", "1"))
        self.assertEqual(row["frip"], "NA" if mode == "copies" else "0.000000")

    def test_cuttag_unfiltered(self):
        self.cuttag()

    def test_native_fragment_name_does_not_rename_public_result(self):
        for path in (self.entry, self.checkout / INVENTORY):
            path.write_text(path.read_text().replace(".cuttag_fragment_size.tsv", ".fragment.tsv"))
        self.cuttag(fragment_source="s000001.fragment.tsv")

    def test_cuttag_copies(self):
        self.cuttag("copies")

    def test_missing_peak(self):
        self.cuttag(fault="missing")

    def test_wrong_peak_count(self):
        self.cuttag(fault="delivered_peak_count")

    def test_wrong_peak_source(self):
        self.cuttag(fault="peaks")

    def test_wrong_summary_owner(self):
        self.cuttag(fault="sample")

    def test_wrong_fragment_owner(self):
        self.cuttag(fault="fragment")

    def test_missing_or_changed_entry(self):
        self.entry.unlink()
        self.call(self.prepare, "missing regular native entry")
        self.assertFalse(self.pack.exists())
        shutil.copyfile(PACK / "testdata/site.smk", self.entry)
        self.call(self.prepare)
        self.entry.write_text("raise RuntimeError('changed')\n")
        self.call(self.engine, "changed ENCODE site file")
        self.assertFalse((self.attempt / ".encode").exists())

    def test_redirected_tool_dir(self):
        self.call(self.prepare)
        for folder in ("reads", "index"):
            shutil.copytree(FIXTURES / folder, self.attempt / folder)
        moved = self.tools[0].rename(self.root / "moved")
        self.tools[0].symlink_to(moved)
        self.call(self.engine, "missing or redirected ENCODE tool directory")
        self.assertFalse((self.attempt / "results").exists())

    def test_unstaged(self):
        self.call(self.prepare)
        self.call(self.engine, "missing staged ENCODE index")
        self.assertFalse((self.attempt / "results").exists())


class SiteReuse(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.hw = os.environ["HELIXWEAVE_BIN"]
        self.checkout = stage_checkout(self.root / "approved-checkout")
        self.resources = self.root / "resources.yaml"
        self.resources.write_text(
            "samples: /private/old/samples.tsv\n"
            "outdir: /private/old/out\n"
            "genome_resources:\n"
            "  toy1:\n"
            "    effective_genome_size: 100\n"
            "    blacklist: toy.bed\n"
            "  toy2:\n"
            "    effective_genome_size: 200\n"
            "    blacklist: toy.bed\n"
        )
        self.volumes = {}
        for role in ("db_root", "work_root", "bundle_root", "reference_root"):
            folder = self.root / "volumes" / role
            folder.mkdir(parents=True)
            self.volumes[role] = str(folder)
        self.intake = self.root / "private-intake"
        self.intake.mkdir()
        (self.intake / "secret_sample.fq").write_text("@read\nACGT\n+\nIIII\n")
        shutil.copytree(FIXTURES / "index", Path(self.volumes["reference_root"]) / "index")
        self.encode_ref = json.loads((FIXTURES / "conformance.json").read_text())[0]["reference"]
        self.bulk_ref = {
            "name": "synthetic-bulk",
            "version": "bulk-v1",
            "assembly": "toy",
            "contract": "rnaseq-reference-v1",
            "members": [
                {
                    "slot": "fasta",
                    "relative_path": "index/toy.1.bt2",
                    "size_bytes": 43,
                    "sha256": self.encode_ref["members"][0]["sha256"],
                }
            ],
            "closure_sha256": "c" * 64,
        }
        self.sample_count = self.root / "sample-count-pack"
        shutil.copytree(PACK.parent / "sample-count", self.sample_count)
        self.sample_count_lock = hashlib.sha256((self.sample_count / "pack.lock.json").read_bytes()).hexdigest()
        self.custom_profile = self.write_json(
            self.root / "custom-profile.json",
            {
                "Engine": "custom",
                "Version": "1",
                "Runtime": "local",
                "Program": "/usr/bin/python3",
                "Entry": str(self.sample_count / "upstream/count.py"),
                "Endpoint": "lab-host",
                "Profile": "a" * 64,
                "Config": {"AllowSubreaper": True},
            },
        )
        self.smk_program = shutil.which(SNAKEMAKE) or "/usr/bin/snakemake"
        self.base_snakemake_profile = {
            "Engine": "snakemake",
            "Version": "9.17.1",
            "Runtime": "local",
            "Program": self.smk_program,
            "Entry": str(self.root / "old-snakemake-pack/workflow/Snakefile"),
            "Endpoint": "lab-host",
            "Profile": "b" * 64,
            "Config": {
                "CgroupParent": "/sys/fs/cgroup/helixweave",
                "AllowSubreaper": False,
                "Grace": 5000000000,
            },
        }

    def write_json(self, path, payload):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload, indent=2) + "\n")
        return path

    def make_mock_pack(self, name, pack_id, version="1.0.0"):
        folder = self.root / name
        (folder / "workflow").mkdir(parents=True)
        (folder / "workflow/Snakefile").write_text("# other snakemake workflow\n")
        lock = {"id": pack_id, "version": version}
        lock_path = self.write_json(folder / "pack.lock.json", lock)
        return folder, hashlib.sha256(lock_path.read_bytes()).hexdigest()

    def make_site(self, name="site.json", execution_packs=None, references=None,
                  single_reference=None, readonly_packs=None):
        doc = {
            "Listen": "127.0.0.1:18080",
            "Origin": "http://127.0.0.1:18080",
            "PackDir": str(self.sample_count),
            "PackLockSHA256": self.sample_count_lock,
            "SiteProfile": str(self.custom_profile),
            "PlanFiles": {"SampleSheet": "plan/other.tsv", "Parameters": "plan/other.json"},
            "EngineParams": {"other_flag": "never-inherit"},
            "ReferenceRevisions": [],
            "ScanRoots": {"intake": str(self.intake)},
            "Volumes": self.volumes,
            "ExecutionPacks": execution_packs or [],
        }
        if single_reference is not None:
            doc["Reference"] = single_reference
        elif references is not None:
            doc["References"] = references
        else:
            doc["References"] = [self.bulk_ref, self.encode_ref]
        if readonly_packs is not None:
            doc["ReadOnlyPacks"] = readonly_packs
        return self.write_json(self.root / name, doc)

    def run_prepare(self, dest, extra_args=(), expect_fail=None, reference="toy1", config=None):
        argv = [
            sys.executable, PACK / "site/prepare.py",
            "--helixweave", self.hw,
            "--native", self.checkout,
            "--config", config or self.resources,
        ]
        if reference is not None:
            argv.extend(["--reference", reference])
        argv.extend(extra_args)
        argv.append(dest)
        proc = subprocess.run(
            argv, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        )
        if expect_fail:
            self.assertNotEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertIn(expect_fail, proc.stderr + proc.stdout)
            return proc
        self.assertEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
        entry = json.loads(proc.stdout)
        self.assertEqual(set(entry), {"PackDir", "PackLockSHA256", "SiteProfile", "ReferenceRevisions", "EngineParams"})
        if entry["SiteProfile"] == "<approved-snakemake-profile>":
            self.assertIn("Missing: SiteProfile", proc.stderr)
            self.assertIn("--profile", proc.stderr)
        else:
            self.assertEqual(proc.stderr, "")
        return entry

    def run_hw(self, *args, expect_ok=True):
        proc = subprocess.run(
            [self.hw, *args], text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        data = json.loads(proc.stdout)
        if expect_ok:
            self.assertEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertTrue(data.get("ok"), data)
        else:
            self.assertNotEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertFalse(data.get("ok"), data)
        return data

    def test_no_reuse_keeps_preview_and_explicit_missing(self):
        # 1. Plain call with no --site / --profile preserves placeholder preview and reports Missing.
        plain_dest = self.root / "plain-pack"
        plain = self.run_prepare(plain_dest)
        self.assertEqual(plain["PackDir"], str(plain_dest))
        self.assertEqual(plain["SiteProfile"], "<approved-snakemake-profile>")
        self.assertEqual(plain["ReferenceRevisions"], ["toy1"])
        self.assertEqual(plain["EngineParams"], {"outdir": "results"})
        self.assertNotIn("Missing", plain)
        self.assertFalse((self.root / "plain-pack.profile.json").exists())
        self.assertNotIn("tool_dirs", json.loads((plain_dest / "workflow/native.json").read_text()))

        # 2. Site with Nextflow + custom + RecoveryOnly Snakemake never inherits any of them.
        nf_pack, nf_lock = self.make_mock_pack("nf-pack", "bulk-rnaseq", "1.0.0")
        nf_profile = self.write_json(
            self.root / "nf-profile.json",
            {
                "Engine": "nextflow",
                "Version": "25.04.6",
                "Runtime": "docker",
                "Program": "/usr/bin/nextflow",
                "Entry": str(nf_pack / "main.nf"),
                "Endpoint": "lab-host",
                "Profile": "<unfilled-nextflow-profile>",
                "Config": {"CgroupParent": "<delegated-cgroup>"},
            },
        )
        old_smk, old_smk_lock = self.make_mock_pack("history-smk", "other-snakemake", "1.0.0")
        old_smk_profile = self.write_json(
            self.root / "history-smk-profile.json",
            dict(self.base_snakemake_profile, Entry=str(old_smk / "workflow/Snakefile")),
        )
        site = self.make_site(
            "no-active-smk-site.json",
            execution_packs=[
                {
                    "PackDir": str(nf_pack),
                    "PackLockSHA256": nf_lock,
                    "SiteProfile": str(nf_profile),
                    "ReferenceRevisions": ["bulk-v1"],
                },
                {
                    "PackDir": str(old_smk),
                    "PackLockSHA256": old_smk_lock,
                    "SiteProfile": str(old_smk_profile),
                    "ReferenceRevisions": [],
                    "RecoveryOnly": True,
                },
            ],
        )
        site_before = site.read_bytes()
        preview_dest = self.root / "site-preview-only"
        preview = self.run_prepare(preview_dest, extra_args=["--site", site], reference=None)
        self.assertEqual(preview["SiteProfile"], "<approved-snakemake-profile>")
        self.assertEqual(preview["ReferenceRevisions"], ["toy1"])
        self.assertNotIn("Missing", preview)
        self.assertFalse((self.root / "site-preview-only.profile.json").exists())
        self.assertEqual(site.read_bytes(), site_before)

        # Requesting --profile-out or --entry-out when no reusable Snakemake env exists fails closed.
        fail_dest = self.root / "no-env-fail"
        self.run_prepare(
            fail_dest,
            extra_args=["--site", site, "--profile-out", self.root / "unused.profile.json"],
            reference=None,
            expect_fail="requires a reusable Snakemake profile",
        )
        self.run_prepare(
            fail_dest,
            extra_args=["--site", site, "--entry-out", self.root / "unused.entry.json"],
            reference=None,
            expect_fail="requires a reusable Snakemake profile",
        )
        self.assertFalse(fail_dest.exists())

    def test_bind_only_selected_native_templates(self):
        inventory = self.checkout / INVENTORY
        original = inventory.read_text()
        before = self.root / "before"
        self.run_prepare(before)
        binding = (before / "workflow/native.json").read_bytes()
        self.assertEqual(len(json.loads(binding)["paths"]), 7)
        inventory.write_text(original.replace("/02_align/", "/irrelevant/"))
        after = self.root / "after"
        self.run_prepare(after)
        self.assertEqual(binding, (after / "workflow/native.json").read_bytes())
        for invalid in ("../other", "<experiment>", "{wildcard}"):
            with self.subTest(invalid=invalid):
                inventory.write_text(original.replace("/03_bigwig/", f"/{invalid}/"))
                dest = self.root / "invalid"
                self.run_prepare(dest, expect_fail="invalid native artifact path")
                self.assertFalse(dest.exists())
        inventory.write_text(original.replace("id: cpm_bigwig\n", "id: unused_track\n"))
        self.run_prepare(self.root / "missing", expect_fail="missing native artifact templates")

    def test_only_selected_native_resources_are_bound(self):
        profile = self.write_json(self.root / "source.json", self.base_snakemake_profile)
        args = ["--profile", profile]
        invalid = [
            ("genome_resources: {}\ngenome_resources: {toy1: {effective_genome_size: 100}}", "duplicate"),
            ("genome_resources:\n  toy1: {effective_genome_size: 100}\n  toy1: {effective_genome_size: 200}", "duplicate"),
            ("genome_resources: {toy1: {effective_genome_size: 100, effective_genome_size: 200}}", "duplicate"),
            ("genome_resources: {toy1: {effective_genome_size: 100, samples: /private/old}}", "unknown"),
            ("genome_resources: {toy1: {effective_genome_size: 100, previous_run: /private/old}}", "unknown"),
            ("genome_resources: {toy1: {effective_genome_size: {samples: /private/old}}}", "effective_genome_size"),
            ("genome_resources: {toy1: {effective_genome_size: true}}", "effective_genome_size"),
            ("genome_resources: {toy1: {effective_genome_size: 100, gtf: [/private/old]}}", "gtf"),
            ("genome_resources: {toy1: {effective_genome_size: 100, organelle_chroms: [[/private/old]]}}",
             "organelle_chroms"),
        ]
        for i, (config, error) in enumerate(invalid):
            with self.subTest(config=config):
                dest = self.root / f"bad-resource-{i}"
                entry = self.root / f"entry-{i}.json"
                self.resources.write_text(config)
                result = self.run_prepare(dest, [*args, "--entry-out", entry], expect_fail=error)
                self.assertNotIn("/private/old", result.stderr + result.stdout)
                self.assertFalse(dest.exists() or entry.exists() or dest.with_suffix(".profile.json").exists())

        self.resources.write_text(
            "samples: /private/old\n"
            "genome_resources:\n"
            "  toy2: &base {effective_genome_size: mm, blacklist: toy.bed, chrom_sizes: ''}\n"
            "  toy1: {<<: *base, effective_genome_size: hs, organelle_chroms: [chrM, MT], "
            "gtf: toy.gtf, reference_fasta: toy.fa}\n"
        )
        dest = self.root / "resources-pack"
        self.run_prepare(dest, args)
        binding = json.loads((dest / "workflow/native.json").read_text())
        self.assertEqual(binding["genome_resources"], {"toy1": {
            "effective_genome_size": "hs", "organelle_chroms": ["chrM", "MT"],
            "blacklist": str(self.checkout / "toy.bed"), "chrom_sizes": "",
            "gtf": str(self.checkout / "toy.gtf"), "reference_fasta": str(self.checkout / "toy.fa"),
        }})

    def test_auto_reuse_requires_confirmed_source_and_one_environment(self):
        other, lock = self.make_mock_pack("other", "another-workflow")
        profile = self.write_json(self.root / "other.json", dict(
            self.base_snakemake_profile, Entry=str(other / "workflow/Snakefile"), Profile="7" * 64,
        ))
        registered = dict(PackDir=str(other), PackLockSHA256=lock, SiteProfile=str(profile))
        missing = {k: v for k, v in registered.items() if k != "PackLockSHA256"}
        for i, item in enumerate([missing, dict(registered, PackDir=""),
                                  dict(registered, PackLockSHA256="<approval>"),
                                  dict(registered, PackLockSHA256="0" * 64)]):
            with self.subTest(source=i):
                dest = self.root / f"bad-source-{i}"
                site = self.make_site(execution_packs=[item])
                self.run_prepare(dest, ["--site", site], expect_fail="PackLockSHA256")
                self.assertFalse(dest.exists())

        seed = self.write_json(self.root / "seed.json", self.base_snakemake_profile)
        dest = self.root / "new-copy"
        active = self.run_prepare(self.root / "active", ["--profile", seed])
        site = self.make_site(execution_packs=[active, registered])
        args = ["--site", site, "--version", "1.0.0-alpha.6"]
        self.run_prepare(dest, args, expect_fail="specify --profile")
        self.assertFalse(dest.exists())
        out = self.run_prepare(dest, [*args, "--profile", profile])
        bound = json.loads(Path(out["SiteProfile"]).read_text())
        self.assertEqual(bound["Profile"], "7" * 64)
        self.assertEqual(bound["Entry"], str(dest / "workflow/Snakefile"))

    def test_reference_prefix(self):
        argv = [sys.executable, PACK / "site/reference.py", "--reference-root", self.volumes["reference_root"],
                "--name", "synthetic", "--version", "toy1", "--assembly", "toy", "--prefix", "index/toy"]

        def build(ok=True):
            proc = subprocess.run(argv, capture_output=True, text=True)
            if ok:
                self.assertEqual(proc.returncode, 0, proc.stderr)
                return json.loads(proc.stdout)
            self.assertNotEqual(proc.returncode, 0)
            self.assertFalse(proc.stdout)

        self.assertEqual(build(), self.encode_ref)
        index = Path(self.volumes["reference_root"]) / "index"
        for path in sorted(index.glob("*.bt2")):
            path.rename(path.with_suffix(".bt2l"))
            if path.name == "toy.1.bt2":
                build(False)  # mixed family
        self.assertTrue(all(m["relative_path"].endswith(".bt2l") for m in build()["members"]))
        first = index / "toy.1.bt2l"
        first.unlink()
        build(False)
        first.symlink_to(index / "toy.2.bt2l")
        build(False)
        argv[-1] = "../index/toy"
        build(False)

    def test_approved_tool_dirs(self):
        site = self.make_site()
        bad = self.root / "bad:path"
        bad.mkdir()
        for folder in (bad, Path("."), self.intake, Path(self.volumes["work_root"])):
            with self.subTest(folder=folder):
                dest = self.root / "denied"
                self.run_prepare(dest, ["--site", site, "--tool-dir", folder], expect_fail="--tool-dir")
                self.assertFalse(dest.exists())
        tools = self.root / "tools"
        tools.mkdir()
        a = self.run_prepare(self.root / "a")
        b = self.run_prepare(self.root / "b", ["--tool-dir", tools])
        self.assertNotEqual(a["PackLockSHA256"], b["PackLockSHA256"])

    def test_relative_site_roots_protect_all_outputs(self):
        profile = self.write_json(self.root / "source.json", self.base_snakemake_profile)
        site = self.make_site()
        doc = json.loads(site.read_text())
        work = Path(self.volumes["work_root"])
        doc["Volumes"]["work_root"] = os.path.relpath(work)
        doc["ScanRoots"]["intake"] = os.path.relpath(self.intake)
        self.write_json(site, doc)
        args = ["--site", site, "--profile", profile]
        dest = self.root / "new-copy"
        self.run_prepare(self.intake / "copy", args, expect_fail="must stay outside")
        self.run_prepare(dest, [*args, "--entry-out", work / "entry.json"], expect_fail="must stay outside")
        self.run_prepare(dest, [*args, "--profile-out", self.intake / "p.json"], expect_fail="must stay outside")
        self.assertFalse(dest.exists())
        self.assertEqual(list(work.iterdir()), [])
        self.assertEqual(list(self.intake.iterdir()), [self.intake / "secret_sample.fq"])

    def test_manual_vs_reused_profile_and_site_add_execution(self):
        other_pack, other_lock = self.make_mock_pack("other-smk", "other-snakemake", "1.0.0")
        source_profile_data = dict(
            self.base_snakemake_profile,
            Entry=str(other_pack / "workflow/Snakefile"),
            TableValidator={"ID": "helixweave-tables", "Version": "1", "SHA256": "d" * 64},
        )
        source_profile = self.write_json(self.root / "other-smk.profile.json", source_profile_data)
        site = self.make_site(
            "active-smk-site.json",
            execution_packs=[
                {
                    "PackDir": str(other_pack),
                    "PackLockSHA256": other_lock,
                    "SiteProfile": str(source_profile),
                    "PlanFiles": {"SampleSheet": "plan/other.tsv", "Parameters": "plan/other.json"},
                    "EngineParams": {"extra": "do-not-copy"},
                    "ReferenceRevisions": [],
                }
            ],
        )
        site_before = site.read_bytes()
        profile_before = source_profile.read_bytes()

        # Manual path: prepare without reuse, copy/edit profile and entry snippet by hand.
        manual_dest = self.root / "encode-manual"
        manual_raw = self.run_prepare(manual_dest)
        self.assertEqual(manual_raw["SiteProfile"], "<approved-snakemake-profile>")
        manual_profile_data = dict(self.base_snakemake_profile, Entry=str(manual_dest / "workflow/Snakefile"))
        manual_profile = self.write_json(self.root / "manual.profile.json", manual_profile_data)
        # Keep every other field exactly as emitted by the old preview command.
        manual_entry_data = dict(manual_raw, SiteProfile=str(manual_profile))
        manual_entry = self.write_json(self.root / "manual.entry.json", manual_entry_data)

        # Reused path: infer unique encode-preview-v1 reference & active Snakemake env from --site.
        reused_dest = self.root / "encode-reused"
        reused_entry_path = self.root / "reused.entry.json"
        reused_stdout = self.run_prepare(
            reused_dest,
            extra_args=["--site", site, "--entry-out", reused_entry_path],
            reference=None,
        )
        self.assertNotIn("Missing", reused_stdout)
        self.assertEqual(json.loads(reused_entry_path.read_text()), reused_stdout)
        reused_profile_path = self.root / "encode-reused.profile.json"
        self.assertEqual(reused_stdout["SiteProfile"], str(reused_profile_path))
        self.assertEqual(reused_stdout["PackLockSHA256"], manual_entry_data["PackLockSHA256"])
        self.assertEqual(reused_stdout["ReferenceRevisions"], ["toy1"])
        self.assertEqual(reused_stdout["EngineParams"], {"outdir": "results"})

        reused_profile_data = json.loads(reused_profile_path.read_text())
        self.assertEqual(reused_profile_data["Entry"], str(reused_dest / "workflow/Snakefile"))
        self.assertNotIn("TableValidator", reused_profile_data)
        self.assertEqual(
            dict(reused_profile_data, Entry=""),
            dict(manual_profile_data, Entry=""),
        )
        # Original files untouched and nothing auto-activated.
        self.assertEqual(site.read_bytes(), site_before)
        self.assertEqual(source_profile.read_bytes(), profile_before)

        # Both manual and reused entries pass the existing helixweave pack add-execution gate cleanly.
        manual_out = self.root / "site-manual-draft.json"
        reused_out = self.root / "site-reused-draft.json"
        for entry_file, out_file in ((manual_entry, manual_out), (reused_entry_path, reused_out)):
            preview = self.run_hw(
                "pack", "add-execution", str(entry_file),
                "--config", str(site),
                "--version", "1.0.0-alpha.5",
                "--lock-sha256", manual_entry_data["PackLockSHA256"],
                "--json",
            )
            self.assertEqual(preview["action"], "add_execution")
            self.assertEqual(preview["apply"], "restart")
            self.assertEqual(preview["reference_revisions"], ["toy1"])
            self.assertFalse(preview["written"])
            self.assertEqual(preview.get("hint", ""), "")
            written = self.run_hw(
                "pack", "add-execution", str(entry_file),
                "--config", str(site),
                "--version", "1.0.0-alpha.5",
                "--lock-sha256", manual_entry_data["PackLockSHA256"],
                "--out", str(out_file),
                "--json",
            )
            self.assertTrue(written["written"])

        manual_added = json.loads(manual_out.read_text())["ExecutionPacks"][-1]
        reused_added = json.loads(reused_out.read_text())["ExecutionPacks"][-1]
        self.assertEqual(
            {k: v for k, v in reused_added.items() if k not in ("PackDir", "SiteProfile")},
            {k: v for k, v in manual_added.items() if k not in ("PackDir", "SiteProfile")},
        )
        self.assertNotIn("ScanRoots", reused_added)
        self.assertNotIn("Volumes", reused_added)
        self.assertNotIn("PlanFiles", reused_added)
        self.assertEqual(site.read_bytes(), site_before)

    def test_rebind_after_copy_switch_and_switch_execution(self):
        # Copy 1 using standalone --profile.
        seed_profile = self.write_json(self.root / "seed.profile.json", self.base_snakemake_profile)
        seed_before = seed_profile.read_bytes()
        copy1 = self.root / "encode-copy-1"
        entry1_path = self.root / "entry1.json"
        entry1 = self.run_prepare(
            copy1,
            extra_args=["--profile", seed_profile, "--entry-out", entry1_path],
        )
        prof1 = Path(entry1["SiteProfile"])
        self.assertEqual(json.loads(prof1.read_text())["Entry"], str(copy1 / "workflow/Snakefile"))
        self.assertEqual(seed_profile.read_bytes(), seed_before)

        # Copy 2 reusing Copy 1's generated profile via --profile: rebinds to Copy 2, Copy 1 intact.
        copy2_standalone = self.root / "encode-copy-2-standalone"
        prof2_custom = self.root / "custom-copy2.profile.json"
        entry2_standalone = self.run_prepare(
            copy2_standalone,
            extra_args=["--profile", prof1, "--profile-out", prof2_custom],
        )
        self.assertEqual(entry2_standalone["SiteProfile"], str(prof2_custom))
        self.assertEqual(json.loads(prof2_custom.read_text())["Entry"], str(copy2_standalone / "workflow/Snakefile"))
        self.assertEqual(json.loads(prof1.read_text())["Entry"], str(copy1 / "workflow/Snakefile"))

        # Activate Copy 1 in an isolated site draft, then prepare Copy 2 with --site and switch-execution.
        site_v0 = self.make_site("site-v0.json")
        site_v1 = self.root / "site-v1.json"
        self.run_hw(
            "pack", "add-execution", str(entry1_path),
            "--config", str(site_v0),
            "--version", "1.0.0-alpha.5",
            "--lock-sha256", entry1["PackLockSHA256"],
            "--out", str(site_v1),
            "--json",
        )
        # Rebuilding against site_v1 with the same default version 1.0.0-alpha.5 must fail closed.
        copy2_conflict = self.root / "encode-copy-2-same-ver"
        self.run_prepare(
            copy2_conflict,
            extra_args=["--site", site_v1],
            reference=None,
            expect_fail="already registered",
        )
        self.assertFalse(copy2_conflict.exists())

        # Rebuilding with a distinct --version reuses Copy 1's active Snakemake env and passes switch-execution.
        updated_res = self.root / "resources-v2.yaml"
        updated_res.write_text("genome_resources: {toy1: {effective_genome_size: 120, blacklist: toy.bed}}\n")
        copy2 = self.root / "encode-copy-2"
        entry2_path = self.root / "entry2.json"
        entry2 = self.run_prepare(
            copy2,
            extra_args=["--site", site_v1, "--version", "1.0.0-alpha.6", "--entry-out", entry2_path],
            reference=None,
            config=updated_res,
        )
        prof2 = Path(entry2["SiteProfile"])
        self.assertNotEqual(entry2["PackLockSHA256"], entry1["PackLockSHA256"])
        self.assertEqual(json.loads(prof2.read_text())["Entry"], str(copy2 / "workflow/Snakefile"))
        self.assertEqual(json.loads(prof1.read_text())["Entry"], str(copy1 / "workflow/Snakefile"))

        site_v2 = self.root / "site-v2.json"
        switched = self.run_hw(
            "pack", "switch-execution", str(entry2_path),
            "--workflow", "encode-chipseq",
            "--config", str(site_v1),
            "--version", "1.0.0-alpha.6",
            "--lock-sha256", entry2["PackLockSHA256"],
            "--out", str(site_v2),
            "--json",
        )
        self.assertEqual(switched["action"], "switch_execution")
        self.assertEqual(switched["version"], "1.0.0-alpha.6")
        self.assertEqual(switched["previous"]["version"], "1.0.0-alpha.5")
        self.assertEqual(switched.get("hint", ""), "")
        execs = json.loads(site_v2.read_text())["ExecutionPacks"]
        self.assertEqual(len(execs), 2)
        self.assertFalse(execs[0].get("RecoveryOnly", False))
        self.assertEqual(execs[0]["PackDir"], str(copy2))
        self.assertEqual(execs[0]["SiteProfile"], str(prof2))
        self.assertTrue(execs[1]["RecoveryOnly"])
        self.assertEqual(execs[1]["PackDir"], str(copy1))
        self.assertEqual(execs[1]["SiteProfile"], str(prof1))

        # Reusing a RecoveryOnly version (1.0.0-alpha.5) against site_v2 must also fail closed.
        copy3_rec_conflict = self.root / "encode-copy-3-rec-ver"
        self.run_prepare(
            copy3_rec_conflict,
            extra_args=["--site", site_v2, "--version", "1.0.0-alpha.5"],
            reference=None,
            expect_fail="already registered",
        )
        self.assertFalse(copy3_rec_conflict.exists())

    def test_container_runtimes_docker_and_apptainer(self):
        site = self.make_site("container-site.json")
        # Docker runtime with case-insensitive keys and explicit zero values in Config.
        docker_sha = "1" * 64
        docker_prof = self.write_json(
            self.root / "docker-smk.json",
            {
                "engine": "snakemake",
                "version": "9.17.1",
                "runtime": "docker",
                "program": "/opt/conda/bin/snakemake",
                "endpoint": "lab-docker",
                "profile": "e" * 64,
                "image": f"ghcr.io/lab/encode-smk@sha256:{docker_sha}",
                "config": {"cgroupparent": "", "allowsubreaper": False, "grace": 0},
            },
        )
        docker_dest = self.root / "encode-docker"
        docker_entry = self.root / "docker-entry.json"
        out = self.run_prepare(
            docker_dest,
            extra_args=["--site", site, "--profile", docker_prof, "--entry-out", docker_entry],
            reference=None,
        )
        bound = json.loads(Path(out["SiteProfile"]).read_text())
        self.assertEqual(bound["Runtime"], "docker")
        self.assertEqual(bound["Image"], f"ghcr.io/lab/encode-smk@sha256:{docker_sha}")
        self.assertEqual(bound["Config"], {"CgroupParent": "", "AllowSubreaper": False, "Grace": 0})
        self.assertEqual(bound["Entry"], str(docker_dest / "workflow/Snakefile"))
        res = self.run_hw(
            "pack", "add-execution", str(docker_entry),
            "--config", str(site),
            "--version", "1.0.0-alpha.5",
            "--lock-sha256", out["PackLockSHA256"],
            "--json",
        )
        self.assertEqual(res.get("hint", ""), "")

        # Apptainer runtime with pinned SIF + ApptainerPath.
        app_dir = self.root / "opt-app"
        app_dir.mkdir(mode=0o700)
        app_bin = app_dir / "apptainer"
        app_bin.write_text("#!/bin/sh\nexit 0\n")
        app_bin.chmod(0o700)
        app_prof = self.write_json(
            self.root / "apptainer-smk.json",
            {
                "Engine": "snakemake",
                "Version": "9.17.1",
                "Runtime": "apptainer",
                "Program": "/opt/conda/bin/snakemake",
                "Endpoint": "lab-apptainer",
                "Profile": "f" * 64,
                "Image": "/srv/images/encode-0.4.1.sif",
                "ImageSHA": "2" * 64,
                "ApptainerPath": str(app_bin),
                "Config": {"AllowSubreaper": True},
            },
        )
        app_dest = self.root / "encode-apptainer"
        app_entry = self.root / "apptainer-entry.json"
        out = self.run_prepare(
            app_dest,
            extra_args=["--site", site, "--profile", app_prof, "--entry-out", app_entry],
            reference=None,
        )
        bound = json.loads(Path(out["SiteProfile"]).read_text())
        self.assertEqual(bound["Runtime"], "apptainer")
        self.assertEqual(bound["Image"], "/srv/images/encode-0.4.1.sif")
        self.assertEqual(bound["ImageSHA"], "2" * 64)
        self.assertEqual(bound["ApptainerPath"], str(app_bin))
        res = self.run_hw(
            "pack", "add-execution", str(app_entry),
            "--config", str(site),
            "--version", "1.0.0-alpha.5",
            "--lock-sha256", out["PackLockSHA256"],
            "--json",
        )
        self.assertEqual(res.get("hint", ""), "")

    def test_missing_profile_fields_and_placeholders_rejected(self):
        cases = [
            ("missing-version", {k: v for k, v in self.base_snakemake_profile.items() if k != "Version"}, "Version"),
            ("placeholder-endpoint", dict(self.base_snakemake_profile, Endpoint="<endpoint>"), "Endpoint"),
            ("bad-profile-sha", dict(self.base_snakemake_profile, Profile="not-a-sha"), "Profile"),
            ("relative-program", dict(self.base_snakemake_profile, Program="snakemake"), "Program"),
            ("bad-runtime", dict(self.base_snakemake_profile, Runtime="podman"), "Runtime"),
            ("missing-config", {k: v for k, v in self.base_snakemake_profile.items() if k != "Config"}, "Config"),
            (
                "placeholder-cgroup",
                dict(self.base_snakemake_profile, Config={"CgroupParent": "<delegated-cgroup>"}),
                "Config.CgroupParent",
            ),
            (
                "relative-cgroup",
                dict(self.base_snakemake_profile, Config={"CgroupParent": "relative/cg"}),
                "Config.CgroupParent",
            ),
            (
                "bool-grace",
                dict(self.base_snakemake_profile, Config={"AllowSubreaper": True, "Grace": True}),
                "Config.Grace",
            ),
            (
                "negative-grace",
                dict(self.base_snakemake_profile, Config={"AllowSubreaper": True, "Grace": -1}),
                "Config.Grace",
            ),
            (
                "docker-unpinned-image",
                dict(self.base_snakemake_profile, Runtime="docker", Image="ghcr.io/lab/smk:latest"),
                "Image",
            ),
            (
                "apptainer-missing-sha",
                dict(self.base_snakemake_profile, Runtime="apptainer", Image="/srv/x.sif"),
                "ImageSHA",
            ),
            (
                "apptainer-bad-path",
                dict(
                    self.base_snakemake_profile,
                    Runtime="apptainer",
                    Image="/srv/x.sif",
                    ImageSHA="3" * 64,
                    ApptainerPath="/opt/bin/not-apptainer",
                ),
                "ApptainerPath",
            ),
        ]
        for label, payload, expected in cases:
            with self.subTest(label=label):
                prof = self.write_json(self.root / f"bad-{label}.json", payload)
                dest = self.root / f"dest-{label}"
                self.run_prepare(dest, extra_args=["--profile", prof], expect_fail=expected)
                self.assertFalse(dest.exists())
                self.assertFalse((self.root / f"dest-{label}.profile.json").exists())

    def test_mismatches_and_conflicts_rejected(self):
        # 1. Wrong engine / Nextflow-only fields / contradictory local container / docker ImageSHA conflict / unknown & dup keys.
        bad_profiles = [
            ("wrong-engine", dict(self.base_snakemake_profile, Engine="nextflow"), "Engine='snakemake'"),
            ("nf-config", dict(self.base_snakemake_profile, IncludeNextflowConfig=True), "IncludeNextflowConfig"),
            ("nf-profile", dict(self.base_snakemake_profile, NextflowProfile="test"), "NextflowProfile"),
            ("task-images", dict(self.base_snakemake_profile, TaskImages={"A": {"Image": "x", "SHA256": "a" * 64}}), "TaskImages"),
            ("local-with-image", dict(self.base_snakemake_profile, Image="/srv/a.sif"), "must not set Image"),
            (
                "docker-sha-conflict",
                dict(
                    self.base_snakemake_profile,
                    Runtime="docker",
                    Image=f"ghcr.io/lab/smk@sha256:{'1' * 64}",
                    ImageSHA="2" * 64,
                ),
                "conflicts with pinned Docker Image digest",
            ),
            ("unknown-key", dict(self.base_snakemake_profile, ExtraField="oops"), "unknown fields"),
        ]
        for label, payload, expected in bad_profiles:
            with self.subTest(label=label):
                prof = self.write_json(self.root / f"conflict-{label}.json", payload)
                dest = self.root / f"dest-conflict-{label}"
                self.run_prepare(dest, extra_args=["--profile", prof], expect_fail=expected)
                self.assertFalse(dest.exists())

        dup_prof = self.root / "dup-keys.json"
        dup_prof.write_text('{"Engine":"snakemake","engine":"snakemake"}\n')
        self.run_prepare(self.root / "dest-dup", extra_args=["--profile", dup_prof], expect_fail="duplicate")

        # 2. Multiple conflicting active Snakemake profiles in --site vs identical normalized environments.
        p1, l1 = self.make_mock_pack("smk-a", "smk-a")
        p2, l2 = self.make_mock_pack("smk-b", "smk-b")
        prof_a = self.write_json(
            self.root / "smk-a.json",
            dict(self.base_snakemake_profile, Entry=str(p1 / "workflow/Snakefile")),
        )
        prof_b_same = self.write_json(
            self.root / "smk-b-same.json",
            dict(self.base_snakemake_profile, Entry=str(p2 / "workflow/Snakefile")),
        )
        prof_b_diff = self.write_json(
            self.root / "smk-b-diff.json",
            dict(self.base_snakemake_profile, Entry=str(p2 / "workflow/Snakefile"), Profile="9" * 64),
        )
        site_same = self.make_site(
            "site-two-same-smk.json",
            execution_packs=[
                {"PackDir": str(p1), "PackLockSHA256": l1, "SiteProfile": str(prof_a), "ReferenceRevisions": []},
                {"PackDir": str(p2), "PackLockSHA256": l2, "SiteProfile": str(prof_b_same), "ReferenceRevisions": []},
            ],
        )
        same_dest = self.root / "dest-two-same"
        out = self.run_prepare(same_dest, extra_args=["--site", site_same], reference=None)
        self.assertEqual(json.loads(Path(out["SiteProfile"]).read_text())["Entry"], str(same_dest / "workflow/Snakefile"))

        site_conflict = self.make_site(
            "site-two-diff-smk.json",
            execution_packs=[
                {"PackDir": str(p1), "PackLockSHA256": l1, "SiteProfile": str(prof_a), "ReferenceRevisions": []},
                {"PackDir": str(p2), "PackLockSHA256": l2, "SiteProfile": str(prof_b_diff), "ReferenceRevisions": []},
            ],
        )
        conflict_dest = self.root / "dest-two-diff"
        self.run_prepare(
            conflict_dest,
            extra_args=["--site", site_conflict],
            reference=None,
            expect_fail="multiple conflicting active Snakemake profiles",
        )
        self.assertFalse(conflict_dest.exists())
        # Explicit --profile disambiguates cleanly.
        disambig_dest = self.root / "dest-disambig"
        out = self.run_prepare(disambig_dest, extra_args=["--site", site_conflict, "--profile", prof_b_diff], reference=None)
        self.assertEqual(json.loads(Path(out["SiteProfile"]).read_text())["Profile"], "9" * 64)

        # 3. Reference conflicts and mismatches (including singular Reference and Reference+References).
        site_single = self.make_site("site-ref-single.json", single_reference=self.encode_ref)
        single_dest = self.root / "dest-ref-single"
        out_single = self.run_prepare(single_dest, extra_args=["--site", site_single, "--profile", prof_a], reference=None)
        self.assertEqual(out_single["ReferenceRevisions"], ["toy1"])

        site_both_doc = json.loads(site_single.read_text())
        site_both_doc["References"] = [dict(self.encode_ref, version="toy2")]
        site_both = self.write_json(self.root / "site-ref-both.json", site_both_doc)
        self.run_prepare(
            self.root / "dest-ref-both",
            extra_args=["--site", site_both, "--profile", prof_a],
            reference=None,
            expect_fail="cannot set both Reference and References",
        )

        site_one = self.make_site("site-ref-one.json")
        self.run_prepare(
            self.root / "dest-ref-unreg",
            extra_args=["--site", site_one],
            reference="toy2",
            expect_fail="not registered",
        )
        self.run_prepare(
            self.root / "dest-ref-wrong-contract",
            extra_args=["--site", site_one],
            reference="bulk-v1",
            expect_fail="not compatible with encode-preview-v1",
        )
        ref_toy2 = dict(self.encode_ref, version="toy2")
        site_two_refs = self.make_site("site-ref-two.json", references=[self.encode_ref, ref_toy2])
        self.run_prepare(
            self.root / "dest-ref-ambig",
            extra_args=["--site", site_two_refs],
            reference=None,
            expect_fail="multiple compatible encode-preview-v1 references",
        )
        out = self.run_prepare(
            self.root / "dest-ref-explicit-toy2",
            extra_args=["--site", site_two_refs, "--profile", prof_a],
            reference="toy2",
        )
        self.assertEqual(out["ReferenceRevisions"], ["toy2"])

        site_no_encode_ref = self.make_site("site-ref-none.json", references=[self.bulk_ref])
        self.run_prepare(
            self.root / "dest-ref-none",
            extra_args=["--site", site_no_encode_ref],
            reference=None,
            expect_fail="no compatible encode-preview-v1 reference",
        )
        site_dup_ref = self.make_site("site-ref-dup.json", references=[self.encode_ref, dict(self.encode_ref)])
        self.run_prepare(
            self.root / "dest-ref-dup",
            extra_args=["--site", site_dup_ref],
            reference=None,
            expect_fail="duplicate reference version",
        )
        only_toy2_res = self.root / "resources-only-toy2.yaml"
        only_toy2_res.write_text("genome_resources: {toy2: {effective_genome_size: 200}}\n")
        self.run_prepare(
            self.root / "dest-ref-missing-yaml",
            extra_args=["--site", site_one, "--profile", prof_a],
            reference=None,
            config=only_toy2_res,
            expect_fail="missing genome_resources",
        )

        # 4. Version and output path boundaries.
        self.run_prepare(
            self.root / "dest-preview-ver",
            extra_args=["--version", "1.0.0-alpha.2"],
            expect_fail="distinct from preview",
        )
        self.run_prepare(
            self.root / "dest-bad-ver",
            extra_args=["--version", "not semver"],
            expect_fail="invalid --version",
        )
        self.run_prepare(
            Path(self.volumes["work_root"]) / "inside-vol",
            extra_args=["--site", site_one, "--profile", prof_a],
            reference=None,
            expect_fail="must stay outside",
        )
        self.run_prepare(
            self.intake / "inside-intake",
            extra_args=["--site", site_one, "--profile", prof_a],
            reference=None,
            expect_fail="must stay outside",
        )
        self.run_prepare(
            self.root / "dest-prof-in-site",
            extra_args=["--site", site_one, "--profile", prof_a, "--profile-out", site_one],
            reference=None,
            expect_fail="will not be overwritten",
        )
        existing_entry = self.root / "already-here.json"
        existing_entry.write_text("{}\n")
        self.run_prepare(
            self.root / "dest-existing-entry",
            extra_args=["--profile", prof_a, "--entry-out", existing_entry],
            expect_fail="will not be overwritten",
        )
        self.assertFalse((self.root / "dest-existing-entry").exists())
        self.assertFalse((self.root / "dest-existing-entry.profile.json").exists())
        self.assertEqual(existing_entry.read_text(), "{}\n")

        self.run_prepare(
            self.root / "dest,bad",
            extra_args=["--profile", prof_a],
            expect_fail="commas, colons or newlines",
        )
        dangling_dest = self.root / "dangling-dest"
        dangling_dest.symlink_to(self.root / "nonexistent-target")
        self.run_prepare(dangling_dest, extra_args=["--profile", prof_a], expect_fail="already exists")
        dangling_prof = self.root / "dangling.profile.json"
        dangling_prof.symlink_to(self.root / "nonexistent-prof")
        self.run_prepare(
            self.root / "dest-dangling-prof",
            extra_args=["--profile", prof_a, "--profile-out", dangling_prof],
            expect_fail="will not be overwritten",
        )
        dangling_entry = self.root / "dangling.entry.json"
        dangling_entry.symlink_to(self.root / "nonexistent-entry")
        self.run_prepare(
            self.root / "dest-dangling-entry",
            extra_args=["--profile", prof_a, "--entry-out", dangling_entry],
            expect_fail="will not be overwritten",
        )
        self.assertFalse((self.root / "dest-dangling-entry").exists())

    def test_generic_cli_reports_missing_bindings_and_keeps_preview(self):
        # Confirm generic CLI boundaries directly against the built helixweave binary.
        prof = self.write_json(self.root / "gap.profile.json", self.base_snakemake_profile)
        ro_copy = self.root / "ro-encode-preview"
        shutil.copytree(PACK, ro_copy)
        ro_lock = hashlib.sha256((ro_copy / "pack.lock.json").read_bytes()).hexdigest()
        site_with_ro = self.make_site(
            "site-with-ro.json",
            readonly_packs=[{"PackDir": str(ro_copy), "PackLockSHA256": ro_lock}],
        )
        dest = self.root / "encode-gap-pack"
        entry_path = self.root / "gap-entry.json"
        entry = self.run_prepare(
            dest,
            extra_args=["--site", site_with_ro, "--profile", prof, "--entry-out", entry_path],
            reference=None,
        )
        # A valid local Pack without its separate execution profile is incomplete.
        before = site_with_ro.read_bytes()
        draft = self.run_hw(
            "init", str(self.root / "new-site-dir"), "--pack", str(dest),
            "--config", str(site_with_ro), "--json", expect_ok=False,
        )
        self.assertCountEqual(draft["missing"], ["SiteProfile", "ReferenceRevisions"])
        install = self.run_hw(
            "pack", "install", str(dest), "--config", str(site_with_ro),
            "--json", expect_ok=False,
        )
        self.assertEqual(install["missing"], ["SiteProfile"])
        self.assertEqual(site_with_ro.read_bytes(), before)

        # add-execution cannot replace a read-only entry in place.
        blocked = self.run_hw(
            "pack", "add-execution", str(entry_path),
            "--config", str(site_with_ro),
            "--version", "1.0.0-alpha.5",
            "--lock-sha256", entry["PackLockSHA256"],
            "--json",
            expect_ok=False,
        )
        self.assertEqual(blocked["code"], "READ_ONLY_PACK")
        site_no_ro = self.root / "site-no-ro.json"
        disabled = self.run_hw(
            "pack", "disable", "encode-chipseq",
            "--config", str(site_with_ro),
            "--out", str(site_no_ro),
            "--json",
        )
        self.assertEqual(disabled["action"], "remove")
        added = self.run_hw(
            "pack", "add-execution", str(entry_path),
            "--config", str(site_no_ro),
            "--version", "1.0.0-alpha.5",
            "--lock-sha256", entry["PackLockSHA256"],
            "--json",
        )
        self.assertEqual(added["action"], "add_execution")
        self.assertEqual(added.get("hint", ""), "")


if __name__ == "__main__":
    unittest.main()
