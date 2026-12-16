"""Exercise start-site in a disposable kit. No server or engine is needed."""
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


class PrepareSite(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        kit = self.root / "kit"
        linux = Path(__file__).resolve().parent
        pack = Path("packs/bulk-rnaseq")
        source = linux.parents[1] / pack
        (kit / pack / "site").mkdir(parents=True)
        for name in ("execution-pack.json", "nextflow.json"):
            shutil.copy(source / "site" / name, kit / pack / "site")
        self.engine_version = json.loads((source / "site/nextflow.json").read_text())["Version"]
        self.launcher = shutil.copy(linux / "start-site", kit)
        binary = kit / "helixweave"
        binary.write_text("#!/bin/sh\ntouch invoked\nexit 1\n")
        binary.chmod(0o700)

        directory = self.root / "new pack"
        self.summary = {
            "pack_id": "bulk-rnaseq", "version": "2.0.0+site.1",
            "PackDir": str(directory), "Entry": str(directory / "upstream/marker.nf"),
            "candidate_lock_sha256": "a" * 64,
        }
        self.reference = json.loads((source / "fixtures/conformance.json").read_text())[1]["reference"]
        self.report = self.root / "pack.json"
        self.manifest = self.root / "ref.json"
        self.report.write_text(json.dumps(self.summary))
        self.manifest.write_text(json.dumps(self.reference))
        self.dest = self.root / "new site"
        self.prepare = ("--prepare", self.dest, "--bulk", self.report, self.manifest)

    def launch(self, *args, success=False):
        result = subprocess.run([self.launcher, *args], cwd=self.root, stdin=subprocess.DEVNULL,
                                capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertFalse((self.root / "invoked").exists())
        return result

    def test_bulk_draft(self):
        # Even extra site or engine settings in the report must not override the templates.
        self.report.write_text(json.dumps(dict(self.summary, PackLockSHA256="b" * 64, Program="other")))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertIn("--bootstrap", output)
        path = self.dest / "site.json"
        profile_path = self.dest / "bulk-nextflow.json"
        site, profile = (json.loads(p.read_text()) for p in (path, profile_path))
        self.assertEqual(site["PackDir"], self.summary["PackDir"])
        self.assertEqual(site["SiteProfile"], str(profile_path))
        self.assertEqual(profile["Entry"], self.summary["Entry"])
        self.assertEqual(site["Reference"], self.reference)
        self.assertEqual(site["ReferenceRevisions"], [self.reference["version"]])
        self.assertIn(self.summary["version"], output)
        self.assertIn(self.reference["version"], output)
        self.assertEqual(profile["Version"], self.engine_version)
        self.assertEqual(profile["Program"], "<offline-nextflow-launcher>")
        self.assertEqual(site["Volumes"]["reference_root"], "<reference-directory>")
        self.assertEqual(site["ScanRoots"]["intake"], "<input-directory>")
        self.assertEqual(site["PackLockSHA256"], "<approved-pack-lock-sha256>")

        # Resolve all other placeholders with inert values and leave just the lock pending.
        site["Volumes"]["reference_root"] = str(self.root / "references")
        site["ScanRoots"]["intake"] = str(self.root / "reads")
        profile.update(Program="/unused", Endpoint="local", Profile="c" * 64,
                       Runtime="docker", Config={}, TaskImages={})
        profile_path.write_text(json.dumps(profile))
        placeholder = site.pop("PackLockSHA256")
        for lock in ({}, {"PackLockSHA256": ""}, {"PackLockSHA256": " \t "},
                     {"PackLockSHA256": None}, {"PackLockSHA256": placeholder}):
            with self.subTest(lock=lock):
                path.write_text(json.dumps({**site, **lock}))
                before = {p: p.read_bytes() for p in (path, profile_path, self.report, self.manifest)}
                error = self.launch("--bootstrap", "alice", path).stderr
                self.assertEqual(error.splitlines()[1:], ["  site.PackLockSHA256"])
                self.assertEqual(list((self.dest / "db_root").iterdir()), [])
                for file, original in before.items():
                    self.assertEqual(file.read_bytes(), original)
        original = path.read_bytes()
        self.assertIn("已存在", self.launch(*self.prepare).stderr)
        self.assertEqual(path.read_bytes(), original)

    def test_production_review_is_not_an_execution_approval(self):
        self.report.write_text(json.dumps(dict(self.summary, ready=False)))
        pack = Path(self.summary["PackDir"])
        pack.mkdir()
        (pack / "pack.lock.json").write_text(json.dumps({"id": "bulk-rnaseq"}))
        (pack / "production-images.json").write_text(json.dumps({"ready": False, "processes": {}}))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertIn("ready=false", output)
        self.assertIn("production-images.json", output)
        self.assertNotIn("--bootstrap", output)
        path = self.dest / "site.json"
        site = json.loads(path.read_bytes())
        self.assertEqual(site["PackLockSHA256"], "<approved-pack-lock-sha256>")
        self.assert_review_stops(pack, "production-images.json")
        self.assertEqual(list((self.dest / "db_root").iterdir()), [])

    def test_input_draft_in_another_site(self):
        pack = self.root / "renamed input draft"
        pack.mkdir(parents=True)
        (pack / "pack.lock.json").write_text(json.dumps({"id": "bulk-rnaseq-test"}))
        self.assert_review_stops(pack, "test-checks.json")

    def test_review_reports_do_not_block_a_separate_execution_pack(self):
        pack = self.root / "catalog"
        pack.mkdir()
        (pack / "pack.lock.json").write_text(json.dumps({"id": "bulk-rnaseq"}))
        (pack / "production-images.json").write_text(json.dumps({"ready": False}))
        other = self.root / "approved"
        other.mkdir()
        (other / "pack.lock.json").write_text(json.dumps({"id": "sample-count"}))
        (other / "production-images.json").write_text(json.dumps({"ready": False}))
        path = self.root / "other-site.json"
        path.write_text(json.dumps({"PackDir": str(other), "PackLockSHA256": "a" * 64,
                                    "ReadOnlyPacks": [{"PackDir": str(pack)}]}))
        result = subprocess.run([self.launcher, "--bootstrap", "alice", path], cwd=self.root,
                                stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=10)
        self.assertTrue((self.root / "invoked").exists(), result.stderr)
        self.assertIn("账号初始化失败", result.stderr)  # Deliberate stub rejection.

    def assert_review_stops(self, pack, notice):
        # No placeholders or original reference to prevent auth or serve.
        path = self.root / "other-site.json"
        entry = {"PackDir": str(pack), "PackLockSHA256": "a" * 64}
        for config in (entry, {"PackDir": str(self.root / "other"), "PackLockSHA256": "b" * 64,
                               "ExecutionPacks": [entry]}):
            path.write_text(json.dumps(config))
            for args in [(), ("--bootstrap", "alice")]:
                self.assertIn(notice, self.launch(*args, path).stderr)

    def test_wrong_inputs_do_not_create_a_site(self):
        error = self.launch(self.dest, "--bulk", self.report, self.manifest).stderr
        self.assertIn("--prepare", error)
        swapped = self.launch("--prepare", self.dest, "--bulk", self.manifest, self.report)
        self.assertIn("prepare-pack", swapped.stderr)
        self.manifest.write_text(json.dumps(dict(self.reference, contract="other")))
        self.assertIn("pack reference", self.launch(*self.prepare).stderr)
        self.manifest.write_text("{")
        self.assertIn(self.manifest.name, self.launch(*self.prepare).stderr)
        self.assertFalse(self.dest.exists())

    def test_empty_template(self):
        self.launch("--prepare", self.dest, success=True)
        site = json.loads((self.dest / "site.json").read_text())
        self.assertEqual(site["PackDir"], "<approved-bulk-pack-directory>")
        self.assertEqual(site["ReferenceRevisions"], ["<approved-revision>"])


if __name__ == "__main__":
    unittest.main()
