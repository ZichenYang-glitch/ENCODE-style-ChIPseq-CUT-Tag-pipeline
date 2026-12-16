"""Exercise start-site in a disposable kit. No server or engine is needed."""
import hashlib
import json
from pathlib import Path
import resource
import shlex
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
        binary.write_text('#!/bin/sh\necho "$1 $2" > invoked\nexit 79\n')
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

    def reaches_stub(self, path, bootstrap):
        args = ["--bootstrap", "alice"] if bootstrap else []
        result = subprocess.run([self.launcher, *args, path], cwd=self.root,
                                stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 1 if bootstrap else 79, result.stderr)
        invoked = self.root / "invoked"
        self.assertTrue(invoked.exists(), result.stderr)
        self.assertEqual(invoked.read_text().strip(), "auth bootstrap" if bootstrap else "serve --config")
        invoked.unlink()

    def execution(self, folder, pack_id="sample-count", version="1.0.0"):
        folder.mkdir(exist_ok=True)
        lock = folder / "pack.lock.json"
        lock.write_text(json.dumps({"id": pack_id, "version": version}))
        return {"PackDir": str(folder), "PackLockSHA256": hashlib.sha256(lock.read_bytes()).hexdigest()}

    def test_bulk_draft(self):
        self.execution(Path(self.summary["PackDir"]), "bulk-rnaseq", self.summary["version"])
        # Even extra site or engine settings in the report must not override the templates.
        self.report.write_text(json.dumps(dict(self.summary, PackLockSHA256="b" * 64, Program="other")))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertNotIn("--bootstrap", output)
        self.assertIn("ready=false", output)
        self.assertIn("doctor", output)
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
        self.report.write_text(json.dumps(dict(self.summary, version="2.0.0+production.2", ready=False)))
        pack = Path(self.summary["PackDir"])
        self.execution(pack, "bulk-rnaseq", "2.0.0+production.2")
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

    def test_production_identity_survives_missing_or_replaced_report(self):
        folder = self.root / "relocated"
        for version in ("1.0.0-alpha.4.production.1", "1.0.0-alpha.4.production.2",
                        "2.0.0+production.1", "2.0.0+production.2"):
            with self.subTest(version=version):
                self.execution(folder, "bulk-rnaseq", version)
                note = folder / "production-images.json"
                note.unlink(missing_ok=True)
                self.assert_review_stops(folder, "production-images.json")
                note.write_text("{}")
                self.assert_review_stops(folder, "production-images.json")

    def test_production_version_alone_disables_bootstrap_hint(self):
        self.report.write_text(json.dumps(dict(self.summary, version="1.0.0-alpha.4.production.1")))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertIn("ready=false", output)
        self.assertNotIn("--bootstrap", output)

    def test_input_draft_in_another_site(self):
        pack = self.root / "renamed input draft"
        self.execution(pack, "bulk-rnaseq-test", "1.0.0-alpha.4.test.1")
        self.assert_review_stops(pack, "test-checks.json")

    def test_missing_lock_stops_before_auth_and_serve(self):
        pack = self.root / "incomplete"
        pack.mkdir()
        self.assert_review_stops(pack, "pack.lock.json")
        (pack / "pack.lock.json").write_text("{}")
        self.assert_review_stops(pack, "pack.lock.json")

    def test_review_reports_do_not_block_a_separate_execution_pack(self):
        pack = self.root / "catalog"
        self.execution(pack, "bulk-rnaseq", "1.0.0-alpha.4.production.2")
        (pack / "production-images.json").write_text(json.dumps({"ready": False}))
        other = self.root / "approved"
        count = self.execution(other)
        (other / "production-images.json").write_text(json.dumps({"ready": False}))
        old = self.root / "old"
        legacy = self.execution(old, "bulk-rnaseq", "1.0.0-alpha.4.site.1")
        (old / "production-images.json").write_text(json.dumps({"ready": False}))
        path = self.root / "other-site.json"
        unused = {"contract": "rnaseq-test-reference-v1"}
        for config in (legacy, dict(count, ExecutionPacks=[legacy]),
                       dict(count, ReferenceRevisions=[], Reference=unused),
                       dict(count, ReferenceRevisions=[], References=[unused])):
            path.write_text(json.dumps(dict(config, ReadOnlyPacks=[{"PackDir": str(pack)}])))
            for bootstrap in (True, False):
                self.reaches_stub(path, bootstrap)

    def test_each_execution_needs_its_own_bootstrap_approval(self):
        default = self.execution(self.root / "default")
        first = self.execution(self.root / "first", "first")
        second = self.execution(self.root / "second", "second")
        path = self.root / "site.json"
        for approval in ({}, {"PackLockSHA256": ""}, {"packlocksha256": " \t "},
                         {"PackLockSHA256": None}, {"PackLockSHA256": 123},
                         {"PackLockSHA256": "<approved>"}, {"RecoveryOnly": True}):
            with self.subTest(approval=approval):
                extra = dict(PackDir=second["PackDir"], **approval)
                path.write_text(json.dumps(dict(default, ExecutionPacks=[first, extra])))
                message = self.launch("--bootstrap", "alice", path).stderr
                self.assertEqual(message.count("site.ExecutionPacks[1].PackLockSHA256"), 1, message)
        path.write_text(json.dumps(dict(default, executionpacks=[{"packdir": second["PackDir"]}])))
        self.assertIn("site.ExecutionPacks[0].PackLockSHA256", self.launch("--bootstrap", "alice", path).stderr)
        self.reaches_stub(path, False)  # The service validates the supplied digest on ordinary startup.
        path.write_text(json.dumps(dict(default, ExecutionPacks=[first, second])))
        self.reaches_stub(path, True)

    def test_folded_execution_list_still_checks_selected_packs(self):
        default = self.execution(self.root / "default")
        extra = self.execution(self.root / "extra", "bulk-rnaseq", "2.0.0+production.2")
        path = self.root / "site.json"
        path.write_text(json.dumps({**default, "ExecutionPack\u017f": [extra]}))
        for args in [(), ("--bootstrap", "alice")]:
            self.assertIn("production-images.json", self.launch(*args, path).stderr)
        (self.root / "extra/pack.lock.json").unlink()
        for args in [(), ("--bootstrap", "alice")]:
            self.assertIn("site.ExecutionPacks[0].PackDir", self.launch(*args, path).stderr)

    def test_folded_approval_names_preserve_data_and_original_json(self):
        default = self.execution(self.root / "default")
        first = self.execution(self.root / "first", "first")
        extra = self.execution(self.root / "extra", "extra")
        default["PackLoc\u212a\u017fHA256"] = default.pop("PackLockSHA256")
        approval = extra.pop("PackLockSHA256")
        site = {**default, "ExecutionPac\u212a\u017f": [first, extra]}
        path = self.root / "site.json"
        path.write_text(json.dumps(site))
        self.assertIn("site.ExecutionPacks[1].PackLockSHA256", self.launch("--bootstrap", "alice", path).stderr)
        extra["PackLock\u017fHA256"] = approval
        site["ScanRoots"] = {"S": "one", "\u017f": "<missing>"}
        path.write_text(json.dumps(site))
        self.assertIn("site.ScanRoots.\u017f", self.launch("--bootstrap", "alice", path).stderr)
        site["ScanRoots"]["\u017f"] = "two"
        original = json.dumps(site, ensure_ascii=False).encode()
        path.write_bytes(original)
        self.reaches_stub(path, True)
        self.assertEqual(path.read_bytes(), original)

    def test_two_spellings_cannot_overwrite_an_execution_check(self):
        default = self.execution(self.root / "default")
        extra = self.execution(self.root / "extra", "extra")
        path = self.root / "site.json"
        for fields, label in [
            ({"ExecutionPacks": [extra], "ExecutionPack\u017f": []}, "site"),
            ({"ExecutionPack\u017f": [], "ExecutionPacks": [extra]}, "site"),
            ({"ExecutionPacks": [{**extra, "PackLock\u017fHA256": ""}]}, "site.ExecutionPacks[0]"),
        ]:
            path.write_text(json.dumps({**default, **fields}))
            for args in [(), ("--bootstrap", "alice")]:
                self.assertIn(label + " 的同一字段", self.launch(*args, path).stderr)

    def assert_review_stops(self, pack, notice):
        # No placeholders or original reference to prevent auth or serve.
        path = self.root / "other-site.json"
        entry = {"PackDir": str(pack), "PackLockSHA256": "a" * 64}
        for config in (entry, dict(self.execution(self.root / "other"), ExecutionPacks=[entry])):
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

    def test_init_in_disposable_kit(self):
        binary = Path(self.launcher).with_name("helixweave")
        binary.unlink()  # Replace the invocation marker with the actual CLI.
        subprocess.run(["go", "build", "-trimpath", "-o", binary, "./cmd/helixweave"],
                       cwd=Path(__file__).resolve().parents[2], check=True)
        tools = self.root / "tools"
        tools.mkdir()
        for name in ("input files", "references"):
            (self.root / name).mkdir()

        def init(*args, success=True, search_path=tools, preexec_fn=None):
            result = subprocess.run([binary, "init", *args, "--json"], cwd=self.root, timeout=10,
                                    env={"PATH": str(search_path)}, capture_output=True, text=True, preexec_fn=preexec_fn)
            self.assertEqual(result.returncode == 0, success, result)
            self.assertFalse((self.root / "invoked").exists())
            report = json.loads(result.stdout)
            if "--help" in args:
                return report
            self.assertIs(report["ok"], success)
            if success:
                self.assertIs(report["ready"], False)
                self.assertIs(report["service_checked"], False)
                self.assertNotIn("--bootstrap", result.stdout)
                self.assertIn("PackLockSHA256", report["missing"]["site.json"])
            return report

        def tool(name):
            path = tools / name
            path.write_text("#!/bin/sh\necho called > invoked\nexit 79\n")
            path.chmod(0o700)

        def limit_writes():
            resource.setrlimit(resource.RLIMIT_FSIZE, (1024, 1024))

        partial = self.root / "interrupted configuration"
        failure = init(partial, success=False, preexec_fn=limit_writes)
        self.assertEqual(set(failure), {"ok", "error"})
        self.assertNotIn("None", failure["error"])
        for hint in ("site.json", "未完成", "保留", "新目录"):
            self.assertIn(hint, failure["error"])
        profile, site = partial / "bulk-nextflow.json", partial / "site.json"
        before = {p: p.read_bytes() for p in (profile, site)}
        json.loads(before[profile])
        self.assertEqual(len(before[site]), 1024)
        with self.assertRaises(json.JSONDecodeError):
            json.loads(before[site])
        retry = init(partial, success=False)
        self.assertIn("新目录", retry["error"])
        self.assertNotIn("直接指定", retry["error"])
        self.assertEqual(before, {p: p.read_bytes() for p in before})

        tool("nextflow")
        empty = init("empty")
        for key in ("profile", "site"):
            json.loads(Path(empty[key]).read_bytes())
        self.assertEqual(empty["detected"], {})
        defaults = {key for key, ok in empty["service_executable"].items() if ok}
        self.assertEqual(empty["filled"].get("Runtime"), next(iter(defaults)) if len(defaults) == 1 else None)
        self.assertIn("Program", empty["missing"]["bulk-nextflow.json"])
        tool("docker")
        single = init("single")
        self.assertEqual(single["filled"].get("Runtime"), "docker" if defaults == {"docker"} else None)
        other = init("explicit", "--runtime", "apptainer")
        self.assertEqual(other["filled"]["Runtime"], "apptainer")
        if "apptainer" not in defaults:
            self.assertIn("未找到", "".join(other["pending"]))
        tool("apptainer")
        both = init("both")
        self.assertEqual(set(both["detected"]), {"docker", "apptainer"})
        self.assertNotIn("Runtime", both["filled"])
        self.assertIn("选择", "".join(both["pending"]))
        relative = init("relative", search_path="./tools")
        self.assertEqual(set(relative["detected"]), {"docker", "apptainer"})
        self.assertNotIn("Runtime", relative["filled"])
        chosen = init("chosen", "--runtime", "apptainer", search_path="./tools")
        self.assertEqual(chosen["filled"]["Runtime"], "apptainer")
        self.assertNotIn("ApptainerPath", json.loads(Path(chosen["profile"]).read_bytes()))
        self.assertEqual(chosen["service_executable"], empty["service_executable"])

        self.report.write_text(json.dumps(dict(self.summary, ready=False)))
        report = init(self.dest.name, "--runtime", "apptainer", "--bulk", self.report, self.manifest,
                      "--input-dir", "input files", "--reference-dir", "references")
        self.assertIn("production-images.json", "".join(report["pending"]))
        site = json.loads(Path(report["site"]).read_bytes())
        profile = json.loads(Path(report["profile"]).read_bytes())
        self.assertEqual(site["ScanRoots"]["intake"], str(self.root / "input files"))
        self.assertEqual(site["Volumes"]["reference_root"], str(self.root / "references"))
        self.assertEqual(site["Reference"], self.reference)
        self.assertEqual(site["PackLockSHA256"], "<approved-pack-lock-sha256>")
        self.assertEqual(profile["Entry"], self.summary["Entry"])
        self.assertEqual(profile["Program"], "<offline-nextflow-launcher>")
        self.assertEqual(profile["Runtime"], "apptainer")
        self.assertIs(report["service_executable"]["apptainer"], True)
        self.assertEqual(profile.get("ApptainerPath"), None if "apptainer" in defaults else str(tools / "apptainer"))
        tools.chmod(0o775)
        unsafe = init("--runtime", "apptainer", "unsafe")
        self.assertNotIn("ApptainerPath", json.loads(Path(unsafe["profile"]).read_bytes()))
        self.assertEqual(unsafe["service_executable"]["apptainer"], "apptainer" in defaults)
        self.assertEqual(profile["TableValidator"]["SHA256"], hashlib.sha256(binary.read_bytes()).hexdigest())
        self.assertEqual(list((self.dest / "db_root").iterdir()), [])
        self.assertEqual(shlex.split(report["next"])[:2], [str(binary), "doctor"])
        Path(report["site"]).write_text("operator changes")
        self.assertIn("已存在", init(self.dest, success=False)["error"])
        self.assertEqual(Path(report["site"]).read_text(), "operator changes")

        (self.root / "alias").symlink_to(self.root / "input files")
        for args in (("--runtime", "other"), ("--bootstrap", "alice"), ("--bulk-test",),
                     ("--input-dir", "alias"), ("--reference-dir", "missing"), ("--input-dir", "")):
            init("invalid", *args, success=False)
            self.assertFalse((self.root / "invalid").exists())
        self.assertIn("--input-dir", init("--help")["help"])
        (binary.parent / "packs/bulk-rnaseq/site/nextflow.json").unlink()
        self.assertIn("模板", init("missing-kit", success=False)["error"])
        self.assertFalse((self.root / "missing-kit").exists())
        Path(self.launcher).unlink()
        self.assertIn("完整 Linux 包", init("missing-kit", success=False)["error"])


if __name__ == "__main__":
    unittest.main()
