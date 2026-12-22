"""Exercise the installed launcher on isolated, synthetic sites without engine tasks."""
import hashlib
import json
from pathlib import Path
import resource
import shlex
import shutil
import signal
import socket
import subprocess
import tempfile
import time
import unittest


class PrepareSite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.repo = Path(__file__).resolve().parents[2]
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name) / "helixweave"
        subprocess.run(["go", "build", "-trimpath", "-o", cls.binary, "./cmd/helixweave"],
                       cwd=cls.repo, check=True)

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
        self.launcher = Path(shutil.copy(linux / "start-site", kit))
        binary = kit / "helixweave"
        binary.symlink_to(self.binary)
        self.volumes = {}
        for role in ("db_root", "work_root", "bundle_root", "reference_root"):
            folder = self.root / role
            folder.mkdir(mode=0o700)
            self.volumes[role] = str(folder)
        with socket.socket() as sock:
            sock.bind(("127.0.0.1", 0))
            self.addr = sock.getsockname()
        listen = "%s:%d" % self.addr
        self.site = dict(Volumes=self.volumes, TemporaryCI=True, Listen=listen, Origin="http://" + listen)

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
        self.assertEqual(list((self.root / "db_root").iterdir()), [])
        return result

    def reaches_service(self, path, bootstrap):
        args = ["--bootstrap", "alice"] if bootstrap else []
        with subprocess.Popen([self.launcher, *args, path], cwd=self.root, stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as child:
            try:
                if bootstrap:
                    child.stdin.write("fixture-password")
                child.stdin.close()
                until = time.monotonic() + 10
                while child.poll() is None and time.monotonic() < until:
                    try:
                        with socket.create_connection(self.addr, timeout=0.5):
                            break
                    except ConnectionRefusedError:
                        time.sleep(0.02)
                else:
                    self.fail(child.stderr.read() if child.poll() is not None else "server timeout")
            finally:
                if child.poll() is None:
                    child.send_signal(signal.SIGINT)
                child.wait(timeout=10)
            self.assertEqual(child.returncode, 0, child.stderr.read())
            self.assertEqual("首个管理员已创建" in child.stdout.read(), bootstrap)

    def execution(self, folder, pack_id="sample-count", version="1.0.0"):
        shutil.copytree(self.repo / "packs/sample-count", folder)
        workflow = folder / "workflow.yaml"
        workflow.write_text(workflow.read_text().replace("id: sample-count", "id: " + pack_id, 1)
                            .replace('version: "1.0.0"', f'version: "{version}"', 1))
        subprocess.run([self.binary, "pack", "compile", folder, "--write"], check=True, stdout=subprocess.DEVNULL)
        profile = folder / "profile.json"
        profile.write_text(json.dumps(dict(Engine="custom", Version="1", Endpoint="local", Runtime="local",
                                           Program="/usr/bin/python3", Entry=str(folder / "upstream/count.py"),
                                           Profile="c" * 64, Config=dict(AllowSubreaper=True))))
        lock = folder / "pack.lock.json"
        return {"PackDir": str(folder), "PackLockSHA256": hashlib.sha256(lock.read_bytes()).hexdigest(),
                "SiteProfile": str(profile)}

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
                self.assertIn("site.PackLockSHA256", error)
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
        self.assertIn("禁止建号和启动", self.launch("--bootstrap", "alice", path).stderr)
        self.assertEqual(list((self.dest / "db_root").iterdir()), [])

    def test_execution_uses_the_lock_not_the_name_version_or_reports(self):
        primary = self.execution(self.root / "default", "bulk-rnaseq-test")
        extra = self.execution(self.root / "relocated", "bulk-rnaseq", "2.0.0+production.2")
        catalog = self.execution(self.root / "read-only", "catalog")
        path = self.root / "site.json"
        path.write_text(json.dumps(dict(self.site, **primary, ExecutionPacks=[extra],
                                        ReadOnlyPacks=[{k: catalog[k] for k in ("PackDir", "PackLockSHA256")}])))
        notes = [self.root / "default/test-checks.json", self.root / "relocated/production-images.json"]
        for note in notes:
            note.write_text('{"ready":false}')
        self.reaches_service(path, True)
        for note in notes:
            note.unlink()
        self.reaches_service(path, False)

    def test_preparation_never_authorizes_by_version(self):
        self.report.write_text(json.dumps(dict(self.summary, version="1.0.0-alpha.4.production.1")))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertIn("ready=false", output)
        self.assertNotIn("production-images.json", output)
        self.assertNotIn("--bootstrap", output)

    def test_bulk_execution_summary_uses_execution_notice(self):
        self.report.write_text(json.dumps(dict(
            self.summary, version="1.0.0-alpha.4.execution.3.images.1", ready=False, review_only=False)))
        output = self.launch(*self.prepare, success=True).stdout
        self.assertIn("ready=false", output)
        self.assertIn("task_coordinates", output)
        self.assertNotIn("production-images.json", output)
        self.assertNotIn("--bootstrap", output)
        site = json.loads((self.dest / "site.json").read_bytes())
        self.assertEqual(site["PackLockSHA256"], "<approved-pack-lock-sha256>")

    def test_renamed_review_keeps_outputs_and_read_only_import(self):
        folder = self.root / "other"
        preview = self.execution(folder, "other")
        workflow = folder / "workflow.yaml"
        original = workflow.read_text()
        before = json.loads((folder / "pack.lock.json").read_bytes())
        workflow.write_text("review_only: true\n" + original)
        compiled = json.loads(subprocess.check_output([self.binary, "pack", "compile", folder, "--write", "--json"]))
        for key in ("contract_sha256", "result_contract_sha256"):
            self.assertEqual(compiled["lock"][key], before[key])
        lock = hashlib.sha256((folder / "pack.lock.json").read_bytes()).hexdigest()
        self.assertNotEqual(lock, preview["PackLockSHA256"])
        preview["PackLockSHA256"] = lock
        site = self.root / "site.json"
        primary = self.execution(self.root / "default")
        site.write_text(json.dumps(dict(self.site, **primary)))
        subprocess.run([self.binary, "pack", "import", folder, "--config", site, "--lock-sha256", lock],
                       check=True, stdout=subprocess.DEVNULL)
        for entries in (preview, dict(primary, ExecutionPacks=[preview]),
                        dict(primary, ExecutionPacks=[dict(preview, RecoveryOnly=True)])):
            site.write_text(json.dumps(dict(self.site, **entries)))
            for args in ((site,), ("--bootstrap", "alice", site)):
                self.assertIn("review_only", self.launch(*args).stderr)
        workflow.write_text(original)
        self.assertIn("PackLockSHA256", self.launch("--bootstrap", "alice", site).stderr)
        for value in ("false", "null", '"true"'):
            workflow.write_text("review_only: " + value + "\n" + original)
            result = subprocess.run([self.binary, "pack", "compile", folder], capture_output=True)
            self.assertNotEqual(result.returncode, 0)

    def test_additional_pack_needs_its_own_runtime_bindings(self):
        primary = self.execution(self.root / "default")
        extra = self.execution(self.root / "extra", "second")
        profile = Path(extra["SiteProfile"])
        base = json.loads(profile.read_bytes())
        path = self.root / "site.json"
        path.write_text(json.dumps(dict(self.site, **primary, ExecutionPacks=[extra])))
        for changes, field in [
            (dict(Runtime=""), "Runtime"),
            (dict(Runtime="docker", Image="example:latest"), "Image"),
            (dict(Runtime="apptainer", Image="/example.sif", ImageSHA=""), "ImageSHA"),
            (dict(Runtime="apptainer", Image="/example.sif", ImageSHA="a" * 64, Program="python"), "Program"),
        ]:
            with self.subTest(field=field):
                profile.write_text(json.dumps({**base, **changes}))
                for args in (("--bootstrap", "alice"), ()):
                    error = self.launch(*args, path).stderr
                    self.assertIn("site.ExecutionPacks[0].SiteProfile." + field, error)

    def test_missing_or_invalid_lock_stops_before_auth_and_serve(self):
        default = dict(self.site, **self.execution(self.root / "default"))
        extra = self.execution(self.root / "incomplete", "renamed")
        path = self.root / "site.json"
        lock = self.root / "incomplete/pack.lock.json"
        lock.unlink()
        for contents in (None, "{}", '{"id":"renamed","version":"1.0.0"}'):
            if contents:
                lock.write_text(contents)
                extra["PackLockSHA256"] = hashlib.sha256(lock.read_bytes()).hexdigest()
            for config in (extra, dict(default, ExecutionPacks=[extra])):
                path.write_text(json.dumps({**self.site, **config}))
                for args in [(), ("--bootstrap", "alice")]:
                    self.assertIn("pack.lock.json", self.launch(*args, path).stderr)

    def test_each_execution_needs_its_own_bootstrap_approval(self):
        default = dict(self.site, **self.execution(self.root / "default"))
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
        self.assertIn("site.ExecutionPacks[0].PackLockSHA256", self.launch(path).stderr)
        path.write_text(json.dumps(dict(default, ExecutionPacks=[first, second])))
        self.reaches_service(path, True)

    def test_folded_execution_list_still_checks_selected_packs(self):
        default = dict(self.site, **self.execution(self.root / "default"))
        extra = self.execution(self.root / "extra", "bulk-rnaseq", "2.0.0+production.2")
        path = self.root / "site.json"
        path.write_text(json.dumps({**default, "ExecutionPack\u017f": [extra]}))
        (self.root / "extra/pack.lock.json").unlink()
        for args in [(), ("--bootstrap", "alice")]:
            self.assertIn("site.ExecutionPacks[0].PackDir", self.launch(*args, path).stderr)

    def test_folded_approval_names_preserve_data_and_original_json(self):
        default = dict(self.site, **self.execution(self.root / "default"))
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
        site["ScanRoots"] = {"S": str(self.root / "first"), "extra": str(self.root / "extra")}
        site["PlanFiles"] = {"parameters": "plan/params.json"}
        site["EngineParams"] = {"nested": ["<unbound>"]}
        path.write_text(json.dumps(site))
        self.assertIn("site.EngineParams.nested[0]", self.launch("--bootstrap", "alice", path).stderr)
        site["EngineParams"] = {"S": 1, "\u017f": 2}
        original = json.dumps(site, ensure_ascii=False).encode()
        path.write_bytes(original)
        self.reaches_service(path, True)
        self.assertEqual(path.read_bytes(), original)

    def test_two_spellings_cannot_overwrite_an_execution_check(self):
        default = dict(self.site, **self.execution(self.root / "default"))
        extra = self.execution(self.root / "extra", "extra")
        path = self.root / "site.json"
        for fields, label in [
            ({"ExecutionPacks": [extra], "ExecutionPack\u017f": []}, "site"),
            ({"ExecutionPack\u017f": [], "ExecutionPacks": [extra]}, "site"),
            ({"ExecutionPacks": [{**extra, "PackLock\u017fHA256": ""}]}, "site.ExecutionPacks[0]"),
        ]:
            path.write_text(json.dumps({**default, **fields}))
            for args in [(), ("--bootstrap", "alice")]:
                message = self.launch(*args, path).stderr
                self.assertIn(label, message)
                self.assertIn("重复", message)

    def test_demo_volume_cannot_be_reused(self):
        site = dict(self.site, **self.execution(self.root / "default"))
        site["Volumes"]["db_root"] = str(self.launcher.parent / "demo-state/db")
        path = self.root / "site.json"
        path.write_text(json.dumps(site))
        self.assertIn("demo-state", self.launch("--bootstrap", "alice", path).stderr)
        self.assertFalse((self.launcher.parent / "demo-state").exists())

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
        path = self.dest / "site.json"
        original = path.read_bytes()
        site = json.loads(original)
        self.assertEqual(site["PackDir"], "<approved-bulk-pack-directory>")
        self.assertEqual(site["ReferenceRevisions"], ["<approved-revision>"])
        self.assertEqual(site["Reference"]["members"], [])
        # A valid external manifest must reach preview instead of failing to parse the template.
        pack = self.repo / "packs/bulk-rnaseq"
        reads, refs = self.root / "reads", self.root / "refs"
        reads.mkdir()
        refs.mkdir()
        for member in self.reference["members"]:
            shutil.copy(pack / "fixtures" / member["relative_path"], refs)
        preview = self.root / "preview site"

        def init(*extra, manifest=self.manifest):
            args = [self.binary, "init", preview, "--pack", pack, "--config", path,
                    "--reference-dir", refs, "--input-dir", reads, "--json", *extra]
            if manifest is not None:
                args += ["--reference-file", manifest]
            result = subprocess.run(args, cwd=self.root, capture_output=True, text=True, timeout=10)
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertFalse(preview.exists())
            self.assertEqual(path.read_bytes(), original)
            self.assertEqual(list((self.root / "db_root").iterdir()), [])
            report = json.loads(result.stdout)
            self.assertFalse(report["ok"])
            self.assertFalse(report["written"])
            self.assertFalse(report["ready"])
            self.assertFalse(report["service_checked"])
            return report

        valid = init("--runtime", "docker")
        self.assertNotIn("config", valid["missing"])
        self.assertNotIn("Reference", valid["missing"])
        self.assertEqual(valid["reference_revisions"], [self.reference["version"]])
        self.assertTrue(any(field.startswith("TaskImages.") for field in valid["missing"]))
        self.assertIn("未连接 Docker", valid["hint"])
        missing = init(manifest=None)
        self.assertNotIn("config", missing["missing"])
        self.assertIn("Reference", missing["missing"])
        invalid = self.root / "invalid-ref.json"
        invalid.write_text("{")
        broken = init(manifest=invalid)
        self.assertNotIn("config", broken["missing"])
        self.assertIn("Reference", broken["missing"])
        self.assertIn("完整清单", broken["hint"])

    def test_init_in_disposable_kit(self):
        binary = Path(self.launcher).with_name("helixweave")
        binary.unlink()
        shutil.copy(self.binary, binary)  # init resolves the adjacent kit from its own executable.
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
                self.assertIs(json.loads(Path(report["site"]).read_bytes())["ManagedSite"], True)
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
