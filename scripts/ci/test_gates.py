"""Black-box policy regressions use staged source in real, disposable Git/Go modules."""

from contextlib import chdir
import json
import re
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest

from check_go_loc import check as loc
from check_licenses import check_npm, check_sbom
from check_package_dag import check as dag
from check_slices import fault_results
from gate import generated, policy

ROOT = Path(__file__).resolve().parents[2]


class GateTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.enterContext(chdir(temp.name))
        shutil.copytree(ROOT / "ci", "ci")
        subprocess.run(["git", "init", "-q"], check=True)
        self.put("go.mod", "module example.org/app\n\ngo 1.22\n")

    def put(self, name, text):
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        subprocess.run(["git", "add", "--", name], check=True)
        return path

    def test_valid_packages_and_base_delta(self):
        self.put("internal/pack/pack.go", "package pack\n")
        self.put(
            "cmd/helixweave/main.go",
            'package main\n\nimport _ "example.org/app/internal/pack"\n\nfunc main() {}\n',
        )
        subprocess.run(
            [
                "git",
                "-c",
                "user.name=CI",
                "-c",
                "user.email=ci@example.invalid",
                "commit",
                "-qm",
                "base",
            ],
            check=True,
        )
        loc("HEAD")
        dag(Path("depguard.json"))
        self.assertIn("internal/pack", Path("depguard.json").read_text())
        self.assertEqual(sum(policy("go-loc-budget")["packages"].values()), 14425)
        self.assertEqual(sum(map(len, policy("package-dag").values())), 35)

    def test_policy_matches_accepted_package_tables(self):
        matrix = policy("package-dag")
        pkg = r"`((?:internal|cmd)/[a-z]+)`"
        documents = ROOT / "docs/architecture"
        for doc in (
            ROOT / "AGENTS.md",
            documents / "go-core-storage-lifecycle-v1-spec.md",
        ):
            expected = {}
            for name, imports in re.findall(
                r"^\| " + pkg + r" \| ([^|]+) \|", doc.read_text(), re.M
            ):
                if name == "cmd/helixweave":
                    self.assertIn("11", imports.replace("eleven", "11"))
                    expected[name] = sorted(
                        p for p in matrix if p.startswith("internal/")
                    )
                else:
                    expected[name] = sorted(re.findall(pkg, imports))
            self.assertEqual(expected, {k: sorted(v) for k, v in matrix.items()})
        spec = (documents / "frontend-and-agent-plugin-v1-spec.md").read_text()
        rows = re.findall(
            r"^\| " + pkg + r" \| [^|]+ \| [^|]+ \| ([0-9,]+) \|", spec, re.M
        )
        self.assertEqual(
            policy("go-loc-budget")["packages"],
            {name: int(size.replace(",", "")) for name, size in rows},
        )

    def test_budget_boundary(self):
        name = "internal/pack/pack.go"
        self.put(name, "package pack\n\n" + "// row\n" * 14998)
        loc()
        self.put(name, Path(name).read_text() + "// row\n")
        with self.assertRaisesRegex(SystemExit, "exceeds 15000"):
            loc()

    def test_reverse_import(self):
        self.put(
            "internal/pack/p.go",
            'package pack\n\nimport _ "example.org/app/cmd/helixweave"\n',
        )
        self.put("cmd/helixweave/c.go", "package wiring\n")
        with self.assertRaisesRegex(SystemExit, "Disallowed edge"):
            dag()

    def test_httpapi_import(self):
        self.put("internal/httpapi/h.go", "package httpapi\n")
        self.put(
            "internal/pack/p.go",
            'package pack\n\nimport _ "example.org/app/internal/httpapi"\n',
        )
        with self.assertRaisesRegex(SystemExit, "Disallowed edge"):
            dag()

    def test_sqlite_driver(self):
        with TemporaryDirectory() as driver:
            Path(driver, "go.mod").write_text("module modernc.org/sqlite\n\ngo 1.22\n")
            Path(driver, "sqlite.go").write_text("package sqlite\n")
            self.put(
                "go.mod",
                Path("go.mod").read_text()
                + f"require modernc.org/sqlite v1.0.0\nreplace modernc.org/sqlite => {driver}\n",
            )
            self.put(
                "internal/run/r.go", 'package run\n\nimport _ "modernc.org/sqlite"\n'
            )
            with self.assertRaisesRegex(SystemExit, "SQLite driver"):
                dag()

    def test_unknown_package_and_catchall_name(self):
        self.put("internal/util/u.go", "package util\n")
        with self.assertRaisesRegex(SystemExit, "Unknown production"):
            loc()
        with self.assertRaisesRegex(SystemExit, "forbidden package"):
            dag()
        subprocess.run(["git", "rm", "-qf", "internal/util/u.go"], check=True)
        self.put("internal/run/r.go", "package util\n")
        with self.assertRaisesRegex(SystemExit, "forbidden package"):
            dag()

    def test_inactive_import(self):
        self.put("internal/run/r.go", "package run\n")
        self.put(
            "internal/auth/a.go",
            '//go:build future\n\npackage auth\n\nimport _ "example.org/app/internal/run"\n',
        )
        with self.assertRaisesRegex(SystemExit, "Disallowed edge"):
            dag()

    def test_line_directive(self):
        self.put("internal/pack/p.go", "package pack\n\n//line other.go:1\nvar A = 1\n")
        with self.assertRaisesRegex(SystemExit, "line directive"):
            loc()

    def test_symlink(self):
        self.put("internal/pack/p.go", "package pack\n")
        Path("internal/pack/s.go").symlink_to("p.go")
        subprocess.run(["git", "add", "internal/pack/s.go"], check=True)
        with self.assertRaisesRegex(SystemExit, "Symlink"):
            loc()

    def test_nested_module_and_workspace(self):
        for name in ("internal/pack/go.mod", "go.work"):
            with self.subTest(name=name):
                self.put(name, "")
                with self.assertRaisesRegex(SystemExit, "module/workspace"):
                    loc()
                subprocess.run(["git", "rm", "-qf", name], check=True)

    def test_unregistered_generation(self):
        self.put("internal/run/r.go", "package run\n")
        self.put("ci/generated-go-files.txt", "internal/run/r.go\n")
        with self.assertRaisesRegex(SystemExit, "generator header"):
            generated()

    def test_license_policy(self):
        project = {
            "type": "application",
            "name": "app",
            "licenses": [{"license": {"id": "MIT"}}],
        }
        for spdx in [
            "MIT",
            "ISC",
            "Apache-2.0",
            "BSD-3-Clause",
            "MPL-2.0",
            "UNKNOWN",
            None,
            "MIT WITH exception",
        ]:
            with self.subTest(spdx=spdx):
                dep = {
                    "name": "example.org/lib",
                    "version": "v1.0.0",
                    "licenses": [{"license": {"id": spdx}}],
                }
                bom = {
                    "bomFormat": "CycloneDX",
                    "metadata": {"component": project},
                    "components": [dep],
                }
                npm = {"packages": {"node_modules/lib": {"license": spdx}}}
                if spdx in {"MIT", "ISC", "Apache-2.0", "BSD-3-Clause"}:
                    check_sbom(bom, "dep example.org/lib v1.0.0")
                    check_npm(npm)
                else:
                    with self.assertRaisesRegex(SystemExit, "license"):
                        check_sbom(bom, "dep example.org/lib v1.0.0")
                    with self.assertRaisesRegex(SystemExit, "license"):
                        check_npm(npm)

    def test_fault_matrix(self):
        events = [
            json.dumps(
                {"Action": "pass", "Test": f"TestC{i}", "Package": "internal/run"}
            )
            for i in range(1, 7)
        ]
        fault_results(events)
        with self.assertRaisesRegex(SystemExit, "C6"):
            fault_results(events[:-1])
        with self.assertRaisesRegex(SystemExit, "skip"):
            fault_results(
                events + [json.dumps({"Action": "skip", "Test": "TestC6/sub"})]
            )
