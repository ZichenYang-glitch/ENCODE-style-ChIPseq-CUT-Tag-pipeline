"""Black-box policy regressions use staged source in real, disposable Git/Go modules."""

from contextlib import chdir, redirect_stdout
from io import StringIO
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from check_go_loc import check as loc
from check_licenses import check_npm, check_sbom
from check_package_dag import check as dag
from check_slices import fault_results, pack_and_fault
import check_docs
import check_openapi
from contracts import generate_sqlc, sqlc_configs
from gate import clean_generation, generated, policy

ROOT = Path(__file__).resolve().parents[2]


class GateTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.enterContext(chdir(temp.name))
        shutil.copytree(ROOT / "ci", "ci")
        # Generated paths belong to the repository that contains their sources.
        Path("ci/generated-go-files.txt").write_text("", encoding="utf-8")
        subprocess.run(["git", "init", "-q"], check=True)
        subprocess.run(["git", "add", "ci"], check=True)
        self.put("go.mod", "module example.org/app\n\ngo 1.22\n")

    def put(self, name, text):
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        subprocess.run(["git", "add", "--", name], check=True)
        return path

    def commit_base(self):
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

    def put_fake_helixweave(self):
        self.put(
            "cmd/helixweave/main.go",
            """package main

import (
\t"encoding/json"
\t"fmt"
\t"os"
\t"path/filepath"
)

func main() {
\targs := os.Args[1:]
\tif len(args) < 3 || args[0] != "pack" {
\t\tfmt.Fprintln(os.Stderr, "unexpected command")
\t\tos.Exit(2)
\t}
\tdir := args[2]
\tif args[1] == "compile" {
\t\tif _, err := os.Stat(filepath.Join(dir, "compile-fail")); err == nil {
\t\t\tfmt.Println(`{"ok":false,"error":"compile failed"}`)
\t\t\tos.Exit(1)
\t\t}
\t\treturn
\t}
\tif args[1] != "conformance" {
\t\tos.Exit(2)
\t}
\traw, err := os.ReadFile(filepath.Join(dir, "report.json"))
\tif err != nil {
\t\tfmt.Fprintln(os.Stderr, err)
\t\tos.Exit(2)
\t}
\tos.Stdout.Write(raw)
\tvar report struct {
\t\tOK bool `json:"ok"`
\t}
\tif json.Unmarshal(raw, &report) != nil {
\t\tos.Exit(2)
\t}
\tif !report.OK {
\t\tos.Exit(1)
\t}
}
""",
        )

    def put_fault_suite(self, skip=False):
        self.put(
            "ci/fault-matrix.yaml",
            json.dumps(
                {
                    "package": "example.org/app/internal/run",
                    "tests": ["TestC1", "TestFaultMatrix/C2"],
                }
            ),
        )
        body = 't.Skip("fault")' if skip else ""
        self.put(
            "internal/run/fault_test.go",
            "//go:build faultinject\n\npackage run\nimport \"testing\"\n"
            f"func TestC1(t *testing.T) {{{body}}}\n"
            'func TestFaultMatrix(t *testing.T) {\n\tt.Run("C2", func(t *testing.T) {})\n}\n',
        )

    def put_pack(self, name, report=None, text=None):
        self.put(f"packs/{name}/workflow.yaml", "pack\n")
        self.put(
            f"packs/{name}/report.json",
            text if text is not None else json.dumps(report),
        )

    def test_valid_packages_and_base_delta(self):
        self.put("internal/pack/pack.go", "package pack\n")
        self.put(
            "cmd/helixweave/main.go",
            'package main\n\nimport _ "example.org/app/internal/pack"\n\nfunc main() {}\n',
        )
        self.commit_base()
        loc("HEAD")
        dag(Path("depguard.json"))
        self.assertIn("internal/pack", Path("depguard.json").read_text())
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

    def test_frozen_client_until_http_slice(self):
        self.put(str(check_openapi.SPEC), (ROOT / check_openapi.SPEC).read_text())
        frozen = json.dumps({"openapi": "3.1.0", "paths": {}})
        self.put(str(check_openapi.SPA), frozen)
        digest = subprocess.check_output(
            ["git", "hash-object", str(check_openapi.SPA)], text=True
        ).strip()
        self.enterContext(patch.object(check_openapi, "FROZEN_BLOB", digest))
        check_openapi.check()
        self.put(str(check_openapi.SPA), frozen + "\n")
        with self.assertRaisesRegex(SystemExit, "SPA OpenAPI drift"):
            check_openapi.check()
        self.put(str(check_openapi.SPA), frozen)
        self.put("internal/httpapi/server.go", "package httpapi\n")
        with self.assertRaisesRegex(SystemExit, "SPA OpenAPI drift"):
            check_openapi.check()

    def test_loc_reports_counts_and_changes_without_quotas(self):
        def report(base=None):
            with redirect_stdout(StringIO()) as log:
                loc(base)
            return log.getvalue()

        name = "internal/pack/pack.go"
        self.put(name, "package pack\n")
        self.commit_base()
        self.put(name, "package pack\n\n" + "// row\n" * 14999)
        self.put("internal/pack/pack_test.go", "package pack\n")
        current = report()
        self.assertIn("Handwritten: 15001.", current)
        self.assertNotIn("delta", current)
        growth = report("HEAD")
        self.assertRegex(growth, r"internal/pack +15001 +delta \+15000")
        self.assertIn("Handwritten: 15001 (delta +15000)", growth)
        self.assertIn("'test': 1", growth)
        self.assertNotIn("::warning::", current + growth)
        self.assertNotIn("target", current + growth)
        self.commit_base()
        self.assertIn("Handwritten: 15001 (delta +0)", report("HEAD"))
        self.put(name, "package pack\n")
        self.assertIn("Handwritten: 1 (delta -15000)", report("HEAD"))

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
        self.put("ci/generated-go-files.txt", "internal/run/r.go\n")
        with self.assertRaisesRegex(SystemExit, "Invalid generated Go path"):
            generated()
        self.put("internal/run/r.go", "package run\n")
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
        matrix = policy("fault-matrix")
        names = matrix["tests"]
        self.assertGreaterEqual(len(set(names)), 45)
        self.assertEqual(len(names), len(set(names)))
        leaf = "TestFaultMatrix/C3/with-previous/after-commit"
        self.assertIn(leaf, names)

        def event(name, action="pass", package=matrix["package"]):
            return json.dumps({"Action": action, "Test": name, "Package": package})

        events = [event(name) for name in names]
        fault_results(events + [event("TestG3Site", "skip"), event("TestC6/new")])
        for i, name in enumerate(names):
            with self.subTest(missing=name), self.assertRaisesRegex(SystemExit, name):
                fault_results(events[:i] + events[i + 1 :])
        # Neither a passing group nor a test with the same name elsewhere counts.
        with self.assertRaisesRegex(SystemExit, leaf):
            fault_results([event(n) for n in names if n.count("/") <= 1])
        with self.assertRaisesRegex(SystemExit, leaf):
            fault_results(
                [e for e in events if e != event(leaf)]
                + [event(leaf, package="example.org/other"), event(leaf, "run")]
            )
        for name in ("TestFaultMatrix", leaf, "TestC6/sub"):
            for action in ("fail", "skip"):
                with self.subTest(name=name, action=action):
                    with self.assertRaisesRegex(SystemExit, action):
                        fault_results(events + [event(name, action)])

    def test_fault_scope_and_deleted_suite(self):
        self.put(
            "ci/fault-matrix.yaml",
            json.dumps(
                {
                    "package": "example.org/app/internal/run",
                    "tests": [f"TestC{i}" for i in range(1, 4)]
                    + [f"TestFaultMatrix/C{i}" for i in range(4, 7)],
                }
            ),
        )
        cases = "\n".join(f"func TestC{i}(t *testing.T) {{}}" for i in range(1, 4))
        cases += "\nfunc TestFaultMatrix(t *testing.T) {\n"
        cases += "\n".join(
            f't.Run("C{i}", func(t *testing.T) {{}})' for i in range(4, 7)
        )
        cases += '\nt.Run("G3Site", func(t *testing.T) { t.Fatal("nightly only") })\n}'
        suite = self.put(
            "internal/run/fault_test.go",
            '//go:build faultinject\n\npackage run\nimport "testing"\n' + cases,
        )
        self.put(
            "internal/run/site_test.go",
            'package run\nimport "testing"\nfunc TestG3Site(t *testing.T) { t.Fatal("site test must only run at its site") }',
        )
        self.commit_base()
        pack_and_fault("HEAD")
        subprocess.run(["git", "rm", "-q", suite], check=True)
        with self.assertRaisesRegex(SystemExit, "Previously active"):
            pack_and_fault("HEAD")
        with self.assertRaisesRegex(SystemExit, "suite is missing"):
            pack_and_fault()

    def test_pack_and_fault_success(self):
        self.put_fake_helixweave()
        self.put_fault_suite()
        self.put_pack(
            "demo",
            {
                "pack_id": "demo",
                "ok": True,
                "cases": [
                    {"case_id": "locked-compile", "status": "pass", "issues": []},
                    {"case_id": "publication", "status": "pass", "issues": []},
                ],
            },
        )
        self.commit_base()
        with redirect_stdout(StringIO()) as log:
            pack_and_fault()
        self.assertIn("Pack packs/demo: passed", log.getvalue())
        self.assertIn("Passed 2 required fault tests with zero skips", log.getvalue())

    def test_pack_and_fault_reports_every_pack_and_runs_faults(self):
        self.put_fake_helixweave()
        self.put_fault_suite()
        self.put_pack(
            "a-failed",
            {
                "pack_id": "a-failed",
                "ok": False,
                "cases": [
                    {"case_id": "locked-compile", "status": "pass", "issues": []},
                    {"case_id": "chip-idr", "status": "fail", "issues": ["fixture mismatch"]},
                ],
            },
        )
        self.put_pack(
            "b-unverified",
            {
                "pack_id": "b-unverified",
                "ok": False,
                "cases": [
                    {
                        "case_id": "publication",
                        "status": "unverified",
                        "issues": ["no passing engine result fixture"],
                    },
                ],
            },
        )
        self.put_pack("c-compile")
        self.put("packs/c-compile/compile-fail", "boom\n")
        self.put_pack("d-report", text="not json\n")
        self.put_pack(
            "e-passed",
            {
                "pack_id": "e-passed",
                "ok": True,
                "cases": [{"case_id": "locked-compile", "status": "pass", "issues": []}],
            },
        )
        self.commit_base()
        with redirect_stdout(StringIO()) as log, self.assertRaises(SystemExit) as error:
            pack_and_fault()
        output = log.getvalue()
        for expected in [
            "Pack packs/a-failed: did not pass conformance",
            "chip-idr: fail: fixture mismatch",
            "Pack packs/b-unverified: did not pass conformance",
            "publication: unverified: no passing engine result fixture",
            'pack compile failed (exit 1): {"ok":false,"error":"compile failed"}',
            "invalid conformance report (exit 2): not json",
            "Pack packs/e-passed: passed",
            "Passed 2 required fault tests with zero skips",
        ]:
            self.assertIn(expected, output)
        for name in ("packs/a-failed", "packs/b-unverified", "packs/c-compile", "packs/d-report"):
            self.assertIn(name, str(error.exception))
        self.assertNotIn("packs/e-passed", str(error.exception))

    def test_pack_and_fault_reports_fault_failure(self):
        self.put_fake_helixweave()
        self.put_fault_suite(skip=True)
        self.put_pack(
            "demo",
            {
                "pack_id": "demo",
                "ok": True,
                "cases": [{"case_id": "locked-compile", "status": "pass", "issues": []}],
            },
        )
        self.commit_base()
        with redirect_stdout(StringIO()) as log:
            with self.assertRaisesRegex(SystemExit, "Fault suite skip: TestC1"):
                pack_and_fault()
        self.assertIn("Pack packs/demo: passed", log.getvalue())

    def test_sqlc_configs_and_binding_drift(self):
        configs = [
            self.put(directory + name, "{}")
            for directory in ("", "internal/sqlite/")
            for name in ("sqlc.yml", "sqlc.yaml", "sqlc.json")
        ]
        self.assertEqual(set(sqlc_configs()), set(configs))
        # Stand in for the pinned executable, recording the working directory and input
        # of every dispatch. Regenerating a stale tracked binding must dirty the tree.
        for config in configs:
            self.put(str(config) + ".binding", "current\n")
        self.commit_base()
        with TemporaryDirectory() as tools:
            executable = Path(tools, "sqlc")
            executable.write_text(
                '#!/bin/sh\nset -eu\ntest "$1 $2" = "generate -f"\n'
                'test -f "$3"\necho current > "$3.binding"\n'
            )
            executable.chmod(0o755)
            with patch.dict(os.environ, PATH=tools + os.pathsep + os.environ["PATH"]):
                for config in configs:
                    Path(str(config) + ".binding").unlink()
                generate_sqlc()
                clean_generation()
                self.put("internal/sqlite/sqlc.json.binding", "stale\n")
                generate_sqlc()
                with self.assertRaises(subprocess.CalledProcessError):
                    clean_generation()

    def test_retained_doc_links_after_target_only_deletion(self):
        sources = [
            "containers/README.md",
            "docs/architecture/bulk-rnaseq-adapter-decision.md",
            "docs/architecture/omics-intake-bundle-consumption.md",
            "docs/development/upstream-coupling-ledger.md",
            "docs/developer/no-hardcoding.md",
        ]
        target = self.put("docs/release-checks/report.md", "Historical results")
        for source in sources:
            relative = os.path.relpath(target, Path(source).parent)
            self.put(source, f"Prior run\n[report]({relative})\n")
        self.commit_base()
        with patch.object(check_docs, "FROZEN", "HEAD"):
            check_docs.check()
            subprocess.run(["git", "rm", "-q", target], check=True)
            with self.assertRaises(SystemExit) as errors:
                check_docs.check()
            for source in sources:
                self.assertIn(source + ":2:", str(errors.exception))
