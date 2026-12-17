"""Activate black-box suites as soon as their Go product slice lands."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from gate import clean_generation, policy, tracked


def has_directive(pattern, paths):
    return any(re.search(pattern, p.read_bytes(), re.MULTILINE) for p in paths)


# Fault cases may be top-level TestC1…TestC6 or subtests of TestFaultMatrix.
# Keep the PR selector positive so a site-only top-level test never starts.
CASE_NAME = r"C[1-6]($|_|[A-Z])"
PR_TESTS = (rf"^Test{CASE_NAME}", rf"^TestFaultMatrix$/^{CASE_NAME}")


def fault_suite_present(ref=None):
    if ref and set(ref) == {"0"}:  # Initial push has no previous tree.
        return False
    if ref:
        files = subprocess.check_output(
            ["git", "ls-tree", "-r", "--name-only", ref, "--", "test/fault"]
        )
    else:
        files = tracked("test/fault/**")
    if files:
        return True
    result = subprocess.run(
        [
            "git",
            "grep",
            "-qE",
            r"^//(go:build|[[:space:]]*\+build).*\bfaultinject\b",
            *([ref] if ref else []),
            "--",
            "*.go",
        ]
    )
    if result.returncode == 1:
        return False
    result.check_returncode()
    return True


def fault_results(lines):
    matrix = policy("fault-matrix")
    missing = set(matrix["tests"])
    for line in lines:
        event = json.loads(line)
        name = event.get("Test", "")
        case = re.match(r"^(?:Test|TestFaultMatrix/)(C[1-6])(?:$|[/_]|(?=[A-Z]))", name)
        if (case or name == "TestFaultMatrix") and event["Action"] in {"skip", "fail"}:
            raise SystemExit(f"Fault suite {event['Action']}: {name}")
        if event["Action"] == "pass" and event.get("Package") == matrix["package"]:
            missing.discard(name)
    if missing:
        raise SystemExit(f"Missing passing fault cases: {sorted(missing)}")
    print(f"Passed {len(matrix['tests'])} required fault tests with zero skips")


def pack_conformance(binary, decl):
    def diagnostic(result):
        return "\n".join(
            stream.strip()
            for stream in (result.stdout, result.stderr)
            if stream.strip()
        )

    compiled = subprocess.run(
        [binary, "pack", "compile", decl.parent], capture_output=True, text=True
    )
    if compiled.returncode:
        return False, [
            f"pack compile failed (exit {compiled.returncode}): "
            f"{diagnostic(compiled)}"
        ]
    result = subprocess.run(
        [binary, "pack", "conformance", decl.parent, "--json"],
        capture_output=True,
        text=True,
    )
    try:
        report = json.loads(result.stdout)
    except json.JSONDecodeError:
        report = None
    if not (
        isinstance(report, dict)
        and isinstance(report.get("ok"), bool)
        and isinstance(report.get("cases"), list)
    ):
        return False, [
            f"invalid conformance report (exit {result.returncode}): "
            f"{diagnostic(result)}"
        ]
    cases = report["cases"]
    problems = []
    for case in cases:
        if isinstance(case, dict) and case.get("status") == "pass":
            continue
        if isinstance(case, dict):
            reasons = "; ".join(str(issue) for issue in case.get("issues", []))
            problem = f"{case.get('case_id')}: {case.get('status')}"
            problems.append(f"{problem}: {reasons}" if reasons else problem)
        else:
            problems.append(f"invalid case: {case!r}")
    passed = len(cases) - len(problems)
    if problems or not cases or report["ok"] is not True or result.returncode != 0:
        if not problems:
            problems.append(
                f"ok={report['ok']}, exit={result.returncode}, cases={len(cases)}"
            )
        return False, [f"{passed}/{len(cases)} cases passed"] + problems
    return True, [f"{passed}/{len(cases)} cases passed"]


def pack_and_fault(base=None):
    packs = tracked("packs/**/workflow.yaml")
    pack_files = tracked("packs/**")
    for p in pack_files:
        if not any(d.parent in (p, *p.parents) for d in packs) and p.suffix != ".md":
            raise SystemExit(f"Pack file without a workflow.yaml: {p}")
    failures = []
    with TemporaryDirectory() as temp:
        if packs:
            binary = Path(temp, "helixweave")
            subprocess.run(
                ["go", "build", "-trimpath", "-o", binary, "./cmd/helixweave"],
                check=True,
            )
            for decl in packs:
                ok, details = pack_conformance(binary, decl)
                print(
                    f"Pack {decl.parent}: "
                    + ("passed" if ok else "did not pass conformance")
                )
                for detail in details:
                    print(f"  {detail}")
                if not ok:
                    failures.append(f"{decl.parent}: " + "; ".join(details))
            clean_generation()
        else:
            print("Unverified: no Go Pack declarations in this revision")
        active = fault_suite_present()
        if not active and base and fault_suite_present(base):
            raise SystemExit("Previously active faultinject suite is missing")
        if active:
            with Path(temp, "fault.jsonl").open("w+") as stream:
                for selector in PR_TESTS:
                    result = subprocess.run(
                        [
                            "go",
                            "test",
                            "-count=1",
                            "-tags=faultinject",
                            "-run",
                            selector,
                            "-json",
                            "./...",
                        ],
                        stdout=stream,
                    )
                    if result.returncode:
                        stream.seek(0)
                        print(stream.read())
                        result.check_returncode()
                stream.seek(0)
                fault_results(stream)
        else:
            raise SystemExit("Required faultinject suite is missing")
    if failures:
        raise SystemExit("Packs did not pass conformance:\n" + "\n".join(failures))


def browser_ready():
    config = Path("frontend/playwright.go.config.ts")
    ready = config.is_file() or has_directive(
        rb"^\s*//go:embed\s+.*(?:dist|html|assets)",
        tracked("cmd/**/*.go", "internal/**/*.go"),
    )
    if ready and not config.is_file():
        raise SystemExit(
            "Go UI needs frontend/playwright.go.config.ts for its Chromium suite"
        )
    if not ready:
        print("Unverified: Go workbench has not landed")
    with open(os.environ["GITHUB_OUTPUT"], "a") as stream:
        print("ready=" + str(ready).lower(), file=stream)


def browser_results(report):
    passed = set()

    def walk(suite):
        for spec in suite.get("specs", []):
            for test in spec["tests"]:
                if test["expectedStatus"] != "passed" or [
                    r["status"] for r in test["results"]
                ] != ["passed"]:
                    raise SystemExit(f"Browser test did not pass: {spec['title']}")
                if test["projectName"] == "chromium":
                    # Playwright's JSON reporter strips the leading @.
                    passed.update("@" + tag.removeprefix("@") for tag in spec.get("tags", []))
        for child in suite.get("suites", []):
            walk(child)

    walk(report)
    missing = {"@packs", "@author", "@evidence", "@handoff", "@agent-dock"} - passed
    if missing:
        raise SystemExit(f"Missing Chromium page coverage: {sorted(missing)}")
    print(f"Passed Chromium tags on the first attempt: {', '.join(sorted(passed))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "suite", choices=["pack-and-fault", "browser-ready", "browser-results"]
    )
    parser.add_argument("report", nargs="?", type=Path)
    parser.add_argument(
        "--base", help="Previous tree used to retain an activated fault gate"
    )
    args = parser.parse_args()
    if args.suite == "browser-ready":
        browser_ready()
    elif args.suite == "browser-results":
        browser_results(json.loads(args.report.read_text()))
    else:
        pack_and_fault(args.base)
