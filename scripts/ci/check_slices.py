"""Activate black-box suites as soon as their Go product slice lands."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from gate import clean_generation, tracked


def has_directive(pattern, paths):
    return any(re.search(pattern, p.read_bytes(), re.MULTILINE) for p in paths)


def fault_results(lines):
    passed = set()
    for line in lines:
        event = json.loads(line)
        name = event.get("Test", "")
        if event["Action"] == "fail" or (name and event["Action"] == "skip"):
            raise SystemExit(
                f"Fault suite {event['Action']}: {name or event['Package']}"
            )
        if event["Action"] == "pass":
            passed.update(re.findall(r"(?:^Test|/)(C[1-6])(?:$|[/_]|(?=[A-Z]))", name))
    missing = {f"C{i}" for i in range(1, 7)} - passed
    if missing:
        raise SystemExit(f"Missing passing fault cases: {sorted(missing)}")


def pack_and_fault():
    packs = tracked("packs/**/workflow.yaml")
    pack_files = tracked("packs/**")
    for p in pack_files:
        if not any(d.parent in (p, *p.parents) for d in packs) and p.suffix != ".md":
            raise SystemExit(f"Pack file without a workflow.yaml: {p}")
    with TemporaryDirectory() as temp:
        if packs:
            binary = Path(temp, "helixweave")
            subprocess.run(
                ["go", "build", "-trimpath", "-o", binary, "./cmd/helixweave"],
                check=True,
            )
            for decl in packs:
                subprocess.run([binary, "pack", "compile", decl.parent], check=True)
                result = subprocess.check_output(
                    [binary, "pack", "conformance", decl.parent, "--json"]
                )
                report = json.loads(result)
                if (
                    report["ok"] is not True
                    or not report["cases"]
                    or any(case["status"] != "pass" for case in report["cases"])
                ):
                    raise SystemExit(f"Pack did not pass conformance: {decl}")
            clean_generation()
        else:
            print("Unverified: no Go Pack declarations in this revision")
        if tracked("test/fault/**") or has_directive(
            rb"^//(?:go:build|\s*\+build).*\bfaultinject\b", tracked("*.go")
        ):
            with Path(temp, "fault.jsonl").open("w+") as stream:
                subprocess.run(
                    ["go", "test", "-count=1", "-tags=faultinject", "-json", "./..."],
                    stdout=stream,
                    check=True,
                )
                stream.seek(0)
                fault_results(stream)
        else:
            print("Unverified: faultinject suite has not landed")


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
                passed.update(spec.get("tags", []))
        for child in suite.get("suites", []):
            walk(child)

    walk(report)
    missing = {"@packs", "@author", "@evidence", "@handoff", "@agent-dock"} - passed
    if missing:
        raise SystemExit(f"Missing Chromium page coverage: {sorted(missing)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "suite", choices=["pack-and-fault", "browser-ready", "browser-results"]
    )
    parser.add_argument("report", nargs="?", type=Path)
    args = parser.parse_args()
    if args.suite == "browser-ready":
        browser_ready()
    elif args.suite == "browser-results":
        browser_results(json.loads(args.report.read_text()))
    else:
        pack_and_fault()
