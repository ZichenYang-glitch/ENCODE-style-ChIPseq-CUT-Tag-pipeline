"""Run as python -m scripts.public_parity from the checkout root."""

import argparse
import csv
from http.client import HTTPException
import json
import re
from pathlib import Path
import subprocess

from .compare import Invalid, compare
from .execute import execute
from .manifest import CASES, MANIFEST, checksum, registration, stage
from .prepare import dump, prepare


def write_report(dst, report):
    dst.mkdir(parents=True, exist_ok=True)
    dump(dst / "report.json", report)
    lines = [
        f"# {report['dataset']} public parity",
        "",
        f"**{report['status']}** · {report['command']}",
        "",
        f"Registration SHA-256 `{report['manifest_sha256']}`",
        "",
    ]
    if "error" in report:
        lines += [report["error"], ""]
    lines += ["| Arm | Status | Seconds |", "|---|---|---:|"]
    for arm, observation in report["arms"].items():
        lines.append(
            f"| {arm} | {observation['status']} | {observation.get('seconds', '—')} |"
        )
    if "wall_seconds_delta" in report:
        lines += [
            "",
            f"Platform minus native wall time: {report['wall_seconds_delta']:.3f} seconds.",
        ]
    lines += [
        "",
        "| Measurement | Platform | Native | Comparison |",
        "|---|---|---|---|",
    ]
    for key, metric in report["metrics"].items():
        cells = [
            json.dumps(v, sort_keys=True).replace("|", "&#124;")
            for v in (
                metric["platform"],
                metric["native"],
                {k: v for k, v in metric.items() if k not in ("platform", "native")},
            )
        ]
        lines.append("| " + " | ".join([key, *cells]) + " |")
    for key in ("thresholds", "parameters", "resources", "software"):
        if key in report:
            lines += [
                "",
                f"## {key.capitalize()}",
                "",
                "```json",
                json.dumps(report[key], indent=2, sort_keys=True),
                "```",
            ]
    (dst / "report.md").write_text("\n".join(lines) + "\n")


def frozen_files(work):
    paths = ["config.json", "samples.json", "options.json", "reference.json"]
    paths.extend(
        str(p.relative_to(work))
        for p in sorted((work / "native/config").iterdir())
        if p.name != "params.json"
    )
    return {p: checksum(work / p) for p in paths}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["prepare", "run", "compare"])
    parser.add_argument("dataset", choices=CASES)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args(argv)
    work, cache = args.work.resolve(), args.cache.resolve()
    report = {
        "dataset": args.dataset,
        "command": args.command,
        "status": "failed",
        "manifest_sha256": checksum(MANIFEST),
        "arms": {k: {"status": "not_run"} for k in ("platform", "native")},
        "metrics": {},
    }
    try:
        manifest = registration()
        case = manifest["datasets"][args.dataset]
        report.update(
            thresholds=manifest["thresholds"],
            parameters=case["parameters"],
            resources=case["resources"],
            software={
                "workflow_baseline": manifest["workflow_baseline"],
                "lock_files": manifest["locks"],
            },
        )
        if case["workflow"] == "bulk-rnaseq":
            report["software"].update(
                nf_core_rnaseq=case["release"],
                commit=case["source_commit"],
                nextflow="25.04.3",
                container_lock_sha256=manifest["availability_lock_sha256"],
            )
        identity = {
            "dataset": args.dataset,
            "cache": str(cache),
            "manifest_sha256": report["manifest_sha256"],
        }
        if args.command == "prepare":
            prepare(case, cache, work, manifest)
            dump(work / "registration.json", {**identity, "files": frozen_files(work)})
            report["status"] = "prepared"
        else:
            frozen = json.loads((work / "registration.json").read_text())
            if frozen != {**identity, "files": frozen_files(work)}:
                raise Invalid("prepared input registration mismatch")
            if args.command == "run":
                for asset in case["inputs"]:
                    stage(asset, cache)
                execute(case, work, manifest, report["arms"])
            receipt = json.loads((work / "execution/completed.json").read_text())
            if (
                receipt["manifest_sha256"] != report["manifest_sha256"]
                or receipt["workflow"] != case["workflow"]
            ):
                raise Invalid("completed run registration mismatch")
            arms = receipt["arms"]
            if any(arms[k]["status"] != "succeeded" for k in ("platform", "native")):
                raise Invalid("both engine runs must succeed")
            if not re.fullmatch(r"[A-Za-z0-9_-]+", arms["platform"]["run_id"]):
                raise Invalid("invalid completed platform run ID")
            report["arms"] = arms
            report["wall_seconds_delta"] = (
                arms["platform"]["seconds"] - arms["native"]["seconds"]
            )
            roots = [
                work / "execution/workspaces" / arms["platform"]["run_id"] / "results",
                work / "native/results",
            ]
            compare(case, roots, manifest, report["metrics"])
            if not report["metrics"] or not all(
                metric["passed"] for metric in report["metrics"].values()
            ):
                raise Invalid("scientific threshold exceeded")
            report["status"] = "passed"
    except Invalid as exc:
        report["error"] = str(exc)
    except subprocess.CalledProcessError as exc:
        report["error"] = f"{Path(str(exc.cmd[0])).name} exited {exc.returncode}"
    except (
        OSError,
        HTTPException,
        ValueError,
        KeyError,
        TypeError,
        csv.Error,
        ArithmeticError,
    ) as exc:
        report["error"] = type(exc).__name__
    write_report(args.report, report)
    return int(report["status"] == "failed")


if __name__ == "__main__":
    raise SystemExit(main())
