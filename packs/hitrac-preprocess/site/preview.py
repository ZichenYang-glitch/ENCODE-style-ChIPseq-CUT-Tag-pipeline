"""Operator-only view of a sealed preflight. No entry invocation or control writes."""

import base64
import json
from pathlib import Path
import re
import sys

from hitrac import ENTRY, effective, installed, require, sha


def preview(run):
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,95}", run), "invalid run ID")
    site, runtime = installed()
    folder = Path(site["Volumes"]["db_root"]) / "locks" / run
    raw = (folder / "plan.json").read_bytes()
    require(sha(raw) == (folder / "plan.sha256").read_text(), "broken plan seal")
    plan = json.loads(raw)
    ref = site["Reference"]
    require(plan["PackLock"] == site["PackLockSHA256"] and plan["Argv"] == ["hitrac.py", ENTRY]
            and plan["Samples"]["selection"]["references"] == {ref["version"]: ref["closure_sha256"]},
            "wrong Pack or reference")
    files = plan["Inputs"]
    view = effective(base64.b64decode(files["samples.tsv"], validate=True),
                     base64.b64decode(files["params.json"], validate=True), ref)
    owners = {item["execution_token"]: item["sample_id"] for item in plan["Samples"]["owners"]}
    require(owners.keys() == view["pairs"].keys(), "sample mismatch")
    return dict(view, pack_lock_sha256=plan["PackLock"],
                usage_warning="Pairing corrected. Small human test only. Not for quantitative use or downstream analysis.",
                owners=owners, run_id=run, snapshot_sha256=plan["Digest"],
                reference=ref["version"], closure_sha256=ref["closure_sha256"],
                entry=ENTRY, entry_sha256=runtime["entry_sha256"],
                runtime_sha256=runtime["runtime_sha256"])


if __name__ == "__main__":
    try:
        require(len(sys.argv) == 2, "expected a prepared run ID")
        print(json.dumps(preview(sys.argv[1]), indent=2, ensure_ascii=False))
    except (OSError, KeyError, TypeError, ValueError) as error:
        sys.exit(f"Cannot preview run: {error}")
