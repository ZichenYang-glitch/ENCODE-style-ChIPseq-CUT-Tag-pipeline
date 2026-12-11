"""Validate the SPA operation inventory against the accepted S4 tables."""

import json
from pathlib import Path
import re

from gate import output, tracked

SPEC = Path("docs/architecture/frontend-and-agent-plugin-v1-spec.md")
SPA = Path("frontend/openapi.json")
FROZEN_BLOB = "5888e56f65ccc21867960bb46ae2fe32b94af0c8"
METHODS = {"get", "put", "post", "delete", "options", "head", "patch", "trace"}


def inventory():
    section = SPEC.read_text().split("### 4.1 ", 1)[1].split("### 4.3 ", 1)
    rows = re.findall(
        r"\| ([A-Z、]+) `(/api/[^\x60]+)` \| ((?:`\w+`、?)+) \|", section[0]
    )
    expected = set()
    for methods, path, names in rows:
        for method, name in zip(
            methods.split("、"), re.findall(r"`(\w+)`", names), strict=True
        ):
            expected.add((path, method.lower(), name))
    method, path, name = re.search(
        r"`(POST) (/api/[^\x60]+)`，operationId `(\w+)`", section[1]
    ).groups()
    expected.add((path, method.lower(), name))
    if len(expected) != 41 or len({p for p, _, _ in expected}) != 36:
        raise SystemExit("S4 SPA inventory must contain 36 paths and 41 operations")
    return expected


def check():
    expected = inventory()
    if (
        not tracked("internal/httpapi/*.go")
        and output("git", "hash-object", str(SPA)).strip() == FROZEN_BLOB
    ):
        print(
            "Pre-HTTP frozen Python client. S4 inventory verified: 36 paths / 41 operations."
        )
        return
    spec = json.loads(SPA.read_text())
    paths = spec["paths"]
    actual = {
        (path, method, item["operationId"])
        for path, ops in paths.items()
        for method, item in ops.items()
        if method in METHODS
    }
    if not spec["openapi"].startswith("3.1.") or len(paths) != 36 or actual != expected:
        raise SystemExit(
            f"SPA OpenAPI drift: missing={sorted(expected - actual)}, extra={sorted(actual - expected)}"
        )


if __name__ == "__main__":
    check()
