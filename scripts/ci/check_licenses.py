"""Apply one strict SPDX policy to the npm lock and delivered Go modules."""

import argparse
import json
from pathlib import Path

from gate import policy


def require(label, ids, allowed):
    if not ids or any(value not in allowed for value in ids):
        raise SystemExit(f"Unapproved or unknown license for {label}: {ids!r}")


def check_npm(lock):
    allowed = policy("license-policy")["allowed"]
    for location, pkg in lock["packages"].items():
        if location and not pkg.get("dev"):
            require(location, [pkg.get("license")], allowed)


def check_sbom(bom, buildinfo):
    allowed = policy("license-policy")["allowed"]
    # Compare to go version -m so an empty or incomplete dependency inventory cannot pass.
    deps = set()
    for line in buildinfo.splitlines():
        parts = line.strip().split()
        if parts and parts[0] == "dep":
            deps.add(tuple(parts[1:3]))
        if parts and parts[0] == "=>":
            raise SystemExit("Module replacements require review")
    found = set()
    if (
        bom["bomFormat"] != "CycloneDX"
        or bom["metadata"]["component"]["type"] != "application"
    ):
        raise SystemExit("Expected a CycloneDX application SBOM")
    root = bom["metadata"]["component"]
    for component in [root, *bom.get("components", [])]:
        name = component["name"]
        ids = [
            item.get("license", {}).get("id") or item.get("expression")
            for item in component.get("licenses", [])
        ]
        require(name, ids, allowed)
        if component is not root:
            found.add((name, component["version"]))
    if found != deps:
        raise SystemExit(f"SBOM/build info mismatch: {found ^ deps}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sbom", type=Path)
    parser.add_argument("--buildinfo", type=Path)
    args = parser.parse_args()
    if args.sbom:
        check_sbom(json.loads(args.sbom.read_text()), args.buildinfo.read_text())
    else:
        check_npm(json.loads(Path("frontend/package-lock.json").read_text()))
