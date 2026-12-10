"""Enforce direct module-local imports and derive the depguard rules from the same matrix."""

import argparse
import json
from pathlib import Path

from gate import output, policy, tracked

SQLITE = (
    "modernc.org/sqlite",
    "github.com/mattn/go-sqlite3",
    "github.com/ncruces/go-sqlite3",
)


def check_package(owner, pkg, module, dag):
    if owner not in dag or pkg["Name"].removesuffix("_test") in {
        "core",
        "common",
        "models",
        "util",
    }:
        raise SystemExit(f"Unknown or forbidden package: {owner} ({pkg['Name']})")
    for field in ("Imports", "TestImports", "XTestImports"):
        for dep in pkg.get(field, []):
            if field == "XTestImports" and dep == f"{module}/{owner}":
                continue
            if dep == module or dep.startswith(module + "/"):
                if dep.removeprefix(module + "/") not in dag[owner]:
                    raise SystemExit(f"Disallowed edge: {owner} -> {dep}")
            if owner != "internal/sqlite" and any(
                dep == d or dep.startswith(d + "/") for d in SQLITE
            ):
                raise SystemExit(
                    f"SQLite driver outside internal/sqlite: {owner} -> {dep}"
                )


def check(config=None):
    dag = policy("package-dag")
    module = output("go", "list", "-m").strip()
    stream = output("go", "list", "-deps", "-json", "./...").lstrip()
    decoder = json.JSONDecoder()
    active = set()
    pos = 0
    while pos < len(stream):
        pkg, pos = decoder.raw_decode(stream, pos)
        while pos < len(stream) and stream[pos].isspace():
            pos += 1
        if pkg.get("Module", {}).get("Main"):
            owner = pkg["ImportPath"].removeprefix(module + "/")
            check_package(owner, pkg, module, dag)
            for group in ("GoFiles", "CgoFiles", "TestGoFiles", "XTestGoFiles"):
                active.update(Path(owner, name) for name in pkg.get(group, []))
    # Account for platform/tag-specific files, including entirely inactive packages.
    for path in set(tracked("internal/**/*.go", "cmd/**/*.go")) - active:
        pkg = json.loads(output("go", "list", "-e", "-json", str(path)))
        if pkg.get("InvalidGoFiles") or pkg.get("Error"):
            raise SystemExit(f"Cannot inspect {path}: {pkg.get('Error')}")
        check_package(str(path.parent), pkg, module, dag)
    if config:
        rules = {}
        for owner, allowed in dag.items():
            denied = [f"{module}/{p}$" for p in dag if p not in allowed and p != owner]
            if owner != "internal/sqlite":
                denied.extend(SQLITE)
            rules[owner] = {
                "files": [f"**/{owner}/*.go"],
                "deny": [
                    {"pkg": p, "desc": "Violates the package DAG"} for p in denied
                ],
            }
        settings = {"depguard": {"rules": rules}}
        config.write_text(
            json.dumps(
                {
                    "version": "2",
                    "linters": {"enable": ["depguard"], "settings": settings},
                },
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depguard", type=Path)
    check(parser.parse_args().depguard)
