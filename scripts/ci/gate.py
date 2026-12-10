"""Shared repository and policy readers. Run CI commands at the repository root."""

import json
import os
from pathlib import Path
import subprocess


def output(*argv):
    return subprocess.check_output(argv, text=True)


def tracked(*patterns):
    data = subprocess.check_output(["git", "ls-files", "-z", "--", *patterns])
    return [Path(os.fsdecode(p)) for p in data.split(b"\0") if p]


def policy(name):
    # Policy bodies use JSON syntax with optional YAML header comments.
    lines = Path("ci", name + ".yaml").read_text().splitlines()
    return json.loads("\n".join(line for line in lines if not line.startswith("#")))


def generated():
    rows = Path("ci/generated-go-files.txt").read_text().splitlines()
    paths = [Path(row) for row in rows if row and not row.startswith("#")]
    valid = set(tracked("cmd/**/*.go", "internal/**/*.go"))
    for p in paths:
        if p not in valid or p.is_symlink() or p.name.endswith("_test.go"):
            raise SystemExit(f"Invalid generated Go path: {p}")
        if not any(
            line.startswith(b"// Code generated ") and line.endswith(b" DO NOT EDIT.")
            for line in p.read_bytes().splitlines()
        ):
            raise SystemExit(f"Missing generator header: {p}")
    return set(paths)


def clean_generation():
    subprocess.run(["git", "diff", "--exit-code"], check=True)
    if output("git", "ls-files", "--others", "--exclude-standard").strip():
        raise SystemExit("Generator left new untracked files")
