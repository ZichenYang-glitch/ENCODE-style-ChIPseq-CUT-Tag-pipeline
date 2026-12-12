"""Count gofmt-formatted physical lines and report changes from a Git tree."""

import argparse
from collections import Counter
import os
from pathlib import Path
import re
import subprocess

from gate import generated, output, policy, tracked


def physical_lines(data):
    return data.count(b"\n") + int(bool(data) and not data.endswith(b"\n"))


def base_counts(ref):
    counts = Counter()
    records = subprocess.check_output(["git", "ls-tree", "-rz", ref])
    files = {}
    for row in records.split(b"\0"):
        if row:
            meta, name = row.split(b"\t", 1)
            files[Path(os.fsdecode(name))] = meta.split()[2].decode()
    registry = files.get(Path("ci/generated-go-files.txt"))
    excluded = (
        set(output("git", "cat-file", "blob", registry).splitlines())
        if registry
        else set()
    )
    for path, oid in files.items():
        if (
            path.parts[0] in {"cmd", "internal"}
            and path.suffix == ".go"
            and not path.name.endswith("_test.go")
            and str(path) not in excluded
        ):
            counts[str(path.parent)] += physical_lines(
                subprocess.check_output(["git", "cat-file", "blob", oid])
            )
    return counts


def check(base=None):
    budget = policy("go-loc-budget")
    targets = budget["packages"]
    if targets.keys() != policy("package-dag").keys():
        raise SystemExit("LOC package list differs from the package DAG")
    for path in tracked("go.mod", "**/go.mod", "go.work", "**/go.work"):
        if str(path) != "go.mod" or path.is_symlink():
            raise SystemExit(f"Unexpected module/workspace: {path}")
    if (
        base
        and subprocess.run(
            ["git", "cat-file", "-e", f"{base}:go.mod"], stderr=subprocess.DEVNULL
        ).returncode
        == 0
        and not Path("go.mod").is_file()
    ):
        raise SystemExit("Root go.mod removed")
    for row in output(
        "git", "ls-files", "--stage", "--", "cmd", "internal", "vendor"
    ).splitlines():
        if row.startswith(("120000 ", "160000 ")):
            raise SystemExit(f"Symlink or submodule in Go tree: {row}")
    rows = subprocess.check_output(["git", "ls-files", "--stage", "-z", "--", "*.go"])
    excluded = generated()
    counts, other = Counter(), Counter()
    files = []
    for row in rows.split(b"\0"):
        if not row:
            continue
        meta, name = row.split(b"\t", 1)
        path = Path(os.fsdecode(name))
        if meta.split()[0] not in {b"100644", b"100755"} or path.is_symlink():
            raise SystemExit(f"Go source must be a regular file: {path}")
        if not Path("go.mod").is_file():
            raise SystemExit(f"Go source without root go.mod: {path}")
        data = path.read_bytes()
        size = physical_lines(data)
        if path.parts[0] == "vendor":
            other["vendored"] += size
            continue
        files.append(str(path))
        if path.name.endswith("_test.go"):
            other["test"] += size
            continue
        owner = str(path.parent)
        if owner not in targets:
            raise SystemExit(f"Unknown production package: {owner}")
        if re.search(rb"(?m)^//line\s|/\*line\s", data):
            raise SystemExit(f"Forbidden line directive: {path}")
        if path in excluded:
            other["registered generated"] += size
        else:
            counts[owner] += size
    if files and output("gofmt", "-l", *files).strip():
        raise SystemExit("gofmt required: " + output("gofmt", "-l", *files))
    before = base_counts(base) if base else Counter()
    for owner, target in targets.items():
        print(
            f"{owner:20} {counts[owner]:5} / {target:4}   delta {counts[owner] - before[owner]:+}"
        )
    total = sum(counts.values())
    goal = budget["target"]
    print(f"Handwritten: {total} (target {goal}). Other lines: {dict(other)}")
    if total > goal and total > sum(before.values()):
        print(f"::warning::Handwritten Go above target ({total} > {goal})")
    if base:
        for row in output(
            "git",
            "diff",
            "--numstat",
            base,
            "--",
            "*.sql",
            "*.tmpl",
            "*.tpl",
            "*.gotmpl",
        ).splitlines():
            added, removed, path = row.split("\t", 2)
            if added.isdigit() and removed.isdigit() and int(added) > int(removed):
                print(
                    f"::warning::Review handwritten SQL/template growth: {path} (+{added}/-{removed})"
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base")
    check(parser.parse_args().base)
