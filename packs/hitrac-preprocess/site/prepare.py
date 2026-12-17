"""Create a new, single-root Hi-TrAC deployment outside the distribution."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import socket
import sys

from hitrac import ENTRY, HERE, INDEX, LAYOUT, profile_digest, require, sha


def prepare(args):
    source = HERE.parent
    root = args.directory.parent.resolve(strict=True) / args.directory.name
    require(source not in root.parents, "choose a directory outside the Pack")
    pack = root / "pack"
    lock = (source / "pack.lock.json").read_bytes()
    require(sha(lock) == args.lock_sha256, "unapproved Pack lock")
    workflow = (source / "workflow.yaml").read_bytes()
    require(sha(workflow) == json.loads(lock)["files"]["workflow.yaml"], "workflow drift")
    script = args.entry.read_bytes()
    require(re.findall(rb"^  revision: ([0-9a-f]{64})$", workflow, re.M) == [sha(script).encode()],
            "expected the locked tracPre2.py")
    # Preserve the runtime's bin directory even for a symlinked venv Python.
    python = args.python.parent.resolve(strict=True) / args.python.name
    require(python.is_file() and os.access(python, os.X_OK) and ":" not in str(python),
            "invalid runtime interpreter")
    require(re.fullmatch("[0-9a-f]{64}", args.runtime_sha256), "invalid runtime digest")
    if args.helixweave is not None:
        path = args.helixweave
        require(path.is_file(), f"--helixweave must name an approved regular helixweave file: {path}")
        try:
            data = path.read_bytes()
        except OSError as error:
            raise ValueError(f"cannot read --helixweave file {path}: {error}") from error
        require(os.access(path, os.X_OK), f"--helixweave file is not executable: {path}")
        require(data, f"--helixweave file is empty: {path}")
        validator = sha(data)
    else:
        validator = args.validator_sha256
        require(re.fullmatch("[0-9a-f]{64}", validator), "invalid helixweave digest")
    runtime = dict(python=str(python), python_sha256=sha(python.read_bytes()),
                   entry_sha256=sha(script), runtime_sha256=args.runtime_sha256)

    ref = json.loads(args.reference.read_bytes())
    prefix = ref["slots"]["bowtie2_index"]["relative_path"]
    files = [m["relative_path"] for m in ref["members"] if m["slot"] == "bowtie2_index"]
    require(ref["contract"] == "hitrac-reference-v1" and
            files == [prefix + suffix for suffix in INDEX], "expected six .bt2 members")
    reads, reference = args.reads.resolve(strict=True), args.reference_root.resolve(strict=True)
    for directory in (reads, reference):
        require(directory.is_dir() and directory not in root.parents,
                "keep the new site separate from inputs and references")
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        listen = "127.0.0.1:" + str(sock.getsockname()[1])
    private = {role: str(root / role) for role in ("db_root", "work_root", "bundle_root")}
    site = dict(Listen=listen, Origin="http://" + listen, PackDir=str(pack),
                PackLockSHA256=args.lock_sha256, SiteProfile=str(root / "profile.json"),
                Volumes=dict(private, reference_root=str(reference)), ScanRoots=dict(intake=str(reads)),
                Reference=ref, ReferenceRevisions=[ref["version"]], PlanFiles=LAYOUT)
    config = {"AllowSubreaper": True} if args.allow_subreaper else {"CgroupParent": args.cgroup_parent}
    profile = dict(Engine="custom", Version="0.0.5", Runtime="local", Endpoint="hitrac-local",
                   Program=str(root / "hitrac.py"), Entry=str(pack / ENTRY), Config=config,
                   TableValidator=dict(ID="helixweave-tables", Version="1", SHA256=validator))
    profile["Profile"] = profile_digest(site, runtime, profile)

    root.mkdir(mode=0o700)
    for folder in private.values():
        Path(folder).mkdir(mode=0o700)
    for name in ("workflow.yaml", "dictionary.json", "schema/params.json", "schema/samples.json",
                 "workbench.schema.json", "pack.lock.json"):
        (pack / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, pack / name)
    (pack / ENTRY).parent.mkdir(parents=True)
    (pack / ENTRY).write_bytes(script)
    for name in ("hitrac.py", "preview.py"):
        shutil.copyfile(HERE / name, root / name)
    (root / "hitrac.py").chmod(0o700)
    for name, data in (("runtime", runtime), ("profile", profile), ("site", site)):
        (root / (name + ".json")).write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(dict(config=str(root / "site.json"), profile=profile["Profile"],
                          pack_lock_sha256=args.lock_sha256, reference=ref["version"])))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("directory", type=Path)
    for flag in ("entry", "python", "reads", "reference-root", "reference"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--lock-sha256", required=True)
    validator = parser.add_mutually_exclusive_group(required=True)
    validator.add_argument("--validator-sha256", help="approved helixweave SHA-256")
    validator.add_argument("--helixweave", type=Path,
                           help="approved local helixweave file; hash its bytes without executing it")
    parser.add_argument("--runtime-sha256", required=True, help="approved offline runtime identity")
    isolation = parser.add_mutually_exclusive_group(required=True)
    isolation.add_argument("--cgroup-parent")
    isolation.add_argument("--allow-subreaper", action="store_true")
    try:
        prepare(parser.parse_args())
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(f"Cannot prepare site: {error}")
