"""Prepare an independent site or one Hi-TrAC execution entry for an existing site."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import socket
import sys

from hitrac import ENTRY, HERE, INDEX, LAYOUT, open_member, profile_digest, require, sha


def reference_for(args, root):
    if args.reference is not None:
        require(all(v is None for v in (args.bowtie2_index, args.assembly, args.reference_version)),
                "do not mix --reference with reference construction options")
        return json.loads(args.reference.read_bytes())

    prefix, version = args.bowtie2_index, args.reference_version
    require(prefix and args.assembly and args.assembly.strip() and version,
            "with --fasta provide --bowtie2-index, --assembly and --reference-version")
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", version),
            "invalid --reference-version")
    for path in (prefix, args.fasta):
        relative = Path(path)
        require(relative.parts and not relative.is_absolute() and ".." not in relative.parts
                and str(relative) == path and not re.search(r"[\\:?#\r\n\t]", path),
                "use paths relative to --reference-root")

    members = []
    for slot, paths in (("bowtie2_index", [prefix + suffix for suffix in INDEX]),
                        ("fasta", [args.fasta])):
        for path in paths:
            with open_member(root, path) as (source, size):
                digest = hashlib.sha256()
                for block in iter(lambda: source.read(1 << 20), b""):
                    digest.update(block)
            members.append(dict(slot=slot, relative_path=path, size_bytes=size, sha256=digest.hexdigest()))
    # The host hashes the ordered member array (fixed ASCII keys, UTF-8 paths and integer sizes).
    closure = json.dumps(members, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()
    return dict(name="hitrac", version=version, assembly=args.assembly, contract="hitrac-reference-v1",
                slots=dict(bowtie2_index=dict(kind="prefix", relative_path=prefix),
                           fasta=dict(kind="file", relative_path=args.fasta)),
                members=members, closure_sha256=sha(closure))


def existing_roots(path, reads, reference, target):
    # Accept only a projection of the approved roots. Never copy a deployment.
    roots = json.loads(path.read_bytes())
    require(set(roots) == {"Volumes", "ScanRoots"}, "expected only Volumes and ScanRoots")
    volumes, scans = roots["Volumes"], roots["ScanRoots"]
    require(set(volumes) == {"db_root", "work_root", "bundle_root", "reference_root"}
            and volumes["reference_root"] == str(reference), "expected four site volumes and matching reference root")
    require(isinstance(scans, dict) and list(scans.values()) == [str(reads)],
            "expected exactly one matching scan root")
    for value in volumes.values():
        folder = Path(value)
        require(folder.is_absolute() and folder.is_dir() and folder.resolve() == folder
                and folder not in target.parents, "expected absolute site volumes outside the new directory")
    return roots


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

    reads, reference = args.reads.resolve(strict=True), args.reference_root.resolve(strict=True)
    roots = existing_roots(args.site_roots, reads, reference, root) if args.site_roots else None
    ref = reference_for(args, reference)
    prefix = ref["slots"]["bowtie2_index"]["relative_path"]
    files = [m["relative_path"] for m in ref["members"] if m["slot"] == "bowtie2_index"]
    require(ref["contract"] == "hitrac-reference-v1" and
            files == [prefix + suffix for suffix in INDEX], "expected six .bt2 members")
    for directory in (reads, reference):
        require(directory.is_dir() and directory not in root.parents,
                "keep the new site separate from inputs and references")
    execution = dict(PackDir=str(pack), PackLockSHA256=args.lock_sha256,
                     SiteProfile=str(root / "profile.json"), ReferenceRevisions=[ref["version"]],
                     PlanFiles=LAYOUT)
    site = dict(execution, Reference=ref)
    if roots:
        site.update(roots)
    else:
        with socket.socket() as sock:
            sock.bind(("127.0.0.1", 0))
            listen = "127.0.0.1:" + str(sock.getsockname()[1])
        private = {role: str(root / role) for role in ("db_root", "work_root", "bundle_root")}
        site.update(Listen=listen, Origin="http://" + listen,
                    Volumes=dict(private, reference_root=str(reference)), ScanRoots=dict(intake=str(reads)))
    config = {"AllowSubreaper": True} if args.allow_subreaper else {"CgroupParent": args.cgroup_parent}
    profile = dict(Engine="custom", Version="0.0.5-irene.529", Runtime="local", Endpoint="hitrac-local",
                   Program=str(root / "hitrac.py"), Entry=str(pack / ENTRY), Config=config,
                   TableValidator=dict(ID="helixweave-tables", Version="1", SHA256=validator))
    profile["Profile"] = profile_digest(site, runtime, profile)

    root.mkdir(mode=0o700)
    if roots:
        (root / "execution.json").write_text(json.dumps(execution, indent=2) + "\n")
        (root / "reference.json").write_text(json.dumps(ref, indent=2) + "\n")
    else:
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
    destination = dict(execution=str(root / "execution.json")) if roots else dict(config=str(root / "site.json"))
    print(json.dumps(dict(destination, profile=profile["Profile"],
                          pack_lock_sha256=args.lock_sha256, entry_sha256=runtime["entry_sha256"],
                          reference=ref["version"])))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--site-roots", type=Path, help="existing site's Volumes and single ScanRoots only")
    for flag in ("entry", "python", "reads", "reference-root"):
        parser.add_argument("--" + flag, type=Path, required=True)
    ref = parser.add_mutually_exclusive_group(required=True)
    ref.add_argument("--reference", type=Path, help="existing site reference JSON")
    ref.add_argument("--fasta", help="FASTA path relative to --reference-root")
    parser.add_argument("--bowtie2-index", help="relative short index prefix without .1.bt2")
    parser.add_argument("--assembly")
    parser.add_argument("--reference-version")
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
