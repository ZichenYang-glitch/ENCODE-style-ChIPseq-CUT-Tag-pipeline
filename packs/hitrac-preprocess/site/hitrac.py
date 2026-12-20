#!/usr/bin/python3 -I
"""Site Program for the fixed custom driver. Entry remains tracPre2.py."""

from contextlib import ExitStack, contextmanager
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ENTRY = "upstream/scripts/tracPre2.py"
LAYOUT = {"samplesheet": "plan/samples.tsv", "parameters": "plan/params.json"}
INDEX = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def profile_digest(site, runtime, profile):
    # Relative names in a custom plan have exactly one meaning at this site.
    binding = {key: site[key] for key in ("ScanRoots", "Volumes", "Reference", "ReferenceRevisions",
                                         "PackDir", "PackLockSHA256", "SiteProfile", "PlanFiles")}
    return sha(json.dumps([binding, runtime, profile, sha(Path(__file__).read_bytes())],
                          sort_keys=True).encode())


def installed():
    site = json.loads((HERE / "site.json").read_bytes())
    runtime = json.loads((HERE / "runtime.json").read_bytes())
    profile = json.loads((HERE / "profile.json").read_bytes())
    digest = profile.pop("Profile")
    require(profile_digest(site, runtime, profile) == digest, "site binding changed")
    require(profile["Program"] == str(HERE / "hitrac.py") and
            profile["Entry"] == str(HERE / "pack" / ENTRY), "wrong installation")
    require(sha(Path(profile["Entry"]).read_bytes()) == runtime["entry_sha256"] and
            sha(Path(runtime["python"]).read_bytes()) == runtime["python_sha256"],
            "entry or interpreter changed")
    return site, runtime


def effective(sheet, parameters, ref):
    params = json.loads(parameters)
    require(set(params) == {"n", "p", "mapq", "fasta", "bowtie2_index"} and
            all(type(params[k]) is int for k in ("n", "p", "mapq")) and
            params["n"] == 1 and 2 <= params["p"] <= 8 and 0 <= params["mapq"] <= 255,
            "invalid plan parameters")
    for slot in ("fasta", "bowtie2_index"):
        require(params[slot] == ref["slots"][slot]["relative_path"], "reference mismatch")

    rows = csv.reader(io.StringIO(sheet.decode(), newline=""), delimiter="\t", strict=True)
    require(next(rows, None) == ["sample", "fastq_1", "fastq_2"], "invalid sample sheet")
    pairs = {}
    for token, first, second in rows:
        require(re.fullmatch(r"s[0-9]{6}", token) and token not in pairs, "invalid sample token")
        pairs[token] = [first, second]
    require(pairs, "empty sample sheet")
    args = ["-fqd", "reads", "-o", "output", "-ref", "index/genome",
            "-n", str(params["n"]), "-p", str(params["p"]), "-mapq", str(params["mapq"])]
    return dict(parameters=params, arguments=args, pairs=pairs)


@contextmanager
def open_member(root, name):
    # Reopen only the selected regular file. No links into the intake, reference
    # or private output trees, even if a directory changes during staging.
    path = Path(name)
    require(path.parts and not path.is_absolute() and ".." not in path.parts, "invalid member")
    flags = os.O_RDONLY | os.O_NOFOLLOW
    with ExitStack() as stack:
        parent = None
        for folder in (root, *path.parts[:-1]):
            parent = os.open(folder, flags | os.O_DIRECTORY, dir_fd=parent)
            stack.callback(os.close, parent)
        fd = os.open(path.name, flags | os.O_NONBLOCK, dir_fd=parent)
        with os.fdopen(fd, "rb") as source:
            before = os.fstat(fd)
            require(stat.S_ISREG(before.st_mode), "expected regular file")
            yield source, before.st_size
            require(source.tell() == before.st_size and
                    os.fstat(fd).st_ctime_ns == before.st_ctime_ns, "member changed")


def copy_member(root, name, destination):
    with open_member(root, name) as (source, size), destination.open("xb") as target:
        shutil.copyfileobj(source, target, length=1 << 20)
        require(target.tell() == size, "incomplete copy")


def run(entry):
    site, runtime = installed()
    require(entry == str(HERE / "pack" / ENTRY) and
            Path(site["Volumes"]["work_root"]) in Path.cwd().parents, "wrong site or entry")
    sheet = Path(LAYOUT["samplesheet"]).read_bytes()
    require(sys.stdin.buffer.read() == sheet, "sample sheet mismatch")
    plan = effective(sheet, Path(LAYOUT["parameters"]).read_bytes(), site["Reference"])

    # Upstream discovers mates by filename and constructs shell commands.
    # Only controlled relative aliases ever enter that namespace.
    reads, index, output = Path("reads"), Path("index"), Path("output")
    for folder in (reads, index, output):
        folder.mkdir(mode=0o700)
    intake, = site["ScanRoots"].values()
    for token, pair in plan["pairs"].items():
        for mate, name in enumerate(pair, 1):
            copy_member(intake, name, reads / f"{token}_R{mate}.fastq.gz")
    for suffix in INDEX:
        copy_member(site["Volumes"]["reference_root"], plan["parameters"]["bowtie2_index"] + suffix,
                    index / ("genome" + suffix))

    python = runtime["python"]
    env = dict(os.environ, PATH=str(Path(python).parent) + ":/usr/bin:/bin")
    with Path("upstream.log").open("xb") as log:
        subprocess.run([python, "-I", "-B", entry, *plan["arguments"]], env=env,
                       stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, check=True)

    # The host verifies the byte-preserving projection after process drain.
    results = Path("results")
    results.mkdir(mode=0o700)
    for token in plan["pairs"]:
        (results / token).mkdir(mode=0o700)
        for kind in ("all", "unique"):
            name = f"{token}/{token}_{kind}.bedpe.gz"
            copy_member(output, name, results / name)
    summary = "tracPre_summary.txt"
    copy_member(output, summary, results / summary)


if __name__ == "__main__":
    try:
        require(len(sys.argv) == 2, "expected site Entry")
        run(sys.argv[1])
    except (OSError, ValueError, KeyError, TypeError, csv.Error, subprocess.CalledProcessError):
        sys.exit("Hi-TrAC launch or output collection failed")
