"""Build the separate offline Hi-TrAC kit from two local Git repositories.

From the HelixWeave repository run
python3 -B packaging/linux/package_hitrac.py /path/to/cLoops2 /path/to/output-directory
"""
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

repo = Path(__file__).resolve().parents[2]
upstream, output = map(Path, sys.argv[1:])
revision = "8183d53fae8584d83c3fb387f4edfcfdf5371922"
pack = "packs/hitrac-preprocess"


def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root)


def digest(data):
    return hashlib.sha256(data).hexdigest()


head = git(repo, "rev-parse", "HEAD").decode().strip()
paths = git(repo, "ls-tree", "-r", "--name-only", head, "--", pack, "LICENSE").decode().splitlines()
files = {path: git(repo, "show", f"{head}:{path}") for path in paths}
for path in ("scripts/tracPre2.py", "LICENSE"):
    files["cLoops2/" + path] = git(upstream, "show", f"{revision}:{path}")
files["README.md"] = git(repo, "show", f"{head}:packaging/linux/HITRAC.md")
lock = json.loads(files[f"{pack}/pack.lock.json"])
name = "hitrac-preprocess-" + lock["version"]
entry = digest(files["cLoops2/scripts/tracPre2.py"])
if (name != "hitrac-preprocess-1.0.0-alpha.5" or lock["id"] != "hitrac-preprocess"
        or f"  revision: {entry}".encode() not in files[f"{pack}/workflow.yaml"].splitlines()
        or any(digest(files[f"{pack}/{path}"]) != sha for path, sha in lock["files"].items())):
    sys.exit("Pack lock, version or cLoops2 entry mismatch")
files["SOURCES"] = (f"HelixWeave {head}\nhttps://github.com/ZichenYang-glitch/cLoops2.git {revision}\n"
                    f"scripts/tracPre2.py SHA-256 {entry}\n").encode()
files["SHA256SUMS"] = "".join(f"{digest(data)}  {path}\n" for path, data in sorted(files.items())).encode()
archive = output / (name + ".tar.gz")
with archive.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
    with tarfile.open(mode="w|", fileobj=gz) as tar:
        for path, data in sorted(files.items()):
            item = tarfile.TarInfo(f"{name}/{path}")
            item.mode = 0o644
            item.size = len(data)
            tar.addfile(item, io.BytesIO(data))
print(digest(archive.read_bytes()), archive.name)
