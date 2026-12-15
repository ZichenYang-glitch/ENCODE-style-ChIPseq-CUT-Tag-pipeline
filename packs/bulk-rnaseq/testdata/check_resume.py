"""Exercise an installed offline launcher with one local integer task."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile


def check(program, root):
    env = {"PATH": "/usr/local/bin:/usr/bin:/bin", "LANG": "C", "TZ": "UTC"}
    for key in ("HOME", "TMPDIR", "NXF_HOME", "NXF_CACHE_DIR", "NXF_TEMP"):
        (root / key).mkdir()
        env[key] = str(root / key)
    (root / "local.config").write_text("trace.fields = 'hash,status'\n")
    (root / "main.nf").write_text("""process NUMBER {
    output: path 'n.txt'
    script: 'echo 17 > n.txt'
}
workflow { NUMBER() }
""")

    def run(name, *args):
        trace = root / (name + ".tsv")
        subprocess.run(
            [program, "-C", "local.config", "-log", name + ".log", "run", "main.nf",
             "-offline", "-ansi-log", "false", "-with-trace", trace, *args],
            env=env, cwd=root, check=True, timeout=90,
        )
        with trace.open() as stream:
            row, = csv.DictReader(stream, delimiter="\t")
        return row["hash"], row["status"]

    # This private history contains exactly one session before -resume.
    task, status = run("cold")
    if not task or status != "COMPLETED" or run("restart", "-resume") != (task, "CACHED"):
        raise SystemExit("Expected one completed task and one cache hit for the same task")
    print("PASS  COMPLETED -> CACHED")


if __name__ == "__main__":
    if len(sys.argv) != 2 or not Path(sys.argv[1]).is_absolute():
        raise SystemExit("Pass the absolute path to the installed offline launcher")
    with tempfile.TemporaryDirectory() as tmp:
        check(sys.argv[1], Path(tmp).resolve())
