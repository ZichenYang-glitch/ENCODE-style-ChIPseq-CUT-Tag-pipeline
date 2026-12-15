"""Exercise the installed Pack's result contract with an isolated synthetic emitter."""

import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from check_results import HERE, PETS, SUMMARY, fixture, read_tsv, require

PACK = HERE.parent
INVALID = "qc: invalid result evidence"
CASES = {
    "native": None, "reverse": None, "default": None, "unpublished": None,
    "named": INVALID, "tokens": INVALID, "borrow": INVALID,
    "missing": "qc: required measurement missing", "detached": "invalid artifact inventory",
    "bedpe-only": INVALID, "stale-mapq": INVALID,
}


def host(cli, action, directory, *flags, rejection=None):
    proc = subprocess.run([cli, "pack", action, directory, *flags, "--json"],
                          capture_output=True, text=True)
    report = json.loads(proc.stdout)
    if rejection:
        lock, case = report["cases"]
        require(proc.returncode == 1 and not report["ok"] and lock["status"] == "pass"
                and case["status"] == "fail" and case["issues"] == [rejection], report)
    else:
        require(proc.returncode == 0 and report["ok"], report)
    return report


def fixture_workflow(digest):
    # Change only the executable's identity. Keep all declarations starting
    # with the sample sheet, including the actual output and QC contract.
    _, body = (PACK / "workflow.yaml").read_text().split("  samplesheet:\n")
    return f"""api_version: helixweave.io/v1
id: hitrac-qc-fixture
version: "1.0.0"
name: Synthetic QC
qualification_tier: standard
upstream: {{name: synthetic, release: "1", revision: {digest}, license: MIT}}
engine:
  driver: custom
  entrypoint: emit.py
  runtime_profile: local-fixture
  resume_capability: none
  output_mode: files
  samplesheet:
{body}"""


def variant(original, metrics, mode):
    if mode in ("native", "bedpe-only", "stale-mapq"):
        return original
    header, a, b = read_tsv(original)
    if mode == "reverse":
        a, b = b, a
    elif mode == "named":
        header[0] = "sample"
    elif mode == "default":
        i = header.index(metrics["all_pets"]["column"])
        header[i] = "total mapped PETs (mapq>=10)"
    elif mode == "tokens":
        a[0], b[0] = b[0], a[0]
    elif mode == "missing":
        a[header.index(metrics["all_pets"]["column"])] = ""
    elif mode in ("borrow", "unpublished", "detached"):
        key = "no_bg_pets" if mode == "borrow" else "all_cis_ratio"
        i = header.index(metrics[key]["column"])
        require(a[i] != b[i], "expected distinguishable values")
        a[i], b[i] = b[i], a[i]
    else:
        raise ValueError(mode)
    return "".join("\t".join(row) + "\n" for row in (header, a, b)).encode()


def build(directory, compiled, mode="native"):
    case, summary, owners, _, metrics = fixture(compiled)
    fixtures = directory / "fixtures"
    shutil.copytree(PACK / "schema", directory / "schema")
    shutil.copyfile(PACK / "dictionary.json", directory / "dictionary.json")
    for part in ("reference", "reads", "golden"):
        shutil.copytree(HERE / part, fixtures / part)
    golden = fixtures / "golden"
    original = (golden / summary).read_bytes()
    (golden / summary).write_bytes(variant(original, metrics, mode))
    if mode == "bedpe-only":
        path = golden / owners["s000002"]["hitrac_bedpe_all"]
        rows = gzip.decompress(path.read_bytes()).splitlines(keepends=True)
        require(len(rows) == 4, "unexpected fixture count")
        path.write_bytes(gzip.compress(b"".join(rows[:3]), mtime=0))
    if mode == "stale-mapq":
        case["inputs"]["config"]["mapq"] = 10
    if mode == "default":
        del case["inputs"]["config"]["mapq"]

    ids = {SUMMARY: summary}
    for token, owner in owners.items():
        for role in PETS:
            ids[role + "." + token] = owner[role]
    outputs, artifacts, expected = [], [], []
    contract = compiled["result_contract"]
    require(set(contract["metrics"]) == set(PETS.values()), "unexpected QC keys")
    for artifact_id, path in sorted(ids.items()):
        role = artifact_id.split(".")[0]
        profile = contract["roles"][role]["format_profile"]
        outputs.append(dict(role=role, artifact_id=artifact_id, output=path, golden="golden/" + path))
        artifacts.append(dict(output_type=role, relative_path="results/" + path,
                              mime_type=contract["formats"][profile]["media_type"]))
    for key in sorted(PETS.values()):
        for token, owner in owners.items():
            expected.append(dict(name=key, display_name=key[0].upper() + key[1:],
                                 sample_id=owner["sample_id"], scope="sample", unit="count",
                                 source_artifact_id=SUMMARY, value=metrics[key][token]))
    case.update(plan_files=dict(parameters="plan/params.json", samplesheet="plan/samples.tsv"),
                engine=dict(outputs=outputs),
                results=dict(extract=dict(artifacts=artifacts), qc=dict(metrics=expected)))
    (fixtures / "conformance.json").write_text(json.dumps([case]))
    bodies = {path: (golden / path).read_bytes() for path in ids.values()}
    if mode == "detached":
        bodies["named.tsv"] = b"sample" + original
    script = f"""from pathlib import Path
import json, sys
assert sys.stdin.buffer.read() == Path("plan/samples.tsv").read_bytes()
assert json.loads(Path("plan/params.json").read_bytes())["mapq"] == {10 if mode in ("default", "stale-mapq") else 17}
for name, data in {bodies!r}.items():
    path = Path("results") / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
"""
    (directory / "emit.py").write_text(script)
    digest = hashlib.sha256(script.encode()).hexdigest()
    (directory / "workflow.yaml").write_text(fixture_workflow(digest))


def main(cli):
    compiled = host(cli, "compile", PACK)
    print("hitrac-preprocess", SUMMARY, compiled["lock"]["result_contract_sha256"])
    for mode, rejection in CASES.items():
        with tempfile.TemporaryDirectory() as root:
            directory = Path(root)
            build(directory, compiled, mode)
            probe = host(cli, "compile", directory, "--write")
            require(probe["result_contract"] == compiled["result_contract"], "result contract drift")
            report = host(cli, "conformance", directory, rejection=rejection)
            case = report["cases"][-1]
            if rejection:
                print(mode, "rejected as expected", *case["issues"])
            else:
                print(mode, case["status"])


if __name__ == "__main__":
    main(sys.argv[1])
