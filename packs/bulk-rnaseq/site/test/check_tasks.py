"""Replay the generated delta in the real Pack compiler and runner, offline."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BULK = HERE.parents[1]
REPO = BULK.parents[1]


def read_candidate():
    command = [sys.executable, "-I", HERE / "task_candidate.py"]
    raw = subprocess.check_output(command)
    if raw != subprocess.check_output(command):
        raise ValueError("unstable declaration")
    doc = json.loads(raw)
    c = doc["candidate"]
    digest = hashlib.sha256(json.dumps(c, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    if digest != doc["candidate_sha256"] or c["ready"] or c["complete"]:
        raise ValueError("invalid test candidate")
    if c["profile"] != "test" or c["pack_id"] != "bulk-rnaseq-test":
        raise ValueError("wrong profile")
    print("test task candidate", digest, flush=True)
    return doc


def fixture(root, doc, control):
    # Only these private copies carry synthetic outputs. The qualified BAM
    # control exercises two existing roles without changing native admission.
    c = doc["candidate"]
    modes = c["engine"]["processes"].copy()
    header = (HERE / "inputs.yaml").read_text()
    _, marker, roles = (BULK / "workflow.yaml").read_text().partition("\noutputs:\n")
    bam, = (key for key, call in c["calls"].items()
            if call["result_family"] == "salmon_sample_quantification")

    def selector(match):
        name = match[1]
        key = bam if control and name == "SALMON_QUANT" else "SYNTHETIC:" + name
        modes[key] = "output"
        return f'      process: "{key}"'

    roles = re.sub(r"^      process: (\w+)$", selector, roles, flags=re.MULTILINE)
    header = header.replace("\nengine:\n", "\nengine:\n  processes: " + json.dumps(modes) + "\n")
    header = header.replace(".test.1\"", ".test.1.replay\"")
    workflow = "# test tasks " + doc["candidate_sha256"] + "\n" + header + marker + roles
    root.mkdir()
    (root / "workflow.yaml").write_text(workflow)
    shutil.copyfile(BULK / "dictionary.json", root / "dictionary.json")
    shutil.copytree(BULK / "upstream", root / "upstream")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap", action="store_true", help="compare legacy and explicitly tagged auxiliaries")
    args = parser.parse_args()
    doc = read_candidate()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "tasks.json").write_text(json.dumps(doc["candidate"]))
        fixture(root / "tagged", doc, False)
        shutil.copytree(BULK / "fixtures/reads", root / "reads")
        case = json.loads((BULK / "fixtures/conformance.json").read_bytes())[0]
        inputs = case["inputs"]
        inputs["config"] = {}
        inputs["samples"] = inputs["samples"][:3]  # A has two lanes, B one.
        (root / "inputs.json").write_text(json.dumps(inputs))
        pattern = "^TestBulkTaggedAuxiliary$"
        if not args.gap:
            fixture(root / "review", doc, False)
            fixture(root / "control", doc, True)
            pattern = "^TestBulk(TaggedAuxiliary|TaskCandidate)$"
        overlay = root / "overlay.json"
        target = REPO / "internal/runner/bulk_test_candidate_test.go"
        overlay.write_text(json.dumps({"Replace": {str(target): str(HERE / "testdata/tasks_test.go")}}))
        subprocess.run(["go", "test", "-overlay", overlay, "-count=1", "-v", "-run", pattern,
                        "./internal/runner"], cwd=REPO, check=True,
                       env=dict(os.environ, GOPROXY="off", BULK_TASK_FIXTURE=str(root)))


if __name__ == "__main__":
    main()
