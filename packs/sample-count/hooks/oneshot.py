"""One request and one response per invocation of the miniature Pack."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--request", type=Path)
parser.add_argument("--sha256")
parser.add_argument("--response", type=Path)
args = parser.parse_args()
raw = args.request.read_bytes() if args.request else sys.stdin.buffer.read()
if args.request and hashlib.sha256(raw).hexdigest() != args.sha256:
    sys.exit(2)
request = json.loads(raw)
if request["schema_version"] != "helixweave-hook-v1":
    sys.exit(2)
verb = request["verb"]
payload = request["payload"]
issues = []
if verb == "validate":
    samples = payload["inputs"]["samples"]
    if all(row["fragments"] == 0 for row in samples):
        issues.append(dict(code="EMPTY_MEASUREMENT", severity="error",
                           path="samples", message="At least one sample must have observed fragments"))
    result = {}
elif verb == "plan":
    table = io.StringIO()
    writer = csv.DictWriter(table, ["sample", "fragments"], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(payload["inputs"]["samples"])
    body = table.getvalue().encode()
    Path("plan/samples.tsv").write_bytes(body)
    result = dict(command=dict(argv=["python3", "upstream/count.py"], cwd="work", env={}),
                  writes=[dict(path="plan/samples.tsv", sha256=hashlib.sha256(body).hexdigest())],
                  expected_outputs=["counts.tsv"])
elif verb == "extract":
    result = {"artifacts": [dict(output_type=s["output_type"], relative_path=s["relative_path"],
                                 mime_type="text/tab-separated-values") for s in payload["artifacts"]]}
elif verb == "qc":
    metrics = []
    for src in payload["sources"]:
        with Path(src["relative_path"]).open() as table:
            row, = csv.DictReader(table, delimiter="\t")
        metrics.append(dict(name="fragments", display_name="Fragments", value=row["fragments"],
                            unit="count", scope="run", source_artifact_id=src["artifact_id"]))
    result = {"metrics": metrics}
else:
    sys.exit(2)
response = dict(schema_version=request["schema_version"], verb=verb, ok=not issues,
                issues=issues, result=None if issues else result)
encoded = json.dumps(response, allow_nan=False).encode()
if args.response:
    tmp = args.response.with_suffix(".tmp")
    tmp.write_bytes(encoded)
    tmp.replace(args.response)
else:
    sys.stdout.buffer.write(encoded)
