"""Exercise numeric spellings on both conformance transports."""
import argparse
import hashlib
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
inputs = request["payload"]["inputs"]
mode = inputs["config"]["mode"]
verb = request["verb"]
if verb == "validate":
    if mode == "sample-change":
        inputs["samples"][0]["dose"] = 2.75
    result = {"normalized_inputs": inputs}
elif verb == "plan":
    body = json.dumps(dict(inputs["config"], unit="fragments"), sort_keys=True).encode()
    if args.response and mode == "file-drift":
        body += b"\n"
    name = "plan/params.json"
    Path(name).write_bytes(body)
    result = {"command": {"argv": ["python3", "upstream/count.py"], "cwd": "work", "env": {}},
              "writes": [{"path": name, "sha256": hashlib.sha256(body).hexdigest()}],
              "expected_outputs": ["counts.tsv"]}
else:
    sys.exit(2)
response = json.dumps(dict(schema_version=request["schema_version"], verb=verb,
                           ok=True, issues=[], result=result)).encode()
if args.response:
    if verb == "validate" and mode in ("replay-spelling", "replay-change"):
        value = b"3e0" if mode == "replay-spelling" else b"3.00000000000000001"
        response = response.replace(b'"threshold": 3.0', b'"threshold": ' + value)
    args.response.write_bytes(response)
else:
    sys.stdout.buffer.write(response)
