"""Probe the stock QC reader with an isolated synthetic Pack and fixed evidence."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from check_results import GOLDEN, HERE, PETS, SUMMARY, fixture, read_tsv, require

PACK = HERE.parent
VIEW = "hitrac_summary_view"
WITNESS = "hitrac_fixture_row"
TSV = "text/tab-separated-values"
INVALID = "invalid result evidence"
# A stale view currently passes. This control demonstrates the missing binding.
CASES = {"named": None, "reverse": None, "blank": INVALID, "tokens": INVALID,
         "borrow": INVALID, "missing": "required measurement missing", "detached": None}


def host(cli, action, directory, *flags, rejection=None):
    proc = subprocess.run([cli, "pack", action, directory, *flags, "--json"],
                          capture_output=True, text=True)
    report = json.loads(proc.stdout)
    if rejection:
        lock, case = report["cases"]
        require(proc.returncode == 1 and not report["ok"] and lock["status"] == "pass"
                and case["status"] == "fail" and case["issues"] == ["qc: " + rejection], report)
    else:
        require(proc.returncode == 0 and report["ok"], report)
    return report


def named_dictionary(metrics):
    dictionary = json.loads((PACK / "dictionary.json").read_text())
    columns = [dict(name="sample", type="string", unit="id")]
    dictionary["formats"]["named"] = dict(
        reader="tsv", media_type=TSV, entity_level="sample", unit="row",
        scaling="none", encoding="identity", columns=columns, visibility="public")
    for key, m in metrics.items():
        unit = "count" if m["unit"] in ("PET", "read_pair") else m["unit"]
        columns.append(dict(name=m["column"], unit=unit,
                            type="integer" if unit == "count" else "decimal"))
        dictionary["metrics"][key] = dict(
            source_role=VIEW, selector="summary", owner_column="sample",
            value_column=m["column"], quantity=key, unit=unit, scope="sample",
            denominator=None, missing_policy="required")
    return dictionary


def fixture_workflow(digest):
    # Retain the input, original files, track and handoff contracts. Give the
    # synthetic emitter its own identity, unrelated to the approved engine pin.
    original = (PACK / "workflow.yaml").read_text()
    _, inputs = original.split("  samplesheet:\n")
    inputs, rest = inputs.split("\nqc:")
    inputs = "\n".join(line for line in inputs.splitlines() if not line.startswith("#"))
    _, tracks = rest.split("\ntracks:\n")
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
{inputs}
    - role: {WITNESS}
      glob: "{{sample}}/expected.tsv"
      scope: sample
      cardinality: one
      format_profile: named
      artifact_role: evidence
    - role: {VIEW}
      glob: named.tsv
      scope: run
      cardinality: one
      format_profile: named
      artifact_role: qc_report
      owner_evidence_role: {WITNESS}
qc:
  dictionary: dictionary.json
  sources: [{{role: {VIEW}, reader: tsv, selector: summary}}]
tracks:
{tracks}"""


def variant(original, metrics, mode):
    # In the positive control only the prefix in named.tsv changes.
    if mode in ("named", "blank"):
        return original
    header, a, b = read_tsv(original)
    cis = header.index(metrics["all_cis_ratio"]["column"])
    if mode == "reverse":
        a, b = b, a
    elif mode == "tokens":
        a[0], b[0] = b[0], a[0]
    elif mode == "missing":
        a[cis] = ""
        metrics["all_cis_ratio"][a[0]] = ""  # No witness mismatch to mask the required-cell check.
    elif mode in ("borrow", "detached"):
        require(a[cis] != b[cis], "expected distinguishable cis ratios")
        a[cis], b[cis] = b[cis], a[cis]
    else:
        raise ValueError(mode)
    return "".join("\t".join(row) + "\n" for row in (header, a, b)).encode()


def build(directory, compiled, mode="named"):
    case, summary, owners, counts, metrics = fixture(compiled)
    dictionary = named_dictionary(metrics)
    fixtures = directory / "fixtures"
    shutil.copytree(PACK / "schema", directory / "schema")
    for part in ("reference", "reads", "golden"):
        shutil.copytree(HERE / part, fixtures / part)
    golden = fixtures / "golden"
    original = (golden / summary).read_bytes()
    raw = variant(original, metrics, mode)
    if raw != original:
        (golden / summary).write_bytes(raw)
    view = original if mode == "detached" else raw
    (golden / "named.tsv").write_bytes(view if mode == "blank" else b"sample" + view)
    ids = {SUMMARY: summary, VIEW: "named.tsv"}

    # Never split the shared table into its own witnesses. Only the two PET
    # counts have independent file-level evidence in this synthetic example.
    header = ["sample"] + [m["column"] for m in metrics.values()]
    for token, owner in owners.items():
        for role in PETS:
            ids[role + "." + token] = owner[role]
        path = token + "/expected.tsv"
        row = [token] + [str(counts[token].get(k, m[token])) for k, m in metrics.items()]
        (golden / path).write_text("\t".join(header) + "\n" + "\t".join(row) + "\n")
        ids[WITNESS + "." + token] = path

    write_case(directory, case, dictionary, ids, metrics, owners)


def write_case(directory, case, dictionary, ids, metrics, owners):
    fixtures = directory / "fixtures"
    outputs, artifacts, expected = [], [], []
    for artifact_id, path in sorted(ids.items()):
        role = artifact_id.split(".")[0]
        outputs.append(dict(role=role, artifact_id=artifact_id, output=path, golden="golden/" + path))
        artifacts.append(dict(output_type=role, relative_path="results/" + path,
                              mime_type=TSV if role in (WITNESS, VIEW) else "application/octet-stream"))
    for key, metric in sorted(dictionary["metrics"].items()):
        for token, owner in owners.items():
            expected.append(dict(name=key, display_name=key[0].upper() + key[1:],
                                 sample_id=owner["sample_id"], scope="sample", unit=metric["unit"],
                                 source_artifact_id=VIEW, value=metrics[key][token]))
    case.update(plan_files=dict(parameters="plan/params.json", samplesheet="plan/samples.tsv"),
                engine=dict(outputs=outputs),
                results=dict(extract=dict(artifacts=artifacts), qc=dict(metrics=expected)))
    (fixtures / "conformance.json").write_text(json.dumps([case]))
    (directory / "dictionary.json").write_text(json.dumps(dictionary))
    bodies = {path: (fixtures / "golden" / path).read_bytes() for path in ids.values()}
    script = f"""from pathlib import Path
import sys
assert sys.stdin.buffer.read() == Path("plan/samples.tsv").read_bytes()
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
    print("hitrac-preprocess declared metric count =", len(compiled["result_contract"]["metrics"]))
    print("hitrac-qc-fixture uses", VIEW)
    for mode, rejection in CASES.items():
        with tempfile.TemporaryDirectory() as root:
            directory = Path(root)
            build(directory, compiled, mode)
            host(cli, "compile", directory, "--write")
            report = host(cli, "conformance", directory, rejection=rejection)
            case = report["cases"][-1]
            if mode == "detached":
                print(mode, "GAP  host accepted a stale view alongside a changed original")
            elif rejection:
                print(mode, "rejected as expected", *case["issues"])
            else:
                print(mode, case["status"])


if __name__ == "__main__":
    main(sys.argv[1])
