"""Check the prepared ENCODE result fixture and reproduce the conformance gap.

The fixture reuses the existing synthetic producer from test_native.py and the
`{engine, results}` publication shape. The host currently accepts that shape
only for Nextflow recordings and custom fixture programs, so the temporary
copies below show the exact Snakemake limitations without changing the Pack.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

PACK = Path(__file__).resolve().parents[1]
FIXTURES = PACK / "fixtures"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_native import synthetic_native  # noqa: E402

METRIC = "pre_duplicate_mapped_reads"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def host(cli, *args):
    proc = subprocess.run([cli, "pack", *args, "--json"], capture_output=True, text=True)
    return proc.returncode, json.loads(proc.stdout)


def declared_owners(case):
    """Tokens follow the unique confirmed sample order; display IDs stay intact."""
    names = []
    for row in case["inputs"]["samples"]:
        if row["sample_id"] not in names:
            names.append(row["sample_id"])
    return [(f"s{i:06d}", name) for i, name in enumerate(names, 1)]


def synthetic(tokens):
    """Regenerate the published synthetic reports with the existing helper."""
    params = json.loads((FIXTURES / "chip-idr.json").read_text())
    branch = "native/analysis_filtered" if params["blacklist_mode"] == "analysis" else "native"
    with tempfile.TemporaryDirectory() as root:
        previous = Path.cwd()
        os.chdir(root)
        try:
            reports = {}
            for token in tokens:
                name = f"{branch}/{token}/05_qc/{token}.mito_fraction.tsv"
                Path(name).parent.mkdir(parents=True, exist_ok=True)
                reports[token] = name
            manifest = "native/multiqc/result_manifest.tsv"
            Path(manifest).parent.mkdir(parents=True, exist_ok=True)
            synthetic_native(params, FIXTURES / "chip-idr.tsv", manifest, reports, "fresh")
            return {token: Path(path).read_bytes() for token, path in reports.items()}
        finally:
            os.chdir(previous)


def check_materials(compiled, case):
    contract = compiled["result_contract"]
    require(compiled["lock"] == json.loads((PACK / "pack.lock.json").read_text()), "wrong compiled Pack")
    require(set(contract["roles"]) == {"mito_fraction"} and set(contract["metrics"]) == {METRIC},
            "unexpected result contract")
    pairs = declared_owners(case)
    tokens = [token for token, _ in pairs]
    sheet = [line.split("\t", 1)[0] for line in (FIXTURES / "chip-idr.tsv").read_text().splitlines()[1:]]
    require(sheet == tokens, "sample sheet tokens differ")
    regenerated = synthetic(tokens)
    columns = [column["name"] for column in contract["formats"]["mito_v2"]["columns"]]
    golden = {}
    for token in tokens:
        data = (FIXTURES / "golden/qc" / f"{token}.mito_fraction.tsv").read_bytes()
        require(data == regenerated[token], f"golden differs from synthetic output: {token}")
        header, row = data.decode("ascii").splitlines()
        require(header.split("\t") == columns, "golden header differs from dictionary")
        cells = dict(zip(header.split("\t"), row.split("\t")))
        require(cells["sample"] == token, "golden owner differs")
        golden[token] = cells
    metric = contract["metrics"][METRIC]
    publication = json.loads((FIXTURES / "publication.json").read_text())
    outputs = publication["engine"]["outputs"]
    require(outputs == [dict(output=f"qc/{token}.mito_fraction.tsv", role="mito_fraction",
                             artifact_id=f"mito_fraction.{token}",
                             golden=f"golden/qc/{token}.mito_fraction.tsv") for token in tokens],
            "unexpected publication outputs")
    mime = contract["formats"]["mito_v2"]["media_type"]
    require(publication["results"]["extract"] == {"artifacts": [
        dict(output_type="mito_fraction", relative_path=f"results/qc/{token}.mito_fraction.tsv", mime_type=mime)
        for token in tokens]}, "unexpected artifact inventory")
    expected = []
    for token, display in sorted(pairs, key=lambda item: item[1]):
        expected.append(dict(name=METRIC, display_name=METRIC[0].upper() + METRIC[1:],
                             sample_id=display, scope=metric["scope"], unit=metric["unit"],
                             source_artifact_id=f"mito_fraction.{token}",
                             value=golden[token][metric["value_column"]]))
    require(publication["results"]["qc"] == {"metrics": expected}, "unexpected QC expectation")
    print("prepared", len(tokens), "golden results match the synthetic producer and contract")
    return publication


def check_host(cli, publication):
    code, report = host(cli, "conformance", PACK)
    require(code == 1 and report["ok"] is False and
            [c["case_id"] for c in report["cases"]] == ["locked-compile", "chip-idr", "cuttag", "publication"],
            report)
    statuses = {c["case_id"]: c["status"] for c in report["cases"]}
    require(statuses["locked-compile"] == statuses["chip-idr"] == statuses["cuttag"] == "pass", report)
    require(statuses["publication"] == "unverified" and
            report["cases"][-1]["issues"] == ["no passing engine result fixture"], report)
    print("baseline 3/4 publication unverified: no passing engine result fixture")
    code, report = host(cli, "conformance", PACK, "--inputs-only")
    require(code == 0 and report["ok"] is True and
            [c["case_id"] for c in report["cases"]] == ["locked-compile", "chip-idr", "cuttag"], report)
    print("inputs-only", len(report["cases"]), "cases pass")
    for label, edit, issue in (
        ("external-publication", lambda case: case.update(publication="publication.json"),
         "invalid publication fixture reference"),
        ("inline-engine", lambda case: case.update(
            plan_files={"parameters": "plan/params.json", "samplesheet": "plan/samples.tsv"},
            engine=publication["engine"], results=publication["results"]),
         "unsupported fixture driver"),
    ):
        with tempfile.TemporaryDirectory() as root:
            directory = Path(root) / "pack"
            shutil.copytree(PACK, directory, ignore=shutil.ignore_patterns("__pycache__"))
            cases = json.loads((directory / "fixtures/conformance.json").read_text())
            edit(cases[0])
            (directory / "fixtures/conformance.json").write_text(json.dumps(cases))
            code, report = host(cli, "conformance", directory)
            failed = [c for c in report["cases"] if c["status"] != "pass"]
            require(code == 1 and report["ok"] is False and len(failed) == 1 and
                    failed[0]["case_id"] == "chip-idr" and failed[0]["issues"] == [issue], report)
            print(label, "reproduced:", issue)


def main(cli):
    code, compiled = host(cli, "compile", PACK)
    require(code == 0 and compiled["ok"] is True, compiled)
    print("encode-chipseq", compiled["lock"]["result_contract_sha256"])
    cases = json.loads((FIXTURES / "conformance.json").read_text())
    case = next(c for c in cases if c["case_id"] == "chip-idr")
    publication = check_materials(compiled, case)
    check_host(cli, publication)


if __name__ == "__main__":
    main(sys.argv[1])
