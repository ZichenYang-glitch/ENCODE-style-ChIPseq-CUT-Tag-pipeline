"""Replay the generated delta in the real Pack compiler and runner, offline."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BULK = HERE.parents[1]
REPO = BULK.parents[1]
EXECUTION_VERSION = "1.0.0-alpha.4.test.1.execution.2"


def check_declaration():
    """Check the shipped generator without a CLI binary or upstream checkout."""
    import yaml

    prep = runpy.run_path(str(HERE.parent / "prepare-pack"))
    test = runpy.run_path(str(HERE / "execution.py"))
    header, *_ = prep["git_declaration"](test["inputs"](), test["SUFFIX"])
    bindings = prep["inventory"]()["entries"]
    text, entries, report = test["declare"](header, bindings)
    assert test["declare"](header, bindings) == (text, entries, report)
    doc = yaml.safe_load(text)
    dictionary = json.loads((HERE / "dictionary.json").read_bytes())
    assert doc["version"] == dictionary["version"] == EXECUTION_VERSION
    mapped = yaml.safe_load(prep["with_coordinates"](text, report))
    assert mapped.pop("version") == EXECUTION_VERSION + ".images.1"
    assert mapped["engine"].pop("task_coordinates") == report["task_coordinates"]
    assert mapped == {k: v for k, v in doc.items() if k != "version"}
    assert not dictionary["metrics"] and report["qc_status"] == "unknown" and "image_only" not in report
    coords = report["task_coordinates"]
    assert coords == {e["process"]: e["image_coordinate"] for e in entries}
    assert doc["engine"].pop("internal_images") == sorted(coords)
    assert doc.pop("qc") == {"dictionary": "dictionary.json", "sources": []}
    outputs = doc.pop("outputs")
    assert doc == yaml.safe_load(header)
    # execution.1 inventory and delivery rules, including optionality and exact paths.
    assert report["inventory_sha256"] == "0363082d621b20d95f3209014a2c75d69154cd47ee54c5c0602e8a4d4f795da5"
    raw = json.dumps(outputs, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(raw).hexdigest() == "082f425aa5890aefbe29b8725b9450f3f7bca172bc23e14e52aea18af196a804"
    print("PASS ", EXECUTION_VERSION, len(coords), "image keys,", len(outputs["artifacts"]), "unchanged roles")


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


def check_calls(upstream, coords, modules):
    # Resolve literal include aliases in this fixed tree. This checks the
    # module identity, not branch reachability or actual Nextflow trace names.
    audit = {r["source_file"]: r for r in modules.values()}
    for name, coordinate in coords.items():
        workflow, *aliases = name.split(":")
        assert workflow == "NFCORE_RNASEQ"
        path = upstream / "main.nf"
        for alias in aliases:
            includes = re.findall(r"""include\s*\{(.*?)\}\s*from\s*['"]([^'"]+)""", path.read_text(), re.S)
            matches = [path.parent / src for keys, src in includes
                       for key in keys.split(";") if key.split()[-1:] == [alias]]
            assert len(matches) == 1, (name, alias, path)
            path = matches[0].resolve()
            path = path / "main.nf" if path.is_dir() else path.with_suffix(".nf")
        module = audit[path.relative_to(upstream).as_posix()]
        assert module["image_coordinates"] == [coordinate], name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == module["source_file_sha256"], name


def execution(root, candidate, binary, git):
    """Exercise the installed entry and two read-only CLI previews with no history."""
    kit, dest = root / "kit", root / "execution"
    examples = kit / "packs/bulk-rnaseq/site"
    shutil.copytree(BULK / "site", examples, ignore=shutil.ignore_patterns("task_candidate.py", "check_tasks.py", "testdata"))
    (kit / "helixweave").symlink_to(binary)
    tool = (examples / "prepare-pack", "--test-execution")

    def run(*command, failure=None):
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        if failure:
            assert result.returncode == 1 and failure in result.stderr + result.stdout, result
            return
        assert result.returncode == 0, result
        return json.loads(result.stdout)

    def cli(*args, **kw):
        return run(binary, "pack", *args, "--json", **kw)

    run(*tool, BULK / "upstream", dest, failure="本地检出")
    assert not dest.exists()
    report = run(*tool, git, dest)
    run(*tool, git, dest, failure="已存在")
    second = root / "second"
    lock = run(*tool, git, second)["candidate_lock_sha256"]
    assert lock == report["candidate_lock_sha256"] and not report["ready"]
    assert report["qc_status"] == "unknown" and "PackLockSHA256" not in report
    assert report["version"] == EXECUTION_VERSION + ".images.1" and "image_only" not in report
    assert "review_only" not in (dest / "workflow.yaml").read_text()
    compiled = cli("compile", dest)
    assert compiled["lock"] == json.loads((dest / "pack.lock.json").read_bytes())
    assert compiled["pack_id"] == candidate["pack_id"] and report["NextflowProfile"] == "test"
    contract = compiled["result_contract"]
    assert contract["schema_version"] == "1.10" and not contract["metrics"] and "processes" not in contract
    assert contract["source"]["commit"] == candidate["commit"]
    assert contract["source"]["entry_sha256"] == candidate["sources"]["main.nf"]
    coords = report["task_coordinates"]
    producers = {role["process"] for role in contract["roles"].values()}
    assert sorted(contract["internal_images"]) == sorted(coords) and producers <= coords.keys()
    assert len(contract["roles"]) == 23 and report["output_process_count"] == len(producers) == 12
    assert report["process_count"] == len(coords) and report["image_coordinates"] == len(set(coords.values()))
    assert not any(p.endswith((":RSEQC_TIN", ":SALMON_INDEX")) for p in coords)
    audit = REPO / "src/encode_pipeline/contracts/nfcore_rnaseq/container-process-audit-3.26.0.json"
    modules = {r["process"]: r for r in json.loads(audit.read_bytes())["processes"]}
    check_calls(dest / "upstream", coords, modules)
    for name, call in candidate["calls"].items():
        if "test" in call["profiles"]:
            assert [coords[name]] == modules[call["module"]]["image_coordinates"]
            assert (name in producers) == name.endswith(":FASTQC_FILTERED")
        else:
            assert name not in coords
    print("PASS  independent Git preparations, compiled roles, aliases and internal images", lock, flush=True)

    # Only marker strings on disk. Two separate synthetic manifests stand in
    # for site-selected mappings and an independent coordinate approval.
    refs, profile = root / "coordinates.json", root / "profile.json"
    images = {}
    for coordinate in set(coords.values()):
        sha = hashlib.sha256(coordinate.encode()).hexdigest()
        images[coordinate] = dict(Image="example.invalid/fixture@sha256:" + sha, SHA256=sha)
    tasks = {name: images[c] for name, c in coords.items()}
    settings = dict(Engine="nextflow", Version="25.10.2", Runtime="docker", Entry=report["Entry"],
                    IncludeNextflowConfig=report["IncludeNextflowConfig"], NextflowProfile="test", TaskImages=tasks)
    check = (*tool, dest, "--lock-sha256", lock, "--check-images", profile, refs)
    refs.write_text(json.dumps(images))
    profile.write_text(json.dumps(dict(settings, NextflowProfile="")))
    run(*check, failure="NextflowProfile=test")
    prep = "NFCORE_RNASEQ:PREPARE_GENOME:BBMAP_BBSPLIT"
    expected = tasks.pop(prep)
    profile.write_text(json.dumps(settings))
    run(*check, failure=prep)
    tasks[prep] = next(value for value in images.values() if value != expected)
    profile.write_text(json.dumps(settings))
    run(*check, failure=prep)
    tasks[prep] = expected
    profile.write_text(json.dumps(settings))
    refs.write_text(json.dumps({k: v for k, v in images.items() if k != coords[prep]}))
    run(*check, failure=coords[prep])
    refs.write_text(json.dumps(images))
    assert run(*check)["mapping_matches"]

    slots = dict(fasta="f.fa", gtf="f.gtf", gff="f.gff", bbsplit_fasta_list="list.csv",
                 additional_fasta="a.fa", transcript_fasta="t.fa", salmon_index="s.idx", hisat2_index="h.idx")
    reference = ["reference", dest, "--reference-root", root, "--assembly", "synthetic",
                 "--name", "fixture", "--version", "ref2", "--metadata", "annotation_style=gencode"]
    for key, filename in slots.items():
        (root / filename).write_text(key)
        reference.extend(["--file", key + "=" + filename])
    cli(*reference[:-2], failure="hisat2_index")
    ref = cli(*reference)
    config, entry = root / "site.json", root / "entry.json"
    demo = hashlib.sha256((BULK / "pack.lock.json").read_bytes()).hexdigest()
    run(*tool, dest, "--lock-sha256", demo, "--check-images", profile, refs, failure="test Pack 声明或锁摘要不符")
    config.write_text(json.dumps(dict(PackDir=str(BULK), PackLockSHA256=demo, ReferenceRevisions=[],
                                      Reference=ref, Volumes={"reference_root": str(root)})))
    settings = json.loads((examples / "execution-pack.json").read_bytes())
    settings.update(PackDir=str(dest), SiteProfile=str(profile), ReferenceRevisions=["ref2"])
    entry.write_text(json.dumps(settings))
    preview = ("add-execution", entry, "--config", config, "--version", report["version"], "--lock-sha256", lock)
    cli(*preview, failure="LOCK_INVALID")
    settings["PackLockSHA256"] = lock  # synthetic site only
    entry.write_text(json.dumps(settings))
    before = [p.read_bytes() for p in (entry, config, profile)]
    for command, action in [(preview, "add_execution"),
                            (("import", dest, "--config", config, "--lock-sha256", lock,
                              "--check-reference", "ref2"), "add")]:
        result = cli(*command)
        assert result["ok"] and result["action"] == action and not result["written"], result
    (root / "f.gtf").write_text("gtX")
    cli(*preview, failure="REFERENCE_INVALID")
    (root / "f.gtf").write_text("gtf")
    assert before == [p.read_bytes() for p in (entry, config, profile)]
    print("PASS  image checks and two no-write previews, missing slot, wrong lock and drift rejected", flush=True)

    # Minimal counterexamples on the other disposable copy. Keep the
    # execution Pack and historical drafts untouched.
    yaml = second / "workflow.yaml"
    head = yaml.read_text().split("outputs:\n")[0]
    bam = "NFCORE_RNASEQ:RNASEQ:QUANTIFY_BAM_SALMON:"
    star = "NFCORE_RNASEQ:RNASEQ:ALIGN_STAR:STAR_ALIGN"

    def control(scope, *items):
        rules = [dict(process=n, role=r, glob=g, cardinality="one", scope=scope, format_profile="source_bytes")
                 for n, r, g in items]
        yaml.write_text(head + "outputs: " + json.dumps(dict(required_anchors=[], artifacts=rules)) +
                        "\nqc: {dictionary: dictionary.json, sources: []}\n")

    quant = bam + "SALMON_QUANT"
    assert quant in coords and quant not in producers
    control("sample", (star, "log", "{sample}.Log.final.out"), (quant, "quant", "{sample}/quant.sf"))
    roles = cli("compile", second)["result_contract"]["roles"]
    assert {k: (v["process"], v["glob"]) for k, v in roles.items()} == {
        "log": (star, "{sample}.Log.final.out"), "quant": (quant, "{sample}/quant.sf")}
    print("PASS  sample log and directory member compile together in the control only", flush=True)
    # Both calls use the same task-relative name, even though their upstream
    # publishDir destinations differ. Isolate this from the run tag check.
    merge = "QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:TXIMETA_TXIMPORT"
    matrix = "salmon.merged.gene_counts.tsv"
    bam_rule = (bam + merge, "bam_matrix", matrix)
    pseudo_rule = ("NFCORE_RNASEQ:RNASEQ:QUANTIFY_PSEUDO_ALIGNMENT:" + merge, "pseudo_matrix", matrix)
    assert all(rule[0] in coords and rule[0] not in producers for rule in (bam_rule, pseudo_rule))
    control("run", pseudo_rule)
    cli("compile", second)
    control("run", bam_rule, pseudo_rule)
    cli("compile", second, failure="overlapping output rules bam_matrix and pseudo_matrix")
    control("run", bam_rule)
    cli("compile", second, "--write")
    print("PASS  TXIMPORT rules compile separately, shared task path rejected:", matrix, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--declaration", action="store_true", help="check the generated test declaration only (PyYAML)")
    mode.add_argument("--gap", action="store_true", help="compare legacy and explicitly tagged auxiliaries")
    mode.add_argument("--execution", nargs=2, type=Path, metavar=("BINARY", "GIT"),
                      help="exercise test execution with a local CLI and the pinned offline Git source")
    args = parser.parse_args()
    if args.declaration:
        return check_declaration()
    doc = read_candidate()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "tasks.json").write_text(json.dumps(doc["candidate"]))
        if args.execution:
            execution(root, doc["candidate"], *(p.resolve(strict=True) for p in args.execution))
        else:
            fixture(root / "tagged", doc, False)
        shutil.copytree(BULK / "fixtures/reads", root / "reads")
        case = json.loads((BULK / "fixtures/conformance.json").read_bytes())[0]
        inputs = case["inputs"]
        inputs["config"] = {}
        inputs["samples"] = inputs["samples"][:3]  # A has two lanes, B one.
        (root / "inputs.json").write_text(json.dumps(inputs))
        pattern = "^TestBulkTaggedAuxiliary$"
        if args.execution:
            pattern = "^TestBulkExecution"
        elif not args.gap:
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
