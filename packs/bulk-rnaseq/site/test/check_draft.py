"""Exercise the Linux entry and Pack CLI with local markers, without a service."""
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_members(run, cli, draft, site, root, reference, case, verify):
    command = "packs/bulk-rnaseq/site/test/check-members"
    config = draft / "site.json"
    proof = draft.parent / "independent.json"
    view = draft.parent / "view"
    mirror = view / root.relative_to("/")
    table = root / "list.csv"
    original = table.read_bytes()
    lock = digest(draft / "pack/pack.lock.json")
    targets = {"blue": "chosen/one.fa", "green": "chosen/two.fa"}
    selected = [option for name in targets.values() for option in ("--selected", name)]
    first, second = (root / name for name in targets.values())
    first.parent.mkdir()
    first.write_bytes(b"AAA")
    second.write_bytes(b"BBB")
    records = {key: dict(relative_path=name, size_bytes=3, sha256=digest(root / name))
               for key, name in targets.items()}
    rows = f"blue,{first}\ngreen,{second}\n"

    def bind(text):
        # Simulate the operator selecting the original CLI declaration. No approval.
        table.write_text(text)
        ref = cli(*reference)
        current = dict(site, Reference=ref, ReferenceRevisions=[ref["version"]],
                       Volumes={"reference_root": str(root)})
        config.write_text(json.dumps(current))
        proof.write_text(json.dumps(dict(reference=ref, candidate_lock_sha256=lock, targets=records)))
        return ref

    def probe(code, line, reason, choices=selected, tree=view):
        args = [command, draft, "--reference-root", root, "--evidence", proof, *choices]
        if tree is not None:
            args.extend(["--view-root", tree])
        before = [digest(p) for p in (config, proof, table)]
        result = run(*args, code=code)
        assert not result.stderr and str(root.parent) not in result.stdout
        report = json.loads(result.stdout)
        assert report["slot"] == "bbsplit_fasta_list" and report["line"] == line, report
        assert reason in report["reason"] and report["ready"] is False, report
        assert report["input_admission"] == report["preflight"] == "unchecked"
        assert before == [digest(p) for p in (config, proof, table)]
        return report

    assert bind(original.decode()) == case["reference"]
    invalid = run(command, draft, "--reference-root", root, "--evidence", proof,
                  "--vew-root", view, code=2)
    assert not invalid.stdout and "--help" in invalid.stderr and str(view) not in invalid.stderr
    print("PASS  mistyped view option rejects without echoing a private path")
    probe(1, 1, "获准根", choices=[])
    ref = bind(rows)
    prepare = ["--prepare-revision", "test2"]
    dest = draft / "members-test2"
    probe(1, 0, "新的参考修订", [*selected, "--prepare-revision", "test1"], None)
    probe(1, 2, "未选中", [*selected[:2], *prepare], None)
    assert not dest.exists()
    candidate = probe(0, 0, "已制备", [*selected, *prepare], None)
    assert candidate["view"] == "unchecked" and candidate["prepared"]
    assert (dest / "members-test2.csv").read_bytes() == b"blue,chosen/one.fa\ngreen,chosen/two.fa\n"
    prepared = read(dest / "reference.json")
    assert prepared["version"] == "test2" and prepared["closure_sha256"] != ref["closure_sha256"]
    assert [m for m in prepared["members"] if m.get("companion")] == [
        dict(m, slot="bbsplit_fasta_list", companion=True) for m in records.values()]
    assert not (root / "members-test2.csv").exists()
    probe(1, 0, "已存在", [*selected, *prepare], None)
    assert read(dest / "reference.json") == prepared
    print("PASS  explicit revision, exact selection, portable CSV and no overwrite or approval")
    for source in (table, first, second):
        copy = mirror / source.relative_to(root)
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, copy)
    match = probe(0, 0, "匹配")
    assert match["list"] == match["targets"] == match["view"] == "matched"
    partial = probe(3, 0, "未验", tree=None)
    assert partial["targets"] == "matched" and partial["view"] == "unchecked"
    print("PASS  two independently selected members, mirrored paths, no view reported separately")

    second.unlink()
    # Even now, the actual eight-slot input admission still passes.
    assert [r["status"] for r in verify([dict(case, reference=ref)], 0)] == ["pass", "pass"]
    probe(1, 2, "缺失", [*selected, "--prepare-revision", "test3"], None)
    assert not (draft / "members-test3").exists()
    assert probe(1, 2, "缺失")["list"] == "matched"
    second.write_bytes(b"BBX")
    probe(1, 2, "摘要")
    second.unlink()
    outside = draft.parent / second.name
    outside.write_bytes(b"BBB")
    second.symlink_to(outside)
    probe(1, 2, "不安全")
    second.unlink()
    os.link(outside, second)
    probe(1, 2, "独立普通文件")
    second.unlink()
    os.mkfifo(second)
    probe(1, 2, "独立普通文件")
    second.unlink()
    second.write_bytes(b"BBB")
    probe(1, 2, "未选中", choices=selected[:2])
    probe(1, 0, "选中集合", choices=[*selected, "--selected", "other"])
    folder = first.parent.rename(root / "elsewhere")
    first.parent.symlink_to(folder)
    probe(1, 1, "不安全")
    first.parent.unlink()
    folder.rename(first.parent)
    probe(1, 0, "独立于参考根", tree=root)
    probe(1, 0, "独立于参考根", tree="//")
    # Simulate two mount roots exposing the same inode without mount privileges.
    checker = runpy.run_path(str(Path(__file__).with_name("check-members")))
    seen = set()
    with checker["directory"](root) as base, checker["directory"](first.parent) as alias:
        checker["measure"](base, records["blue"], seen)
        with unittest.TestCase().assertRaisesRegex(checker["Mismatch"], "复用"):
            checker["measure"](alias, dict(records["blue"], relative_path=first.name), seen)
    (mirror / "list.csv").write_text(rows.replace("blue", "gray"))
    assert probe(1, 0, "摘要")["view"] == "failed"
    shutil.copyfile(table, mirror / "list.csv")
    projected = mirror / targets["green"]
    projected.write_bytes(b"BBX")
    assert probe(1, 2, "摘要")["targets"] == "matched"
    projected.unlink()
    probe(1, 2, "缺失")
    print("PASS  unchanged list, missing or replaced target, aliases, FIFO, selection and view drift")

    evidence = read(proof)
    proof.write_text(json.dumps(dict(evidence, targets={"blue": records["blue"]})))
    probe(1, 2, "独立绑定")
    proof.write_text(json.dumps(dict(evidence, candidate_lock_sha256="0" * 64)))
    probe(1, 0, "候选锁")
    proof.write_text('{"targets":{},' + json.dumps(evidence)[1:])
    probe(1, 0, "字段重复")
    proof.write_text(json.dumps(evidence))
    current = read(config)
    config.write_text(json.dumps(dict(current, PackLockSHA256="unapproved")))
    probe(1, 0, "草稿")
    for update in (dict(ReferenceRevisions=["other"]), dict(Reference=case["reference"]),
                   dict(Volumes={"reference_root": str(view)})):
        config.write_text(json.dumps(dict(current, **update)))
        assert probe(1, 0, "独立声明")["list"] == "unchecked"
    config.write_text(json.dumps(current))
    workflow = draft / "pack/workflow.yaml"
    declaration = workflow.read_bytes()
    workflow.write_bytes(declaration + b"\n")
    probe(1, 0, "草稿声明")
    workflow.write_bytes(declaration)
    table.write_text(rows.replace("green", "other"))
    assert probe(1, 0, "摘要")["list"] == "failed"
    print("PASS  unbound existing file, wrong lock, revision, declaration, root and list bytes")

    for bad, why in [("blue," + str(second), "重复"), ("B_lue," + str(second), "歧义"),
                     ("green", "两列"), ("green,x,y", "两列"), ("green,chosen/two.fa", "完整路径"),
                     ('green,"unterminated', "CSV"), ("", "两列"),
                     ("green,https://invalid.test/a", "完整路径"), (f"green,{outside}", "获准根"),
                     (f"green,{root}/../two.fa", "路径不符"), (f"green,{root}/other/two.fa", "路径不符")]:
        bind(f"blue,{first}\n{bad}\n")
        probe(1, 2, why)
    records["green"] = dict(records["blue"])
    bind(f"blue,{first}\ngreen,{first}\n")
    probe(1, 2, "目标重复")
    records["green"] = dict(relative_path="f.fa", size_bytes=5, sha256=digest(root / "f.fa"))
    bind(f"blue,{first}\ngreen,{root}/f.fa\n")
    probe(1, 2, "借用", choices=[*selected[:2], "--selected", "f.fa"])
    table.write_bytes(original)
    assert digest(draft / "pack/pack.lock.json") == lock and read(config)["PackLockSHA256"].startswith("<")
    print("PASS  duplicate and ambiguous names, column count, cross-root, URL and lookalike paths")


def check(binary, root):
    source = Path(__file__).resolve().parents[2]
    kit = root / "kit"
    bulk = kit / "packs" / source.name
    shutil.copytree(source, bulk)
    (kit / "helixweave").symlink_to(binary)
    launcher = source.parents[1] / "start-site"
    if not launcher.is_file():
        launcher = source.parents[1] / "packaging/linux/start-site"
    start = shutil.copy(launcher, kit)

    def run(*args, code=0):
        result = subprocess.run(args, cwd=kit, stdin=subprocess.DEVNULL,
                                capture_output=True, text=True, timeout=20)
        assert result.returncode == code and "Traceback" not in result.stderr, result
        return result

    def cli(*args, code=0):
        return json.loads(run(binary, "pack", *args, "--json", code=code).stdout)

    original = digest(bulk / "pack.lock.json")
    draft = root / "test site"
    prepare = (start, "--prepare", draft, "--bulk-test")
    for args in [(*prepare, "-profile", "test"), (*prepare, "--bulk", "summary", "ref"),
                 (*prepare, "--extra-args", "value"), (start, "--bulk-test", draft),
                 (start, "--prepare", draft, "--bulk-test=production")]:
        run(*args, code=2)
    (root / "alias").symlink_to(kit)
    for dest in (root / "alias/nested", kit / "demo-state"):
        run(start, "--prepare", dest, "--bulk-test", code=1)
        assert not dest.exists()
    assert not draft.exists()

    result = run(*prepare)
    path = draft / "site.json"
    site, report = read(path), read(draft / "test-checks.json")
    profile = read(Path(site["SiteProfile"]))
    pack = draft / "pack"
    lock = digest(pack / "pack.lock.json")
    assert report["pack_id"] == "bulk-rnaseq-test" and report["ready"] is False
    assert lock == report["candidate_lock_sha256"] != original
    assert "ready=false" in result.stdout and "BBMAP_BBSPLIT" in result.stdout
    assert site["PackDir"] == str(pack) and site["PackLockSHA256"].startswith("<")
    assert site["Reference"]["contract"] == "rnaseq-test-reference-v1"
    assert profile["Profile"] == "<site-profile-sha256>" and not profile["TaskImages"]
    assert profile["IncludeNextflowConfig"] is True and profile["NextflowProfile"] == "test"
    assert "NextflowProfile=test" in result.stdout and "task-candidate.json" in result.stdout
    assert "db_root" not in site["Volumes"] and not (pack / "main.nf").exists()
    assert site["EngineParams"] == {"input": site["PlanFiles"]["samplesheet"], "outdir": "results"}
    compiled = cli("compile", pack)
    assert compiled["lock"] == read(pack / "pack.lock.json")
    assert compiled["lock"]["version"] == report["version"] != read(bulk / "pack.lock.json")["version"]
    assert not any(p["status"] == "editable" for p in compiled["parameter_catalog"])
    assert compiled["lock"]["result_contract_sha256"] == read(bulk / "pack.lock.json")["result_contract_sha256"]
    fixed = {p["name"] for p in compiled["parameter_catalog"] if p["status"] == "fixed"}
    assert fixed == {"skip_bbsplit", "skip_pseudo_alignment", "pseudo_aligner", "with_umi",
                     "umitools_bc_pattern", "min_mapped_reads", "skip_quantification_merge"}
    assert "已存在" in run(*prepare, code=1).stderr and site == read(path)
    for args in [(path,), ("--bootstrap", "alice", path)]:
        assert "禁止建号和启动" in run(start, *args, code=1).stderr
    print("PASS  test-only entry, new directory, distinct lock, no activation")

    # The original draft path still uses the two-slot contract.
    normal = root / "normal"
    run(start, "--prepare", normal)
    assert read(normal / "site.json")["Reference"]["contract"] == "rnaseq-reference-v1"
    assert (normal / "db_root").is_dir() and (normal / "bulk-nextflow.json").is_file()
    # The third digest is the independent IRENE-270 site.1 checkout control.
    site_lock = "a1c341973e68da6d2a29bb8796d7af6b189ec5b17034bd91c1d5b624cb817e36"
    for target, other in [(pack, original), (bulk, lock), (pack, site_lock)]:
        denial = cli("import", target, "--config", path, "--lock-sha256", other, code=1)
        assert denial["code"] == "LOCK_INVALID" and denial["written"] is False
    assert read(path) == site and digest(bulk / "pack.lock.json") == original
    print("PASS  production draft, demo/test lock swaps and old site.1 lock refused")

    fixture = root / "markers"
    files = {"additional_fasta": "a.fa", "bbsplit_fasta_list": "list.csv", "fasta": "f.fa",
             "gff": "f.gff", "gtf": "f.gtf", "hisat2_index": "h.idx",
             "salmon_index": "s.idx", "transcript_fasta": "t.fa"}
    shutil.copytree(bulk / "fixtures/reads", fixture / "reads")
    reference = ["reference", pack, "--reference-root", fixture, "--assembly", "synthetic",
                 "--name", "marker", "--version", "test1", "--metadata", "annotation_style=gencode"]
    for slot, filename in files.items():
        assert slot in result.stdout
        # The list is bound as a file. Nothing verifies or stages its targets.
        data = "marker,/unbound/marker.fa" if slot == "bbsplit_fasta_list" else slot
        (fixture / filename).write_text(data + "\n")
        reference.extend(["--file", slot + "=" + filename])
    assert "transcript_fasta" in cli(*reference[:-2], code=1)["error"]
    case = read(bulk / "fixtures/conformance.json")[0]
    normal_ref = case["reference"]
    path.write_text(json.dumps(dict(site, Reference=normal_ref, PackLockSHA256=site_lock)))
    assert "禁止建号和启动" in run(start, "--bootstrap", "alice", "../test site/site.json", code=1).stderr
    case.pop("publication")
    case.update(reference=cli(*reference), engine_params=site["EngineParams"], plan_files=site["PlanFiles"])
    case["inputs"]["config"] = {}
    for row in case["inputs"]["samples"]:
        row["reference_id"] = "test1"

    def verify(cases, code):
        (fixture / "conformance.json").write_text(json.dumps(cases))
        suite = cli("conformance", pack, "--fixtures", fixture, "--inputs-only", code=code)
        return suite["cases"]

    assert [item["status"] for item in verify([case], 0)] == ["pass", "pass"]
    cases = [case, dict(case, case_id="wrong-contract", reference=normal_ref)]
    for key, value in [("skip_bbsplit", True), ("skip_pseudo_alignment", True),
                       ("pseudo_aligner", "kallisto"), ("umitools_bc_pattern", "other"),
                       ("with_umi", True), ("gencode", False), ("profile", "test"),
                       ("bbsplit_fasta_list", "other.csv")]:
        for channel in ("config", "engine_params"):
            bad = deepcopy(case)
            bad["case_id"] = channel + "-" + key
            (bad["inputs"]["config"] if channel == "config" else bad[channel])[key] = value
            cases.append(bad)
    outcomes = verify(cases, 1)
    assert len(outcomes) == len(cases) + 1
    assert "reference declaration mismatch" in outcomes[2]["issues"][0]
    for outcome in outcomes[3:]:
        reason = "additional properties" if outcome["case_id"].startswith("config-") else "unexpected engine key"
        assert outcome["status"] == "fail" and reason in outcome["issues"][0]
    check_members(run, cli, draft, site, fixture, reference, case, verify)
    (fixture / "s.idx").write_text("salmon_indeX\n")
    assert verify([case], 1)[1]["status"] == "fail"
    print("PASS  eight slots, seven rows, missing slot, wrong contract, 16 overrides, file drift")

    declaration = bulk / "site/test/inputs.yaml"
    declaration.write_text(declaration.read_text().replace("skip_bbsplit: false", "skip_bbsplit: 'false'"))
    dest = root / "invalid"
    assert "编译失败" in run(start, "--prepare", dest, "--bulk-test", code=1).stderr
    assert not dest.exists()
    print("PASS  compiler rejects wrong type and no partial draft remains")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Pass the path to the HelixWeave binary")
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(strict=True), Path(tmp).resolve())
