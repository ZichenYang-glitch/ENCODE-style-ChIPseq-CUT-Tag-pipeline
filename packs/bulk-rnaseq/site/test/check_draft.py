"""Exercise the Linux entry and Pack CLI with local markers, without a service."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
