"""Exercise the packaged helper and CLI with a disposable local Git fixture."""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def snapshot(root):
    return {p.relative_to(root): digest(p) for p in root.rglob("*") if p.is_file()}


def check_inventory(source, inventory):
    contracts = source.parents[1] / "src/encode_pipeline/contracts/nfcore_rnaseq"
    runtime = json.loads((contracts / "runtime-identity-3.26.0.json").read_bytes())["containers"]
    assert inventory.read_bytes() == (contracts / runtime["inventory"]).read_bytes()
    assert digest(inventory) == runtime["inventory_sha256"]
    assert runtime["inventory_sha256"] in (source / "site/prepare-pack").read_text()
    doc = json.loads(inventory.read_bytes())
    audit_file = contracts / runtime["process_audit"]
    assert digest(audit_file) == runtime["process_audit_sha256"]
    audit = json.loads(audit_file.read_bytes())
    manifest = json.loads((contracts / "source-manifest-3.26.0.json").read_bytes())
    for key in ("project", "release", "commit"):
        assert doc[key] == audit[key] == manifest[key]
    for obj, key, sha in [(doc, "entries", runtime["inventory_entries_sha256"]),
                          (audit, "processes", runtime["process_audit_processes_sha256"]),
                          (manifest, "files", audit["source_tree_sha256"])]:
        raw = json.dumps(obj[key], sort_keys=True, separators=(",", ":")).encode()
        assert hashlib.sha256(raw).hexdigest() == sha
    files = {f["path"]: f["sha256"] for f in manifest["files"]}
    included = {r["process"]: r for r in audit["processes"] if r["disposition"] == "included"}
    excluded = {r["process"] for r in audit["processes"] if r["disposition"] == "excluded"}
    assert len(excluded) == 22 and "BBMAP_BBSPLIT" in excluded and not excluded.intersection(included)
    assert len(included) == len(doc["entries"]) == 56
    coords = {r["image_coordinate"] for r in doc["entries"]}
    assert len(coords) == 34 and sum(c.startswith("community.wave.") for c in coords) == 15
    for row in doc["entries"]:
        proof = included.pop(row["process"])
        assert proof["image_coordinates"] == [row["image_coordinate"]]
        assert proof["source_file"] == row["source_file"]
        assert files[row["source_file"]] == row["source_file_sha256"] == proof["source_file_sha256"]
    print("PASS  pinned source manifest, 56 included, 22 excluded, 34 coordinates")


def check_images(tool, root, dest, lock, old_locks, entries):
    profile, refs = root / "profile.json", root / "coordinates.json"
    for runtime in ("docker", "apptainer"):
        images = {}
        for e in entries:
            coordinate = e["image_coordinate"]
            sha = hashlib.sha256(coordinate.encode()).hexdigest()
            image = "example.invalid/review@sha256:" + sha if runtime == "docker" else "/review/" + sha + ".sif"
            images[coordinate] = {"Image": image, "SHA256": sha}
        tasks = {r["process"]: images[r["image_coordinate"]] for r in entries}

        def check(mapping, expected=images, key=lock, success=False, duplicate=False):
            data = json.dumps({"Engine": "nextflow", "Runtime": runtime, "TaskImages": mapping})
            if duplicate:
                data = data.replace('"FASTQC":', '"FASTQC": {}, "FASTQC":')
            profile.write_text(data)
            refs.write_text(json.dumps(expected))
            result = subprocess.run([tool, dest, "--lock-sha256", key, "--check-images", profile, refs],
                                    capture_output=True, text=True)
            assert (result.returncode == 0) == success, result.stderr
            if success:
                report = json.loads(result.stdout)
                assert report["runtime"] == runtime and report["mapping_matches"] and not report["ready"]
                assert (report["process_count"], report["image_coordinates"], report["output_process_count"]) == (56, 34, 6)
            else:
                assert not result.stdout and "Traceback" not in result.stderr
            return result.stderr

        # Both tables agree, but two different coordinates now share a path.
        first, second = list(images)[:2]
        shared = {**images, second: images[first]}
        mapped = {r["process"]: shared[r["image_coordinate"]] for r in entries}
        message = check(mapped, expected=shared, success=runtime == "docker")
        if runtime == "apptainer":
            assert "不同的 SIF 路径" in message
            # Identical bytes at two distinct paths are allowed.
            shared[second] = {**images[second], "SHA256": images[first]["SHA256"]}
            check({r["process"]: shared[r["image_coordinate"]] for r in entries}, expected=shared, success=True)
        missing = tasks.copy()
        bad = missing.pop("FASTQC")
        assert "FASTQC" in check(missing)
        check({**tasks, "EXTRA": bad})
        check({**missing, "fastqc": bad})
        check({**missing, "BBMAP_BBSPLIT": bad})
        check({**missing, "FASTQC": tasks["STAR_ALIGN"]})
        check({**missing, "FASTQC": {**bad, "SHA256": "0" * 64}})
        # Even identical malformed values on both sides must fail.
        malformed = {k: {**v, "Image": "relative.sif"} for k, v in images.items()}
        check({r["process"]: malformed[r["image_coordinate"]] for r in entries}, expected=malformed)
        check(tasks, duplicate=True)
        check({n: tasks[n] for n in ("CUSTOM_TX2GENE", "RSEQC_TIN", "SALMON_QUANT",
                                     "STAR_ALIGN", "MULTIQC", "TXIMETA_TXIMPORT")})
        review = dest / "production-images.json"
        original = review.read_bytes()
        review.write_bytes(original.replace(b"FASTQC", b"BBMAP_BBSPLIT"))
        assert "核对表" in check(tasks)
        review.write_bytes(original)
        for stale in old_locks:
            check(tasks, key=stale)
        incomplete = images.copy()
        incomplete.popitem()
        check(tasks, expected=incomplete)
        check(tasks, success=True)
        print(f"PASS  {runtime} complete site map, missing/extra/substituted/test/duplicate, "
              "wrong image or SHA, missing coordinate and all three old locks")


def check(binary, root):
    source = Path(__file__).resolve().parents[1]
    kit = root / "test kit"
    pack = kit / "packs" / source.name
    tool = pack / "site" / "prepare-pack"
    tool.parent.mkdir(parents=True)
    shutil.copy(source / "site" / tool.name, tool)
    origin = source / "site/container-inventory-3.26.0.json"
    if "--runner" in sys.argv:
        check_inventory(source, origin)
    inventory = tool.parent / origin.name
    shutil.copy(origin, inventory)
    (kit / "helixweave").symlink_to(binary)
    for name in ("dictionary.json", "workflow.yaml", "pack.lock.json", "workbench.schema.json"):
        shutil.copy(source / name, pack)
    shutil.copytree(source / "upstream", pack / "upstream")

    installed, dest = root / "local repo", root / "new pack"
    shutil.copytree(source / "upstream", installed)
    env = {"PATH": os.defpath, "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": os.devnull,
           "GIT_AUTHOR_DATE": "2000-01-01T00:00:00Z", "GIT_COMMITTER_DATE": "2000-01-01T00:00:00Z"}

    def git(*args):
        return subprocess.check_output(
            ["git", "-c", "user.name=Fixture", "-c", "user.email=test@example.invalid", *args],
            cwd=installed, env=env, text=True).strip()

    git("init", "-q", "--template=")
    git("add", ".")
    git("commit", "-qm", "schemas only")
    incomplete = git("rev-parse", "HEAD")
    entry = installed / "marker.nf"
    entry.write_text("// inert marker\n")
    (installed / "nextflow.config").write_text("// empty\n")
    doc = json.loads(inventory.read_bytes())
    for row in doc["entries"]:
        module = installed / row["source_file"]
        module.parent.mkdir(parents=True, exist_ok=True)
        tag = '    tag "$meta.id"\n' if row["process"] in ("FASTQC", "STAR_ALIGN", "SALMON_QUANT") else ""
        module.write_text("process " + row["process"] + " {\n" + tag + "}\n")
        row["source_file_sha256"] = digest(module)
    expected = digest(entry)
    git("add", ".")
    git("commit", "-qm", "required checkout")
    pinned = git("rev-parse", "HEAD")

    # Reproduce the previous hand-edited Pack independently, before moving HEAD.
    workflow = pack / "workflow.yaml"
    text = re.sub(r'^  revision: .*$', '  revision: ' + pinned, workflow.read_text(), flags=re.M)
    text = re.sub(r'^  entrypoint: .*$', '  entrypoint: marker.nf', text, flags=re.M)
    control = root / "manual"
    shutil.copytree(installed, control / "upstream")
    shutil.copy(pack / "dictionary.json", control)
    manual = re.sub(r'^version: "(.*)"$', r'version: "\1.site.1"', text, flags=re.M)
    manual = manual.replace("\nupstream:\n", "\nupstream:\n  git_root: upstream\n")
    (control / "workflow.yaml").write_text(manual)
    subprocess.check_output([binary, "pack", "compile", control, "--write", "--json"])
    old_lock = digest(control / "pack.lock.json")

    entry.write_text("// newer checkout\n")
    git("commit", "-qam", "newer version")
    entry.write_text("// uncommitted\n")
    before = snapshot(installed)

    def prepare(path, success=False):
        result = subprocess.run([tool, installed.name, path], cwd=root, capture_output=True, text=True)
        assert (result.returncode == 0) == success, result.stderr
        assert snapshot(installed) == before
        if not success:
            assert not result.stdout and "Traceback" not in result.stderr
        return result

    # The unmodified Pack's real upstream commit is absent in this repository.
    missing = prepare(dest)
    assert "离线 Git" in missing.stderr and not dest.exists()
    template = tool.read_text()

    # Replace the pin only in the disposable kit. No runtime test mode.
    def pin(commit, release="3.26.0"):
        doc["commit"], doc["release"] = commit, release
        raw = json.dumps(doc["entries"], sort_keys=True, separators=(",", ":")).encode()
        doc["entries_sha256"] = hashlib.sha256(raw).hexdigest()
        inventory.write_text(json.dumps(doc))
        tool.write_text(template.replace(digest(origin), digest(inventory)))

    pin(incomplete)
    workflow.write_text(text.replace(pinned, incomplete))
    assert "upstream commit or source tree mismatch" in prepare(dest).stderr and not dest.exists()

    updated = re.sub(r'^version: .*$', 'version: "2.0.0"', text, flags=re.M)
    # In this alternate synthetic release the same role names a different producer.
    updated = updated.replace("process: STAR_ALIGN", "process: FASTQC")
    workflow.write_text(re.sub(r'^  release: .*$', '  release: "9.0.1"', updated, flags=re.M))
    assert "版本或提交不符" in prepare(dest).stderr and not dest.exists()
    pin(pinned, "9.0.1")
    other = json.loads(prepare("other", success=True).stdout)
    assert other["version"] == "2.0.0+production.3" and other["upstream_release"] == "9.0.1"
    variant = json.loads(subprocess.check_output([binary, "pack", "compile", root / "other", "--json"]))
    modes = variant["result_contract"]["processes"]
    assert modes["STAR_ALIGN"] == "image_only" and modes["FASTQC"] == "output"

    workflow.write_text(text)
    pin(pinned)
    inventory.write_bytes(inventory.read_bytes() + b" ")
    assert "清单摘要不符" in prepare(dest).stderr and not dest.exists()
    first = doc["entries"][0]
    sha = first["source_file_sha256"]
    first["source_file_sha256"] = "0" * 64
    pin(pinned)
    assert "模块摘要" in prepare(dest).stderr and not dest.exists()
    first["source_file_sha256"] = sha
    pin(pinned)
    workflow.write_text(text.replace("skip_bbsplit: true", "skip_bbsplit: false"))
    assert "不能混用" in prepare(dest).stderr and not dest.exists()
    workflow.write_text(text)
    preview = snapshot(kit)
    # Rebuild production.1 (no explicit inventory) on the same fixture.
    previous = f"# production inventory sha256 {digest(inventory)}\n" + manual.replace(".site.1", ".production.1")
    (control / "workflow.yaml").write_text(previous)
    old = json.loads(subprocess.check_output([binary, "pack", "compile", control, "--write", "--json"]))
    assert old["result_contract"]["schema_version"] == "1.7" and "processes" not in old["result_contract"]
    old_locks = (old_lock, digest(control / "pack.lock.json"), digest(pack / "pack.lock.json"))
    result = prepare(dest.name, success=True)
    report = json.loads(result.stdout)
    lock = digest(dest / "pack.lock.json")
    assert lock not in old_locks and report["ready"] is False and report["inventory_sha256"] == digest(inventory)
    assert (report["process_count"], report["image_coordinates"], report["output_process_count"]) == (56, 34, 6)
    assert digest(dest / "workflow.yaml") == json.loads((dest / "pack.lock.json").read_text())["files"]["workflow.yaml"]
    assert digest(inventory) in (dest / "workflow.yaml").read_text()
    assert (dest / "workflow.yaml").read_text().splitlines().count("review_only: true") == 1
    assert digest(dest / "workbench.schema.json") == digest(control / "workbench.schema.json")
    assert "review_only" in result.stderr and "站点授权" in result.stderr and "PackLockSHA256" not in report
    assert report["PackDir"] == str(dest) and report["Entry"] == str(dest / "upstream" / entry.name)
    assert report["version"] == "1.0.0-alpha.4.production.3"
    assert report["commit"] == pinned and report["entry_sha256"] == expected
    assert report["candidate_lock_sha256"] == lock and digest(Path(report["Entry"])) == expected
    assert (dest / "upstream/.git/HEAD").read_text().strip() == pinned
    assert not (dest / "upstream/.git/objects/info/alternates").exists()

    table = json.loads((dest / "production-images.json").read_bytes())
    rows = table["processes"]
    assert {n: r["image_coordinate"] for n, r in rows.items()} == {
        r["process"]: r["image_coordinate"] for r in doc["entries"]}
    assert rows["FASTQC"]["tag_declarations"] == ['"$meta.id"'] and not rows["FASTQC"]["output_roles"]
    contract = json.loads(subprocess.check_output([binary, "pack", "compile", dest, "--json"]))["result_contract"]
    assert contract["schema_version"] == "1.8" and contract["roles"] == old["result_contract"]["roles"]
    assert contract["metrics"] == old["result_contract"]["metrics"] == table["metrics"]
    assert len([n for n, r in rows.items() if r["output_roles"]]) == 6
    assert contract["processes"] == {n: "output" if r["output_roles"] else "image_only" for n, r in rows.items()}
    assert len(rows["TXIMETA_TXIMPORT"]["output_roles"]) == 8
    for role, witness in (("star_mapping", "star_counts"), ("multiqc_tin", "tin_summary")):
        assert rows["MULTIQC"]["output_roles"][role]["owner_evidence_role"] == witness
    assert {m["source_role"] for m in table["metrics"].values()} == {"star_mapping", "multiqc_tin"}
    saved = snapshot(dest)
    check_images(tool, root, dest, lock, old_locks, doc["entries"])
    assert snapshot(dest) == saved
    independent = json.loads(prepare("second", success=True).stdout)
    assert independent["candidate_lock_sha256"] == lock
    assert "已存在" in prepare(dest).stderr and snapshot(dest) == saved
    prepare(pack / "nested")
    prepare(installed / "nested")
    assert snapshot(kit) == preview
    installed.rename(root / "removed source")

    # Only a synthetic registration. The helper never supplies a site or approves a lock.
    site = root / "site.json"
    site.write_text(json.dumps({"PackDir": str(dest), "PackLockSHA256": lock}))
    original = site.read_bytes()
    plan = json.loads(subprocess.check_output(
        [binary, "pack", "import", dest, "--config", site, "--lock-sha256", lock, "--json"]))
    assert plan["ok"] and plan["action"] == "unchanged" and not plan["written"]
    assert plan["version"] == report["version"] and site.read_bytes() == original
    for stale in old_locks:
        result = subprocess.run([binary, "pack", "import", dest, "--config", site, "--lock-sha256", stale, "--json"],
                                capture_output=True, text=True)
        assert result.returncode == 1 and "LOCK_INVALID" in result.stdout and site.read_bytes() == original
    for fixture in ("--inputs-only", ""):
        cmd = [binary, "pack", "conformance", dest, "--fixtures", source / "fixtures", "--json"]
        result = subprocess.run(cmd + ([fixture] if fixture else []), capture_output=True, text=True)
        assert result.returncode == (0 if fixture else 1), result.stdout
        if fixture:
            assert [item["status"] for item in json.loads(result.stdout)["cases"]] == ["pass"] * 5
        else:
            assert "recorded Nextflow receipt differs" in result.stdout, result.stdout
    print("PASS  production inputs 5/5, demo recording rejected, new lock reproducible")
    print("Synthetic fixture commit", pinned, "production.1 lock", old_locks[1], "production.3 lock", lock)
    # A fresh local lock cannot promote an image-only name in the fixed declaration.
    example = root / "counterexample"
    shutil.copytree(dest, example)
    declaration = (dest / "workflow.yaml").read_text()
    for mode in ("output", "auxiliary"):
        changed = declaration.replace('"FASTQC": image_only', f'"FASTQC": {mode}')
        assert changed != declaration
        (example / "workflow.yaml").write_text(changed)
        result = subprocess.run([binary, "pack", "compile", example, "--write", "--json"], capture_output=True, text=True)
        if mode == "output":
            assert result.returncode == 1 and "FASTQC conflicts with output rules" in result.stdout
        else:
            assert result.returncode == 0 and json.loads(result.stdout)["result_contract"]["schema_version"] == "1.8"
            check = subprocess.run([tool, example, "--lock-sha256", digest(example / "pack.lock.json"),
                                    "--check-images", root / "profile.json", root / "coordinates.json"],
                                   capture_output=True, text=True)
            assert check.returncode != 0 and "生产 Pack 声明或锁摘要不符" in check.stderr
    print("PASS  6 output + 50 image_only, unchanged roles and QC, no promotion with a replacement lock")
    if "--runner" in sys.argv:
        repo = source.parents[1]
        overlay = root / "overlay.json"
        target = repo / "internal/runner/bulk_production_test.go"
        overlay.write_text(json.dumps({"Replace": {str(target): str(source / "testdata/production_test.go")}}))
        subprocess.run(["go", "test", "-overlay", overlay, "-v", "-count=1", "-run", "^TestBulkProductionReview$",
                        "./internal/runner"], cwd=repo, check=True, env=dict(
                            os.environ, GOPROXY="off", CGO_ENABLED="0", PRODUCTION_REVIEW_FIXTURE=str(dest),
                            BULK_REVIEW_INPUTS=str(source / "fixtures")))
    print("PASS  pinned offline checkout, independent Pack, import preview, failure and overwrite guards")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[2:] not in ([], ["--runner"]):
        sys.exit("Pass the path to the HelixWeave binary [--runner]")
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(strict=True), Path(tmp).resolve())
