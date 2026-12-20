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
    # Also verify the audited RSEM_PREPAREREFERENCE entry used by ordinary Bulk execution.
    import runpy
    exe = runpy.run_path(str(source / "site/execution.py"))
    by_proc = {r["process"]: r for r in audit["processes"]}
    for proc, extra in exe["EXTRA"].items():
        proof = by_proc[proc]
        assert proof["image_coordinates"] == [extra["image_coordinate"]]
        assert proof["source_file"] == extra["source_file"]
        assert files[extra["source_file"]] == extra["source_file_sha256"] == proof["source_file_sha256"]
    print("PASS  pinned source manifest, 56 included, 22 excluded, 34 coordinates, audited MAKE_TRANSCRIPTS_FASTA")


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
            result = subprocess.run([tool, "--production-review", dest, "--lock-sha256", key, "--check-images", profile, refs],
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


def check_execution_images(tool, root, dest, lock, old_locks, coords, outputs=12):
    profile, refs = root / "exec-profile.json", root / "exec-coordinates.json"
    for runtime in ("docker", "apptainer"):
        images = {}
        for coordinate in sorted(set(coords.values())):
            sha = hashlib.sha256(coordinate.encode()).hexdigest()
            image = "example.invalid/exec@sha256:" + sha if runtime == "docker" else "/exec/" + sha + ".sif"
            images[coordinate] = {"Image": image, "SHA256": sha}
        tasks = {name: images[coord] for name, coord in coords.items()}

        def run_check(mapping, *, include_cfg=True, nf_profile=None, expected=images, key=lock, success=False):
            payload = {"Engine": "nextflow", "Runtime": runtime, "IncludeNextflowConfig": include_cfg, "TaskImages": mapping}
            if nf_profile is not None:
                payload["NextflowProfile"] = nf_profile
            profile.write_text(json.dumps(payload))
            refs.write_text(json.dumps(expected))
            result = subprocess.run([tool, dest, "--lock-sha256", key, "--check-images", profile, refs],
                                    capture_output=True, text=True)
            assert (result.returncode == 0) == success, result.stderr
            if success:
                report = json.loads(result.stdout)
                assert report["runtime"] == runtime and report["mapping_matches"] and not report["ready"]
                assert (report["process_count"], report["image_coordinates"], report["output_process_count"]) == (55, 24, outputs)
            else:
                assert not result.stdout and "Traceback" not in result.stderr
            return result.stderr

        assert "IncludeNextflowConfig=true" in run_check(tasks, include_cfg=False)
        assert "NextflowProfile" in run_check(tasks, nf_profile="test")
        for key in ("NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA",
                    "NFCORE_RNASEQ:RNASEQ:FASTQ_QC_TRIM_FILTER_SETSTRANDEDNESS:FASTQ_SUBSAMPLE_FQ_SALMON:SALMON_INDEX"):
            missing = tasks.copy()
            missing.pop(key)
            assert key in run_check(missing)
        for stale in old_locks:
            run_check(tasks, key=stale)
        run_check(tasks, success=True)
    print("PASS  ordinary Bulk execution docker/apptainer image check, config/profile guards and stale locks")


def check_image_reuse(tool, binary, root, installed, old_pack, exec_dir, exec_lock, old_locks, exec_report, old_site, launcher, legacy):
    def pin(coord, runtime="docker"):
        sha = hashlib.sha256(coord.encode()).hexdigest()
        img = "example.invalid/bulk@sha256:" + sha if runtime == "docker" else "/bulk/" + sha + ".sif"
        return {"Image": img, "SHA256": sha}

    old_table = json.loads((old_pack / "production-images.json").read_bytes())["processes"]
    old_coords = {row["image_coordinate"]: pin(row["image_coordinate"]) for row in old_table.values()}
    prev_coords_file = root / "prev-coordinates.json"
    prev_coords_file.write_text(json.dumps(old_coords))

    # Verified legacy site config (.production.3 short-name TaskImages + valid Config).
    site_doc = json.loads(old_site.read_bytes())
    env_doc = json.loads(Path(site_doc["SiteProfile"]).read_bytes())
    env_doc.update(Program=str(launcher), Endpoint="lab-node", Profile="b" * 64,
                   Config={"CgroupParent": str(root / "delegated"), "AllowSubreaper": True, "Grace": 5000000000},
                   TaskImages={proc: old_coords[row["image_coordinate"]] for proc, row in old_table.items()})
    verified_env = root / "verified-old-env.json"
    verified_env.write_text(json.dumps(env_doc))
    verified_site = root / "verified-old-site.json"
    verified_site.write_text(json.dumps({**site_doc, "PackDir": str(old_pack), "SiteProfile": str(verified_env)}))

    # 1. Preparation-time coordinate reuse from the 34-coordinate .production.3 table covers 23/24 coords (54/55 keys).
    partial_profile = root / "reuse-partial.json"
    reused_pack = root / "bulk-exec-reused"
    prep = subprocess.run([tool, installed.name, reused_pack.name,
                           "--coordinates", str(prev_coords_file),
                           "--candidate-profile", str(partial_profile)],
                          cwd=root, capture_output=True, text=True)
    assert prep.returncode == 0, prep.stderr
    prep_doc = json.loads(prep.stdout)
    assert prep_doc["candidate_lock_sha256"] == exec_lock
    reuse = prep_doc["image_reuse"]
    assert reuse["runtime"] == "docker" and reuse["complete"] is False and reuse["ready"] is False
    assert (reuse["matched_coordinates"], reuse["total_coordinates"]) == (23, 24)
    assert (reuse["matched_keys"], reuse["total_keys"]) == (54, 55)
    assert reuse["missing_keys"] == ["NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA"]
    assert reuse["missing_coordinates"] == [{
        "image_coordinate": "community.wave.seqera.io/library/rsem_star:5acb4e8c03239c32",
        "processes": ["NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA"],
    }]
    assert len(reuse["unused_coordinates"]) == 11
    cand = json.loads(partial_profile.read_bytes())
    assert set(cand) == {"IncludeNextflowConfig", "TaskImages"} and cand["IncludeNextflowConfig"] is True
    assert len(cand["TaskImages"]) == 54 and "NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA" not in cand["TaskImages"]

    # Previewing with only the 54-key candidate profile reports exactly 1 missing key and preserves Config.
    preview_one = subprocess.run([
        binary, "init", str(root / "trial-reuse"), "--pack", str(legacy), "--config", str(verified_site),
        "--reference", "ref2", "--profile", str(partial_profile), "--json"], capture_output=True, text=True)
    assert preview_one.returncode != 0
    one_doc = json.loads(preview_one.stdout)
    assert one_doc["missing"] == ["TaskImages.NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA"]
    assert one_doc["filled"]["Config"] == env_doc["Config"] and not one_doc["written"] and not one_doc["ready"]

    # Supplying only the 1 new coordinate via --image reaches pending local-admin confirmation and passes --check-images.
    rsem_coord = "community.wave.seqera.io/library/rsem_star:5acb4e8c03239c32"
    rsem_pin = pin(rsem_coord)
    preview_ok = subprocess.run([
        binary, "init", str(root / "trial-reuse"), "--pack", str(legacy), "--config", str(verified_site),
        "--reference", "ref2", "--profile", str(partial_profile),
        "--image", "NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA=" + rsem_pin["Image"], "--json"],
        capture_output=True, text=True)
    assert preview_ok.returncode == 0, preview_ok.stdout + preview_ok.stderr
    ok_doc = json.loads(preview_ok.stdout)
    assert ok_doc["ok"] and not ok_doc["written"] and not ok_doc["ready"]
    assert ok_doc["filled"]["Config"] == env_doc["Config"]
    assert "--local-admin" in ok_doc["next"] and "--preview-sha256" in ok_doc["next"]
    assert not (root / "trial-reuse").exists()
    checked_profile = root / "reused-filled.json"
    checked_profile.write_text(json.dumps(ok_doc["filled"]))
    coords_24 = {c: pin(c) for c in sorted(set(exec_report["task_coordinates"].values()))}
    coords_24_file = root / "coords-24.json"
    coords_24_file.write_text(json.dumps(coords_24))
    verified = json.loads(subprocess.check_output([
        tool, exec_dir, "--lock-sha256", exec_lock, "--check-images", checked_profile, coords_24_file]))
    assert verified["mapping_matches"] is True and verified["runtime"] == "docker"

    # 2. Standalone reuse on an already-prepared Pack using --reuse-profile + 1 new coordinate file -> 24/24 complete.
    extra_coord = root / "new-rsem.json"
    extra_coord.write_text(json.dumps({rsem_coord: rsem_pin}))
    full_profile = root / "reuse-full.json"
    exec_before = snapshot(exec_dir)
    standalone = subprocess.run([
        tool, exec_dir, "--lock-sha256", exec_lock,
        "--reuse-profile", str(verified_env), str(old_pack / "production-images.json"),
        "--coordinates", str(extra_coord), "--candidate-profile", str(full_profile)],
        capture_output=True, text=True)
    assert standalone.returncode == 0, standalone.stderr
    assert snapshot(exec_dir) == exec_before
    st_reuse = json.loads(standalone.stdout)["image_reuse"]
    assert st_reuse["complete"] is True and st_reuse["matched_coordinates"] == 24 and st_reuse["matched_keys"] == 55
    assert st_reuse["missing_coordinates"] == [] and st_reuse["missing_keys"] == []
    full_preview = subprocess.run([
        binary, "init", str(root / "trial-full"), "--pack", str(legacy), "--config", str(verified_site),
        "--reference", "ref2", "--profile", str(full_profile), "--json"], capture_output=True, text=True)
    assert full_preview.returncode == 0 and json.loads(full_preview.stdout)["ok"]

    # 3. Partial Config patch preserves unmodified CgroupParent and Grace while applying AllowSubreaper=false.
    env_full = dict(env_doc, TaskImages=json.loads(full_profile.read_bytes())["TaskImages"])
    env_full_file = root / "verified-full-env.json"
    env_full_file.write_text(json.dumps(env_full))
    site_full_file = root / "verified-full-site.json"
    site_full_file.write_text(json.dumps({**site_doc, "PackDir": str(old_pack), "SiteProfile": str(env_full_file)}))
    partial_cfg = root / "partial-cfg.json"
    partial_cfg.write_text(json.dumps({"IncludeNextflowConfig": True, "Config": {"AllowSubreaper": False}}))
    cfg_preview = subprocess.run([
        binary, "init", str(root / "trial-cfg"), "--pack", str(legacy), "--config", str(site_full_file),
        "--reference", "ref2", "--profile", str(partial_cfg), "--json"], capture_output=True, text=True)
    assert cfg_preview.returncode == 0
    assert json.loads(cfg_preview.stdout)["filled"]["Config"] == dict(env_doc["Config"], AllowSubreaper=False)

    # 4. Fail-closed checks: no short-name guessing, conflicts, shared-image mismatch, Apptainer SIF collision, overwrite.
    def expect_fail(args, needle, out_file=None):
        res = subprocess.run([tool, *args], cwd=root, capture_output=True, text=True)
        assert res.returncode != 0 and not res.stdout and "Traceback" not in res.stderr, res.stdout + res.stderr
        assert needle in res.stderr, f"expected {needle!r} in {res.stderr!r}"
        if out_file is not None:
            assert not out_file.exists()

    short_only = root / "short-only.json"
    short_only.write_text(json.dumps({"FASTQC": pin("quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0")}))
    expect_fail([exec_dir, "--lock-sha256", exec_lock, "--coordinates", short_only,
                 "--candidate-profile", root / "out-short.json"], "禁止按短名猜配", root / "out-short.json")

    first_coord = next(iter(old_coords))
    conflict_coord = root / "conflict-coord.json"
    conflict_coord.write_text(json.dumps({first_coord: pin("conflict:" + first_coord)}))
    expect_fail([exec_dir, "--lock-sha256", exec_lock, "--coordinates", prev_coords_file,
                 "--coordinates", conflict_coord, "--candidate-profile", root / "out-conflict.json"],
                "冲突", root / "out-conflict.json")

    # Shared-image conflict in old profile (SAMTOOLS_SORT vs SAMTOOLS_INDEX share one coordinate).
    bad_shared_env = root / "bad-shared-env.json"
    bad_tasks = dict(env_doc["TaskImages"], SAMTOOLS_INDEX=pin("different-samtools"))
    bad_shared_env.write_text(json.dumps({**env_doc, "TaskImages": bad_tasks}))
    expect_fail([exec_dir, "--lock-sha256", exec_lock,
                 "--reuse-profile", bad_shared_env, old_pack / "production-images.json",
                 "--candidate-profile", root / "out-shared.json"], "共享镜像坐标", root / "out-shared.json")

    # Incomplete shared-image binding in old profile.
    incomplete_shared_env = root / "incomplete-shared-env.json"
    inc_tasks = dict(env_doc["TaskImages"])
    inc_tasks.pop("SAMTOOLS_INDEX")
    incomplete_shared_env.write_text(json.dumps({**env_doc, "TaskImages": inc_tasks}))
    expect_fail([exec_dir, "--lock-sha256", exec_lock,
                 "--reuse-profile", incomplete_shared_env, old_pack / "production-images.json",
                 "--candidate-profile", root / "out-inc.json"], "绑定不完整", root / "out-inc.json")

    # Old short-name profile paired with new full-name task_coordinates must refuse short-name guessing.
    exec_summary = root / "exec-summary.json"
    exec_summary.write_text(json.dumps(exec_report))
    expect_fail([exec_dir, "--lock-sha256", exec_lock,
                 "--reuse-profile", verified_env, exec_summary,
                 "--candidate-profile", root / "out-mismatch.json"], "禁止按短名猜配", root / "out-mismatch.json")

    # Apptainer: valid reuse works; duplicate .sif path across distinct coordinates fails; mixed runtime fails.
    app_coords = {c: pin(c, "apptainer") for c in old_coords}
    app_file = root / "app-coords.json"
    app_file.write_text(json.dumps(app_coords))
    app_out = root / "reuse-app.json"
    app_res = subprocess.run([tool, exec_dir, "--lock-sha256", exec_lock, "--coordinates", app_file,
                              "--candidate-profile", app_out], capture_output=True, text=True)
    assert app_res.returncode == 0 and json.loads(app_res.stdout)["image_reuse"]["runtime"] == "apptainer"
    assert "SIF" in app_res.stderr and "--profile" in app_res.stderr and "--image" not in app_res.stderr
    c1, c2 = list(app_coords)[:2]
    dup_sif = root / "dup-sif.json"
    dup_sif.write_text(json.dumps({**app_coords, c2: app_coords[c1]}))
    expect_fail([exec_dir, "--lock-sha256", exec_lock, "--coordinates", dup_sif,
                 "--candidate-profile", root / "out-sif.json"], "不同的 SIF 路径", root / "out-sif.json")
    expect_fail([exec_dir, "--lock-sha256", exec_lock, "--coordinates", app_file, "--coordinates", extra_coord,
                 "--candidate-profile", root / "out-mixed.json"], "冲突", root / "out-mixed.json")

    # Refuses overwriting existing candidate profile, rejects stale locks, and rejects non-execution modes.
    before_bytes = partial_profile.read_bytes()
    expect_fail([exec_dir, "--lock-sha256", exec_lock, "--coordinates", prev_coords_file,
                 "--candidate-profile", partial_profile], "已存在")
    assert partial_profile.read_bytes() == before_bytes
    expect_fail([exec_dir, "--lock-sha256", old_locks[0], "--coordinates", prev_coords_file,
                 "--candidate-profile", root / "out-stale.json"], "锁摘要不符", root / "out-stale.json")
    expect_fail(["--production-review", installed.name, "bad-review-reuse", "--coordinates", prev_coords_file,
                 "--candidate-profile", root / "out-review.json"], "仅用于普通 Bulk", root / "out-review.json")
    print("PASS  coordinate-based image reuse (23/24 -> 54/55 + 1 new key, reuse-profile, conflict/no-guess/SIF/Config guards)")


def check(binary, root):
    source = Path(__file__).resolve().parents[1]
    kit = root / "test kit"
    pack = kit / "packs" / source.name
    tool = pack / "site" / "prepare-pack"
    tool.parent.mkdir(parents=True)
    shutil.copy(source / "site" / tool.name, tool)
    for extra_file in ("execution.py", "execution-dictionary.json", "execution-pack.json", "nextflow.json"):
        shutil.copy(source / "site" / extra_file, tool.parent / extra_file)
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
    # Also create the audited RSEM_PREPAREREFERENCE module in the disposable Git repo.
    rsem = installed / "modules/nf-core/rsem/preparereference/main.nf"
    rsem.parent.mkdir(parents=True, exist_ok=True)
    rsem.write_text("process RSEM_PREPAREREFERENCE {\n    tag \"$fasta\"\n}\n")
    rsem_sha = digest(rsem)
    exec_py = tool.parent / "execution.py"
    exec_py.write_text(exec_py.read_text().replace(
        "34d4e58cd468cff3d74643b06ba71ac2ffb05b42ac12d4f545bddbc806f3e39f", rsem_sha))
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

    def prepare(path, success=False, extra_args=()):
        result = subprocess.run([tool, *extra_args, installed.name, path], cwd=root, capture_output=True, text=True)
        assert (result.returncode == 0) == success, result.stderr
        assert snapshot(installed) == before
        if not success:
            assert not result.stdout and "Traceback" not in result.stderr
        return result

    def prepare_review(path, success=False):
        return prepare(path, success=success, extra_args=("--production-review",))

    # The unmodified Pack's real upstream commit is absent in this repository.
    missing = prepare_review(dest)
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
    assert "upstream commit or source tree mismatch" in prepare_review(dest).stderr and not dest.exists()

    updated = re.sub(r'^version: .*$', 'version: "2.0.0"', text, flags=re.M)
    # In this alternate synthetic release the same role names a different producer.
    updated = updated.replace("process: STAR_ALIGN", "process: FASTQC")
    workflow.write_text(re.sub(r'^  release: .*$', '  release: "9.0.1"', updated, flags=re.M))
    assert "版本或提交不符" in prepare_review(dest).stderr and not dest.exists()
    pin(pinned, "9.0.1")
    other = json.loads(prepare_review("other", success=True).stdout)
    assert other["version"] == "2.0.0+production.3" and other["upstream_release"] == "9.0.1"
    variant = json.loads(subprocess.check_output([binary, "pack", "compile", root / "other", "--json"]))
    modes = variant["result_contract"]["processes"]
    assert modes["STAR_ALIGN"] == "image_only" and modes["FASTQC"] == "output"

    workflow.write_text(text)
    pin(pinned)
    inventory.write_bytes(inventory.read_bytes() + b" ")
    assert "清单摘要不符" in prepare_review(dest).stderr and not dest.exists()
    first = doc["entries"][0]
    sha = first["source_file_sha256"]
    first["source_file_sha256"] = "0" * 64
    pin(pinned)
    assert "模块摘要" in prepare_review(dest).stderr and not dest.exists()
    first["source_file_sha256"] = sha
    pin(pinned)
    workflow.write_text(text.replace("skip_bbsplit: true", "skip_bbsplit: false"))
    assert "不能混用" in prepare_review(dest).stderr and not dest.exists()
    assert "不能混用" in prepare("bad-exec").stderr and not (root / "bad-exec").exists()
    workflow.write_text(text)
    preview = snapshot(kit)
    # Rebuild production.1 (no explicit inventory) on the same fixture.
    previous = f"# production inventory sha256 {digest(inventory)}\n" + manual.replace(".site.1", ".production.1")
    (control / "workflow.yaml").write_text(previous)
    old = json.loads(subprocess.check_output([binary, "pack", "compile", control, "--write", "--json"]))
    assert old["result_contract"]["schema_version"] == "1.7" and "processes" not in old["result_contract"]
    old_locks = (old_lock, digest(control / "pack.lock.json"), digest(pack / "pack.lock.json"))
    result = prepare_review(dest.name, success=True)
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
    independent = json.loads(prepare_review("second", success=True).stdout)
    assert independent["candidate_lock_sha256"] == lock
    assert "已存在" in prepare_review(dest).stderr and snapshot(dest) == saved
    prepare_review(pack / "nested")
    prepare_review(installed / "nested")

    # Exercise the default ordinary Bulk execution Pack (1.0.0-alpha.4.execution.4.images.1).
    exec_dir = root / "bulk-exec"
    exec_result = prepare(exec_dir.name, success=True)
    exec_report = json.loads(exec_result.stdout)
    exec_lock = digest(exec_dir / "pack.lock.json")
    assert exec_lock not in (*old_locks, lock)
    assert exec_report["pack_id"] == "bulk-rnaseq" and exec_report["version"] == "1.0.0-alpha.4.execution.4.images.1"
    assert json.loads((exec_dir / "dictionary.json").read_bytes())["version"] == "1.0.0-alpha.4.execution.4"
    workflow_text = (exec_dir / "workflow.yaml").read_text()
    locked_line = '    pipelines_testdata_base_path: "."\n'
    assert workflow_text.count(locked_line) == 1
    assert "locked_params:\n" + locked_line in workflow_text
    assert exec_report["ready"] is False and exec_report["review_only"] is False and exec_report["qc_status"] == "unknown"
    assert exec_report["IncludeNextflowConfig"] is True and "NextflowProfile" not in exec_report
    assert (exec_report["process_count"], exec_report["image_coordinates"], exec_report["output_process_count"]) == (55, 24, 15)
    assert "review_only" not in (exec_dir / "workflow.yaml").read_text()
    assert not (exec_dir / "production-images.json").exists()
    assert "IncludeNextflowConfig" not in exec_result.stderr or "--include-nextflow-config" in exec_result.stderr
    assert exec_report["candidate_lock_sha256"] == exec_lock
    exec_second = json.loads(prepare("bulk-exec-second", success=True).stdout)
    assert exec_second["candidate_lock_sha256"] == exec_lock
    exec_compiled = json.loads(subprocess.check_output([binary, "pack", "compile", exec_dir, "--json"]))
    exec_contract = exec_compiled["result_contract"]
    assert exec_contract["schema_version"] == "1.10" and "processes" not in exec_contract and exec_contract["validation"]["reference_required"]
    assert list(exec_contract["metrics"]) == ["rseqc.tin.median_score"]
    assert exec_contract["roles"]["tin_summary"]["format_profile"] == "tin"
    assert exec_contract["formats"]["tin"]["sample_file_role"] == "markdup_bam"
    assert sum(r["format_profile"] == "source_bytes" for r in exec_contract["roles"].values()) == 17
    assert sum("TXIMETA_TXIMPORT" in r["process"] for r in exec_contract["roles"].values()) == 5
    assert exec_contract["roles"]["salmon_quant_transcript"]["published_directory"] == "{sample}"
    assert exec_contract["roles"]["tx2gene"]["run_tag"] == "null"
    assert exec_contract["handoffs"][0]["required"] and len(exec_contract["handoffs"][0]["include_roles"]) == 7
    assert sorted(exec_contract["internal_images"]) == sorted(exec_report["task_coordinates"])
    assert len(exec_contract["roles"]) == 25 and "tin_summary" in exec_contract["roles"]
    assert not any("filtered" in k for k in exec_contract["roles"])
    assert "NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA" in exec_contract["internal_images"]
    assert not any("BBMAP_BBSPLIT" in k for k in exec_contract["internal_images"])
    assert digest(exec_dir / "workbench.schema.json") == digest(dest / "workbench.schema.json")
    subprocess.check_output([binary, "pack", "compile", exec_dir, "--write", "--json"])
    assert digest(exec_dir / "pack.lock.json") == exec_lock
    inputs = subprocess.check_output([binary, "pack", "conformance", exec_dir, "--fixtures", source / "fixtures",
                                      "--inputs-only", "--json"])
    assert [item["status"] for item in json.loads(inputs)["cases"]] == ["pass"] * 5
    # A replacement lock must not bless an optional file as sample evidence.
    invalid = root / "invalid-score-source"
    shutil.copytree(exec_dir, invalid)
    dictionary = invalid / "dictionary.json"
    changed = json.loads(dictionary.read_bytes())
    changed["formats"]["tin"]["sample_file_role"] = "fastqc_raw_html"
    dictionary.write_text(json.dumps(changed))
    before_invalid = snapshot(invalid)
    rejected = subprocess.run([binary, "pack", "compile", invalid, "--write", "--json"], capture_output=True)
    assert rejected.returncode == 1 and b"invalid result evidence" in rejected.stdout
    assert snapshot(invalid) == before_invalid
    # The new declaration only accepts the exact dot literal for a locked directory-path.
    replaced = root / "replaced-testdata-directory"
    shutil.copytree(exec_dir, replaced)
    (replaced / "workflow.yaml").write_text(workflow_text.replace(locked_line, '    pipelines_testdata_base_path: "./"\n', 1))
    before_replaced = snapshot(replaced)
    rejected = subprocess.run([binary, "pack", "compile", replaced, "--write", "--json"], capture_output=True)
    assert rejected.returncode == 1 and b"requires a bound slot" in rejected.stdout
    assert snapshot(replaced) == before_replaced
    print("PASS  ordinary inputs 5/5, locked local testdata directory, TIN source bound to mandatory sample file, invalid update preserves lock")
    check_execution_images(tool, root, exec_dir, exec_lock, (*old_locks, lock), exec_report["task_coordinates"], outputs=15)

    coord_line, = [line for line in workflow_text.splitlines() if line.startswith("  task_coordinates: ")]
    assert json.loads(coord_line.split(": ", 1)[1]) == exec_report["task_coordinates"]
    assert exec_compiled["lock"]["files"]["workflow.yaml"] == digest(exec_dir / "workflow.yaml")
    # Preserve the last TIN-only release and both earlier locks.
    previous = root / "legacy-tin"
    shutil.copytree(exec_dir, previous)
    shutil.copy(pack / "site/execution-dictionary.json", previous / "dictionary.json")
    previous_text = workflow_text.split('    - {"role": "salmon_quant_transcript"', 1)[0]
    previous_text += "qc:\n" + workflow_text.split("\nqc:\n", 1)[1].split("handoffs:", 1)[0]
    previous_text = previous_text.replace(".execution.4.images.1", ".execution.3.images.1", 1)
    (previous / "workflow.yaml").write_text(previous_text)
    previous_contract = json.loads(subprocess.check_output(
        [binary, "pack", "compile", previous, "--write", "--json"]))["result_contract"]
    assert len(previous_contract["roles"]) == 18 and "validation" not in previous_contract
    assert previous_contract["handoffs"] == [] and previous_contract["metrics"] == exec_contract["metrics"]
    check_execution_images(tool, root, previous, digest(previous / "pack.lock.json"), (exec_lock,), exec_report["task_coordinates"])
    legacy_images = root / "legacy-execution-images"
    legacy_images_text = previous_text.replace(locked_line, "", 1).replace(".execution.3.images.1", ".execution.2.images.1", 1)
    shutil.copytree(previous, legacy_images)
    (legacy_images / "workflow.yaml").write_text(legacy_images_text)
    old_images = json.loads(subprocess.check_output([binary, "pack", "compile", legacy_images, "--write", "--json"]))
    old_images_lock = digest(legacy_images / "pack.lock.json")
    assert old_images["lock"]["version"] == "1.0.0-alpha.4.execution.2.images.1"
    assert old_images_lock not in (exec_lock,) and old_images["result_contract"] == previous_contract
    check_execution_images(tool, root, legacy_images, old_images_lock, (exec_lock,), exec_report["task_coordinates"])
    legacy = root / "legacy-execution"
    shutil.copytree(previous, legacy)
    legacy_text = legacy_images_text.replace(coord_line + "\n", "").replace(".execution.2.images.1", ".execution.2", 1)
    (legacy / "workflow.yaml").write_text(legacy_text)
    old_exec = json.loads(subprocess.check_output([binary, "pack", "compile", legacy, "--write", "--json"]))
    legacy_lock = digest(legacy / "pack.lock.json")
    assert old_exec["lock"]["version"] == "1.0.0-alpha.4.execution.2"
    assert legacy_lock not in (exec_lock, old_images_lock) and old_exec["result_contract"] == previous_contract
    check_execution_images(tool, root, legacy, legacy_lock, (exec_lock, old_images_lock), exec_report["task_coordinates"])
    for old_dir in (legacy_images, legacy):
        old_inputs = subprocess.check_output([binary, "pack", "conformance", old_dir, "--fixtures", source / "fixtures",
                                              "--inputs-only", "--json"])
        assert [item["status"] for item in json.loads(old_inputs)["cases"]] == ["pass"] * 5

    # Real CLI preview reusing an old Bulk draft with 2-sample PE inputs + 2-file rnaseq-reference-v1.
    reads_dir, refs_dir = root / "reads", root / "refs"
    reads_dir.mkdir()
    refs_dir.mkdir()
    for name in ("A_R1.fastq.gz", "A_R2.fastq.gz", "B_R1.fastq.gz", "B_R2.fastq.gz"):
        (reads_dir / name).write_text("synthetic " + name)
    (refs_dir / "genome.fa").write_text(">chr1\nACGT\n")
    (refs_dir / "genes.gtf").write_text("chr1\tsynth\texon\t1\t4\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n")
    ref_manifest = json.loads(subprocess.check_output([
        binary, "pack", "reference", exec_dir, "--reference-root", refs_dir,
        "--name", "synth", "--version", "ref2", "--assembly", "synth",
        "--file", "fasta=genome.fa", "--file", "gtf=genes.gtf",
        "--metadata", "annotation_style=gencode", "--json"]))
    assert ref_manifest["contract"] == "rnaseq-reference-v1" and len(ref_manifest["members"]) == 2
    old_draft = root / "old-draft"
    old_draft.mkdir()
    for sub in ("db_root", "work_root", "bundle_root"):
        (old_draft / sub).mkdir()
    launcher = root / "offline-nextflow"
    launcher.write_text("#!/bin/sh\nexit 0\n")
    launcher.chmod(0o700)
    old_profile = old_draft / "bulk-nextflow.json"
    old_profile.write_text(json.dumps({
        "Engine": "nextflow", "Version": "25.10.2", "Entry": str(dest / "upstream" / entry.name),
        "IncludeNextflowConfig": True, "Runtime": "docker",
        "Program": "<offline-nextflow-launcher>", "Endpoint": "<site-endpoint-id>",
        "Profile": "<site-profile-sha256>", "Config": {"CgroupParent": "<delegated-cgroup>"},
        "TaskImages": {"<process>": {"Image": "<image>", "SHA256": "<image-sha256>"}},
    }))
    old_site = old_draft / "site.json"
    old_site.write_text(json.dumps({
        "Listen": "127.0.0.1:0", "Origin": "http://127.0.0.1:0",
        "Volumes": {"db_root": str(old_draft / "db_root"), "work_root": str(old_draft / "work_root"),
                    "bundle_root": str(old_draft / "bundle_root"), "reference_root": str(refs_dir)},
        "ScanRoots": {"intake": str(reads_dir)},
        "PackDir": "<approved-bulk-pack-directory>", "PackLockSHA256": "<approved-pack-lock-sha256>",
        "SiteProfile": str(old_profile),
        "PlanFiles": {"SampleSheet": "plan/samples.csv", "Parameters": "plan/params.json"},
        "EngineParams": {"input": "plan/samples.csv", "outdir": "results"},
        "ReferenceRevisions": ["ref2"], "Reference": ref_manifest,
    }))
    # 1. Incomplete old draft previews cleanly with exact missing fields (not Pack/review_only/DIR).
    gaps = subprocess.run([
        binary, "init", str(root / "trial-bulk"), "--pack", str(legacy), "--config", str(old_site),
        "--reference", "ref2", "--include-nextflow-config", "--json"], capture_output=True, text=True)
    assert gaps.returncode != 0
    gaps_doc = json.loads(gaps.stdout)
    assert "Pack" not in gaps_doc["missing"] and "DIR" not in gaps_doc["missing"]
    assert "Program" in gaps_doc["missing"] and "TaskImages.NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA" in gaps_doc["missing"]
    # 2. Historical production.3 draft is still rejected as review_only.
    rej = subprocess.run([
        binary, "init", str(root / "trial-review"), "--pack", str(dest), "--config", str(old_site),
        "--reference", "ref2", "--json"], capture_output=True, text=True)
    assert rej.returncode != 0 and json.loads(rej.stdout)["missing"] == ["Pack"] and "review_only" in json.loads(rej.stdout)["next"]
    # 3. With environment + TaskImages supplied via --profile, reaches pending local-admin confirmation.
    task_images = {}
    for proc, coord in exec_report["task_coordinates"].items():
        s = hashlib.sha256(coord.encode()).hexdigest()
        task_images[proc] = {"Image": "example.invalid/bulk@sha256:" + s, "SHA256": s}
    changes = root / "changes.json"
    changes.write_text(json.dumps({
        "Program": str(launcher), "Endpoint": "lab-node", "Profile": "b" * 64,
        "Config": {"AllowSubreaper": True}, "TaskImages": task_images,
    }))
    ready_preview = subprocess.run([
        binary, "init", str(root / "trial-bulk"), "--pack", str(legacy), "--config", str(old_site),
        "--reference", "ref2", "--include-nextflow-config", "--profile", str(changes), "--json"],
        capture_output=True, text=True)
    assert ready_preview.returncode == 0, ready_preview.stdout + ready_preview.stderr
    pdoc = json.loads(ready_preview.stdout)
    assert pdoc["ok"] and not pdoc["written"] and not pdoc["ready"]
    assert pdoc["filled"]["IncludeNextflowConfig"] is True and pdoc["filled"].get("NextflowProfile", "") == ""
    assert pdoc["reference_revisions"] == ["ref2"] and pdoc["input_dir"] == str(reads_dir) and pdoc["reference_dir"] == str(refs_dir)
    assert "--local-admin" in pdoc["next"] and "--write" in pdoc["next"] and "--preview-sha256" in pdoc["next"]
    assert not (root / "trial-bulk").exists()
    print("PASS  ordinary Bulk execution Pack (55 keys, 24 coords, 25 roles), old-draft reuse and review_only rejection")
    check_image_reuse(tool, binary, root, installed, dest, exec_dir, exec_lock, (*old_locks, lock), exec_report, old_site, launcher, legacy)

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
            check = subprocess.run([tool, "--production-review", example, "--lock-sha256", digest(example / "pack.lock.json"),
                                    "--check-images", root / "profile.json", root / "coordinates.json"],
                                   capture_output=True, text=True)
            assert check.returncode != 0 and "生产 Pack 声明或锁摘要不符" in check.stderr
    print("PASS  6 output + 50 image_only, unchanged roles and QC, no promotion with a replacement lock")
    if "--runner" in sys.argv:
        repo = source.parents[1]
        overlay = root / "overlay.json"
        # Exercise both selected declarations against the synthetic checkout.
        # The test version here only exercises mapping and installation, not a source audit.
        import runpy
        helper = runpy.run_path(str(tool))
        test = runpy.run_path(str(source / "site/test/execution.py"))
        header, *_ = helper["git_declaration"](test["inputs"](), test["SUFFIX"])
        header = re.sub(r'^  revision: .*$', '  revision: ' + pinned, header, flags=re.M)
        header = re.sub(r'^  entrypoint: .*$', '  entrypoint: marker.nf', header, flags=re.M)
        test_text, _, metadata = test["declare"](header, doc["entries"])
        test_dir = root / "test-exec"
        shutil.copytree(exec_dir / "upstream", test_dir / "upstream")
        shutil.copy(source / "site/test/dictionary.json", test_dir)
        (test_dir / "workflow.yaml").write_text(helper["with_coordinates"](test_text, metadata))
        subprocess.check_output([binary, "pack", "compile", test_dir, "--write", "--json"])
        target = repo / "cmd/helixweave/bulk_install_test.go"
        overlay.write_text(json.dumps({"Replace": {str(target): str(source / "testdata/install_images_test.go")}}))
        subprocess.run(["go", "test", "-overlay", overlay, "-v", "-count=1", "-run", "^TestPreparedDockerImages$",
                        "./cmd/helixweave"], cwd=repo, check=True, env=dict(
                            os.environ, GOPROXY="off", CGO_ENABLED="0", PREPARED_FIXTURES=str(root)))
        target = repo / "internal/runner/bulk_production_test.go"
        results = repo / "internal/bundle/bulk_results_test.go"
        contract = root / "bulk-results.json"
        contract.write_text(json.dumps(previous_contract))
        salmon = root / "salmon-results.json"
        salmon.write_text(json.dumps(exec_contract, separators=(",", ":")))
        overlay.write_text(json.dumps({"Replace": {str(target): str(source / "testdata/production_test.go"),
                                                   str(results): str(source / "testdata/results_test.go")}}))
        subprocess.run(["go", "test", "-overlay", overlay, "-v", "-count=1", "-run", "^TestBulk(ProductionReview|OrdinaryExecution|Salmon|TIN|Matrix)$",
                        "./internal/runner", "./internal/bundle"], cwd=repo, check=True, env=dict(
                            os.environ, GOPROXY="off", CGO_ENABLED="0", PRODUCTION_REVIEW_FIXTURE=str(dest),
                            BULK_RESULT_CONTRACT=str(contract), BULK_SALMON_CONTRACT=str(salmon),
                            BULK_EXECUTION_FIXTURE=str(previous), BULK_SALMON_FIXTURE=str(exec_dir), BULK_EXECUTION_PROFILE=str(changes),
                            BULK_EXECUTION_LEGACY=str(legacy_images),
                            BULK_REVIEW_INPUTS=str(source / "fixtures")))
    print("PASS  pinned offline checkout, independent Pack, import preview, failure and overwrite guards")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[2:] not in ([], ["--runner"]):
        sys.exit("Pass the path to the HelixWeave binary [--runner]")
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(strict=True), Path(tmp).resolve())
