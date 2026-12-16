"""Exercise --bulk-test --test-source with inert markers in a disposable kit."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BULK = Path("packs/bulk-rnaseq")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def check(binary, root):
    kit, repo, draft, dest = (root / name for name in ("kit", "local git", "draft", "source review"))
    bulk = kit / BULK
    shutil.copytree(REPO / BULK, bulk)
    start = shutil.copy(HERE / "start-site", kit)
    (kit / "helixweave").symlink_to(binary)
    template = bulk / "site/test/inputs.yaml"
    manifest = template.with_name("task-candidate.json")
    generator = REPO / BULK / "site/test/task_candidate.py"
    manifest.write_bytes(subprocess.check_output([sys.executable, "-IB", generator]))
    original = read(manifest)["candidate"]
    modes = original["engine"]["processes"]
    assert len(modes) == 13 and set(modes.values()) == {"image_only"}

    def run(*args, code=0):
        result = subprocess.run(args, cwd=kit, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=30)
        assert result.returncode == code and "Traceback" not in result.stderr, result
        return result

    def prepare(folder=dest, source=repo, code=1):
        return run(start, "--prepare", folder, "--bulk-test", "--test-source", source, code=code)

    run(start, "--prepare", draft, "--bulk-test")
    old = read(draft / "test-checks.json")
    assert "commit" not in old and not (draft / "pack/upstream/.git").exists()
    run(start, "--prepare", dest, "--test-source", repo, code=2)
    run(start, "--prepare", dest, "--bulk-test", "--test-source", "", code=2)
    run(start, "--prepare", dest, "--bulk", "a", "b", "--test-source", repo, code=2)
    assert "本地离线 Git" in prepare(source="https://invalid.example/offline").stderr
    shutil.copytree(bulk / "upstream", repo)
    (repo / "main.nf").write_text("// inert entry\n")
    (repo / "nextflow.config").write_text("// inert config\n")
    env = dict(PATH=os.defpath, GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull,
               GIT_AUTHOR_DATE="2000-01-01T00:00:00Z", GIT_COMMITTER_DATE="2000-01-01T00:00:00Z")

    def git(*args):
        return subprocess.check_output(["git", "-c", "user.name=Fixture", "-c", "user.email=test@example.invalid",
                                        *args], cwd=repo, env=env, text=True).strip()

    git("init", "-q", "--template=")
    git("add", ".")
    git("commit", "-qm", "missing named config")
    missing = git("rev-parse", "HEAD")
    (repo / "conf").mkdir()
    (repo / "conf/test.config").write_text("// test marker\n")
    git("add", ".")
    git("commit", "-qm", "inert test source")
    pin = git("rev-parse", "HEAD")
    assert original["commit"] in prepare().stderr and not dest.exists()
    print("PASS  no implicit source, mixed modes, URL and absent shipped commit refused")

    # Only these copies receive synthetic pins. The launcher has no revision override.
    text = template.read_text()
    names = ("main.nf", "nextflow.config", "conf/test.config")
    hashes = {name: digest(repo / name) for name in names}

    def bind(commit, changed=None):
        template.write_text(text.replace(original["commit"], commit))
        sources = dict(hashes)
        if changed:
            sources[changed] = "0" * 64
        candidate = dict(original, commit=commit, inputs_sha256=digest(template), sources=sources)
        raw = json.dumps(candidate, sort_keys=True, separators=(",", ":")).encode()
        manifest.write_text(json.dumps(dict(candidate=candidate, candidate_sha256=hashlib.sha256(raw).hexdigest())))

    bind(missing)
    assert "conf/test.config" in prepare().stderr and not dest.exists()
    for name in names:
        bind(pin, name)
        assert "摘要" in prepare().stderr and not dest.exists()
    bind(pin)
    loose = root / "loose files"
    shutil.copytree(repo, loose, ignore=shutil.ignore_patterns(".git"))
    assert "本地检出" in prepare(source=loose).stderr and not dest.exists()
    # A non-strict Git fetch also tries <directory>.git, even when the
    # requested directory contains only loose files.
    bare = loose.with_suffix(".git")
    git("clone", "-q", "--bare", "--no-local", repo, bare)
    linked = root / "linked"
    git("worktree", "add", "-q", "--detach", linked, pin)
    for folder in (loose, repo / "conf", bare / "objects"):
        assert "本地检出" in prepare(source=folder).stderr and not dest.exists()
    nested = repo / "nested"
    assert "本地检出" in prepare(nested, repo / ".git").stderr and not nested.exists()
    template.write_text(text)
    assert "声明" in prepare().stderr and not dest.exists()
    bind(pin)
    (root / "alias").symlink_to(repo)
    for folder in (root / "alias/nested", kit / "nested"):
        prepare(folder)
        assert not folder.exists()
    print("PASS  loose files, missing named config, mismatched entry, configs and declaration, nested destinations")

    def snapshot(folder):
        return {p.relative_to(folder): digest(p) for p in folder.rglob("*") if p.is_file()}

    before = snapshot(repo), snapshot(bulk)
    assert "ready=false" in prepare(code=0).stdout
    site, report = read(dest / "site.json"), read(dest / "test-checks.json")
    profile = read(Path(site["SiteProfile"]))
    pack = dest / "pack"
    source = pack / "upstream"
    lock = digest(pack / "pack.lock.json")
    for draft_report in (old, report):
        notice = " ".join(draft_report["pending"])
        assert "候选锁不能授权执行" in notice and "--local-admin" in notice and "--approval LOCK" in notice
    assert report["candidate_lock_sha256"] == lock != old["candidate_lock_sha256"]
    assert old["version"] == "1.0.0-alpha.4.test.1.input.1" and old["ready"] is False
    assert report["version"] == "1.0.0-alpha.4.test.1.source.2" and report["ready"] is False
    for folder in (draft / "pack", pack):
        declaration = folder / "workflow.yaml"
        assert declaration.read_text().splitlines().count("review_only: true") == 1
        assert digest(declaration) == read(folder / "pack.lock.json")["files"]["workflow.yaml"]
    assert report["pack_id"] == "bulk-rnaseq-test" and report["commit"] == pin
    assert report["config_sha256"] == {name: hashes[name] for name in names[1:]}
    assert report["entry_sha256"] == hashes["main.nf"] and not (source / ".git/objects/info/alternates").exists()
    assert site["PackDir"] == str(pack) and site["PackLockSHA256"] == "<independent-test-pack-lock-sha256>"
    assert profile["Entry"] == str(source / "main.nf") and profile["NextflowProfile"] == "test"
    assert profile["IncludeNextflowConfig"] and profile["TaskImages"] == {} and profile["Profile"].startswith("<")
    assert profile["TableValidator"]["SHA256"] == digest(binary)
    assert "未绑定完整 Git" not in json.dumps(report, ensure_ascii=False)
    saved = snapshot(dest)
    assert "已存在" in prepare().stderr
    replay = root / "replay"
    prepare(replay, code=0)
    assert read(replay / "test-checks.json") == report
    assert digest(replay / "pack/pack.lock.json") == lock
    for origin in (bare, linked):
        folder = root / (origin.name + " review")
        prepare(folder, origin, code=0)
        assert read(folder / "test-checks.json") == report
        assert digest(folder / "pack/pack.lock.json") == lock
    print("PASS  explicit worktree, linked worktree and bare roots only, no suffix or parent lookup")
    for args in ((), ("--bootstrap", "alice")):
        assert "禁止建号和启动" in run(start, *args, dest / "site.json", code=1).stderr
    for invalid in (site["PackLockSHA256"], old["candidate_lock_sha256"], digest(bulk / "pack.lock.json")):
        reply = json.loads(run(binary, "pack", "import", pack, "--config", dest / "site.json",
                               "--lock-sha256", invalid, "--json", code=1).stdout)
        assert reply["code"] == "LOCK_INVALID" and reply["written"] is False
    assert saved == snapshot(dest) and before == (snapshot(repo), snapshot(bulk))
    print("PASS  repeatable candidate, no approval, mixed locks, overwrite, bootstrap and start refused")
    print("Marker commit", pin, "candidate lock", lock, flush=True)

    repo.rename(root / "removed origin")
    compiled = json.loads(run(binary, "pack", "compile", pack, "--json").stdout)
    control = json.loads(run(binary, "pack", "compile", draft / "pack", "--json").stdout)
    assert compiled["lock"] == read(pack / "pack.lock.json")
    assert compiled["lock"]["files"]["upstream/main.nf"] == report["entry_sha256"]
    assert compiled["parameter_catalog"] == control["parameter_catalog"]
    contract = compiled["result_contract"]
    assert contract["source"] == dict(commit=pin, entry_sha256=report["entry_sha256"])
    assert "processes" not in contract
    for key in ("roles", "metrics"):
        assert contract[key] == control["result_contract"][key]
    for name in (*names, ".git/HEAD"):
        path = source / name
        raw = path.read_bytes()
        path.write_bytes(b"X" + raw[1:])
        assert "source tree mismatch" in run(binary, "pack", "compile", pack, "--json", code=1).stdout
        path.write_bytes(raw)
    print("PASS  independent checkout, original parameters and synthetic rules, source drift refused", flush=True)

    overlay = root / "overlay.json"
    target = REPO / "cmd/helixweave/bulk_source_test.go"
    overlay.write_text(json.dumps({"Replace": {str(target): str(HERE / "testdata/bulk_source_test.go")}}))
    subprocess.run(["go", "test", "-overlay", overlay, "-count=1", "-v", "-run", "^TestBulkSourceReview$",
                    "./cmd/helixweave"], cwd=REPO, check=True,
                   env=dict(os.environ, GOPROXY="off", CGO_ENABLED="0", BULK_SOURCE_FIXTURE=str(root)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Pass the path to the HelixWeave binary")
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(strict=True), Path(tmp).resolve())
