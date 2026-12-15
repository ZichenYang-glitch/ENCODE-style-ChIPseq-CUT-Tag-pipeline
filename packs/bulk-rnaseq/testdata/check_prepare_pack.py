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


def check(binary, root):
    source = Path(__file__).resolve().parents[1]
    kit = root / "test kit"
    pack = kit / "packs" / source.name
    tool = pack / "site" / "prepare-pack"
    tool.parent.mkdir(parents=True)
    shutil.copy(source / "site" / tool.name, tool)
    (kit / "helixweave").symlink_to(binary)
    for name in ("dictionary.json", "workflow.yaml", "pack.lock.json", "workbench.schema.json"):
        shutil.copy(source / name, pack)

    installed, dest = root / "local repo", root / "new pack"
    shutil.copytree(source / "upstream", installed)
    env = {"PATH": os.defpath, "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": os.devnull}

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
    lock = digest(control / "pack.lock.json")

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
    workflow.write_text(text.replace(pinned, incomplete))
    assert "upstream commit or source tree mismatch" in prepare(dest).stderr and not dest.exists()

    updated = re.sub(r'^version: .*$', 'version: "2.0.0"', text, flags=re.M)
    workflow.write_text(re.sub(r'^  release: .*$', '  release: "9.0.1"', updated, flags=re.M))
    other = json.loads(prepare("other", success=True).stdout)
    assert other["version"] == "2.0.0+site.1" and other["upstream_release"] == "9.0.1"

    workflow.write_text(text)
    preview = snapshot(kit)
    result = prepare(dest.name, success=True)
    report = json.loads(result.stdout)
    assert digest(dest / "pack.lock.json") == lock
    assert digest(dest / "workbench.schema.json") == digest(control / "workbench.schema.json")
    assert "独立核准" in result.stderr and "PackLockSHA256" not in report
    assert report["PackDir"] == str(dest) and report["Entry"] == str(dest / "upstream" / entry.name)
    assert report["version"] == json.loads((control / "pack.lock.json").read_text())["version"]
    assert report["commit"] == pinned and report["entry_sha256"] == expected
    assert report["candidate_lock_sha256"] == lock and digest(Path(report["Entry"])) == expected
    assert (dest / "upstream/.git/HEAD").read_text().strip() == pinned
    assert not (dest / "upstream/.git/objects/info/alternates").exists()

    saved = snapshot(dest)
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
    print("PASS  pinned offline checkout, independent Pack, import preview, failure and overwrite guards")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Pass the path to the HelixWeave binary")
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(strict=True), Path(tmp).resolve())
