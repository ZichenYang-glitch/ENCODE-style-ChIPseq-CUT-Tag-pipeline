"""Public export, distribution closure and release policy contracts."""

import ast
from importlib.util import resolve_name
import json
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile

import pytest

import audit_public_release_sbom as audit
import export_public_repo as exporter


ROOT = Path(__file__).resolve().parents[2]
DEPLOYMENT = "encode_pipeline.deployment"


def test_public_modules_have_no_static_operator_imports():
    sources = [ROOT / "scripts/package_frontend_assets.py"]
    for directory in ("src/encode_pipeline", "src/helixweave", "containers/quickstart"):
        sources.extend((ROOT / directory).rglob("*.py"))
    for source in sources:
        if exporter.excluded(source.relative_to(ROOT).as_posix()):
            continue
        package = ".".join(source.relative_to(ROOT).parts[1:-1])
        for node in ast.walk(ast.parse(source.read_bytes())):
            names = []
            if isinstance(node, ast.ImportFrom):
                base = resolve_name("." * node.level + (node.module or ""), package)
                names = [base, *(base + "." + a.name for a in node.names)]
            elif isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            assert not any(
                n == DEPLOYMENT or n.startswith(DEPLOYMENT + ".") for n in names
            ), source


def git(root, *args):
    return subprocess.check_output(["git", "-C", root, *args], text=True).strip()


def test_export_selects_only_the_requested_commit_and_preserves_modes(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q")
    for name in exporter.EXCLUSIONS:
        path = repo / name.replace("*", "_fixture") / "private"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("internal")
    (repo / "pyproject.toml").write_text('[project]\nname = "example"\n')
    ui_includes = (
        "include src/encode_pipeline/frontend_assets/asset-manifest.json\n"
        "recursive-include src/encode_pipeline/frontend_assets/static *\n"
    )
    (repo / "MANIFEST.in").write_text(
        "include scripts/bootstrap_helixweave_operator.py\n" + ui_includes
    )
    (repo / "public").write_text("original")
    (repo / "public").chmod(0o755)
    (repo / "alias").symlink_to("public")
    (repo / "README.md").write_text("[archived note](docs/development/story.md)")
    git(repo, "add", ".")
    git(
        repo,
        "-c",
        "user.name=Test",
        "-c",
        "user.email=test@example.invalid",
        "commit",
        "-qm",
        "one",
    )
    revision = git(repo, "rev-parse", "HEAD")
    (repo / "public").write_text("changed")
    (repo / "untracked").touch()
    git(repo, "add", "public")
    git(
        repo,
        "-c",
        "user.name=Test",
        "-c",
        "user.email=test@example.invalid",
        "commit",
        "-qm",
        "two",
    )
    candidate = tmp_path / "candidate"
    receipt = exporter.export(repo, revision, candidate)
    assert receipt["source_commit"] == revision
    assert receipt["file_count"] == 5
    assert (candidate / "MANIFEST.in").read_text() == ui_includes
    assert receipt["excluded_paths_present"] == []
    assert (candidate / "alias").readlink() == Path("public")
    assert (candidate / "alias").read_text() == "original"
    assert (candidate / "public").stat().st_mode & 0o111
    assert not (candidate / ".git").exists()
    assert (candidate / "README.md").read_text() == "archived note (internal)"
    with pytest.raises(ValueError, match="already exists"):
        exporter.export(repo, revision, candidate)
    (repo / "README.md").write_text("[missing](oops.md)")
    git(
        repo,
        "-c",
        "user.name=Test",
        "-c",
        "user.email=test@example.invalid",
        "commit",
        "-qam",
        "bad link",
    )
    with pytest.raises(ValueError, match="broken link"):
        exporter.export(repo, "HEAD", tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_audit_built_candidate_and_reject_changed_inputs(
    tmp_path, frontend_release_dir
):
    candidate = tmp_path / "candidate"
    receipt = exporter.export(ROOT, "HEAD", candidate)
    git(candidate, "init", "-q")
    git(candidate, "add", ".")
    assert (
        len(git(candidate, "ls-files", "-z").split("\0")) - 1 == receipt["file_count"]
    )
    sbom = tmp_path / "bom.json"
    notices = candidate / "THIRD_PARTY_NOTICES"
    expected = notices.read_bytes()
    audit.main(
        [
            "--root",
            str(candidate),
            "--source-only",
            "--write-notices",
            "--sbom",
            str(sbom),
        ]
    )
    assert notices.read_bytes() == expected
    inventory = json.loads(sbom.read_bytes())
    assert inventory["bomFormat"] == "CycloneDX"
    records = inventory["components"]
    assert len({r["bom-ref"] for r in records}) == len(records)
    edges = {item["ref"]: set(item["dependsOn"]) for item in inventory["dependencies"]}
    runner_urls = {
        line
        for line in (candidate / "workflow/envs/runner.lock").read_text().splitlines()
        if line.startswith("https://")
    }
    expected_runner = {
        item["bom-ref"]
        for item in records
        if any(ref["url"] in runner_urls for ref in item.get("externalReferences", []))
    }
    assert len(expected_runner) == len(runner_urls)
    assert edges[audit.APPTAINER_RUNNER] == expected_runner | {
        "image:condaforge/miniforge3:24.11.3-0"
    }
    npm_lock = json.loads((candidate / "frontend/package-lock.json").read_bytes())
    assert {
        r["bom-ref"][4:] for r in records if r["bom-ref"].startswith("npm:")
    } == set(npm_lock["packages"])
    assert all(
        r["hashes"][0]["alg"] == "SHA-512"
        for r in records
        if r["bom-ref"].startswith("npm:node_modules/")
    )
    assert {
        "pytest",
        "openai",
        "alembic",
        "jsonschema",
        "httpcore",
        "snakemake-minimal",
    } <= {r["name"] for r in records}
    wheels = []
    dist = candidate / "frontend/dist"
    for variant in ("core", "ui"):
        if variant == "ui":
            shutil.copytree(frontend_release_dir / "static", dist)
            shutil.copyfile(
                candidate / "frontend/notices" / audit.UI_NOTICES,
                dist / audit.UI_NOTICES,
            )
        out = tmp_path / variant
        subprocess.run(
            [
                sys.executable,
                "-m",
                "pip",
                "wheel",
                "--no-index",
                "--no-deps",
                "--no-build-isolation",
                "-w",
                out,
                candidate,
            ],
            check=True,
            capture_output=True,
        )
        (wheel,) = out.glob("*.whl")
        wheels.append(str(wheel))
    args = [
        "--root",
        str(candidate),
        "--core-wheel",
        wheels[0],
        "--ui-wheel",
        wheels[1],
        "--dist",
        str(dist),
    ]
    audit.main(args)
    document = dist / audit.UI_NOTICES
    full_text = document.read_bytes()
    assert b"@codemirror/view@6.38.6" in full_text
    assert b"Marijn Haverbeke" in full_text
    document.write_bytes(full_text.replace(b"Marijn Haverbeke", b"anonymous"))
    with pytest.raises(ValueError, match="dist third-party notices"):
        audit.main(args)
    document.unlink()
    with pytest.raises(ValueError, match="dist third-party notices"):
        audit.main(args)
    document.write_bytes(full_text)
    altered_ui = tmp_path / "altered-ui.whl"
    with ZipFile(wheels[1]) as source, ZipFile(altered_ui, "w") as altered:
        for member in source.infolist():
            content = source.read(member)
            if member.filename == audit.STATIC + audit.UI_NOTICES:
                assert content == full_text
                content = b"MIT"
            altered.writestr(member, content)
    with pytest.raises(ValueError, match="UI wheel third-party notices"):
        audit.main([str(altered_ui) if arg == wheels[1] else arg for arg in args])
    definition = candidate / audit.APPTAINER_RUNNER
    approved = definition.read_text()
    for before, after in (
        (
            "From: condaforge/miniforge3:24.11.3-0",
            "From: condaforge/miniforge3:unreviewed",
        ),
        ("    workflow/envs/runner.lock ", "    workflow/envs/ci-fast.lock "),
        ("--file /opt/pipeline/workflow/envs/runner.lock", "--file /opt/other.lock"),
    ):
        assert approved.count(before) == 1
        definition.write_text(approved.replace(before, after))
        with pytest.raises(ValueError, match="Apptainer.runner.def"):
            audit.main(args)
    definition.write_text(approved)
    with ZipFile(wheels[0], "a") as archive:
        archive.writestr("unreviewed/vendored.py", "print(42)")
    with pytest.raises(ValueError, match="unreviewed wheel member"):
        audit.main(args)
    ignored = candidate / "src/encode_pipeline/frontend_assets/static"
    ignored.mkdir()
    with pytest.raises(ValueError, match="private path in candidate"):
        audit.main(args)
    ignored.rmdir()
    notices.write_text("stale")
    with pytest.raises(ValueError, match="stale THIRD_PARTY_NOTICES"):
        audit.main(["--root", str(candidate), "--source-only"])
    path = candidate / "frontend/package-lock.json"
    npm_lock["packages"]["node_modules/react"]["license"] = "NOASSERTION"
    path.write_text(json.dumps(npm_lock))
    with pytest.raises(ValueError):
        audit.npm_components(candidate)


def test_policy_distinguishes_reviewed_references_from_distributed_content():
    policy = audit.read_json(ROOT / audit.DATA / "policy.json")
    checker = audit.ContentAudit(policy)
    source = "src/encode_pipeline/frontend_assets/manifest.py"
    declaration = policy["references"][source]["lines"][0].encode()
    checker.check(source, declaration)
    with pytest.raises(ValueError, match="forbidden release content"):
        checker.check(
            source, declaration + b"\npayload = " + declaration.partition(b"=")[2]
        )
    with pytest.raises(ValueError, match="forbidden release content"):
        checker.check("assets/bundle.js", declaration)
    with pytest.raises(ValueError):
        checker.check("plugin.py", b"# SPDX-License-Identifier: LicenseRef-Unknown")
    with pytest.raises(ValueError, match="unrecognized license file"):
        checker.check("vendor/LICENSE.txt", b"special terms")
    with pytest.raises(ValueError, match="unreviewed npm package manifest"):
        checker.check("vendor/package.json", b'{"license":"unknown"}')


def test_incomplete_release_gate_and_unknown_container_install_fail(tmp_path):
    with pytest.raises(SystemExit):
        audit.main(["--root", str(tmp_path)])
    shutil.copytree(ROOT / "containers", tmp_path / "containers")
    runner = tmp_path / "containers/Dockerfile.runner"
    runner.write_text(runner.read_text() + "\nRUN pip install unreviewed\n")
    with pytest.raises(ValueError, match="container dependency definition changed"):
        audit.container_components(
            tmp_path, audit.read_json(ROOT / audit.DATA / "policy.json"), "test"
        )
