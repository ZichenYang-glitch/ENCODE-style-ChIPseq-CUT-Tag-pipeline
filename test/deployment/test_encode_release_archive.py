"""Lab release archive content and identity contracts."""

import os
from pathlib import Path


from encode_pipeline.deployment.encode_release_archive import EncodeReleaseArchive
from encode_pipeline.services.defaults import create_default_workflow_registry


WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"


def _project(root: Path, *, marker: str = "same") -> Path:
    files = {
        "pyproject.toml": f"[project]\nname = {marker!r}\n",
        "src/encode_pipeline/__init__.py": f'__version__ = "0.0.0"\n# {marker}\n',
        "src/encode_pipeline/qc/__init__.py": f"# {marker}\n",
        "src/encode_pipeline/qc/contract.py": f"CONTRACT = {marker!r}\n",
        "src/encode_pipeline/qc/histone.py": f"HISTONE = {marker!r}\n",
        "src/encode_pipeline/qc/policy.py": f"POLICY = {marker!r}\n",
        "src/encode_pipeline/errors.py": "class ValidationError(Exception):\n    pass\n",
        "src/encode_pipeline/config/__init__.py": f"# {marker}\n",
        "src/encode_pipeline/samples/__init__.py": f"# {marker}\n",
        "src/encode_pipeline/runtime.py": f"VALUE = {marker!r}\n",
        "src/encode_pipeline/adapters/encode_qc.py": f"CATALOG = {marker!r}\n",
        "workflow/Snakefile": (
            f"# {marker}\n"
            "# scripts/tool.py scripts/tool.sh scripts/qc_common.py\n"
            "rule all:\n    input: []\n"
        ),
        "workflow/rules/main.smk": f"# {marker}\n",
        "workflow/schemas/config.schema.json": '{"type":"object"}\n',
        "workflow/envs/tool.lock": f"# {marker}\n",
        "profiles/default/config.yaml": "cores: 1\n",
        "scripts/tool.py": f"VALUE = {marker!r}\n",
        "scripts/tool.sh": f"#!/bin/sh\n# {marker}\n",
        "scripts/qc_common.py": f"VALUE = {marker!r}\n",
        "scripts/source_provenance.py": f"# {marker}\n",
    }
    for relative_path, contents in files.items():
        path = root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(contents, encoding="utf-8")
    return root


def _capture(root: Path):
    return EncodeReleaseArchive(
        create_default_workflow_registry(),
        project_root=root,
    ).capture_release_bundle(WORKFLOW_ID)


def test_encode_runtime_build_digest_matches_release_golden(tmp_path, monkeypatch):
    # Use the original golden's inventory bytes at the new resource location.
    inventory = tmp_path / "artifact-inventory.yaml"
    inventory.write_bytes(b"artifacts: []\n")
    monkeypatch.setattr(
        "encode_pipeline.deployment.encode_release_archive.catalog_resource",
        lambda: inventory,
    )
    result = _capture(_project(tmp_path / "project"))

    assert result.is_success
    # The adapter version is framed into this identity; this golden is for 0.4.1.
    assert result.value.digest == (
        "2801f5ad220b2028952af6d0d7bc022a1ef73683bafc43df4ca367403f2b0849"
    )


def test_source_manifest_includes_the_shared_qc_runtime_closure(tmp_path):
    root = _project(tmp_path / "project")
    manifest = dict(
        EncodeReleaseArchive(
            create_default_workflow_registry(),
            project_root=root,
        ).source_manifest()
    )

    assert "scripts/qc_common.py" in manifest
    assert "scripts/source_provenance.py" in manifest
    assert "pyproject.toml" in manifest
    assert {
        logical_path for logical_path in manifest if logical_path.startswith("src/")
    } == {
        "src/encode_pipeline/__init__.py",
        "src/encode_pipeline/errors.py",
        "src/encode_pipeline/config/__init__.py",
        "src/encode_pipeline/qc/__init__.py",
        "src/encode_pipeline/qc/contract.py",
        "src/encode_pipeline/qc/histone.py",
        "src/encode_pipeline/qc/policy.py",
        "src/encode_pipeline/samples/__init__.py",
    }


def test_build_digest_covers_the_shared_qc_contract(tmp_path):
    root = _project(tmp_path / "project")
    before = _capture(root)
    (root / "src/encode_pipeline/qc/contract.py").write_text(
        "CONTRACT = 'changed'\n",
        encoding="utf-8",
    )
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert not before.value.matches(after.value)


def test_build_capture_rejects_missing_shared_qc_contract(tmp_path):
    root = _project(tmp_path / "project")
    (root / "src/encode_pipeline/qc/contract.py").unlink()

    result = _capture(root)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_digest_is_stable_across_absolute_roots_and_mtimes(tmp_path):
    first_root = _project(tmp_path / "first")
    second_root = _project(tmp_path / "second")
    os.utime(second_root / "workflow" / "Snakefile", (1, 1))

    first = _capture(first_root)
    second = _capture(second_root)

    assert first.is_success
    assert second.is_success
    assert first.value.matches(second.value)


def test_build_digest_changes_when_controlled_source_changes(tmp_path):
    root = _project(tmp_path / "project")
    before = _capture(root)
    (root / "scripts" / "tool.py").write_text("VALUE = 'changed'\n", encoding="utf-8")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert not before.value.matches(after.value)


def test_build_digest_changes_when_packaged_artifact_inventory_changes(
    tmp_path, monkeypatch
):
    root = _project(tmp_path / "project")
    inventory = tmp_path / "artifact-inventory.yaml"
    inventory.write_bytes(b"artifacts: []\n")
    monkeypatch.setattr(
        "encode_pipeline.deployment.encode_release_archive.catalog_resource",
        lambda: inventory,
    )
    before = _capture(root)
    inventory.write_text(
        "artifacts:\n- id: changed\n",
        encoding="utf-8",
    )
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert not before.value.matches(after.value)


def test_build_digest_does_not_mix_platform_python_into_runtime_identity(tmp_path):
    root = _project(tmp_path / "project")
    before = _capture(root)
    (root / "src/encode_pipeline/adapters/encode_qc.py").write_text(
        "CATALOG = 'changed'\n",
        encoding="utf-8",
    )
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert before.value.matches(after.value)


def test_build_digest_does_not_mix_operator_scripts_into_runtime_identity(tmp_path):
    root = _project(tmp_path / "project")
    operator_script = root / "scripts" / "bootstrap_helixweave_operator.py"
    operator_script.write_text("VALUE = 'first'\n", encoding="utf-8")
    before = _capture(root)
    operator_script.write_text("VALUE = 'second'\n", encoding="utf-8")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert before.value.matches(after.value)


def test_build_digest_covers_workflow_files_without_known_suffixes(tmp_path):
    root = _project(tmp_path / "project")
    source = root / "workflow" / "scripts" / "analysis.R"
    source.parent.mkdir()
    source.write_text("VALUE <- 1\n", encoding="utf-8")
    before = _capture(root)
    source.write_text("VALUE <- 2\n", encoding="utf-8")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert not before.value.matches(after.value)


def test_build_digest_ignores_cache_and_pyc_files(tmp_path):
    root = _project(tmp_path / "project")
    before = _capture(root)
    cache = root / "workflow" / "__pycache__"
    cache.mkdir()
    (cache / "runtime.cpython-313.pyc").write_bytes(b"generated")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert before.value.matches(after.value)


def test_build_digest_includes_all_default_profile_files(tmp_path):
    root = _project(tmp_path / "project")
    profile_marker = root / "profiles" / "default" / "runtime-flags"
    profile_marker.write_text("first\n", encoding="utf-8")
    before = _capture(root)
    profile_marker.write_text("second\n", encoding="utf-8")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert not before.value.matches(after.value)


def test_build_digest_uses_only_top_level_execution_scripts(tmp_path):
    root = _project(tmp_path / "project")
    nested_script = root / "scripts" / "internal" / "helper.py"
    nested_script.parent.mkdir()
    nested_script.write_text("VALUE = 'first'\n", encoding="utf-8")
    before = _capture(root)
    nested_script.write_text("VALUE = 'second'\n", encoding="utf-8")
    after = _capture(root)

    assert before.is_success
    assert after.is_success
    assert before.value.matches(after.value)


def test_build_capture_rejects_missing_required_source(tmp_path):
    root = _project(tmp_path / "project")
    (root / "workflow" / "Snakefile").unlink()

    result = _capture(root)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    assert str(root) not in str(result.issues[0].to_dict())


def test_build_capture_rejects_missing_referenced_runtime_script(tmp_path):
    root = _project(tmp_path / "project")
    (root / "scripts" / "tool.py").unlink()

    result = _capture(root)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_capture_requires_checkout_loader_named_by_legacy_snakefile(tmp_path):
    root = _project(tmp_path / "project")
    (root / "workflow/Snakefile").write_text(
        'loader = Path(workflow.basedir).parent / "scripts" / "source_provenance.py"\n'
    )
    (root / "scripts/source_provenance.py").unlink()
    assert _capture(root).issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_capture_rejects_nested_runtime_script_reference(tmp_path):
    root = _project(tmp_path / "project")
    with (root / "workflow" / "Snakefile").open("a", encoding="utf-8") as handle:
        handle.write("# scripts/internal/helper.py\n")

    result = _capture(root)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_capture_rejects_symlinked_source(tmp_path):
    root = _project(tmp_path / "project")
    target = root / "scripts" / "tool.py"
    backing = root / "scripts" / "tool-target.py"
    target.rename(backing)
    target.symlink_to(backing)

    result = _capture(root)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
