"""Tests for content-addressed workflow build identities."""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timezone
import os
from pathlib import Path

import pytest

from encode_pipeline.deployment.encode_release_archive import EncodeReleaseArchive
from encode_pipeline.platform.adapters import (
    CommandSpec,
    WorkflowAvailability,
    WorkflowCapabilities,
    WorkflowMetadata,
)
from encode_pipeline.platform.builds import WorkflowBuildIdentity
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Issue, Result
from encode_pipeline.services.defaults import create_default_workflow_registry
from encode_pipeline.services import workflow_builds as build_module
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider


WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"


class _IdentityAdapter:
    metadata = WorkflowMetadata(
        workflow_id="identity-adapter",
        name="Identity adapter",
        version="2.0.0",
        engines=("opaque-engine",),
    )
    capabilities = WorkflowCapabilities(
        supports=("validation", "workspace_plan", "command")
    )

    def __init__(self, callback):
        self._callback = callback

    def schema(self): ...
    def validate(self, inputs): ...
    def preview_dag(self, inputs): ...
    def plan_workspace(self, inputs, workspace): ...

    def build_command(self, plan, workspace):
        return Result.success(CommandSpec(argv=("unused",)))

    def extract_artifacts(self, inputs, workspace): ...

    def execution_availability(self):
        return WorkflowAvailability()

    def capture_build_identity(self):
        return self._callback()


class _AvailabilityIdentityAdapter(_IdentityAdapter):
    def __init__(self, callback, *, execution: str) -> None:
        super().__init__(callback)
        self.capabilities = WorkflowCapabilities(
            supports=(
                "validation",
                "input_authoring",
                "workspace_plan",
                "command",
            )
        )
        self._execution = execution

    def execution_availability(self) -> WorkflowAvailability:
        reason_code = {
            "available": "WORKFLOW_EXECUTION_READY",
            "not_configured": "WORKFLOW_EXECUTION_NOT_CONFIGURED",
            "unavailable": "WORKFLOW_EXECUTION_UNAVAILABLE",
        }[self._execution]
        return WorkflowAvailability(
            execution=self._execution,
            reason_code=reason_code,
        )


class _SnakemakeAdapterWithoutIdentity:
    metadata = WorkflowMetadata(
        workflow_id="other-snakemake",
        name="Other Snakemake",
        version="1.0.0",
        engines=("snakemake",),
    )
    capabilities = WorkflowCapabilities(supports=("validation",))

    def schema(self): ...
    def validate(self, inputs): ...
    def preview_dag(self, inputs): ...
    def plan_workspace(self, inputs, workspace): ...
    def build_command(self, plan, workspace): ...
    def extract_artifacts(self, inputs, workspace): ...


def _adapter_identity(**overrides) -> WorkflowBuildIdentity:
    values = {
        "workflow_id": "identity-adapter",
        "adapter_version": "2.0.0",
        "scheme": "adapter-lock-v1",
        "logical_entrypoint": "main.nf",
        "digest": "a" * 64,
        "captured_at": datetime.now(timezone.utc),
    }
    values.update(overrides)
    return WorkflowBuildIdentity(**values)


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


def test_build_identity_delegates_to_adapter_without_reading_project_root(tmp_path):
    identity = _adapter_identity()
    adapter = _IdentityAdapter(lambda: Result.success(identity))
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=(tmp_path / "absent").resolve(),
    )

    result = provider.capture(adapter.metadata.workflow_id)

    assert result.is_success
    assert result.value is identity


def test_default_project_root_uses_cwd_outside_a_source_checkout(
    tmp_path,
    monkeypatch,
):
    monkeypatch.setattr(build_module, "SOURCE_CHECKOUT_ROOT", None)
    monkeypatch.chdir(tmp_path)

    provider = WorkflowBuildIdentityProvider(WorkflowRegistry())

    assert provider.project_root == tmp_path


def test_build_provider_requires_registry_and_absolute_root():
    with pytest.raises(ValueError, match="registry must be a WorkflowRegistry"):
        WorkflowBuildIdentityProvider(None)
    with pytest.raises(ValueError, match="project_root must be an absolute"):
        WorkflowBuildIdentityProvider(WorkflowRegistry(), project_root=Path("relative"))


def test_missing_workflow_identity_has_operation_specific_errors():
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry())
    lookup = provider.capture("missing")
    admission = provider.capture_executable("missing")
    assert (
        lookup.is_failure
        and lookup.issues[0].code == "WORKFLOW_BUILD_WORKFLOW_NOT_FOUND"
    )
    assert (
        admission.is_failure
        and admission.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


@pytest.mark.parametrize(
    "change",
    [
        {"workflow_id": "missing"},
        {"version": "2.1.0"},
        {"engines": ("different",)},
    ],
)
def test_resolved_build_requires_matching_registration(change):
    registered = _IdentityAdapter(pytest.fail)
    bound = _IdentityAdapter(pytest.fail)
    bound.metadata = replace(registered.metadata, **change)
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))

    result = provider.capture_resolved_executable(bound)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_resolved_build_rechecks_execution_availability():
    registered = _AvailabilityIdentityAdapter(pytest.fail, execution="available")
    bound = _AvailabilityIdentityAdapter(pytest.fail, execution="unavailable")
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))
    result = provider.capture_resolved_executable(bound)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_resolved_build_requires_adapter_and_identity_protocols():
    registered = _IdentityAdapter(pytest.fail)
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([registered]))
    bound = _SnakemakeAdapterWithoutIdentity()
    bound.metadata = registered.metadata
    bound.capabilities = registered.capabilities
    bound.execution_availability = registered.execution_availability
    for candidate in (object(), bound):
        result = provider.capture_resolved_executable(candidate)
        assert (
            result.is_failure
            and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
        )


def test_successful_capture_with_malformed_identity_is_refused():
    adapter = _IdentityAdapter(lambda: Result.success({"digest": "invalid"}))
    provider = WorkflowBuildIdentityProvider(WorkflowRegistry([adapter]))
    result = provider.capture_executable(adapter.metadata.workflow_id)
    assert (
        result.is_failure
        and result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    )


def test_executable_adapter_identity_requires_current_execution_availability(
    tmp_path,
):
    adapter = _AvailabilityIdentityAdapter(
        lambda: Result.success(_adapter_identity()),
        execution="unavailable",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_executable(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_executable_adapter_identity_accepts_available_adapter_owned_identity(
    tmp_path,
):
    identity = _adapter_identity()
    adapter = _AvailabilityIdentityAdapter(
        lambda: Result.success(identity),
        execution="available",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_executable(adapter.metadata.workflow_id)

    assert result.is_success
    assert result.value is identity


def test_resolved_adapter_capture_uses_bound_identity_not_registered_identity(
    tmp_path,
):
    registered_identity = _adapter_identity(digest="a" * 64)
    bound_identity = _adapter_identity(digest="b" * 64)
    registered = _AvailabilityIdentityAdapter(
        lambda: Result.success(registered_identity),
        execution="available",
    )
    bound = _AvailabilityIdentityAdapter(
        lambda: Result.success(bound_identity),
        execution="available",
    )
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([registered]),
        project_root=tmp_path.resolve(),
    )

    result = provider.capture_resolved_executable(bound)

    assert result.is_success
    assert result.value is bound_identity


def test_non_encode_adapter_cannot_inherit_encode_source_identity(tmp_path):
    root = _project(tmp_path / "project")
    adapter = _SnakemakeAdapterWithoutIdentity()
    provider = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=root,
    )

    result = provider.capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_identity_rejects_mismatched_adapter_identity(tmp_path):
    adapter = _IdentityAdapter(
        lambda: Result.success(_adapter_identity(workflow_id="different"))
    )
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert result.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_build_identity_sanitizes_adapter_failure(tmp_path):
    secret = str(tmp_path / "private" / "asset-lock")
    adapter = _IdentityAdapter(
        lambda: Result.failure(
            [
                Issue(
                    code="PRIVATE_IDENTITY_FAILURE",
                    message=secret,
                    technical_message=secret,
                )
            ]
        )
    )
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert [issue.code for issue in result.issues] == [
        "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    ]
    assert secret not in str(result.issues[0].to_dict())


def test_build_identity_sanitizes_adapter_exception(tmp_path):
    secret = str(tmp_path / "private" / "asset-lock")

    def fail():
        raise RuntimeError(secret)

    adapter = _IdentityAdapter(fail)
    result = WorkflowBuildIdentityProvider(
        WorkflowRegistry([adapter]),
        project_root=tmp_path.resolve(),
    ).capture(adapter.metadata.workflow_id)

    assert result.is_failure
    assert [issue.code for issue in result.issues] == [
        "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"
    ]
    assert secret not in str(result.issues[0].to_dict())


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
