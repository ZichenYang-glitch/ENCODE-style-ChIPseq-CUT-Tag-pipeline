"""Discovered SDK sample plans bind real catalog revisions at validation."""

from contextlib import contextmanager
from dataclasses import replace
from importlib import import_module
import os
from pathlib import Path
import shutil
import sys

import pytest
from sqlalchemy import select

from api_test_client import ApiTestClient
from conftest import seed_test_authentication
from encode_pipeline.api.main import create_app
from encode_pipeline.persistence.models import ValidatedInputSnapshotRow
from encode_pipeline.platform.discovery import DiscoveryError, discover_registry
from encode_pipeline.services.input_file_access import InputFileAccess
from encode_pipeline.services.managed_input_verification import (
    ManagedInputVerificationService,
)
import helixweave.sdk as sdk
from test_authoring_sample_plan_adapter import _draft, _managed_reads, _session_url


@pytest.fixture(autouse=True)
def installed_plugin(tmp_path, monkeypatch):
    """Expose a real distribution to importlib.metadata in this test only."""
    site = tmp_path / "site-packages"
    info = site / "sdk_sample_plan-1.0.0.dist-info"
    info.mkdir(parents=True)
    info.joinpath("METADATA").write_text(
        "Metadata-Version: 2.1\nName: sdk-sample-plan\nVersion: 1.0.0\n"
    )
    info.joinpath("entry_points.txt").write_text(
        "[helixweave.adapters]\nsample-plan = sdk_sample_plan_plugin:SamplePlanPlugin\n"
    )
    source = (
        Path(__file__).resolve().parents[1] / "fixtures" / "sdk_sample_plan_plugin.py"
    )
    shutil.copyfile(source, site / source.name)
    monkeypatch.syspath_prepend(str(site))
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ADAPTERS", "sdk-sample-plan")
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_ENTRY_POINTS", "sample-plan")
    monkeypatch.setenv("HELIXWEAVE_ALLOWED_WORKFLOWS", "sample-plan")
    yield
    sys.modules.pop("sdk_sample_plan_plugin", None)


@contextmanager
def _project(tmp_path):
    app = create_app()
    try:
        seed_test_authentication(app)
        root, project, sample, reads = _managed_reads(app, tmp_path)
        yield app, root, project, sample, reads["r1"]
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()


def _validate_plan(app, project, sample, file_revision):
    with ApiTestClient(app) as client:
        url = _session_url(client, project, "sample-plan")
        plan = {"sample_revision_id": sample, "file_revision": file_revision}
        saved = client.request(
            "PUT", url + "/draft", json=_draft(0, sample, None, [plan])
        )
        assert saved.status_code == 200, saved.text
        return client.post(
            url + "/validate",
            json={"expected_revision": saved.json()["draft_revision"]},
        )


def _omit_capability(monkeypatch, name):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    monkeypatch.setattr(
        plugin, "supports", tuple(item for item in plugin.supports if item != name)
    )


def _plugin_error(*args, **kwargs):
    raise RuntimeError("/private/plugin")


@pytest.mark.parametrize("field", ["container_digest", "container_images"])
@pytest.mark.parametrize(
    ("suffix", "admitted"),
    [
        pytest.param("@sha256:" + "ab" * 32, True, id="pinned"),
        pytest.param(":latest", False, id="tag"),
        pytest.param("@sha256:ab", False, id="truncated"),
    ],
)
def test_snapshot_requires_digest_pinned_plugin_images(
    tmp_path, monkeypatch, field, suffix, admitted
):
    image = "registry.example/tool" + suffix
    coordinate = (
        ("prepare=sha256:" + "cd" * 32, "analyse=" + image)
        if field == "container_images"
        else image
    )
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    capture = plugin.capture_build_identity

    def capture_images(self):
        identity = replace(
            capture(self).value, conda_lock_id=None, **{field: coordinate}
        )
        return sdk.Result.success(identity)

    monkeypatch.setattr(plugin, "capture_build_identity", capture_images)
    with _project(tmp_path) as (app, root, project, sample, revision):
        response = _validate_plan(app, project, sample, revision)
        if not admitted:
            _assert_refused(
                app, response, root, "VALIDATION_WORKFLOW_BUILD_UNAVAILABLE", status=503
            )
        else:
            assert response.status_code == 200, response.text
            snapshot_id = response.json()["snapshot"]["snapshot_id"]
            stored = app.state.persistence.repository.get_validated_input_snapshot(
                snapshot_id
            )
            assert getattr(stored.workflow_build_identity, field) == coordinate


@pytest.mark.parametrize("validator", ["declared", "undeclared", "raises"])
def test_sample_plan_snapshot_holds_verified_file(tmp_path, monkeypatch, validator):
    if validator == "undeclared":
        _omit_capability(monkeypatch, sdk.MANAGED_INPUT_VALIDATION_CAPABILITY)
    elif validator == "raises":
        plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
        monkeypatch.setattr(plugin, "validate_managed_input_uses", _plugin_error)

    with _project(tmp_path) as (app, root, project, sample, revision):
        adapter = app.state.registry.get("sample-plan")
        assert adapter.admitted_distribution == ("sdk-sample-plan", "1.0.0")
        assert isinstance(adapter, sdk.ManagedInputBindingAdapter)
        assert isinstance(adapter, sdk.ManagedInputUseValidatingAdapter) == (
            validator != "undeclared"
        )

        held = {}
        bind = InputFileAccess.bind_candidate
        repository = app.state.persistence.repository
        store = repository.create_validated_input_snapshot

        def bind_candidate(access, expected, candidate):
            fd = bind(access, expected, candidate)
            held[expected.input_file_revision_id] = fd
            return fd

        def store_while_bound(*args, **kwargs):
            leaf = root / "reads" / "s1.fastq.gz"
            assert os.path.samestat(os.fstat(held[revision]), leaf.stat())
            return store(*args, **kwargs)

        monkeypatch.setattr(InputFileAccess, "bind_candidate", bind_candidate)
        monkeypatch.setattr(
            repository, "create_validated_input_snapshot", store_while_bound
        )
        response = _validate_plan(app, project, sample, revision)

        assert response.status_code == 200, response.text
        assert response.json()["ok"]
        assert str(root) not in response.text
        snapshot = response.json()["snapshot"]
        assert snapshot["project_id"] == project.project_id
        assert snapshot["sample_revision_ids"] == [sample]
        assert snapshot["input_binding"]["fully_managed"]
        assert snapshot["input_binding"]["input_uses"][0][
            "input_file_revision_ids"
        ] == [revision]
        stored = repository.get_validated_input_snapshot(snapshot["snapshot_id"])
        binding = repository.get_validated_input_use_binding(stored.snapshot_id)
        assert (
            binding.contract_mode is sdk.InputBindingContractMode.DECLARED_INPUT_USES_V1
        )
        (use,) = binding.input_uses
        (member,) = use.members
        assert (use.key, use.occurrence, member.input_file_revision_id) == (
            "sample-a",
            0,
            revision,
        )
        verification = ManagedInputVerificationService(
            run_repository=repository,
            input_registry_repository=app.state.persistence.input_registry_repository,
            storage_pool_config_path=tmp_path / "pools.json",
        ).verify_binding(stored.to_workflow_inputs(), binding, adapter)
        if validator == "declared":
            assert verification.is_success, verification.issues
        else:
            assert [issue.code for issue in verification.issues] == [
                "MANAGED_INPUT_VERIFICATION_FAILED"
            ]
            assert "/private/plugin" not in str(verification.issues)


@pytest.mark.parametrize(
    "method",
    ["declare_input_uses", "locate_managed_input_path", "validate_managed_input_uses"],
)
def test_missing_declared_operation_refuses_discovery(monkeypatch, method):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    monkeypatch.delattr(plugin, method)
    with pytest.raises(DiscoveryError, match="^ADAPTER_LOAD_FAILED$"):
        discover_registry()


def _assert_refused(app, response, root, code, *, status=409):
    assert response.status_code == status, response.text
    body = response.json()
    assert body["ok"] is False
    assert body["snapshot"] is None
    assert [issue["code"] for issue in body["issues"]] == [code]
    assert str(root) not in response.text
    assert "/private/plugin" not in response.text
    with app.state.persistence.engine.connect() as connection:
        assert (
            connection.scalar(select(ValidatedInputSnapshotRow.snapshot_id).limit(1))
            is None
        )


def test_sample_plan_without_declared_binding_refuses_selection(tmp_path, monkeypatch):
    _omit_capability(monkeypatch, sdk.MANAGED_INPUT_BINDING_CAPABILITY)
    with _project(tmp_path) as (app, root, project, sample, revision):
        adapter = app.state.registry.get("sample-plan")
        assert not hasattr(adapter, "declare_input_uses")
        assert not hasattr(adapter, "locate_managed_input_path")
        response = _validate_plan(app, project, sample, revision)
        _assert_refused(app, response, root, "INPUT_USE_CAPABILITY_UNAVAILABLE")


@pytest.mark.parametrize(
    "problem",
    ["missing_revision", "missing_selection", "missing_file", "different_file"],
)
def test_workflow_validation_refuses_invalid_input(tmp_path, problem):
    with _project(tmp_path) as (app, root, project, sample, revision):
        selected = "inpfr_" + "0" * 32 if problem == "missing_revision" else revision
        selection = {
            "input_use_key": "sample-a",
            "occurrence": 0,
            "input_file_revision_ids": [selected],
        }
        source = root / "reads" / "s1.fastq.gz"
        if problem == "missing_file":
            source.unlink()
        elif problem == "different_file":
            source = shutil.copyfile(source, source.with_name("copy.fastq.gz"))
        with ApiTestClient(app) as client:
            response = client.post(
                "/api/v1/workflows/sample-plan/validate",
                json={
                    "config": {},
                    "samples": [{"library": "sample-a", "source": str(source)}],
                    "project_id": project.project_id,
                    "sample_revision_ids": [sample],
                    "input_selections": []
                    if problem == "missing_selection"
                    else [selection],
                },
            )
        _assert_refused(app, response, root, "INPUT_BINDING_SELECTION_INVALID")


def test_undeclared_use_cannot_be_bound(tmp_path, monkeypatch):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    empty = sdk.AdapterInputUseContract("library-v1", (), allows_mixed=False)
    monkeypatch.setattr(
        plugin, "declare_input_uses", lambda *args: sdk.Result.success(empty)
    )
    with _project(tmp_path) as (app, root, project, sample, revision):
        response = _validate_plan(app, project, sample, revision)
        _assert_refused(app, response, root, "INPUT_BINDING_SELECTION_INVALID")


def test_file_changed_during_validation_refuses_snapshot(tmp_path, monkeypatch):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    validate = plugin.validate

    def change_file(self, inputs):
        result = validate(self, inputs)
        Path(inputs.samples[0]["source"]).write_bytes(b"changed during validation")
        return result

    monkeypatch.setattr(plugin, "validate", change_file)
    with _project(tmp_path) as (app, root, project, sample, revision):
        response = _validate_plan(app, project, sample, revision)
        _assert_refused(app, response, root, "INPUT_BINDING_SELECTION_INVALID")


@pytest.mark.parametrize(
    ("method", "code"),
    [
        ("declare_input_uses", "INPUT_USE_CAPABILITY_UNAVAILABLE"),
        ("locate_managed_input_path", "INPUT_BINDING_SELECTION_INVALID"),
    ],
)
def test_plugin_exception_is_a_controlled_validation_failure(
    tmp_path, monkeypatch, method, code
):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    monkeypatch.setattr(plugin, method, _plugin_error)
    with _project(tmp_path) as (app, root, project, sample, revision):
        response = _validate_plan(app, project, sample, revision)
        _assert_refused(app, response, root, code)


@pytest.mark.parametrize(
    "failure", [_plugin_error, lambda *a, **kw: {"error": "/private/plugin"}]
)
def test_malformed_sample_selections_refuse_validation(tmp_path, monkeypatch, failure):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    monkeypatch.setattr(plugin, "describe_workflow_sample_inputs", failure)
    with _project(tmp_path) as (app, root, project, sample, revision):
        response = _validate_plan(app, project, sample, revision)
        _assert_refused(app, response, root, "WORKFLOW_SAMPLE_PLAN_INVALID", status=200)


def test_schema_fault_after_admission_uses_public_error_response(tmp_path, monkeypatch):
    plugin = import_module("sdk_sample_plan_plugin").SamplePlanPlugin
    original = plugin.schema
    broken = False

    def schema(self):
        if broken:
            raise RuntimeError("/private/plugin TOKEN=private")
        return original(self)

    monkeypatch.setattr(plugin, "schema", schema)
    with _project(tmp_path) as (app, root, *_):
        broken = True
        response = ApiTestClient(app).get("/api/v1/workflows/sample-plan/schema")
        assert response.status_code == 500
        assert response.json()["issues"][0]["code"] == "INTERNAL_SERVER_ERROR"
        assert all(
            marker not in response.text
            for marker in (str(root), "/private/plugin", "TOKEN=", "Traceback")
        )
