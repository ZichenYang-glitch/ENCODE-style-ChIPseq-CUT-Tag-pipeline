from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock, create_autospec

import pytest

from encode_pipeline.platform import discovery
from helixweave.sdk import (
    SDK_API_VERSION,
    AdapterDescriptor,
    WorkflowAvailability,
    WorkflowDescriptor,
    WorkflowMetadata,
    WorkflowSchema,
)


class Plugin:
    def describe(self):
        return WorkflowMetadata("example", "Example", "1", sdk_api_version="1.0.0")

    def schema(self):
        return WorkflowSchema()

    def validate(self, inputs):
        raise AssertionError("startup must not validate user data")


def discover(monkeypatch, *entries, **settings):
    installed = discovery.metadata.entry_points
    monkeypatch.setattr(
        discovery.metadata,
        "entry_points",
        lambda *, group: (
            entries if group == "helixweave.adapters" else installed(group=group)
        ),
    )
    return discovery.discover_registry(
        environ={"HELIXWEAVE_ALLOWED_ADAPTERS": "EXAMPLE_pkg", **settings}
    )


def entry(load, distribution="example.pkg"):
    return SimpleNamespace(
        dist=SimpleNamespace(name=distribution, version="1"), name="test", load=load
    )


def legacy_factory(schema, **declaration):
    metadata = WorkflowMetadata("example", "Example", "1", **declaration)
    adapter = SimpleNamespace(
        metadata=metadata,
        capabilities=metadata.capabilities,
        schema=schema,
        validate=Plugin().validate,
    )
    return discovery.BundledFactory(lambda _: adapter, trusted_commands=True)


def test_distribution_checked_before_import(monkeypatch, caplog):
    def forbidden():
        pytest.fail("unauthorized module loaded")

    registry = discover(
        monkeypatch,
        entry(forbidden, None),
        entry(forbidden, "other"),
        entry(lambda: Plugin),
    )
    assert registry.get("example").admitted_distribution == ("example-pkg", "1")
    assert caplog.text.count("ADAPTER_DISTRIBUTION_UNAUTHORIZED") == 2
    assert not registry.trusts_command_adapter(registry.get("example"))


@pytest.mark.parametrize("version", [None, "2.0.0", "1x", "1", "01.0.0"])
def test_incompatible_sdk(monkeypatch, version):
    plugin = Plugin()
    desc = replace(plugin.describe(), sdk_api_version=version)
    plugin.describe = lambda: desc
    with pytest.raises(discovery.DiscoveryError, match="^ADAPTER_SDK_INCOMPATIBLE$"):
        discover(monkeypatch, entry(lambda: plugin))


@pytest.mark.parametrize(
    "form", [WorkflowMetadata, WorkflowDescriptor, AdapterDescriptor]
)
@pytest.mark.parametrize(
    "declaration", [{}, {"sdk_api_version": "1.2.3"}], ids=["omitted", "declared"]
)
def test_external_sdk_version_declaration(monkeypatch, form, declaration):
    plugin = Plugin()
    if form is AdapterDescriptor:
        # This descriptor owns the declaration even when its metadata has a version.
        metadata = plugin.describe()
        description = AdapterDescriptor(metadata, metadata.capabilities, **declaration)
    else:
        metadata = WorkflowMetadata("example", "Example", "1", **declaration)
        description = metadata
        if form is WorkflowDescriptor:
            description = WorkflowDescriptor(
                metadata, "1.0.0", metadata.capabilities, None, WorkflowAvailability()
            )
    plugin.describe = lambda: description
    installed = entry(lambda: plugin)
    if declaration:
        registry = discover(monkeypatch, installed)
        assert registry.get("example").metadata.sdk_api_version == "1.2.3"
    else:
        with pytest.raises(
            discovery.DiscoveryError, match="^ADAPTER_SDK_INCOMPATIBLE$"
        ):
            discover(monkeypatch, installed)


def test_installed_bundled_schemas_are_checked_during_discovery(monkeypatch):
    from encode_pipeline.adapters.bulk_rnaseq.adapter import BulkRnaSeqWorkflowAdapter
    from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
    from encode_pipeline.adapters.hitrac_preprocess.adapter import (
        HiTracPreprocessAdapter,
    )

    checks = []
    for adapter_type in (
        EncodeStyleWorkflowAdapter,
        BulkRnaSeqWorkflowAdapter,
        HiTracPreprocessAdapter,
    ):
        check = create_autospec(adapter_type.schema, side_effect=adapter_type.schema)
        monkeypatch.setattr(adapter_type, "schema", check)
        checks.append(check)

    registry = discovery.discover_registry(environ={})
    for check in checks:
        check.assert_called_once()
        (adapter,) = check.call_args.args
        assert registry.get(adapter.metadata.workflow_id) is adapter
        assert adapter.metadata.sdk_api_version == SDK_API_VERSION


def test_legacy_metadata_fallback_is_limited_to_core_factory(monkeypatch):
    factory = legacy_factory(Plugin().schema)
    with pytest.raises(discovery.DiscoveryError, match="^ADAPTER_LOAD_FAILED$"):
        discover(monkeypatch, entry(lambda: factory))
    registry = discover(
        monkeypatch,
        entry(lambda: factory, "helixweave"),
        HELIXWEAVE_ALLOWED_ADAPTERS="helixweave",
    )
    adapter = registry.get("example")
    assert adapter.metadata.sdk_api_version == SDK_API_VERSION
    assert registry.trusts_command_adapter(adapter)


def test_bundled_legacy_rejects_incompatible_declared_version(monkeypatch):
    factory = legacy_factory(Plugin().schema, sdk_api_version="2.0.0")
    with pytest.raises(discovery.DiscoveryError, match="^ADAPTER_SDK_INCOMPATIBLE$"):
        discover(
            monkeypatch,
            entry(lambda: factory, "helixweave"),
            HELIXWEAVE_ALLOWED_ADAPTERS="helixweave",
        )


def test_post_load_scope_and_duplicate(monkeypatch):
    plugin = entry(lambda: Plugin)
    with pytest.raises(
        discovery.DiscoveryError, match="^ADAPTER_WORKFLOW_UNAUTHORIZED$"
    ):
        discover(monkeypatch, plugin, HELIXWEAVE_ALLOWED_WORKFLOWS="another")
    with pytest.raises(discovery.DiscoveryError, match="^ADAPTER_WORKFLOW_DUPLICATE$"):
        discover(monkeypatch, plugin, plugin)


@pytest.mark.parametrize("stage", ["load", "construct", "describe", "schema"])
def test_safe_plugin_failure(monkeypatch, stage):
    def fail():
        raise discovery.DiscoveryError("/private/path")

    plugin = Plugin()
    if stage in ("describe", "schema"):
        setattr(plugin, stage, fail)
    target = fail if stage == "construct" else plugin
    loader = fail if stage == "load" else lambda: target
    with pytest.raises(
        discovery.DiscoveryError, match="^ADAPTER_LOAD_FAILED$"
    ) as error:
        discover(monkeypatch, entry(loader))
    assert error.value.__context__ is None


@pytest.mark.parametrize(
    ("bundled", "raises"),
    [(False, False), (True, False), (True, True)],
    ids=["external-wrong-type", "bundled-wrong-type", "bundled-exception"],
)
def test_schema_failure_is_controlled(monkeypatch, bundled, raises):
    schema = Mock(
        return_value={},
        side_effect=discovery.DiscoveryError("/private/path") if raises else None,
    )
    if bundled:
        installed = entry(lambda: legacy_factory(schema), "helixweave")
    else:
        plugin = Plugin()
        plugin.schema = schema
        installed = entry(lambda: plugin)

    with pytest.raises(
        discovery.DiscoveryError, match="^ADAPTER_LOAD_FAILED$"
    ) as error:
        discover(
            monkeypatch, installed, HELIXWEAVE_ALLOWED_ADAPTERS="helixweave,example.pkg"
        )
    schema.assert_called_once_with()
    assert error.value.__context__ is None


def test_entry_name_filter_precedes_load(monkeypatch):
    def forbidden():
        pytest.fail("excluded entry point loaded")

    registry = discover(
        monkeypatch, entry(forbidden), HELIXWEAVE_ALLOWED_ENTRY_POINTS="other"
    )
    assert registry.list_metadata() == ()


def test_callable_instance_is_registered_without_invocation(monkeypatch):
    class CallablePlugin(Plugin):
        def __call__(self):
            pytest.fail("adapter instance called as factory")

    registry = discover(monkeypatch, entry(CallablePlugin))
    assert registry.has("example")


def test_descriptor_cannot_substitute_distribution_version(monkeypatch):
    installed = entry(lambda: Plugin)
    installed.dist.version = "0.9"
    with pytest.raises(
        discovery.DiscoveryError, match="^ADAPTER_DISTRIBUTION_VERSION_MISMATCH$"
    ):
        discover(monkeypatch, installed)


def test_external_plugin_runner_and_identity(monkeypatch, tmp_path):
    from datetime import datetime, timezone
    from encode_pipeline.services.defaults import (
        create_default_process_runner,
        create_default_workflow_build_identity_provider,
    )
    from encode_pipeline.workers.settings import load_worker_settings
    from helixweave.sdk import Result, WorkflowBuildIdentity, WorkflowCapabilities

    class ExecutingPlugin(Plugin):
        identity = WorkflowBuildIdentity(
            workflow_id="example",
            adapter_version="1",
            scheme="helixweave-identity-v1",
            logical_entrypoint="tool",
            captured_at=datetime.now(timezone.utc),
            digest=None,
            sdk_api_version="1.0.0",
            authoring_schema_version="1.0.0",
            workspace_schema_version="1.0.0",
            persistence_capability="v1",
            plugin_name="example.pkg",
            upstream_release="1",
            engine_version="1",
            conda_lock_id="example/runner-1.lock",
        )

        def __init__(self):
            self.identity_changes = {}

        def describe(self):
            return replace(
                super().describe(), capabilities=WorkflowCapabilities(("execution",))
            )

        def capture_build_identity(self):
            return Result.success(replace(self.identity, **self.identity_changes))

        def availability(self):
            raise AssertionError

        def plan_workspace(self, *args):
            raise AssertionError

        def build_command(self, *args):
            raise AssertionError

    plugin = ExecutingPlugin()
    registry = discover(monkeypatch, entry(lambda: plugin))
    assert "validation" in registry.get("example").capabilities.supports
    provider = create_default_workflow_build_identity_provider(registry)
    assert provider.capture("example").value == plugin.identity
    path = str(tmp_path / "deployment-tool")
    settings = load_worker_settings({"HELIXWEAVE_ALLOWED_EXECUTABLES": path})
    runner = create_default_process_runner(registry=registry, settings=settings)
    assert runner._allowed_executables == (path,)

    plugin.identity_changes = {"plugin_name": "substitute"}
    assert provider.capture("example").is_failure
    plugin.identity_changes = {"conda_lock_id": None}
    unpinned = provider.capture("example")
    assert unpinned.is_failure
    assert unpinned.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


def test_only_core_distribution_may_supply_worker_policy(monkeypatch):
    def forbidden():
        pytest.fail("non-core worker policy loaded")

    monkeypatch.setattr(
        discovery.metadata, "entry_points", lambda **kw: (entry(forbidden),)
    )
    with pytest.raises(discovery.DiscoveryError, match="^WORKER_POLICY_UNAVAILABLE$"):
        discovery.bundled_worker_policy()


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        ("/private/key", None),
        ("config.threads", "config.threads"),
        ("samples[3].sample_id", "samples[3].sample_id"),
    ],
)
def test_external_adapter_issues_are_path_free(monkeypatch, path, expected):
    from helixweave.sdk import Issue, Result, WorkflowInputs

    class DiagnosticPlugin(Plugin):
        def validate(self, inputs):
            return Result.failure(
                [
                    Issue(
                        "INVALID_INPUT",
                        "/private/source",
                        hint="/private/hint",
                        technical_message="/private/exception",
                        path=path,
                        context={"local": "/private/context"},
                    )
                ]
            )

    plugin = discover(monkeypatch, entry(lambda: DiagnosticPlugin())).get("example")
    result = plugin.validate(WorkflowInputs({}))
    assert result.is_failure and result.issues[0].code == "INVALID_INPUT"
    assert "/private" not in str(result.issues[0].to_dict())
    assert result.issues[0].path == expected
