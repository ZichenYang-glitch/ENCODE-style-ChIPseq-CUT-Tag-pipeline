from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider
from encode_pipeline.platform import discovery
from helixweave.sdk import (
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


def test_distribution_name_cannot_grant_legacy_adapter_privileges(monkeypatch):
    plugin = SimpleNamespace(schema=Plugin().schema, validate=Plugin().validate)
    with pytest.raises(discovery.DiscoveryError, match="^ADAPTER_LOAD_FAILED$"):
        discover(
            monkeypatch,
            entry(lambda: lambda: plugin, "helixweave"),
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


@pytest.mark.parametrize("raises", [False, True])
def test_schema_failure_is_controlled(monkeypatch, raises):
    schema = Mock(
        return_value={},
        side_effect=discovery.DiscoveryError("/private/path") if raises else None,
    )
    plugin = Plugin()
    plugin.schema = schema
    with pytest.raises(
        discovery.DiscoveryError, match="^ADAPTER_LOAD_FAILED$"
    ) as error:
        discover(monkeypatch, entry(lambda: plugin))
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


def test_external_plugin_identity(monkeypatch):
    from datetime import datetime, timezone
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
    provider = WorkflowBuildIdentityProvider(registry)
    assert provider.capture("example").value == plugin.identity
    plugin.identity_changes = {"plugin_name": "substitute"}
    assert provider.capture("example").is_failure
    plugin.identity_changes = {"conda_lock_id": None}
    unpinned = provider.capture("example")
    assert unpinned.is_failure
    assert unpinned.issues[0].code == "WORKFLOW_BUILD_SOURCE_UNAVAILABLE"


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
