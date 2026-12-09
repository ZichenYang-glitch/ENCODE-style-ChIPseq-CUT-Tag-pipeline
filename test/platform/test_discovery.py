from dataclasses import replace
from types import SimpleNamespace

import pytest

from encode_pipeline.platform import discovery
from helixweave.sdk import WorkflowMetadata, WorkflowSchema


class Plugin:
    def describe(self):
        return WorkflowMetadata(workflow_id="example", name="Example", version="1")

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
        )

        def describe(self):
            return replace(
                super().describe(), capabilities=WorkflowCapabilities(("execution",))
            )

        def capture_build_identity(self):
            return Result.success(self.identity)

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
    plugin.identity = replace(plugin.identity, plugin_name="substitute")
    assert provider.capture("example").is_failure
    path = str(tmp_path / "deployment-tool")
    settings = load_worker_settings({"HELIXWEAVE_ALLOWED_EXECUTABLES": path})
    runner = create_default_process_runner(registry=registry, settings=settings)
    assert runner._allowed_executables == (path,)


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
