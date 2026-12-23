"""Non-Result SDK operations provide only values their consumers can use."""

from dataclasses import replace

import pytest

from helixweave import sdk
from encode_pipeline.platform.registry import WorkflowRegistry
from helixweave._plugin_values import PluginOperationError
from encode_pipeline.services.authoring import _sample_plan_adapter
from encode_pipeline.platform.authoring import AuthoringRejected


OFFER = sdk.TrackArtifact("artifact-1", "signal", "signal.bw")
TRACK = sdk.TrackDescriptor(
    "artifact-1",
    "bigwig",
    "signal",
    "signal",
    "original",
    "Signal",
    "Read coverage.",
    "coverage",
    True,
)
FIELD = sdk.AuthoringField(
    "config.limit", "Limit", "config", "limit", sdk.FieldConstraint("integer", 1, 10)
)
PROJECTION = sdk.AuthoringFieldProjection(
    (FIELD,), (sdk.IssueLabel("VALUE_INVALID", "Value invalid."),)
)
PLAN = [{"sample_revision_id": "smpr_" + "1" * 32}]


class Plugin:
    def describe(self):
        return sdk.AdapterDescriptor(
            sdk.WorkflowMetadata("example", "Example", "1"),
            sdk.WorkflowCapabilities(
                (
                    "track_describe",
                    "input_authoring",
                    "workflow_sample_plan",
                    "managed_input_binding",
                    "execution",
                    "qc_summary_extract",
                )
            ),
            sdk_api_version="1.0.0",
        )

    def schema(self):
        return sdk.WorkflowSchema()

    def unused(self, *args, **kwargs):
        raise AssertionError

    validate = declare_input_uses = materialize_workflow_sample_rows = unused
    plan_workspace = build_command = capture_build_identity = extract_qc = unused

    def availability(self):
        return sdk.WorkflowAvailability()

    def qc_source_output_types(self):
        return ("qc_summary",)

    def track_descriptors(self, artifacts):
        return (TRACK,)

    def project_authoring_fields(self, schema):
        return PROJECTION

    def normalize_sample_plans(self, plans):
        return plans

    def describe_workflow_sample_inputs(self, plans, *, sample_names):
        return ()

    def supports_workflow_sample_plan(self):
        return True

    def locate_managed_input_path(self, inputs, *, key, occurrence):
        return "/candidate"


def _fault(*args, **kwargs):
    raise RuntimeError("/private/plugin TEST_SECRET=private")


@pytest.mark.parametrize(
    ("name", "registered", "args", "kwargs", "invalid"),
    [
        ("project_authoring_fields", "project_authoring_fields", ({},), {}, {}),
        (
            "project_authoring_fields",
            "project_authoring_fields",
            ({},),
            {},
            sdk.AuthoringFieldProjection((replace(FIELD, constraint=None),), ()),
        ),
        (
            "project_authoring_fields",
            "project_authoring_fields",
            ({},),
            {},
            sdk.AuthoringFieldProjection(
                (FIELD,), (sdk.IssueLabel("INVALID", "/private/host"),)
            ),
        ),
        (
            "normalize_sample_plans",
            "normalize_workflow_sample_plans",
            (PLAN,),
            {},
            None,
        ),
        ("normalize_sample_plans", "normalize_workflow_sample_plans", (PLAN,), {}, []),
        (
            "describe_workflow_sample_inputs",
            "describe_workflow_sample_inputs",
            (PLAN,),
            {"sample_names": {}},
            ("private",),
        ),
        (
            "locate_managed_input_path",
            "locate_managed_input_path",
            ({},),
            {"key": "example", "occurrence": 0},
            {},
        ),
        ("availability", "execution_availability", (), {}, "ready"),
        ("qc_source_output_types", "qc_source_output_types", (), {}, ("qc", "qc")),
    ],
)
def test_public_values_and_controlled_failures(name, registered, args, kwargs, invalid):
    for provider in (None, _fault, lambda *args, **kwargs: invalid):
        plugin = Plugin()
        if provider is not None:
            setattr(plugin, name, provider)
        adapter = WorkflowRegistry([plugin]).get("example")
        if provider is None:
            assert getattr(adapter, registered)(*args, **kwargs) == getattr(
                plugin, name
            )(*args, **kwargs)
        else:
            with pytest.raises(ValueError, match="^ADAPTER_OPERATION_FAILED$") as error:
                getattr(adapter, registered)(*args, **kwargs)
            assert error.value.__context__ is None


@pytest.mark.parametrize(
    "invalid",
    [
        None,
        ("private",),
        (TRACK, TRACK),
        (replace(TRACK, artifact_id="other"),),
        (replace(TRACK, detail="/private/host"),),
    ],
)
def test_registry_rejects_entire_invalid_track_batch(invalid):
    plugin = Plugin()
    assert WorkflowRegistry([plugin]).get("example").track_descriptors((OFFER,)) == (
        TRACK,
    )
    for method in (_fault, lambda artifacts: invalid):
        plugin.track_descriptors = method
        adapter = WorkflowRegistry([plugin]).get("example")
        with pytest.raises(PluginOperationError, match="^ADAPTER_OPERATION_FAILED$"):
            adapter.track_descriptors((OFFER,))


@pytest.mark.parametrize("provider", [_fault, lambda: None])
def test_broken_sample_plan_capability_cannot_fall_back(provider):
    plugin = Plugin()
    plugin.supports_workflow_sample_plan = provider
    with pytest.raises(AuthoringRejected, match="CAPABILITY_UNAVAILABLE") as rejected:
        _sample_plan_adapter(WorkflowRegistry([plugin]).get("example"))
    assert rejected.value.status_code == 503


def test_registry_checks_each_live_schema_before_returning_a_copy():
    from encode_pipeline.services.workflow_info import WorkflowInfoService

    plugin = Plugin()
    schema = plugin.schema()
    plugin.schema = lambda: schema
    registry = WorkflowRegistry([plugin])
    adapter = registry.get("example")
    adapter.schema().config_schema.clear()
    assert adapter.schema().config_schema["type"] == "object"
    schema.config_schema["type"] = "/private/host"
    result = WorkflowInfoService(registry).get_schema("example")
    assert result.is_failure and result.issues[0].code == "WORKFLOW_SCHEMA_UNAVAILABLE"


def test_normalized_plans_are_safe_before_draft_persistence():
    plugin = Plugin()
    plan = dict(PLAN[0], reads=[{"number": 1, "revision": "r1"}])
    adapter = WorkflowRegistry([plugin]).get("example")
    assert adapter.normalize_workflow_sample_plans(plans=[plan]) == [plan]
    assert adapter.track_descriptors(artifacts=(OFFER,)) == (TRACK,)
    for private in ("/private/test", "TOKEN=private", "Traceback\n  File"):
        plugin.normalize_sample_plans = lambda plans: [dict(plans[0], reads=[private])]
        adapter = WorkflowRegistry([plugin]).get("example")
        with pytest.raises(ValueError, match="^ADAPTER_OPERATION_FAILED$"):
            adapter.normalize_workflow_sample_plans([plan])
