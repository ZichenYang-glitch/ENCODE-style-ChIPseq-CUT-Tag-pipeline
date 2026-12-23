from dataclasses import replace

import pytest

from helixweave.sdk import (
    Issue,
    Result,
    WorkflowMetadata,
    WorkflowSchema,
    WorkflowInputs,
    WorkflowCapabilities,
    project_advanced_properties,
)
from helixweave.testing import (
    AdapterConformanceCase,
    AdapterConformanceError,
    verify_adapter_conformance,
    check_plugin_imports,
)


def test_shared_types_keep_legacy_host_identity():
    from encode_pipeline.platform import (
        adapters,
        authoring,
        builds,
        input_registry,
        reference_profiles,
        results,
    )
    from helixweave import sdk

    assert sdk.WorkflowInputs is adapters.WorkflowInputs
    assert sdk.AuthoringFieldProjection is authoring.AuthoringFieldProjection
    assert sdk.WorkflowBuildIdentity is builds.WorkflowBuildIdentity
    assert sdk.InputUseBindingEnvelope is input_registry.InputUseBindingEnvelope
    assert sdk.BoundWorkflowReference is reference_profiles.BoundWorkflowReference
    assert sdk.Result is results.Result
    assert sdk.Issue is results.Issue


class Minimal:
    def describe(self):
        return WorkflowMetadata("example", "Example", "1", sdk_api_version="1.0.0")

    def schema(self):
        return WorkflowSchema()

    def validate(self, inputs):
        if inputs.config:
            return Result.success({})
        return Result.failure(
            [Issue("MISSING_VALUE", "Missing value", path="config.value")]
        )


def test_minimal_plugin():
    verify_adapter_conformance(
        AdapterConformanceCase(
            Minimal(), WorkflowInputs({"value": 1}), WorkflowInputs({})
        )
    )


@pytest.mark.parametrize("form", ["metadata", "adapter_descriptor"])
def test_conformance_requires_a_declared_sdk_version(form):
    from helixweave.sdk import AdapterDescriptor

    class Undeclared(Minimal):
        def describe(self):
            if form == "adapter_descriptor":
                metadata = super().describe()
                return AdapterDescriptor(metadata, metadata.capabilities)
            return WorkflowMetadata("example", "Example", "1")

    with pytest.raises(
        AdapterConformanceError, match=r"^adapter\.describe\.sdk_api_version:"
    ):
        verify_adapter_conformance(
            AdapterConformanceCase(
                Undeclared(), WorkflowInputs({"value": 1}), WorkflowInputs({})
            )
        )


def test_missing_declared_method():
    class Broken(Minimal):
        def describe(self):
            return replace(
                super().describe(), capabilities=WorkflowCapabilities(("dag_preview",))
            )

    with pytest.raises(AdapterConformanceError, match="capabilities"):
        verify_adapter_conformance(
            AdapterConformanceCase(
                Broken(), WorkflowInputs({"value": 1}), WorkflowInputs({})
            )
        )


def test_project_advanced():
    props = {"enabled": {"type": "boolean", "default": True}}
    assert project_advanced_properties(props, ["enabled"]) == {
        "enabled": {"type": "boolean"}
    }
    with pytest.raises(ValueError, match="Reserved"):
        project_advanced_properties(props, ["executor"])


@pytest.mark.parametrize(
    "source",
    [
        "from encode_pipeline import platform",
        "import helixweave.private",
        "from helixweave import testing",
        "__import__('encode_pipeline')",
    ],
)
def test_private_import(tmp_path, source):
    plugin = tmp_path / "plugin.py"
    plugin.write_text(source)
    with pytest.raises(AssertionError, match="private plugin import"):
        check_plugin_imports(plugin)


def test_projection_preserves_literal_json_and_property_names():
    schema = {
        "properties": {"hidden": {"type": "boolean", "default": False}},
        "const": {"default": 1},
    }
    assert project_advanced_properties({"nested": schema}, ["nested"]) == {
        "nested": {
            "properties": {"hidden": {"type": "boolean"}},
            "const": {"default": 1},
        }
    }


def test_dynamic_import_alias(tmp_path):
    source = tmp_path / "plugin.py"
    source.write_text(
        "from importlib import import_module as load\nload('encode_pipeline.api')"
    )
    with pytest.raises(AssertionError):
        check_plugin_imports(source)


def test_native_descriptor():
    from helixweave.sdk import WorkflowDescriptor, WorkflowAvailability

    class Native(Minimal):
        def describe(self):
            metadata = super().describe()
            return WorkflowDescriptor(
                metadata, "1.0.0", metadata.capabilities, None, WorkflowAvailability()
            )

    verify_adapter_conformance(
        AdapterConformanceCase(
            Native(), WorkflowInputs({"value": 1}), WorkflowInputs({})
        )
    )


def test_public_facades_import_without_execution_services():
    import subprocess
    import sys

    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
import helixweave.sdk
import helixweave.testing
for name in sys.modules:
    assert not name.startswith(("encode_pipeline.adapters.", "encode_pipeline.services.", "encode_pipeline.api.", "encode_pipeline.persistence.", "encode_pipeline.workers.")), name
""",
        ],
        check=True,
    )


@pytest.mark.parametrize("version", ["1.1.0", "2.0.0"])
def test_explicit_adapter_descriptor_version(version):
    from helixweave.sdk import AdapterDescriptor

    class Versioned(Minimal):
        def describe(self):
            metadata = super().describe()
            return AdapterDescriptor(metadata, metadata.capabilities, version)

    case = AdapterConformanceCase(
        Versioned(), WorkflowInputs({"value": 1}), WorkflowInputs({})
    )
    if version.startswith("1."):
        verify_adapter_conformance(case)
    else:
        with pytest.raises(AdapterConformanceError, match="sdk_api_version"):
            verify_adapter_conformance(case)


def test_managed_parameters_are_reserved_even_when_present_in_upstream_schema():
    with pytest.raises(ValueError, match="Reserved"):
        project_advanced_properties({"outdir": {"type": "string"}}, ["outdir"])


def test_allowed_plugin_imports(tmp_path):
    source = tmp_path / "plugin.py"
    source.write_text("from helixweave.sdk import WorkflowInputs\nimport json")
    check_plugin_imports(tmp_path)
    source.write_text("from helixweave.testing import verify_adapter_conformance")
    check_plugin_imports(tmp_path, testing=True)
    source.write_text("from helixweave._conformance import _verify_workspace")
    with pytest.raises(AssertionError, match="private plugin import"):
        check_plugin_imports(tmp_path, testing=True)


@pytest.mark.parametrize(
    "expression",
    [
        "import_module(name='helixweave.private')",
        "__import__(name='encode_pipeline')",
        "from importlib.util import spec_from_file_location as spec\nspec('demo', filename)",
        "importlib.util.spec_from_file_location(name='demo', location=filename)",
        "import_module(prefix + suffix)",
        "import_module(name=module)",
        "import_module('.child', package='demo')",
        "__import__('child', level=1)",
        "__import__('child', {}, {}, (), depth)",
        "__import__('helixweave', fromlist=['sdk', 'testing'])",
        "__import__('helixweave', {}, {}, ['private'])",
        "__import__('helixweave.sdk', fromlist=fields)",
        "__import__('helixweave', fromlist=[field])",
        "import_module(**arguments)",
        "__import__('json', *arguments)",
    ],
)
def test_reject_unverifiable_or_private_import(tmp_path, expression):
    source = tmp_path / "example.py"
    source.write_text(expression)
    with pytest.raises(AssertionError, match=r"example\.py:\d+: .*plugin import"):
        check_plugin_imports(source)


def test_public_literal_dynamic_imports(tmp_path):
    source = tmp_path / "example.py"
    source.write_text(
        "from importlib import import_module as load\n"
        "load(name='helixweave.sdk')\n"
        "__import__(name='helixweave', fromlist=('sdk',), level=0)\n"
        "__import__('json', {}, {}, [])\n"
        "from . import sibling\n"
    )
    check_plugin_imports(source)
