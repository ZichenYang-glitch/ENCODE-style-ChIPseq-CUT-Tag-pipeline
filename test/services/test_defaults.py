"""Tests for default workflow service composition."""

import os
import subprocess
import sys
import textwrap
from pathlib import Path


from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
from encode_pipeline.adapters.bulk_rnaseq import (
    BulkRnaSeqWorkflowAdapter,
)
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Issue
from encode_pipeline.services.runs import RunService
from encode_pipeline.services.validation import ValidationService

from encode_pipeline.services.defaults import (
    create_default_artifact_extraction_service,
    create_default_qc_summary_indexing_service,
    create_default_validation_service,
    create_default_workflow_build_identity_provider,
    create_default_workflow_registry,
)


SRC_ROOT = Path(__file__).resolve().parents[2] / "src"
WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"
BULK_WORKFLOW_ID = "bulk-rnaseq"


def _write_samples(path: Path) -> Path:
    root = path.parent.resolve()
    path.write_text(
        "sample\tfastq_1\tfastq_2\tlayout\tassay\ttarget\tpeak_mode\tgenome\tbowtie2_index\n"
        f"S1\t{root / 'R1.fq'}\t{root / 'R2.fq'}\tPE\tchipseq\tCTCF\tnarrow\ths\t{root / 'idx'}\n",
        encoding="utf-8",
    )
    return path


def test_create_default_workflow_registry_returns_workflow_registry():
    registry = create_default_workflow_registry()

    assert isinstance(registry, WorkflowRegistry)


def test_default_registry_lists_encode_bulk_and_hitrac_metadata_without_runtime():
    registry = create_default_workflow_registry(environ={})

    metadata = registry.list_metadata()

    assert len(metadata) == 3
    assert metadata[0].workflow_id == WORKFLOW_ID
    assert metadata[0].name == "ENCODE-style ChIP-seq/CUT&Tag/ATAC/MNase"
    assert metadata[1].workflow_id == BULK_WORKFLOW_ID
    assert metadata[1].name == "Bulk RNA-seq"
    assert metadata[2].workflow_id == "hitrac-preprocess"
    assert metadata[2].name == "Hi-TrAC preprocessing"


def test_default_registry_resolves_encode_adapter():
    registry = create_default_workflow_registry()

    adapter = registry.get(WORKFLOW_ID)

    assert isinstance(adapter, EncodeStyleWorkflowAdapter)
    assert registry.trusts_command_adapter(adapter)
    assert adapter.execution_availability().execution == "available"


def test_default_registry_resolves_authoring_only_bulk_adapter_without_runtime():
    registry = create_default_workflow_registry(environ={})

    adapter = registry.get(BULK_WORKFLOW_ID)

    assert isinstance(adapter, BulkRnaSeqWorkflowAdapter)
    assert adapter.capabilities.supports == (
        "validation",
        "input_authoring",
        "reference_binding",
        "track_describe",
    )
    availability = adapter.execution_availability()
    assert availability.execution == "not_configured"
    assert availability.reason_code == "WORKFLOW_EXECUTION_NOT_CONFIGURED"


def test_repeated_default_registry_calls_return_distinct_objects():
    first = create_default_workflow_registry()
    second = create_default_workflow_registry()

    assert first is not second


def test_repeated_default_registry_calls_return_distinct_adapter_instances():
    first = create_default_workflow_registry()
    second = create_default_workflow_registry()

    assert first.get(WORKFLOW_ID) is not second.get(WORKFLOW_ID)


def test_create_default_validation_service_returns_validation_service():
    service = create_default_validation_service()

    assert isinstance(service, ValidationService)


def test_default_validation_service_validates_encode_inputs(tmp_path):
    samples_path = _write_samples(tmp_path / "samples.tsv")
    service = create_default_validation_service()

    result = service.validate(
        WORKFLOW_ID,
        WorkflowInputs(
            config={
                "samples": str(samples_path),
                "use_control": False,
                "blacklist_mode": "off",
            }
        ),
    )

    assert result.is_success
    assert isinstance(result.value, dict)
    assert set(result.value) == {"config", "samples"}
    assert result.value["config"]["samples"] == str(samples_path)
    assert result.value["samples"][0]["id"] == "S1"


def test_unknown_workflow_through_default_service_returns_workflow_not_found():
    service = create_default_validation_service()

    result = service.validate("missing", WorkflowInputs(config={}))

    assert result.is_failure
    assert result.errors == (
        Issue(
            code="WORKFLOW_NOT_FOUND",
            message="Workflow was not found.",
            source="registry",
            path="workflow_id",
            context={"workflow_id": "missing"},
        ),
    )


def test_services_package_exports_default_factory_functions():
    code = """
        from encode_pipeline.services import (
            create_default_validation_service,
            create_default_workflow_registry,
        )
        print(create_default_workflow_registry.__name__)
        print(create_default_validation_service.__name__)
    """
    proc = _run_python(code)

    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.splitlines() == [
        "create_default_workflow_registry",
        "create_default_validation_service",
    ]


def test_importing_services_defaults_does_not_import_heavy_workflow_modules():
    code = """
        import sys
        import encode_pipeline.services.defaults

        forbidden = [
            "encode_pipeline.adapters.encode",
            "encode_pipeline.config.validator",
            "encode_pipeline.samples",
            "encode_pipeline.cli.dag",
            "fastapi",
            "pydantic",
            "snakemake",
        ]
        for name in forbidden:
            print(f"{name}={name in sys.modules}")
    """
    proc = _run_python(code)

    assert proc.returncode == 0, proc.stderr
    assert set(proc.stdout.splitlines()) == {
        "encode_pipeline.adapters.encode=False",
        "encode_pipeline.config.validator=False",
        "encode_pipeline.samples=False",
        "encode_pipeline.cli.dag=False",
        "fastapi=False",
        "pydantic=False",
        "snakemake=False",
    }


def test_importing_services_package_does_not_import_heavy_workflow_modules():
    code = """
        import sys
        import encode_pipeline.services

        forbidden = [
            "encode_pipeline.adapters.encode",
            "encode_pipeline.config.validator",
            "encode_pipeline.samples",
            "encode_pipeline.cli.dag",
            "fastapi",
            "pydantic",
            "snakemake",
        ]
        for name in forbidden:
            print(f"{name}={name in sys.modules}")
    """
    proc = _run_python(code)

    assert proc.returncode == 0, proc.stderr
    assert set(proc.stdout.splitlines()) == {
        "encode_pipeline.adapters.encode=False",
        "encode_pipeline.config.validator=False",
        "encode_pipeline.samples=False",
        "encode_pipeline.cli.dag=False",
        "fastapi=False",
        "pydantic=False",
        "snakemake=False",
    }


def test_calling_default_registry_factory_intentionally_imports_encode_adapter():
    code = """
        import sys
        from encode_pipeline.services.defaults import create_default_workflow_registry

        print(f"before={ 'encode_pipeline.adapters.encode' in sys.modules }")
        create_default_workflow_registry()
        print(f"after={ 'encode_pipeline.adapters.encode' in sys.modules }")
    """
    proc = _run_python(code)

    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.splitlines() == [
        "before=False",
        "after=True",
    ]


def test_create_default_local_run_driver_returns_instance():
    from encode_pipeline.services import create_default_local_run_driver

    registry = create_default_workflow_registry()
    run_service = RunService(registry=registry)
    driver = create_default_local_run_driver(run_service=run_service)

    assert driver.__class__.__name__ == "LocalRunDriver"


def test_default_indexers_consult_the_supplied_run_service(tmp_path):
    registry = create_default_workflow_registry(environ={})
    runs = RunService(registry=registry)
    record = runs.create_run(WORKFLOW_ID, WorkflowInputs(config={}))
    dependencies = dict(
        run_service=runs,
        registry=registry,
        workspace_root=tmp_path,
        build_identity_provider=create_default_workflow_build_identity_provider(
            registry
        ),
    )
    extraction = create_default_artifact_extraction_service(**dependencies)
    indexing = create_default_qc_summary_indexing_service(**dependencies)

    assert (
        extraction.extract(record.run_id).issues[0].context["reason_code"]
        == "ARTIFACT_EXTRACTION_RUN_NOT_SUCCEEDED"
    )
    assert (
        indexing.index(record.run_id, ()).issues[0].context["reason_code"]
        == "QC_INDEXING_RUN_NOT_SUCCEEDED"
    )


def test_create_default_workspace_materializer_returns_instance():
    from encode_pipeline.services import create_default_workspace_materializer

    materializer = create_default_workspace_materializer()
    assert materializer.__class__.__name__ == "WorkspaceMaterializer"


def test_create_default_command_builder_returns_instance():
    from encode_pipeline.services import create_default_command_builder

    builder = create_default_command_builder()

    assert builder.__class__.__name__ == "CommandBuilder"


def test_create_default_command_builder_forwards_project_root(tmp_path):
    from encode_pipeline.services import create_default_command_builder

    project_root = (tmp_path / "source").resolve()
    builder = create_default_command_builder(project_root=project_root)

    adapter = builder._registry.get("encode-style-chipseq-cuttag-atac-mnase")
    assert adapter._execution_binding.project_root == project_root


def test_operator_paths_only_reach_trusted_registry_instances(tmp_path):
    from encode_pipeline.services import create_default_command_builder

    trusted = create_default_workflow_registry(project_root=tmp_path)
    adapter = trusted.get(WORKFLOW_ID)
    assert adapter._execution_binding.project_root == tmp_path

    untrusted = WorkflowRegistry([adapter])
    create_default_command_builder(untrusted, project_root=tmp_path / "other")
    assert adapter._execution_binding.project_root == tmp_path

    create_default_command_builder(trusted, project_root=tmp_path / "selected")
    assert trusted.get(WORKFLOW_ID) is adapter
    assert adapter._execution_binding.project_root == tmp_path / "selected"


def _run_python(code: str) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(SRC_ROOT)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, "-c", textwrap.dedent(code)],
        capture_output=True,
        text=True,
        env=env,
    )
