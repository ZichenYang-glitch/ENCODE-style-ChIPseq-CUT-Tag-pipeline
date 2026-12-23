"""Validation and indexing with explicit workflow services."""

import os
import subprocess
import sys
import textwrap
from pathlib import Path

from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.results import Issue
from encode_pipeline.services.artifact_extraction import ArtifactExtractionService
from encode_pipeline.services.qc_summary_indexing import QcSummaryIndexingService
from encode_pipeline.services.runs import RunService
from encode_pipeline.services.validation import ValidationService
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider

SRC_ROOT = Path(__file__).resolve().parents[2] / "src"
WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"


def _write_samples(path: Path) -> Path:
    root = path.parent.resolve()
    path.write_text(
        "sample\tfastq_1\tfastq_2\tlayout\tassay\ttarget\tpeak_mode\tgenome\tbowtie2_index\n"
        f"S1\t{root / 'R1.fq'}\t{root / 'R2.fq'}\tPE\tchipseq\tCTCF\tnarrow\ths\t{root / 'idx'}\n",
        encoding="utf-8",
    )
    return path


def test_validation_service_validates_encode_inputs(tmp_path):
    samples_path = _write_samples(tmp_path / "samples.tsv")
    service = ValidationService(WorkflowRegistry([EncodeStyleWorkflowAdapter()]))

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


def test_unknown_workflow_returns_workflow_not_found():
    service = ValidationService(WorkflowRegistry([EncodeStyleWorkflowAdapter()]))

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


def test_importing_services_and_adapters_does_not_import_heavy_workflow_modules():
    code = """
        import sys
        import encode_pipeline.services
        import encode_pipeline.adapters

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


def test_indexers_consult_the_supplied_run_service(tmp_path):
    registry = WorkflowRegistry([EncodeStyleWorkflowAdapter()])
    runs = RunService(registry=registry)
    record = runs.create_run(WORKFLOW_ID, WorkflowInputs(config={}))
    dependencies = dict(
        run_service=runs,
        registry=registry,
        workspace_root=tmp_path,
        build_identity_provider=WorkflowBuildIdentityProvider(registry),
    )
    extraction = ArtifactExtractionService(**dependencies)
    indexing = QcSummaryIndexingService(**dependencies)

    assert (
        extraction.extract(record.run_id).issues[0].context["reason_code"]
        == "ARTIFACT_EXTRACTION_RUN_NOT_SUCCEEDED"
    )
    assert (
        indexing.index(record.run_id, ()).issues[0].context["reason_code"]
        == "QC_INDEXING_RUN_NOT_SUCCEEDED"
    )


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
