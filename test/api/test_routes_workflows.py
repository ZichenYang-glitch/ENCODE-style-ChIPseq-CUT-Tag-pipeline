"""Tests for the FastAPI validation MVP routes."""

from __future__ import annotations

import os
import tempfile
from collections.abc import Iterator

import pytest

from encode_pipeline.api.main import create_app
from encode_pipeline.platform.adapters import (
    MAX_AUTHORING_REQUEST_BYTES,
    MAX_SAMPLE_CELL_LENGTH,
    MAX_SAMPLE_COLUMN_NAME_LENGTH,
    MAX_SAMPLE_COLUMNS,
    MAX_SAMPLE_ROWS,
    WorkflowCapabilities,
    WorkflowMetadata,
)
from encode_pipeline.platform.data_registry import LEGACY_PROJECT_ID
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.services.validation import ValidationService
from encode_pipeline.services.validated_inputs import ValidatedInputService
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider
from api_test_client import ApiTestClient
from conftest import seed_test_authentication

fastapi = pytest.importorskip("fastapi")


@pytest.fixture
def client(reference_ready_app) -> Iterator[ApiTestClient]:
    """Default app wired to the bundled ENCODE-style adapter."""
    with ApiTestClient(reference_ready_app) as tc:
        yield tc


def _reference_revision_id(client: ApiTestClient) -> str:
    return client.app.state.test_reference_profile.revision_id


@pytest.fixture
def minimal_config_and_samples() -> Iterator[tuple[str, str]]:
    """Provide a minimal valid config file and sample sheet."""
    with tempfile.TemporaryDirectory() as tmpdir:
        samples_path = os.path.join(tmpdir, "samples.tsv")
        config_path = os.path.join(tmpdir, "config.yaml")
        fastq_path = os.path.join(tmpdir, "ctl1.fastq.gz")
        with open(samples_path, "w") as f:
            f.write(
                "sample\tfastq_1\tlayout\tassay\ttarget\tpeak_mode\n"
                f"ctl1\t{fastq_path}\tSE\tchipseq\tH3K4me3\tnarrow\n"
            )
        with open(config_path, "w") as f:
            f.write(f"samples: {samples_path}\n")
        yield config_path, samples_path


@pytest.fixture
def unsupported_capability_client() -> Iterator[ApiTestClient]:
    """App with a workflow that does not support validation."""

    class StubAdapter:
        metadata = WorkflowMetadata(
            workflow_id="no-validation",
            name="No Validation",
            version="0.0.1",
            description="Adapter without validation capability.",
            engines=("snakemake",),
            tags=("stub",),
        )
        capabilities = WorkflowCapabilities(supports=())

        def schema(self):
            from encode_pipeline.platform.adapters import WorkflowSchema

            return WorkflowSchema()

        def validate(self, inputs):
            from encode_pipeline.platform.results import Result

            return Result.success(None)

        def preview_dag(self, inputs):
            from encode_pipeline.platform.results import Result

            return Result.success(None)

        def plan_workspace(self, inputs, workspace):
            from encode_pipeline.platform.results import Result

            return Result.success(None)

        def build_command(self, plan):
            from encode_pipeline.platform.results import Result

            return Result.success(None)

        def extract_artifacts(self, inputs, workspace):
            from encode_pipeline.platform.results import Result

            return Result.success(())

    registry = WorkflowRegistry(adapters=[StubAdapter()])
    service = ValidationService(registry=registry)

    app = create_app()
    seed_test_authentication(app)
    app.state.registry = registry
    app.state.validation_service = service
    app.state.validated_input_service = ValidatedInputService(
        registry=registry,
        validation_service=service,
        build_identity_provider=WorkflowBuildIdentityProvider(registry),
        repository=app.state.persistence.repository,
    )
    with ApiTestClient(app) as tc:
        yield tc


def test_list_workflows_returns_encode_and_authoring_only_bulk(
    client: ApiTestClient,
) -> None:
    response = client.get("/api/v1/workflows")
    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is True
    assert len(data["workflows"]) == 3
    by_id = {item["metadata"]["workflow_id"]: item for item in data["workflows"]}
    assert list(by_id) == [
        "encode-style-chipseq-cuttag-atac-mnase",
        "bulk-rnaseq",
        "hitrac-preprocess",
    ]
    item = by_id["encode-style-chipseq-cuttag-atac-mnase"]
    assert "validation" in item["capabilities"]["supports"]
    bulk = by_id["bulk-rnaseq"]
    assert bulk["metadata"]["name"] == "Bulk RNA-seq"
    assert bulk["schema_version"] == "1.1.0"
    assert bulk["metadata"]["engines"] == ["nextflow"]
    assert bulk["upstream_identity"] == {
        "name": "nf-core/rnaseq",
        "version": "3.26.0",
        "revision": "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4",
    }
    assert bulk["capabilities"]["supports"] == [
        "validation",
        "input_authoring",
        "reference_binding",
        "track_describe",
    ]
    assert bulk["availability"] == {
        "authoring": "available",
        "execution": "not_configured",
        "reason_code": "WORKFLOW_EXECUTION_NOT_CONFIGURED",
    }
    hitrac = by_id["hitrac-preprocess"]
    assert hitrac["metadata"]["name"] == "Hi-TrAC preprocessing"
    assert hitrac["schema_version"] == "1.0.0"
    assert hitrac["metadata"]["engines"] == ["hitrac-qualification"]
    assert hitrac["upstream_identity"] == {
        "name": "cLoops2/tracPre2",
        "version": "git-v0.0.5",
        "revision": "de6cc732fa00b408551b9f4272933640c08447f1",
    }
    assert hitrac["capabilities"]["supports"] == [
        "reference_binding",
        "validation",
        "input_authoring",
        "track_describe",
    ]
    assert hitrac["availability"] == {
        "authoring": "available",
        "execution": "not_configured",
        "reason_code": "WORKFLOW_EXECUTION_NOT_CONFIGURED",
    }
    assert data["issues"] == []


def test_get_workflow_detail_returns_safe_bulk_product_descriptor(
    client: ApiTestClient,
) -> None:
    response = client.get("/api/v1/workflows/bulk-rnaseq")

    assert response.status_code == 200
    body = response.json()
    assert body["ok"] is True
    assert body["workflow_id"] == "bulk-rnaseq"
    assert body["workflow"]["metadata"]["name"] == "Bulk RNA-seq"
    assert body["workflow"]["availability"]["execution"] == "not_configured"
    assert "/" not in body["workflow"]["availability"]["reason_code"]
    assert body["issues"] == []


def test_get_workflow_detail_unknown_returns_404(client: ApiTestClient) -> None:
    response = client.get("/api/v1/workflows/missing")

    assert response.status_code == 404
    assert response.json()["workflow"] is None
    assert response.json()["issues"][0]["code"] == "WORKFLOW_NOT_FOUND"


def test_bulk_validation_requires_reference_before_unavailable_runtime(
    client: ApiTestClient,
) -> None:
    response = client.post(
        "/api/v1/workflows/bulk-rnaseq/validate",
        json={
            "config": {
                "standard": {
                    "reference": {
                        "reference_id": "tiny",
                        "fasta": "/operator/ref.fa",
                        "fasta_sha256": "a" * 64,
                        "gtf": "/operator/ref.gtf",
                        "gtf_sha256": "b" * 64,
                        "annotation_style": "gencode",
                    }
                }
            },
            "samples": [
                {
                    "sample": "S1",
                    "library": "lib1",
                    "lane": "L001",
                    "layout": "SE",
                    "fastq_1": "/operator/S1.fastq.gz",
                    "strandedness": "auto",
                    "platform": "ILLUMINA",
                }
            ],
            "options": {},
        },
    )

    assert response.status_code == 409
    body = response.json()
    assert body["ok"] is False
    assert body["snapshot"] is None
    assert [issue["code"] for issue in body["issues"]] == ["REFERENCE_PROFILE_REQUIRED"]
    assert "/operator/" not in response.text


def test_get_schema_returns_versioned_renderable_contract(
    client: ApiTestClient,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.get(f"/api/v1/workflows/{workflow_id}/schema")
    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is True
    assert data["workflow_id"] == workflow_id
    assert data["schema"]["schema_version"] == "3.2.0"
    assert data["schema"]["schema_dialect"] == (
        "https://json-schema.org/draft/2020-12/schema"
    )
    assert data["schema"]["coverage"] == {
        "config": "partial",
        "samples": "complete",
        "options": "complete",
    }
    assert data["schema"]["sample_schema"]["type"] == "array"
    assert data["schema"]["limits"] == {
        "max_request_bytes": MAX_AUTHORING_REQUEST_BYTES,
        "max_sample_rows": MAX_SAMPLE_ROWS,
        "max_sample_columns": MAX_SAMPLE_COLUMNS,
        "max_sample_column_name_length": MAX_SAMPLE_COLUMN_NAME_LENGTH,
        "max_sample_cell_length": MAX_SAMPLE_CELL_LENGTH,
    }
    assert data["issues"] == []


def test_get_schema_unknown_workflow_returns_404(client: ApiTestClient) -> None:
    response = client.get("/api/v1/workflows/missing-workflow/schema")
    assert response.status_code == 404
    data = response.json()
    assert data["ok"] is False
    assert data["workflow_id"] == "missing-workflow"
    assert data["schema"] is None
    assert data["issues"][0]["code"] == "WORKFLOW_NOT_FOUND"


def test_validate_success(
    client: ApiTestClient,
    minimal_config_and_samples: tuple[str, str],
) -> None:
    config_path, samples_path = minimal_config_and_samples
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={
            "config": {"samples": samples_path},
            "samples": samples_path,
            "options": {"strict_inputs": False},
            "reference_profile_revision_id": _reference_revision_id(client),
        },
    )
    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is True
    assert data["workflow_id"] == workflow_id
    assert data["value"] is None
    assert data["snapshot"]["workflow_id"] == workflow_id
    assert data["snapshot"]["schema_version"] == "3.2.0"
    assert data["snapshot"]["reference_profile"]["revision_id"] == (
        _reference_revision_id(client)
    )
    assert len(data["snapshot"]["payload_digest"]) == 64
    assert data["snapshot"]["project_id"] == LEGACY_PROJECT_ID
    assert data["snapshot"]["binding_mode"] == "legacy_v1"
    assert data["snapshot"]["provenance"] == "unresolved"
    assert data["snapshot"]["sample_revision_ids"] == []
    assert len(data["snapshot"]["binding_digest"]) == 64
    assert data["issues"] == []


def test_validate_inline_rows_without_config_samples_is_successful(
    client: ApiTestClient,
    tmp_path,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    row = {
        "sample": "S1",
        "fastq_1": str((tmp_path / "S1.R1.fastq.gz").resolve()),
        "fastq_2": str((tmp_path / "S1.R2.fastq.gz").resolve()),
        "layout": "PE",
        "assay": "chipseq",
        "target": "CTCF",
        "peak_mode": "narrow",
    }

    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={
            "config": {},
            "samples": [row],
            "options": {},
            "reference_profile_revision_id": _reference_revision_id(client),
        },
    )

    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is True
    assert data["workflow_id"] == workflow_id
    assert data["value"] is None
    assert data["snapshot"]["snapshot_id"].startswith("vsnap_")
    assert data["issues"] == []
    assert tempfile.gettempdir() not in response.text


def test_validate_semantic_switches_returns_snapshot_without_warnings(
    client: ApiTestClient,
    tmp_path,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    row = {
        "sample": "S1",
        "fastq_1": str((tmp_path / "S1.R1.fastq.gz").resolve()),
        "fastq_2": str((tmp_path / "S1.R2.fastq.gz").resolve()),
        "layout": "PE",
        "assay": "chipseq",
        "target": "CTCF",
        "peak_mode": "narrow",
    }

    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={
            "config": {
                "replicate_analysis": {"enabled": False},
                "chipseq_idr": {"enabled": False},
            },
            "samples": [row],
            "options": {},
            "reference_profile_revision_id": _reference_revision_id(client),
        },
    )

    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is True
    assert data["snapshot"] is not None
    assert data["snapshot"]["schema_version"] == "3.2.0"
    assert data["issues"] == []
    assert str(tmp_path) not in response.text


def test_validate_rejects_oversized_sample_cell_with_safe_400(
    client: ApiTestClient,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={"config": {}, "samples": [{"sample": "x" * 4097}]},
    )

    assert response.status_code == 400
    data = response.json()
    assert data["ok"] is False
    assert data["value"] is None
    assert data["issues"][0]["code"] == "API_REQUEST_INVALID"
    assert "x" * 128 not in response.text


def test_validate_rejects_control_characters_in_sample_path_with_safe_400(
    client: ApiTestClient,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={"config": {}, "samples": "private\npath.tsv"},
    )

    assert response.status_code == 400
    data = response.json()
    assert data["issues"][0]["code"] == "API_REQUEST_INVALID"
    assert "private" not in response.text


@pytest.mark.parametrize(
    "unsafe_value",
    [2**53, -(2**53)],
)
def test_validate_rejects_unsafe_json_integers_without_echo(
    client: ApiTestClient,
    unsafe_value: int,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={"config": {"threads": unsafe_value}, "samples": None, "options": {}},
    )

    assert response.status_code == 400
    body = response.json()
    assert body["issues"][0]["code"] == "API_REQUEST_INVALID"
    assert body["issues"][0]["technical_message"] is None
    assert str(unsafe_value) not in response.text


def test_separate_successful_validations_create_distinct_opaque_snapshots(
    client: ApiTestClient,
) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    request = {
        "config": {},
        "samples": [
            {
                "sample": "S1",
                "fastq_1": "/tmp/S1.R1.fastq.gz",
                "layout": "SE",
                "assay": "chipseq",
                "target": "CTCF",
                "peak_mode": "narrow",
            }
        ],
        "options": {},
        "reference_profile_revision_id": _reference_revision_id(client),
    }

    first = client.post(
        f"/api/v1/workflows/{workflow_id}/validate", json=request
    ).json()["snapshot"]
    second = client.post(
        f"/api/v1/workflows/{workflow_id}/validate", json=request
    ).json()["snapshot"]

    assert first["snapshot_id"] != second["snapshot_id"]
    assert first["payload_digest"] == second["payload_digest"]


def test_validate_failure_with_structured_issues(client: ApiTestClient) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={
            "config": {},
            "samples": "nonexistent.tsv",
            "reference_profile_revision_id": _reference_revision_id(client),
        },
    )
    assert response.status_code == 200
    data = response.json()
    assert data["ok"] is False
    assert data["workflow_id"] == workflow_id
    assert len(data["issues"]) >= 1
    codes = {issue["code"] for issue in data["issues"]}
    assert codes.intersection(
        {
            "ENCODE_CONFIG_INVALID",
            "ENCODE_SAMPLES_INVALID",
            "ENCODE_REFERENCE_BINDING_CONFLICT",
        }
    )


def test_validate_unknown_workflow_returns_404(client: ApiTestClient) -> None:
    response = client.post(
        "/api/v1/workflows/missing-workflow/validate",
        json={"config": {}, "samples": "samples.tsv"},
    )
    assert response.status_code == 404
    data = response.json()
    assert data["ok"] is False
    assert data["issues"][0]["code"] == "WORKFLOW_NOT_FOUND"


def test_validate_unsupported_capability_returns_409(
    unsupported_capability_client: ApiTestClient,
) -> None:
    response = unsupported_capability_client.post(
        "/api/v1/workflows/no-validation/validate",
        json={"config": {}, "samples": "samples.tsv"},
    )
    assert response.status_code == 409
    data = response.json()
    assert data["ok"] is False
    assert data["issues"][0]["code"] == "WORKFLOW_CAPABILITY_UNSUPPORTED"


def test_validate_malformed_json_returns_400(client: ApiTestClient) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        content="not-json",
        headers={"content-type": "application/json"},
    )
    assert response.status_code == 400
    data = response.json()
    assert data["ok"] is False
    assert data["issues"][0]["code"] == "API_REQUEST_INVALID"


def test_validate_wrong_field_types_returns_400(client: ApiTestClient) -> None:
    workflow_id = "encode-style-chipseq-cuttag-atac-mnase"
    response = client.post(
        f"/api/v1/workflows/{workflow_id}/validate",
        json={"config": "must-be-object", "samples": "samples.tsv"},
    )
    assert response.status_code == 400
    data = response.json()
    assert data["ok"] is False
    assert data["issues"][0]["code"] == "API_REQUEST_INVALID"


def test_api_routes_import_boundary() -> None:
    """API routes must not import validator/sample-loader/workflow-engine internals."""
    from encode_pipeline.api import routes
    from encode_pipeline.api.routes import workflows

    assert "encode_pipeline.config.validator" not in str(routes)
    assert "encode_pipeline.samples.load" not in str(workflows)
    assert "snakemake" not in str(workflows)
    assert "Snakefile" not in str(workflows)
