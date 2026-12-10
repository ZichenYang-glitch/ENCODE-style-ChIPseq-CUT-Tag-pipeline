"""Contract and drift tests for the OpenAPI export."""

from __future__ import annotations

import json
from importlib import util as importlib_util
import os
import site
import subprocess
import sys
from pathlib import Path

import pytest
from pydantic import ValidationError

from encode_pipeline.api.main import create_app
from encode_pipeline.api.models import WorkflowInputLimitsResponse
from encode_pipeline.persistence import open_run_persistence
from encode_pipeline.platform.adapters import (
    MAX_AUTHORING_REQUEST_BYTES,
    MAX_SAMPLE_CELL_LENGTH,
    MAX_SAMPLE_COLUMN_NAME_LENGTH,
    MAX_SAMPLE_COLUMNS,
    MAX_SAMPLE_ROWS,
    WorkflowInputs,
)
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services.defaults import (
    create_default_run_service,
    create_default_workflow_registry,
)
from encode_pipeline.workers.settings import (
    JOB_TIMEOUT_SECONDS_ENV,
    QUEUE_NAME_ENV,
    REDIS_API_READ_TIMEOUT_SECONDS_ENV,
    REDIS_CONNECT_TIMEOUT_SECONDS_ENV,
    REDIS_URL_ENV,
    WORKSPACE_ROOT_ENV,
)
from conftest import seed_test_authentication


ARCHIVED_TRACKS_PATH = (
    "/api/v1/catalog/projects/{project_id}/experiments/{experiment_id}/archived-tracks"
)
ARCHIVED_VERSION_PATH = ARCHIVED_TRACKS_PATH + "/{archive_version_id}"

EXPECTED_OPERATIONS = {
    ("GET", "/api/v1/workflows/"): "listWorkflows",
    ("GET", "/api/v1/workflows/{workflow_id}"): "getWorkflow",
    (
        "GET",
        "/api/v1/workflows/{workflow_id}/reference-profiles",
    ): "listCompatibleReferenceProfiles",
    ("GET", "/api/v1/workflows/{workflow_id}/schema"): "getWorkflowSchema",
    ("POST", "/api/v1/workflows/{workflow_id}/validate"): "validateWorkflow",
    ("POST", "/api/v1/workflows/{workflow_id}/runs"): "createRun",
    ("GET", "/api/v1/runs"): "listRuns",
    (
        "GET",
        "/api/v1/artifact-publications",
    ): "listArtifactPublications",
    (
        "GET",
        "/api/v1/artifact-publications/{run_id}/{artifact_id}",
    ): "getArtifactPublication",
    ("GET", "/api/v1/runs/{run_id}"): "getRun",
    ("POST", "/api/v1/runs/{run_id}/start"): "startRun",
    ("POST", "/api/v1/runs/{run_id}/cancel"): "cancelRun",
    ("GET", "/api/v1/runs/{run_id}/events"): "listRunEvents",
    ("GET", "/api/v1/runs/{run_id}/logs"): "listRunLogs",
    ("GET", "/api/v1/runs/{run_id}/artifacts"): "listRunArtifacts",
    ("GET", "/api/v1/runs/{run_id}/qc-metrics"): "listRunQcMetrics",
    (
        "GET",
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}",
    ): "getRunArtifact",
    (
        "GET",
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}/download",
    ): "downloadRunArtifact",
    ("POST", "/api/v1/runs/{run_id}/preflight"): "triggerPreflight",
    ("POST", "/api/v1/workflows/{workflow_id}/agent/chat"): "chatWithWorkflowAgent",
    ("POST", "/api/v1/auth/login"): "login",
    ("POST", "/api/v1/auth/logout"): "logout",
    ("GET", "/api/v1/auth/session"): "session_state",
    (
        "GET",
        "/api/v1/auth/preferences/terminal-email",
    ): "get_terminal_email_preference",
    (
        "PATCH",
        "/api/v1/auth/preferences/terminal-email",
    ): "set_terminal_email_preference",
    ("GET", "/api/v1/auth/accounts"): "list_accounts",
    ("POST", "/api/v1/auth/accounts"): "create_member_account",
    ("POST", "/api/v1/auth/accounts/{user_id}/status"): "set_account_status",
    ("POST", "/api/v1/auth/accounts/{user_id}/password"): "reset_account_password",
    (
        "POST",
        "/api/v1/auth/accounts/{user_id}/sessions/revoke",
    ): "revoke_account_sessions",
    ("GET", "/api/v1/viewer-config"): "getViewerConfig",
    ("GET", "/api/v1/runs/{run_id}/browser-session"): "getRunBrowserSession",
    (
        "POST",
        "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/derivative",
    ): "prepareRunBrowserTrack",
    (
        "GET",
        "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/region-summary/{generation}/{revision}",
    ): "summarizeRunBrowserTrackRegion",
    (
        "GET",
        "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}",
    ): "readRunBrowserTrackBytes",
    (
        "HEAD",
        "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}",
    ): "headRunBrowserTrackBytes",
    ("GET", "/api/v1/projects"): "authoringListProjects",
    ("GET", "/api/v1/projects/{project_id}/samples"): "authoringListProjectSamples",
    (
        "GET",
        "/api/v1/projects/{project_id}/input-revisions",
    ): "authoringListProjectInputRevisions",
    ("GET", "/api/v1/agent/authoring-sessions"): "authoringListSessions",
    ("POST", "/api/v1/agent/authoring-sessions"): "authoringCreateSession",
    ("GET", "/api/v1/agent/authoring-sessions/{sid}"): "authoringGetSession",
    (
        "GET",
        "/api/v1/agent/authoring-sessions/{sid}/receipts",
    ): "authoringListReceipts",
    ("PUT", "/api/v1/agent/authoring-sessions/{sid}/draft"): "authoringSaveDraft",
    (
        "POST",
        "/api/v1/agent/authoring-sessions/{sid}/connection",
    ): "authoringOpenConnection",
    (
        "DELETE",
        "/api/v1/agent/authoring-sessions/{sid}/connection",
    ): "authoringCloseConnection",
    ("POST", "/api/v1/agent/authoring-sessions/{sid}/turns"): "authoringCreateTurn",
    (
        "GET",
        "/api/v1/agent/authoring-sessions/{sid}/turns/{turn_id}",
    ): "authoringGetTurn",
    (
        "POST",
        "/api/v1/agent/authoring-sessions/{sid}/proposals/{proposal_id}/adopt",
    ): "authoringAdoptProposal",
    (
        "POST",
        "/api/v1/agent/authoring-sessions/{sid}/proposals/{proposal_id}/reject",
    ): "authoringRejectProposal",
    (
        "POST",
        "/api/v1/agent/authoring-sessions/{sid}/validate",
    ): "authoringValidateDraft",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/registered-results",
    ): "catalogListRegisteredResults",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/registered-results",
    ): "catalogRegisterRegisteredResult",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/registered-results/{result_id}/revisions",
    ): "catalogListRegisteredResultRevisions",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/registered-results/{result_id}/revisions",
    ): "catalogReviseRegisteredResult",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/registered-results/{result_id}/archive",
    ): "catalogArchiveRegisteredResult",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/registered-result-revisions/{result_revision_id}",
    ): "catalogGetRegisteredResultRevision",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/registered-result-revisions/{result_revision_id}/content",
    ): "catalogDownloadRegisteredResultRevision",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/experiments",
    ): "catalogListExperiments",
    ("GET", ARCHIVED_TRACKS_PATH): "catalogListArchivedTracks",
    ("GET", ARCHIVED_VERSION_PATH): "catalogGetArchivedTrack",
    ("GET", ARCHIVED_VERSION_PATH + "/content"): "catalogReadArchivedTrackContent",
    ("HEAD", ARCHIVED_VERSION_PATH + "/content"): "catalogHeadArchivedTrackContent",
    ("GET", ARCHIVED_VERSION_PATH + "/content.tbi"): "catalogReadArchivedTrackIndex",
    ("HEAD", ARCHIVED_VERSION_PATH + "/content.tbi"): "catalogHeadArchivedTrackIndex",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/samples",
    ): "catalogListSamples",
    (
        "GET",
        "/api/v1/catalog/samples/{sample_id}/revisions",
    ): "catalogListSampleRevisions",
    (
        "GET",
        "/api/v1/catalog/samples/{sample_id}/revisions/{sample_revision_id}",
    ): "catalogGetSampleRevision",
    (
        "GET",
        "/api/v1/catalog/experiments/{experiment_id}/revisions",
    ): "catalogListExperimentRevisions",
    (
        "GET",
        "/api/v1/catalog/experiments/{experiment_id}/revisions/{experiment_revision_id}",
    ): "catalogGetExperimentRevision",
    ("GET", "/api/v1/catalog/terms"): "catalogListTerms",
    ("GET", "/api/v1/catalog/terms/{term_id}"): "catalogGetTerm",
    ("POST", "/api/v1/catalog/terms"): "catalogCreateTerm",
    (
        "POST",
        "/api/v1/catalog/terms/{term_id}/revisions",
    ): "catalogReviseTerm",
    ("POST", "/api/v1/catalog/terms/{term_id}/archive"): "catalogArchiveTerm",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/experiments",
    ): "catalogCreateExperiment",
    (
        "POST",
        "/api/v1/catalog/experiments/{experiment_id}/revisions",
    ): "catalogReviseExperiment",
    (
        "POST",
        "/api/v1/catalog/experiments/{experiment_id}/archive",
    ): "catalogArchiveExperiment",
    (
        "POST",
        "/api/v1/catalog/samples/{sample_id}/catalog-revisions",
    ): "catalogReviseSampleCatalog",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/sample-revisions/{sample_revision_id}/run-results",
    ): "catalogListSampleRevisionRunResults",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/experiment-revisions/{experiment_revision_id}/run-results",
    ): "catalogListExperimentRevisionRunResults",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/experiments/{experiment_id}/classification-suggestions",
    ): "catalogGenerateClassificationSuggestion",
    (
        "POST",
        "/api/v1/catalog/projects/{project_id}/proposals",
    ): "catalogRegisterProposal",
    ("GET", "/api/v1/catalog/proposals/{proposal_id}"): "catalogGetProposal",
    (
        "POST",
        "/api/v1/catalog/proposals/{proposal_id}/preview",
    ): "catalogPreviewProposal",
    (
        "POST",
        "/api/v1/catalog/proposals/{proposal_id}/adoptions",
    ): "catalogAdoptProposal",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/adoption-receipts",
    ): "catalogListAdoptionReceipts",
    (
        "GET",
        "/api/v1/catalog/projects/{project_id}/artifact-publications/{run_id}/{artifact_id}/experiment-trace",
    ): "catalogGetArtifactPublicationExperimentTrace",
    (
        "GET",
        "/api/v1/agent/projects/{project_id}/artifact-publications/{run_id}/{artifact_id}/context",
    ): "readPublishedResultContext",
}

HTTP_METHODS = {"get", "put", "post", "delete", "options", "head", "patch", "trace"}

REPO_ROOT = Path(__file__).resolve().parents[2]
COMMITTED_OPENAPI_PATH = REPO_ROOT / "frontend" / "openapi.json"
_EXPORT_SPEC = importlib_util.spec_from_file_location(
    "_helixweave_openapi_export_test",
    REPO_ROOT / "scripts" / "export_openapi.py",
)
assert _EXPORT_SPEC is not None
assert _EXPORT_SPEC.loader is not None
OPENAPI_EXPORT = importlib_util.module_from_spec(_EXPORT_SPEC)
sys.modules[_EXPORT_SPEC.name] = OPENAPI_EXPORT
_EXPORT_SPEC.loader.exec_module(OPENAPI_EXPORT)
WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"
INPUT_LIMIT_FIELDS = (
    ("max_request_bytes", MAX_AUTHORING_REQUEST_BYTES),
    ("max_sample_rows", MAX_SAMPLE_ROWS),
    ("max_sample_columns", MAX_SAMPLE_COLUMNS),
    ("max_sample_column_name_length", MAX_SAMPLE_COLUMN_NAME_LENGTH),
    ("max_sample_cell_length", MAX_SAMPLE_CELL_LENGTH),
)


def _isolated_app_schema(
    tmp_path: Path,
    name: str,
    *,
    enable_peri: bool = False,
) -> dict:
    runtime_root = tmp_path / name
    app = create_app(
        database_url=f"sqlite:///{runtime_root / 'platform.db'}",
        workspace_root=runtime_root / "workspaces",
        enable_peri=enable_peri,
    )
    seed_test_authentication(app)
    try:
        return app.openapi()
    finally:
        try:
            app.state.run_queue.close()
        finally:
            app.state.persistence.close()


def _export_schema(output: Path, *, environment: dict[str, str] | None = None) -> None:
    result = subprocess.run(
        [
            sys.executable,
            "-I",
            "-S",
            "scripts/checkout_bootstrap.py",
            "--repository-root",
            ".",
            "openapi",
            "--output",
            str(output),
        ],
        check=False,
        capture_output=True,
        text=True,
        env=environment,
    )
    assert result.returncode == 0, (
        "OpenAPI export subprocess failed.\n"
        f"stdout:\n{result.stdout}\n"
        f"stderr:\n{result.stderr}"
    )


def _collect_operations(schema: dict) -> dict[tuple[str, str], str]:
    operations: dict[tuple[str, str], str] = {}
    for path, path_item in schema.get("paths", {}).items():
        for method, operation in path_item.items():
            if method.lower() not in HTTP_METHODS:
                continue
            if not isinstance(operation, dict):
                continue
            op_id = operation.get("operationId")
            if op_id is None:
                raise AssertionError(f"Missing operationId for {method.upper()} {path}")
            operations[(method.upper(), path)] = op_id
    return operations


def test_exported_openapi_matches_app_openapi(tmp_path):
    output = tmp_path / "openapi.json"
    _export_schema(output)

    app_schema = _isolated_app_schema(tmp_path, "app-schema")
    exported = json.loads(output.read_text(encoding="utf-8"))

    assert exported["info"]["title"] == app_schema["info"]["title"]
    assert exported["info"]["version"] == app_schema["info"]["version"]
    assert exported["paths"].keys() == app_schema["paths"].keys()
    assert "/api/v1/workflows/" in exported["paths"]
    assert "/api/v1/workflows/{workflow_id}/runs" in exported["paths"]
    assert "/api/v1/runs/{run_id}" in exported["paths"]
    assert "/api/v1/runs/{run_id}/preflight" in exported["paths"]
    assert "/api/v1/workflows/{workflow_id}/agent/chat" not in exported["paths"]
    assert "/api/v1/agent/authoring-sessions/{sid}/connection" not in exported["paths"]


def test_openapi_operations_match_expected_contract(tmp_path):
    schema = _isolated_app_schema(tmp_path, "operations")
    operations = _collect_operations(schema)

    operation_ids = list(operations.values())
    assert len(operation_ids) == len(set(operation_ids)), "duplicate operation_id found"

    peri_paths = {
        "/api/v1/catalog/projects/{project_id}/experiments/{experiment_id}/classification-suggestions",
        "/api/v1/workflows/{workflow_id}/agent/chat",
        "/api/v1/agent/authoring-sessions/{sid}/connection",
        "/api/v1/agent/authoring-sessions/{sid}/turns",
        "/api/v1/agent/authoring-sessions/{sid}/turns/{turn_id}",
    }
    expected = {
        key: value
        for key, value in EXPECTED_OPERATIONS.items()
        if key[1] not in peri_paths
    }
    assert len(operations) == len(expected)
    assert operations == expected


def test_peri_operations_return_only_when_explicitly_enabled(tmp_path):
    operations = _collect_operations(
        _isolated_app_schema(tmp_path, "peri-operations", enable_peri=True)
    )

    assert operations == EXPECTED_OPERATIONS


def test_artifact_publication_openapi_is_strict_path_free_and_has_no_422(tmp_path):
    schema = _isolated_app_schema(tmp_path, "artifact-publications")
    list_operation = schema["paths"]["/api/v1/artifact-publications"]["get"]
    detail_operation = schema["paths"][
        "/api/v1/artifact-publications/{run_id}/{artifact_id}"
    ]["get"]

    assert list_operation["operationId"] == "listArtifactPublications"
    assert detail_operation["operationId"] == "getArtifactPublication"
    assert "422" not in list_operation["responses"]
    assert "422" not in detail_operation["responses"]
    assert "4XX" in list_operation["responses"]
    assert "4XX" in detail_operation["responses"]

    parameters = {item["name"]: item for item in list_operation["parameters"]}
    assert set(parameters) == {
        "project_id",
        "run_id",
        "workflow_id",
        "output_type",
        "associated_run_sample_revision_id",
        "published_from",
        "published_before",
        "current_only",
        "after",
        "limit",
    }
    assert parameters["current_only"]["schema"]["default"] is True
    assert parameters["published_from"]["description"] == (
        "Inclusive UTC publication timestamp lower bound."
    )
    assert parameters["published_before"]["description"] == (
        "Exclusive UTC publication timestamp upper bound."
    )
    assert parameters["limit"]["schema"] == {
        "default": 50,
        "maximum": 100,
        "minimum": 1,
        "title": "Limit",
        "type": "integer",
    }
    detail_parameters = {item["name"]: item for item in detail_operation["parameters"]}
    assert detail_parameters["generation"]["required"] is True

    issue = schema["components"]["schemas"]["ArtifactPublicationIssueResponse"]
    assert issue["additionalProperties"] is False
    assert set(issue["properties"]) == {
        "code",
        "message",
        "severity",
        "path",
        "source",
        "hint",
    }
    assert "technical_message" not in issue["properties"]
    assert "context" not in issue["properties"]

    publication = schema["components"]["schemas"]["ArtifactPublicationResponse"]
    assert publication["additionalProperties"] is False
    assert set(publication["properties"]) == {
        "run_id",
        "project_id",
        "workflow_id",
        "artifact_id",
        "output_type",
        "artifact_generation",
        "artifact_revision",
        "published_at",
        "current_artifact_generation",
        "generation_status",
        "run_sample_binding",
    }
    forbidden = {
        "path",
        "uri",
        "name",
        "mime_type",
        "metadata",
        "config",
        "environment",
        "display_name",
    }
    assert forbidden.isdisjoint(publication["properties"])


def test_workflow_authoring_contract_is_typed_versioned_and_bounded(tmp_path):
    schema = _isolated_app_schema(tmp_path, "workflow-authoring-contract")
    schema_response = schema["components"]["schemas"]["SchemaResponse"]
    assert "schema_hints" not in schema_response["properties"]
    assert "schema" in schema_response["required"]
    assert schema_response["properties"]["schema"] == {
        "anyOf": [
            {"$ref": "#/components/schemas/WorkflowSchemaResponse"},
            {"type": "null"},
        ]
    }

    for component_name in ("JsonValue-Input", "JsonValue-Output"):
        component_ref = f"#/components/schemas/{component_name}"
        json_value = schema["components"]["schemas"][component_name]
        assert json_value == {
            "anyOf": [
                {
                    "additionalProperties": {"$ref": component_ref},
                    "type": "object",
                },
                {
                    "items": {"$ref": component_ref},
                    "type": "array",
                },
                {"type": "string"},
                {"type": "integer"},
                {"type": "number"},
                {"type": "boolean"},
                {"type": "null"},
            ]
        }

    contract = schema["components"]["schemas"]["WorkflowSchemaResponse"]
    assert contract["additionalProperties"] is False
    assert set(contract["required"]) == {
        "schema_version",
        "schema_dialect",
        "coverage",
        "authoring_modes",
        "input_modes",
        "limits",
        "config_schema",
        "sample_schema",
        "option_schema",
    }
    assert contract["properties"]["schema_dialect"]["const"] == (
        "https://json-schema.org/draft/2020-12/schema"
    )

    limits = schema["components"]["schemas"]["WorkflowInputLimitsResponse"]
    assert set(limits["required"]) == {name for name, _ in INPUT_LIMIT_FIELDS}
    for field_name, ceiling in INPUT_LIMIT_FIELDS:
        assert limits["properties"][field_name]["minimum"] == ceiling
        assert limits["properties"][field_name]["maximum"] == ceiling

    validation_request = schema["components"]["schemas"]["ValidationRequest"]
    assert validation_request["additionalProperties"] is False
    samples = validation_request["properties"]["samples"]["anyOf"]
    inline = next(item for item in samples if item.get("type") == "array")
    assert inline["minItems"] == 1
    assert inline["maxItems"] == 1000
    assert inline["items"]["minProperties"] == 1
    assert inline["items"]["maxProperties"] == 64
    assert inline["items"]["propertyNames"]["maxLength"] == 128
    assert inline["items"]["additionalProperties"]["maxLength"] == 4096

    create_request = schema["components"]["schemas"]["RunCreateRequest"]
    assert create_request["additionalProperties"] is False
    assert set(create_request["required"]) == {"snapshot_id"}
    assert set(create_request["properties"]) == {"snapshot_id", "tags"}
    assert create_request["properties"]["snapshot_id"]["pattern"] == (
        "^vsnap_[0-9a-f]{32}$"
    )


@pytest.mark.parametrize(("field_name", "ceiling"), INPUT_LIMIT_FIELDS)
@pytest.mark.parametrize("offset", (-1, 1), ids=("lower", "upper"))
def test_workflow_input_limit_response_requires_exact_platform_ceiling(
    field_name: str,
    ceiling: int,
    offset: int,
):
    values = dict(INPUT_LIMIT_FIELDS)
    values[field_name] = ceiling + offset

    with pytest.raises(ValidationError):
        WorkflowInputLimitsResponse(**values)


def test_authoring_operations_declare_stable_too_large_envelopes(tmp_path):
    schema = _isolated_app_schema(tmp_path, "authoring-too-large")
    validate = schema["paths"]["/api/v1/workflows/{workflow_id}/validate"]["post"]
    create = schema["paths"]["/api/v1/workflows/{workflow_id}/runs"]["post"]

    assert validate["responses"]["413"]["description"] == "Request body too large."
    assert create["responses"]["413"]["description"] == "Request body too large."
    assert validate["responses"]["413"]["content"]["application/json"]["schema"] == {
        "$ref": "#/components/schemas/ValidationResponse"
    }
    assert create["responses"]["413"]["content"]["application/json"]["schema"] == {
        "$ref": "#/components/schemas/RunResponse"
    }


def test_artifact_operations_do_not_publish_unreachable_422_responses(tmp_path):
    schema = _isolated_app_schema(tmp_path, "artifact-responses")

    for path in (
        "/api/v1/runs/{run_id}/artifacts",
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}",
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}/download",
    ):
        responses = schema["paths"][path]["get"]["responses"]
        assert "422" not in responses
        assert "4XX" in responses


def test_artifact_generation_cursor_detail_and_download_are_publicly_bound(
    tmp_path,
):
    schema = _isolated_app_schema(tmp_path, "artifact-generation-contract")
    paths = schema["paths"]
    list_operation = paths["/api/v1/runs/{run_id}/artifacts"]["get"]
    detail_operation = paths["/api/v1/runs/{run_id}/artifacts/{artifact_id}"]["get"]
    download_operation = paths[
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}/download"
    ]["get"]

    list_parameters = {
        parameter["name"]: parameter for parameter in list_operation["parameters"]
    }
    detail_parameters = {
        parameter["name"]: parameter for parameter in detail_operation["parameters"]
    }
    download_parameters = {
        parameter["name"]: parameter for parameter in download_operation["parameters"]
    }

    assert list_parameters["after"]["required"] is False
    assert list_parameters["generation"]["required"] is False
    assert list_parameters["after"]["schema"]["anyOf"][0]["pattern"].startswith(
        "^artifactcur_"
    )
    assert detail_parameters["generation"]["required"] is True
    assert download_parameters["generation"]["required"] is True
    assert download_parameters["revision"]["required"] is True
    assert "409" in list_operation["responses"]
    assert "409" in detail_operation["responses"]
    assert list_operation["responses"]["409"]["content"]["application/json"][
        "schema"
    ] == {"$ref": "#/components/schemas/RunArtifactsResponse"}
    assert detail_operation["responses"]["409"]["content"]["application/json"][
        "schema"
    ] == {"$ref": "#/components/schemas/RunArtifactDetailResponse"}

    list_schema = schema["components"]["schemas"]["RunArtifactsResponse"]
    detail_schema = schema["components"]["schemas"]["RunArtifactDetailResponse"]
    assert "artifact_generation" in list_schema["required"]
    assert "artifact_generation" in detail_schema["required"]
    assert (
        list_schema["properties"]["artifact_generation"]["anyOf"][0]["pattern"]
        == "^artifactgen-[0-9a-f]{64}$"
    )


def test_artifact_download_contract_is_binary_and_has_bounded_error_envelopes(
    tmp_path,
):
    schema = _isolated_app_schema(tmp_path, "artifact-download-contract")
    operation = schema["paths"][
        "/api/v1/runs/{run_id}/artifacts/{artifact_id}/download"
    ]["get"]

    assert operation["operationId"] == "downloadRunArtifact"
    assert set(operation["responses"]) == {"200", "404", "409", "4XX", "500"}
    binary = operation["responses"]["200"]["content"]["application/octet-stream"][
        "schema"
    ]
    assert binary == {"type": "string", "format": "binary"}
    for status in ("404", "409", "4XX", "500"):
        response_schema = operation["responses"][status]["content"]["application/json"][
            "schema"
        ]
        assert response_schema == {
            "$ref": "#/components/schemas/RunArtifactDownloadErrorResponse"
        }
    issue_properties = schema["components"]["schemas"]["ArtifactDownloadIssueResponse"][
        "properties"
    ]
    assert "technical_message" not in issue_properties
    context_ref = issue_properties["context"]["$ref"]
    assert context_ref == ("#/components/schemas/ArtifactDownloadIssueContextResponse")
    context_schema = schema["components"]["schemas"][
        "ArtifactDownloadIssueContextResponse"
    ]
    assert context_schema["additionalProperties"] is False
    assert set(context_schema["properties"]) == {"reason_code"}


def test_qc_metric_operation_is_lossless_and_has_declared_error_envelopes(tmp_path):
    schema = _isolated_app_schema(tmp_path, "qc-metric-contract")
    operation = schema["paths"]["/api/v1/runs/{run_id}/qc-metrics"]["get"]

    assert operation["operationId"] == "listRunQcMetrics"
    assert "422" not in operation["responses"]
    assert {"200", "400", "404", "4XX", "500"} <= set(operation["responses"])
    value_schema = schema["components"]["schemas"]["QcMetricResponse"]["properties"][
        "value"
    ]
    assert value_schema["type"] == "string"
    unit_schema = schema["components"]["schemas"]["QcMetricResponse"]["properties"][
        "unit"
    ]
    assert unit_schema["enum"] == ["count", "fraction", "ratio", "score"]
    required = set(schema["components"]["schemas"]["QcMetricResponse"]["required"])
    assert {"sample_id", "experiment_id", "assay", "qc_flag"} <= required


def test_committed_openapi_matches_current_app(tmp_path):
    """Drift gate: the committed frontend/openapi.json must equal create_app().openapi().

    This prevents frontend code from running against a stale contract.
    """
    assert COMMITTED_OPENAPI_PATH.exists(), "committed openapi.json not found"
    committed = json.loads(COMMITTED_OPENAPI_PATH.read_text(encoding="utf-8"))
    current = _isolated_app_schema(tmp_path, "committed-contract")

    assert committed == current, (
        "committed openapi.json drifts from create_app().openapi()"
    )


def test_export_does_not_recover_environment_configured_runtime_database(
    tmp_path,
):
    runtime_database = tmp_path / "configured-runtime" / "platform.db"
    database_url = f"sqlite:///{runtime_database}"
    output = tmp_path / "configured-openapi.json"
    environment = dict(os.environ)
    environment["ENCODE_PIPELINE_DATABASE_URL"] = database_url

    persistence = open_run_persistence(database_url)
    try:
        run_service = create_default_run_service(
            registry=create_default_workflow_registry(),
            repository=persistence.repository,
        )
        created = run_service.create_run(WORKFLOW_ID, WorkflowInputs(config={}))
        run_service.transition_run(created.run_id, RunStatus.VALIDATING)
        events_before_export = run_service.list_events(created.run_id)
    finally:
        persistence.close()

    _export_schema(output, environment=environment)

    assert output.is_file()
    persistence = open_run_persistence(database_url)
    try:
        run_service = create_default_run_service(
            registry=create_default_workflow_registry(),
            repository=persistence.repository,
        )
        assert run_service.get_run(created.run_id).status is RunStatus.VALIDATING
        assert run_service.list_events(created.run_id) == events_before_export
    finally:
        persistence.close()


def test_export_does_not_create_default_runtime_database(tmp_path):
    fake_home = tmp_path / "isolated-home"
    fake_home.mkdir()
    output = tmp_path / "default-openapi.json"
    environment = dict(os.environ)
    environment.pop("ENCODE_PIPELINE_DATABASE_URL", None)
    # The CI environment may install editable dependencies in the user site.
    # Preserve that import location while HOME independently exercises runtime
    # default-path isolation in the child process.
    environment["PYTHONUSERBASE"] = site.getuserbase()
    environment["HOME"] = str(fake_home)

    _export_schema(output, environment=environment)

    assert output.is_file()
    assert not (fake_home / ".encode-pipeline" / "platform.db").exists()


def test_export_ignores_invalid_environment_worker_settings(tmp_path):
    output = tmp_path / "isolated-worker-openapi.json"
    environment = dict(os.environ)
    environment[REDIS_URL_ENV] = "not-a-redis-url"
    environment[QUEUE_NAME_ENV] = " "
    environment[JOB_TIMEOUT_SECONDS_ENV] = "not-an-integer"
    environment[REDIS_CONNECT_TIMEOUT_SECONDS_ENV] = "not-a-timeout"
    environment[REDIS_API_READ_TIMEOUT_SECONDS_ENV] = "not-a-timeout"
    environment[WORKSPACE_ROOT_ENV] = "relative/runtime-workspaces"

    _export_schema(output, environment=environment)

    assert output.is_file()
    exported = json.loads(output.read_text(encoding="utf-8"))
    assert exported["info"] == {
        "title": "HelixWeave API",
        "description": "Reproducible omics workflows, from inputs to evidence.",
        "version": "0.4.1",
    }
