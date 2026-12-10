"""Authenticated dual-state checks for the public Peri feature boundary."""

from __future__ import annotations

import pytest

from api_test_client import ApiTestClient
from conftest import seed_test_authentication
from encode_pipeline.api.feature_flags import ENABLE_PERI_ENV, peri_enabled
from encode_pipeline.api.main import create_app
from encode_pipeline.services.data_registry import DataRegistryService


WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"
SESSIONS = "/api/v1/agent/authoring-sessions"


def _close(app) -> None:
    try:
        app.state.run_queue.close()
    finally:
        app.state.persistence.close()


@pytest.mark.parametrize("value", ["1", "true", "TRUE", "yes", "on"])
def test_peri_flag_accepts_explicit_true_values(value: str) -> None:
    assert peri_enabled({ENABLE_PERI_ENV: value}) is True


@pytest.mark.parametrize("value", [None, "", "0", "false", "off", "invalid"])
def test_peri_flag_fails_closed(value: str | None) -> None:
    environment = {} if value is None else {ENABLE_PERI_ENV: value}
    assert peri_enabled(environment) is False


def test_default_disables_owner_and_agent_composition(monkeypatch, tmp_path) -> None:
    def unexpected(*args, **kwargs):
        raise AssertionError("disabled Peri composition must not run")

    monkeypatch.delenv(ENABLE_PERI_ENV, raising=False)
    monkeypatch.setenv("HELIXWEAVE_PERI_OWNER_SOCKET", str(tmp_path / "owner.sock"))
    monkeypatch.setattr("encode_pipeline.api.main.load_catalog_model", unexpected)
    monkeypatch.setattr(
        "encode_pipeline.api.main.load_authoring_bridge",
        unexpected,
    )
    monkeypatch.setattr(
        "encode_pipeline.api.main.create_default_agent_service",
        unexpected,
    )
    app = create_app(
        database_url=f"sqlite:///{tmp_path / 'platform.db'}",
        workspace_root=tmp_path / "workspaces",
    )
    try:
        assert app.state.peri_enabled is False
        assert app.state.experiment_catalog_service._catalog_model is None
        assert app.state.authoring_bridge is None
        assert app.state.agent_service is None
    finally:
        _close(app)


def test_authenticated_peri_routes_are_absent_by_default(tmp_path) -> None:
    app = create_app(
        database_url=f"sqlite:///{tmp_path / 'platform.db'}",
        workspace_root=tmp_path / "workspaces",
        enable_peri=False,
    )
    seed_test_authentication(app)
    try:
        project = DataRegistryService(
            repository=app.state.persistence.data_registry_repository
        ).create_project("Disabled Peri fixture")
        with ApiTestClient(app) as client:
            session = client.get("/api/v1/auth/session")
            assert session.status_code == 200
            assert session.json()["authenticated"] is True
            assert session.json()["peri_enabled"] is False
            created = client.post(
                SESSIONS,
                json={
                    "project_id": project.project_id,
                    "workflow_id": WORKFLOW_ID,
                },
            )
            assert created.status_code == 200, created.text
            sid = created.json()["sid"]
            experiment_url = (
                f"/api/v1/catalog/projects/{project.project_id}/experiments"
            )
            assert client.get(experiment_url).status_code == 200
            suggestion = client.post(
                f"{experiment_url}/experiment-test/classification-suggestions", json={}
            )
            assert suggestion.status_code == 404
            requests = (
                (
                    f"/api/v1/workflows/{WORKFLOW_ID}/agent/chat",
                    {"message": "Explain this workflow."},
                ),
                (
                    f"{SESSIONS}/{sid}/run-actions/preview",
                    {"target": {"action": "cancel", "run_id": "run-valid"}},
                ),
                (
                    f"{SESSIONS}/{sid}/run-actions/confirm",
                    {
                        "target": {"action": "cancel", "run_id": "run-valid"},
                        "confirmation": "1." + "0" * 64,
                    },
                ),
                (f"{SESSIONS}/{sid}/connection", None),
                (
                    f"{SESSIONS}/{sid}/turns",
                    {
                        "client_turn_id": "0" * 32,
                        "expected_revision": 0,
                        "question": {"intent": "suggest", "field_tokens": []},
                    },
                ),
            )
            for url, body in requests:
                response = client.post(url, json=body)
                assert response.status_code == 404, (url, response.text)
            assert (
                client.request("DELETE", f"{SESSIONS}/{sid}/connection").status_code
                == 404
            )
            assert (
                client.get(f"{SESSIONS}/{sid}/turns/atr_{'0' * 32}").status_code == 404
            )
    finally:
        _close(app)


def test_explicit_enable_restores_composition_and_session_capability(
    monkeypatch,
    tmp_path,
) -> None:
    monkeypatch.setenv(ENABLE_PERI_ENV, "true")
    app = create_app(
        database_url=f"sqlite:///{tmp_path / 'platform.db'}",
        workspace_root=tmp_path / "workspaces",
    )
    seed_test_authentication(app)
    try:
        assert app.state.peri_enabled is True
        assert app.state.authoring_bridge is not None
        assert app.state.agent_service is not None
        with ApiTestClient(app) as client:
            session = client.get("/api/v1/auth/session")
            assert session.json()["peri_enabled"] is True
            response = client.post(
                f"/api/v1/workflows/{WORKFLOW_ID}/agent/chat",
                json={"message": "Explain this workflow."},
            )
            assert response.status_code == 200, response.text
    finally:
        _close(app)


@pytest.mark.parametrize("enable_peri", [False, True])
def test_manual_authoring_request_limits(tmp_path, enable_peri):
    app = create_app(
        database_url=f"sqlite:///{tmp_path / 'limits.db'}",
        workspace_root=tmp_path / "workspaces",
        enable_peri=enable_peri,
    )
    seed_test_authentication(app)
    try:
        with ApiTestClient(app) as client:
            body = b" " * (256 * 1024 + 1)
            for method, path in (
                ("POST", SESSIONS),
                ("PUT", f"{SESSIONS}/session/draft"),
                ("POST", f"{SESSIONS}/session/validate"),
            ):
                response = client.request(method, path, content=body)
                assert response.status_code == 413
                assert response.json()["reason_code"] == "REQUEST_TOO_LARGE"
            assert client.post(
                f"{SESSIONS}/session/turns", content=body
            ).status_code == (413 if enable_peri else 404)
    finally:
        _close(app)
