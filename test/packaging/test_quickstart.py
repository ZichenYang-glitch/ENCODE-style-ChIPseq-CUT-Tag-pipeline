"""Deterministic checks for the loopback Docker Compose quickstart."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import sys

import pytest
import yaml

from encode_pipeline.persistence import (
    create_session_factory,
    open_run_persistence,
)
from encode_pipeline.persistence.authentication import (
    SqlAlchemyAuthenticationRepository,
)


ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "containers" / "quickstart" / "init.py"
SPEC = importlib.util.spec_from_file_location("_quickstart_init", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
QUICKSTART = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = QUICKSTART
SPEC.loader.exec_module(QUICKSTART)
DEMO_SPEC = importlib.util.spec_from_file_location(
    "_quickstart_demo",
    ROOT / "containers" / "quickstart" / "demo.py",
)
assert DEMO_SPEC is not None and DEMO_SPEC.loader is not None
DEMO = importlib.util.module_from_spec(DEMO_SPEC)
sys.modules[DEMO_SPEC.name] = DEMO
DEMO_SPEC.loader.exec_module(DEMO)


def test_compose_is_loopback_only_and_disables_peri_by_default() -> None:
    compose = yaml.safe_load((ROOT / "docker-compose.yml").read_text(encoding="utf-8"))
    assert {"redis", "init", "api", "worker", "frontend"} <= set(compose["services"])
    assert compose["services"]["frontend"]["ports"] == [
        "127.0.0.1:${HELIXWEAVE_FRONTEND_PORT:-5173}:8080"
    ]
    assert "ports" not in compose["services"]["api"]
    assert "ports" not in compose["services"]["redis"]
    environment = compose["services"]["api"]["environment"]
    assert environment["HELIXWEAVE_ENABLE_PERI"] == "${HELIXWEAVE_ENABLE_PERI:-false}"
    assert environment["ENCODE_PIPELINE_DATABASE_URL"] == "sqlite:////data/platform.db"
    assert "/home/" not in json.dumps(compose)


def test_quickstart_initializes_once_and_reuses_existing_admin(
    tmp_path,
    capsys,
) -> None:
    root = tmp_path / "data"
    database_url = f"sqlite:///{root / 'platform.db'}"
    environ = {
        "HELIXWEAVE_QUICKSTART_ROOT": str(root),
        "ENCODE_PIPELINE_DATABASE_URL": database_url,
    }

    assert QUICKSTART.main(environ) == 0
    first = capsys.readouterr().out
    assert "Initial administrator: admin" in first
    password_lines = [
        line
        for line in first.splitlines()
        if line.startswith("Initial administrator password: ")
    ]
    assert len(password_lines) == 1
    assert len(password_lines[0].removeprefix("Initial administrator password: ")) >= 32
    demo = json.loads((root / "demo-inputs.json").read_text(encoding="utf-8"))
    assert demo["workflowId"] == "encode-style-chipseq-cuttag-atac-mnase"
    assert Path(demo["configPath"]).is_file()
    assert Path(demo["samplesPath"]).is_file()
    assert demo["referenceProfileRevisionId"].startswith("refpr_")

    assert QUICKSTART.main(environ) == 0
    second_demo = json.loads((root / "demo-inputs.json").read_text(encoding="utf-8"))
    assert (
        second_demo["referenceProfileRevisionId"] == demo["referenceProfileRevisionId"]
    )
    second = capsys.readouterr().out
    assert "Administrator setup is already complete." in second
    assert "Initial administrator password:" not in second

    persistence = open_run_persistence(database_url)
    try:
        accounts = SqlAlchemyAuthenticationRepository(
            create_session_factory(persistence.engine)
        )
        assert len(accounts.list_accounts()) == 1
    finally:
        persistence.close()


def test_demo_uses_the_prepared_reference_and_snapshot(
    tmp_path, monkeypatch, capsys
) -> None:
    snapshot_id = "vsnap_" + "0" * 32
    (tmp_path / "demo-project").mkdir()
    (tmp_path / "demo-inputs.json").write_text(
        json.dumps(
            {
                "workflowId": "encode-style-chipseq-cuttag-atac-mnase",
                "configPath": "/data/demo-config.yaml",
                "samplesPath": "/data/demo-project/samples.tsv",
                "referenceProfileRevisionId": "refpr_" + "1" * 32,
            }
        ),
        encoding="utf-8",
    )
    calls = []

    def invoke(argv, **kwargs):
        calls.append(argv)
        validated = argv[1] == "validate"
        return type(
            "Result",
            (),
            {
                "returncode": 0,
                "stdout": json.dumps({"snapshot_id": snapshot_id})
                if validated
                else '{"ok":true}',
                "stderr": "",
            },
        )()

    monkeypatch.setattr(DEMO.subprocess, "run", invoke)
    assert DEMO.main(tmp_path) == 0
    assert Path.cwd() == tmp_path / "demo-project"
    assert calls[0][1:3] == ["validate", "--workflow"]
    assert calls[0][-3:] == [
        "--reference-profile-revision-id",
        "refpr_" + "1" * 32,
        "--json",
    ]
    assert calls[1][1:] == ["run", "--snapshot", snapshot_id, "--wait", "--json"]
    assert snapshot_id in capsys.readouterr().out


def test_quickstart_rejects_unsafe_runtime_root(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    for root in ("/", "relative"):
        with pytest.raises(ValueError):
            QUICKSTART.main(
                {
                    "HELIXWEAVE_QUICKSTART_ROOT": root,
                    "ENCODE_PIPELINE_DATABASE_URL": "sqlite:///unused.db",
                }
            )
