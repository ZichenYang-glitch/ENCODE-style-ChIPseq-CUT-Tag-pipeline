"""Seed one temporary SQLite project and serve its real catalog API."""

from __future__ import annotations

import argparse
from http.cookiejar import CookieJar
import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request

from encode_pipeline.api.main import create_app
from encode_pipeline.frontend_assets.asgi import ManifestStaticApplication
from encode_pipeline.frontend_assets import load_packaged_frontend_assets
from encode_pipeline.services.authentication_service import (
    AccountAdministrationService,
    AuthenticationActor,
)
from encode_pipeline.services.data_registry import DataRegistryService
from encode_pipeline.services.input_registry import InputRegistryService


ADMIN_USERNAME = "catalog-admin"
ADMIN_PASSWORD = "catalog-browser-admin"
MEMBER_USERNAME = "catalog-member"
MEMBER_PASSWORD = "catalog-browser-member"


def _csrf(jar: CookieJar) -> str:
    for cookie in jar:
        if cookie.name == "helixweave_csrf":
            return cookie.value
    raise RuntimeError("login did not set a CSRF cookie")


def _request(
    opener: urllib.request.OpenerDirector,
    method: str,
    url: str,
    body: dict | None = None,
    headers: dict[str, str] | None = None,
) -> dict:
    data = None if body is None else json.dumps(body).encode()
    request = urllib.request.Request(url, data=data, method=method)
    if body is not None:
        request.add_header("Content-Type", "application/json")
    for key, value in (headers or {}).items():
        request.add_header(key, value)
    try:
        with opener.open(request, timeout=30) as response:
            raw = response.read()
            status = response.status
    except urllib.error.HTTPError as error:
        raw = error.read()
        status = error.code
    payload = json.loads(raw.decode()) if raw else {}
    if status >= 400:
        raise RuntimeError(f"{method} {url} -> {status} {payload}")
    if not isinstance(payload, dict):
        raise RuntimeError(f"{method} {url} returned {payload!r}")
    return payload


def _wait_until_ready(opener: urllib.request.OpenerDirector, base: str) -> None:
    deadline = time.monotonic() + 30
    last_error = "API did not start"
    while time.monotonic() < deadline:
        try:
            _request(opener, "GET", f"{base}/api/v1/auth/session")
            return
        except (RuntimeError, urllib.error.URLError, TimeoutError) as error:
            last_error = str(error)
            time.sleep(0.1)
    raise RuntimeError(last_error)


def _known(term: dict) -> dict:
    return {
        "status": "known",
        "term_id": term["term_id"],
        "term_revision_id": term["revision"]["term_revision_id"],
    }


def _pin(term: dict) -> dict:
    return {
        "term_id": term["term_id"],
        "term_revision_id": term["revision"]["term_revision_id"],
    }


def _seed(base: str) -> dict[str, object]:
    jar = CookieJar()
    # Ignore HTTP_PROXY. Python's bypass does not treat 127.0.0.1 as loopback
    # for a 127.* no_proxy pattern, so the seed client would hit the proxy.
    opener = urllib.request.build_opener(
        urllib.request.ProxyHandler({}),
        urllib.request.HTTPCookieProcessor(jar),
    )
    _wait_until_ready(opener, base)
    _request(
        opener,
        "POST",
        f"{base}/api/v1/auth/login",
        {"username": ADMIN_USERNAME, "password": ADMIN_PASSWORD},
    )

    def post(path: str, body: dict, key: str) -> dict:
        return _request(
            opener,
            "POST",
            f"{base}{path}",
            body,
            {"Idempotency-Key": key, "X-CSRF-Token": _csrf(jar)},
        )

    def term(term_type: str, name: str, key: str) -> dict:
        return post(
            "/api/v1/catalog/terms",
            {"term_type": term_type, "display_name": name},
            key,
        )

    cuttag = term("assay", "CUT&Tag", "assay-cuttag")
    atac = term("assay", "ATAC-seq", "assay-atac")
    target = term("target", "H3K27me3", "target-h3k27me3")
    batch = term("batch", "batch-1", "batch-1")
    role = term("replicate_role", "treatment", "role-treatment")
    cell_type = term("cell_type", "regulatory T cell", "cell-treg")
    return {
        "opener": opener,
        "post": post,
        "cuttag": cuttag,
        "atac": atac,
        "target": target,
        "batch": batch,
        "role": role,
        "cell_type": cell_type,
    }


def _experiments(seed: dict, project_id: str, sample_revision_id: str) -> dict:
    post = seed["post"]

    def create(key: str, name: str, assay: dict) -> dict:
        return post(
            f"/api/v1/catalog/projects/{project_id}/experiments",
            {
                "stable_key": key,
                "display_name": name,
                "assay": _known(assay),
                "target": _known(seed["target"]),
                "batch": _known(seed["batch"]),
                "samples": [
                    {
                        "sample_revision_id": sample_revision_id,
                        "replicate_role": _known(seed["role"]),
                    }
                ],
            },
            f"experiment-{key}",
        )

    first = create("cut-page-00", "Treg CUT&Tag v1", seed["cuttag"])
    revised = post(
        f"/api/v1/catalog/experiments/{first['experiment_id']}/revisions",
        {
            "expected_revision_number": 1,
            "display_name": "Treg CUT&Tag v2",
            "assay": _known(seed["cuttag"]),
            "target": _known(seed["target"]),
            "batch": _known(seed["batch"]),
            "samples": [
                {
                    "sample_revision_id": sample_revision_id,
                    "replicate_role": _known(seed["role"]),
                }
            ],
        },
        "experiment-cut-page-00-revise",
    )
    for number in range(1, 21):
        create(f"cut-page-{number:02d}", f"CUT&Tag page {number:02d}", seed["cuttag"])
    create("atac-excluded", "ATAC excluded", seed["atac"])
    return {"first": first, "revised": revised}


def _history(
    seed: dict,
    project_id: str,
    sample_revision_id: str,
    revision_count: int,
) -> dict:
    post = seed["post"]
    first = post(
        f"/api/v1/catalog/projects/{project_id}/experiments",
        {
            "stable_key": "history",
            "display_name": "History 1",
            "assay": _known(seed["cuttag"]),
            "target": _known(seed["target"]),
            "batch": _known(seed["batch"]),
            "samples": [
                {
                    "sample_revision_id": sample_revision_id,
                    "replicate_role": _known(seed["role"]),
                }
            ],
        },
        "history-0001",
    )
    current = first
    for number in range(1, revision_count):
        current = post(
            f"/api/v1/catalog/experiments/{first['experiment_id']}/revisions",
            {
                "expected_revision_number": number,
                "display_name": f"History {number + 1}",
                "assay": _known(seed["cuttag"]),
                "target": _known(seed["target"]),
                "batch": _known(seed["batch"]),
                "samples": [
                    {
                        "sample_revision_id": sample_revision_id,
                        "replicate_role": _known(seed["role"]),
                    }
                ],
            },
            f"history-{number + 1:04d}",
        )
        if number % 100 == 0:
            print(f"catalog history seeded {number + 1}", file=sys.stderr, flush=True)
    return {"first": first, "revised": current}


def _configure_archive_fixture(root: Path, database_url: str, workspace: Path) -> None:
    if not all(
        (root / "pool" / version / "signal.bw").is_file() for version in ("v1", "v2")
    ):
        raise RuntimeError(
            "Generate both bigWigs with archive_track_fixtures.py first."
        )
    if (root / "catalog.sqlite").exists():
        raise RuntimeError(
            "--archive-work needs a directory without an existing database."
        )
    archive = root / "archive"
    archive.mkdir()
    config = root / "storage-pools.json"
    with config.open("x", encoding="utf-8") as stream:
        json.dump(
            {
                "schema_version": "storage-pool-roots-v1",
                "storage_pool_roots": {"archive-fixture": str(root / "pool")},
            },
            stream,
        )
    # The API and each separate operator process use the same fresh database.
    os.environ.update(
        ENCODE_PIPELINE_ARCHIVE_ROOT=str(archive),
        ENCODE_PIPELINE_DATABASE_URL=database_url,
        ENCODE_PIPELINE_STORAGE_POOL_CONFIG=str(config),
        ENCODE_PIPELINE_WORKSPACE_ROOT=str(workspace),
    )


def _archive_command(*arguments: str) -> dict:
    result = subprocess.run(
        [sys.executable, "-I", "-m", "encode_pipeline", "archive", *arguments],
        capture_output=True,
        text=True,
        timeout=30,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"Archive {arguments[0]} failed: {result.stderr or result.stdout}"
        )
    return json.loads(result.stdout)


def _seal_archived_signal(
    project_id: str, experiment: dict, registered_revision: dict
) -> dict:
    return _archive_command(
        "seal",
        "registered",
        "--project-id",
        project_id,
        "--experiment-id",
        experiment["experiment_id"],
        "--experiment-revision-id",
        experiment["experiment_revision_id"],
        "--track-key",
        "signal",
        "--display-name",
        "signal.bw",
        "--assembly",
        "hg38",
        "--track-type",
        "bigwig",
        "--result-id",
        registered_revision["result_id"],
        "--result-revision-id",
        registered_revision["result_revision_id"],
    )


def _archive_versions(
    root: Path, seed: dict, project_id: str, experiments: dict
) -> list[dict]:
    post = seed["post"]
    collection = f"/api/v1/catalog/projects/{project_id}/registered-results"
    first = post(
        collection,
        {
            "stable_key": "synthetic-archive-signal",
            "display_name": "signal.bw",
            "format": "bigwig",
            "origin": {"kind": "external", "source": {"status": "unknown"}},
            "method": {"status": "unknown"},
            "reference": {"status": "unknown"},
            "pool_relative_path": "v1/signal.bw",
        },
        "register-synthetic-signal",
    )["revision"]
    first_seal = _seal_archived_signal(project_id, experiments["first"], first)
    second = post(
        f"{collection}/{first['result_id']}/revisions",
        {"expected_revision_number": 1, "pool_relative_path": "v2/signal.bw"},
        "revise-synthetic-signal",
    )["revision"]
    second_seal = _seal_archived_signal(project_id, experiments["revised"], second)
    replay = _seal_archived_signal(project_id, experiments["first"], first)
    if replay["archive_version_id"] != first_seal["archive_version_id"]:
        raise RuntimeError("Re-sealing the first registered revision changed its ID.")
    # Both registered paths disappear before the browser opens the experiment.
    (root / "pool").rename(root / "retired-pool")
    backup = (root / "archive").rename(root / "archive-backup")
    shutil.copytree(backup, root / "archive")
    fixtures = []
    for seal, revision, experiment in (
        (first_seal, first, experiments["first"]),
        (second_seal, second, experiments["revised"]),
    ):
        restored = _archive_command(
            "restore",
            "--project-id",
            project_id,
            "--experiment-id",
            experiment["experiment_id"],
            "--archive-version-id",
            seal["archive_version_id"],
        )
        if restored != seal:
            raise RuntimeError(
                "Restoring the archive changed the original seal receipt."
            )
        if seal["version_number"] != revision["revision_number"]:
            raise RuntimeError(
                "The operator seal returned an unexpected result version."
            )
        registered_bytes = revision["bytes"]
        if seal["members"] != {
            "data": {
                "size_bytes": registered_bytes["size_bytes"],
                "sha256": registered_bytes["content_sha256"],
            }
        }:
            raise RuntimeError("The sealed bytes differ from the registered revision.")
        fixtures.append(
            {
                "archive_version_id": seal["archive_version_id"],
                "restored_version_id": restored["archive_version_id"],
                "version_number": revision["revision_number"],
                "project_id": project_id,
                "experiment_id": experiment["experiment_id"],
                "experiment_revision_id": experiment["experiment_revision_id"],
                "source": {
                    "kind": "registered",
                    "result_id": revision["result_id"],
                    "result_revision_id": revision["result_revision_id"],
                },
                **registered_bytes,
            }
        )
    return fixtures


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument(
        "--long-history",
        action="store_true",
        help="Seed one experiment with 24 revisions instead of the paging fixture.",
    )
    parser.add_argument(
        "--head-revision",
        type=int,
        default=0,
        help="Seed one experiment with this many revisions.",
    )
    parser.add_argument(
        "--packaged",
        action="store_true",
        help="Serve the packaged frontend on this origin.",
    )
    parser.add_argument(
        "--archive-work",
        type=Path,
        help="Serve the installed frontend with two sealed tracks from a fresh fixture.",
    )
    args = parser.parse_args()
    if args.archive_work and (
        args.host != "127.0.0.1" or args.head_revision or args.long_history
    ):
        parser.error("--archive-work requires the default host and history options")

    with socket.socket() as listener:
        listener.bind((args.host, 0))
        serve(args, listener)


def serve(args: argparse.Namespace, listener: socket.socket) -> None:
    root = (
        args.archive_work.resolve()
        if args.archive_work
        else Path(tempfile.mkdtemp(prefix="catalog-page-"))
    )
    database_url = f"sqlite:///{root / 'catalog.sqlite'}"
    workspace = root / "workspaces"
    if args.archive_work:
        _configure_archive_fixture(root, database_url, workspace)
    app = create_app(
        database_url=database_url,
        workspace_root=workspace,
    )
    if args.archive_work or args.packaged:
        assets = load_packaged_frontend_assets()
        app.mount(
            "/",
            ManifestStaticApplication(assets),
            name="frontend",
        )
    accounts = AccountAdministrationService(
        repository=app.state.authentication_repository
    )
    admin = accounts.bootstrap_initial_administrator(ADMIN_USERNAME, ADMIN_PASSWORD)
    accounts.create_member(
        AuthenticationActor.local_operator(),
        MEMBER_USERNAME,
        MEMBER_PASSWORD,
    )
    registry = DataRegistryService(
        repository=app.state.persistence.data_registry_repository
    )
    project = registry.create_project("Treg project")
    sample = registry.import_sample(
        project.project_id,
        stable_key="treg",
        display_name="treg",
        attributes={"organism": "human"},
    )
    if args.archive_work:
        inputs = InputRegistryService(
            repository=app.state.persistence.input_registry_repository
        )
        pool = inputs.create_storage_pool(
            display_name="Synthetic registered tracks", config_key="archive-fixture"
        )
        inputs.bind_project_storage_pool(project.project_id, pool.storage_pool_id)
    port = listener.getsockname()[1]
    import uvicorn

    server = uvicorn.Server(
        uvicorn.Config(
            app,
            host=args.host,
            port=port,
            log_level="warning",
            access_log=False,
        )
    )
    server.install_signal_handlers = lambda: None
    thread = threading.Thread(
        target=server.run, kwargs={"sockets": [listener]}, daemon=True
    )
    thread.start()
    base = f"http://{args.host}:{port}"
    try:
        seeded = _seed(base)
        classified = seeded["post"](
            f"/api/v1/catalog/samples/{sample.sample.sample_id}/catalog-revisions",
            {
                "expected_revision_number": 1,
                "display_name": "treg",
                "catalog": {
                    "schema_version": 1,
                    "species": {"status": "unknown"},
                    "tissue": {"status": "unknown"},
                    "cell_type": {
                        "status": "known",
                        "values": [_pin(seeded["cell_type"])],
                    },
                    "cell_line": {"status": "not_applicable", "values": []},
                    "treatment": {"status": "not_applicable", "values": []},
                    "tag": {"status": "not_applicable", "values": []},
                },
            },
            "catalog-treg",
        )
        sample_revision_id = classified["sample_revision_id"]
        history_count = (
            2
            if args.archive_work
            else args.head_revision or (24 if args.long_history else 0)
        )
        if history_count > 0:
            created = _history(
                seeded,
                project.project_id,
                sample_revision_id,
                history_count,
            )
            current_name = f"History {history_count}"
            older_name = "History 1"
            head_revision_number = history_count
        else:
            created = _experiments(seeded, project.project_id, sample_revision_id)
            current_name = "Treg CUT&Tag v2"
            older_name = "Treg CUT&Tag v1"
            head_revision_number = 2
        if args.archive_work:
            archive_versions = _archive_versions(
                root, seeded, project.project_id, created
            )
    except Exception:
        server.should_exit = True
        raise
    manifest = {
        "api_base": base,
        "admin_username": ADMIN_USERNAME,
        "admin_password": ADMIN_PASSWORD,
        "member_username": MEMBER_USERNAME,
        "member_password": MEMBER_PASSWORD,
        "admin_user_id": admin.user_id,
        "project_id": project.project_id,
        "project_name": "Treg project",
        "assay_term_id": seeded["cuttag"]["term_id"],
        "assay_name": "CUT&Tag",
        "cell_type_term_id": seeded["cell_type"]["term_id"],
        "cell_type_name": "regulatory T cell",
        "sample_revision_id": sample_revision_id,
        "experiment_id": created["revised"]["experiment_id"],
        "older_revision_id": created["first"]["experiment_revision_id"],
        "current_name": current_name,
        "older_name": older_name,
        "head_revision_number": head_revision_number,
        "page_two_name": "CUT&Tag page 20",
        "excluded_name": "ATAC excluded",
        "write": {
            "assay": _known(seeded["cuttag"]),
            "target": _known(seeded["target"]),
            "batch": _known(seeded["batch"]),
            "sample_revision_id": sample_revision_id,
            "replicate_role": _known(seeded["role"]),
        },
    }
    if args.archive_work:
        manifest["archive_versions"] = archive_versions
        manifest["frontend_identity"] = assets.manifest.identity
    print(f"CATALOG_PAGE_READY {json.dumps(manifest)}", flush=True)
    try:
        while thread.is_alive():
            thread.join(timeout=3600)
    finally:
        server.should_exit = True


if __name__ == "__main__":
    main()
