"""Precompiled frontend identity, verification, and same-origin serving tests."""

from __future__ import annotations

import asyncio
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import runpy
from unittest.mock import Mock

import httpx
import pytest

from encode_pipeline.deployment.errors import DeploymentError
from encode_pipeline.deployment.frontend import (
    API_CONTRACT_ENVIRONMENT,
    ENCODE_RUNTIME_ROOT_ENVIRONMENT,
    ManifestStaticApplication,
    create_app as create_deployed_app,
)
from encode_pipeline.frontend_assets import (
    AssetRecord,
    FrontendAssetManifest,
    VerifiedFrontendAssets,
    build_frontend_assets,
    canonical_json_sha256,
    load_frontend_asset_directory,
    parse_manifest_bytes,
    verify_asset_directory,
    verify_frontend_api_contract,
)


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
PACKAGING_SCRIPT = REPOSITORY_ROOT / "scripts" / "package_frontend_assets.py"


def _write_build(root: Path) -> Path:
    root.mkdir(parents=True)
    (root / "assets").mkdir()
    (root / "index.html").write_bytes(
        b'<!doctype html><div id="root"></div><script src="/assets/app-a1.js"></script>\n'
    )
    (root / "viewer.html").write_bytes(
        b'<!doctype html><div id="root"></div><script src="/assets/viewer-a1.js"></script>\n'
    )
    (root / "favicon.svg").write_bytes(b"<svg></svg>\n")
    (root / "assets" / "app-a1.js").write_bytes(b"window.HELIXWEAVE = true;\n")
    (root / "assets" / "viewer-a1.js").write_bytes(
        b"window.HELIXWEAVE_VIEWER = true;\n"
    )
    (root / "assets" / "app-a1.css").write_bytes(b"body { color: black; }\n")
    return root


def _verified(root: Path, *, schema: object | None = None) -> VerifiedFrontendAssets:
    return build_frontend_assets(
        _write_build(root),
        frontend_version="0.3.0",
        package_lock_bytes=b'{"lockfileVersion":3}\n',
        openapi_bytes=json.dumps(
            schema
            if schema is not None
            else {"openapi": "3.1.0", "info": {"version": "0.3.0"}},
            indent=2,
        ).encode("utf-8"),
    )


def _request(app, method: str, path: str, **kwargs) -> httpx.Response:
    async def run() -> httpx.Response:
        transport = httpx.ASGITransport(app=app)
        async with httpx.AsyncClient(
            transport=transport,
            base_url="http://testserver",
            follow_redirects=False,
        ) as client:
            response = await client.request(method, path, **kwargs)
            await response.aread()
            return response

    return asyncio.run(run())


def _asgi_messages(app, scope: dict[str, object]) -> list[dict[str, object]]:
    async def run() -> list[dict[str, object]]:
        messages: list[dict[str, object]] = []

        async def receive() -> dict[str, object]:
            return {"type": "http.disconnect"}

        async def send(message: dict[str, object]) -> None:
            messages.append(message)

        await app(scope, receive, send)
        return messages

    return asyncio.run(run())


def _runtime_root(root: Path) -> Path:
    runtime = (
        root
        / "runtimes"
        / "encode"
        / f"sha256-{'a' * 64}"
        / "payload"
        / "contracts"
        / "encode-runtime"
    )
    (runtime / "workflow").mkdir(parents=True)
    (runtime / "workflow" / "Snakefile").write_text("# fixed workflow\n")
    (runtime / "profiles" / "default").mkdir(parents=True)
    (runtime / "scripts").mkdir()
    return runtime


def test_manifest_is_canonical_complete_and_content_addressed(tmp_path: Path) -> None:
    first = _verified(tmp_path / "first")
    second = _verified(tmp_path / "second")

    assert first.manifest == second.manifest
    manifest_bytes = first.manifest.to_bytes()
    assert manifest_bytes.endswith(b"\n")
    assert b"\n" not in manifest_bytes[:-1]
    assert parse_manifest_bytes(manifest_bytes) == first.manifest
    assert [item.path for item in first.manifest.files] == [
        "assets/app-a1.css",
        "assets/app-a1.js",
        "assets/viewer-a1.js",
        "favicon.svg",
        "index.html",
        "viewer.html",
    ]
    assert set(first.content) == {item.path for item in first.manifest.files}
    assert first.manifest.entrypoint == "index.html"
    assert (
        first.manifest.package_lock_sha256
        == hashlib.sha256(b'{"lockfileVersion":3}\n').hexdigest()
    )

    changed_root = _write_build(tmp_path / "changed")
    (changed_root / "assets" / "app-a1.js").write_bytes(b"window.HELIXWEAVE = false;\n")
    changed = build_frontend_assets(
        changed_root,
        frontend_version="0.3.0",
        package_lock_bytes=b'{"lockfileVersion":3}\n',
        openapi_bytes=b'{"openapi":"3.1.0","info":{"version":"0.3.0"}}',
    )
    assert changed.manifest.identity != first.manifest.identity


def test_openapi_identity_is_semantic_and_exact_compatibility_is_fail_closed(
    tmp_path: Path,
) -> None:
    compact = b'{"info":{"version":"0.3.0"},"openapi":"3.1.0"}'
    pretty = b'{\n  "openapi": "3.1.0",\n  "info": {"version": "0.3.0"}\n}\n'
    assert canonical_json_sha256(compact) == canonical_json_sha256(pretty)

    assets = _verified(
        tmp_path / "dist",
        schema={"openapi": "3.1.0", "info": {"version": "0.3.0"}},
    )
    verify_frontend_api_contract(
        assets.manifest,
        {"info": {"version": "0.3.0"}, "openapi": "3.1.0"},
    )
    with pytest.raises(DeploymentError) as caught:
        verify_frontend_api_contract(
            assets.manifest,
            {"openapi": "3.1.0", "info": {"version": "0.3.1"}},
        )
    assert caught.value.issue.code == "FRONTEND_API_INCOMPATIBLE"
    assert "0.3.1" not in caught.value.issue.message


@pytest.mark.parametrize(
    "member", ["assets/viewer-a1.js", "assets/app-a1.css", "favicon.svg"]
)
def test_installed_assets_require_local_html_resources_even_with_matching_hashes(
    tmp_path: Path,
    member: str,
) -> None:
    static = _write_build(tmp_path / "static")
    (static / "viewer.html").write_text(
        '<base href="./assets/">'
        '<link rel="modulepreload" href="viewer-a1.js?version=1">'
        '<link rel="stylesheet" href="app-a1.css">'
        '<link rel="icon" href="/favicon.svg#icon">'
        '<link rel="canonical" href="/catalog">'
        '<a href="/runs">Runs</a>',
        encoding="utf-8",
    )
    complete = build_frontend_assets(
        static,
        frontend_version="0.4.1",
        package_lock_bytes=b"lock",
        openapi_bytes=b"{}",
    ).manifest
    (static / member).unlink()
    incomplete = FrontendAssetManifest.create(
        frontend_version=complete.frontend_version,
        package_lock_sha256=complete.package_lock_sha256,
        api_contract_sha256=complete.api_contract_sha256,
        entrypoint=complete.entrypoint,
        files=[record for record in complete.files if record.path != member],
    )
    (tmp_path / "asset-manifest.json").write_bytes(incomplete.to_bytes())
    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_INTEGRITY_FAILED"):
        load_frontend_asset_directory(tmp_path)


@pytest.mark.parametrize(
    "mutation",
    ("same-length", "missing", "extra"),
)
def test_asset_directory_verification_rejects_every_closure_drift(
    tmp_path: Path,
    mutation: str,
) -> None:
    assets = _verified(tmp_path / "dist")
    if mutation == "same-length":
        target = tmp_path / "dist" / "assets" / "app-a1.js"
        target.write_bytes(b"X" * len(target.read_bytes()))
    elif mutation == "missing":
        (tmp_path / "dist" / "favicon.svg").unlink()
    else:
        (tmp_path / "dist" / "unexpected.txt").write_bytes(b"unexpected")

    with pytest.raises(DeploymentError) as caught:
        verify_asset_directory(assets.manifest, tmp_path / "dist")
    assert caught.value.issue.code == "FRONTEND_ASSET_INTEGRITY_FAILED"
    assert str(tmp_path) not in caught.value.issue.message


def test_asset_scanner_rejects_symlinks_and_unsafe_manifest_paths(
    tmp_path: Path,
) -> None:
    build = _write_build(tmp_path / "dist")
    private_target = tmp_path / "private-secret.js"
    private_target.write_bytes(b"secret")
    (build / "assets" / "linked.js").symlink_to(private_target)

    with pytest.raises(DeploymentError) as caught:
        build_frontend_assets(
            build,
            frontend_version="0.3.0",
            package_lock_bytes=b"lock",
            openapi_bytes=b"{}",
        )
    assert caught.value.issue.code == "FRONTEND_ASSET_PACKAGE_INVALID"
    assert str(private_target) not in caught.value.issue.message

    unsafe = AssetRecord(
        path="../private.js",
        size_bytes=1,
        sha256=hashlib.sha256(b"x").hexdigest(),
    )
    with pytest.raises(DeploymentError) as unsafe_error:
        FrontendAssetManifest.create(
            frontend_version="0.3.0",
            package_lock_sha256=hashlib.sha256(b"lock").hexdigest(),
            api_contract_sha256=hashlib.sha256(b"api").hexdigest(),
            entrypoint="index.html",
            files=(unsafe,),
        )
    assert unsafe_error.value.issue.code == "FRONTEND_ASSET_MANIFEST_INVALID"


def test_manifest_parser_rejects_noncanonical_duplicate_and_unknown_fields(
    tmp_path: Path,
) -> None:
    manifest = _verified(tmp_path / "dist").manifest
    document = manifest.to_dict()
    noncanonical = json.dumps(document, indent=2).encode("utf-8")
    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_MANIFEST_INVALID"):
        parse_manifest_bytes(noncanonical)

    duplicate = b'{"schema_version":"a","schema_version":"b"}\n'
    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_MANIFEST_INVALID"):
        parse_manifest_bytes(duplicate)

    document["unexpected"] = True
    from encode_pipeline.deployment.canonical import canonical_json_bytes

    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_MANIFEST_INVALID"):
        parse_manifest_bytes(canonical_json_bytes(document))

    entrypoint_record = next(
        item for item in manifest.files if item.path == manifest.entrypoint
    )
    duplicate_path = AssetRecord(
        path="index.html",
        size_bytes=entrypoint_record.size_bytes + 1,
        sha256=hashlib.sha256(b"duplicate").hexdigest(),
    )
    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_MANIFEST_INVALID"):
        FrontendAssetManifest.create(
            frontend_version="0.3.0",
            package_lock_sha256=hashlib.sha256(b"lock").hexdigest(),
            api_contract_sha256=hashlib.sha256(b"api").hexdigest(),
            entrypoint="index.html",
            files=(*manifest.files, duplicate_path),
        )

    with pytest.raises(DeploymentError, match="FRONTEND_ASSET_MANIFEST_INVALID"):
        build_frontend_assets(
            tmp_path / "dist",
            frontend_version="0.3.0",
            package_lock_bytes=b"",
            openapi_bytes=b"{}",
        )


def test_packaging_script_replaces_only_generated_payload_and_is_offline(
    tmp_path: Path,
) -> None:
    module = runpy.run_path(str(PACKAGING_SCRIPT))
    source = PACKAGING_SCRIPT.read_text(encoding="utf-8")
    assert "subprocess" not in source
    assert "urllib" not in source
    assert "socket" not in source

    dist = _write_build(tmp_path / "dist")
    package_json = tmp_path / "package.json"
    package_json.write_text(
        '{"name":"helixweave-frontend","version":"0.3.0"}\n',
        encoding="utf-8",
    )
    package_lock = tmp_path / "package-lock.json"
    package_lock.write_text('{"lockfileVersion":3}\n', encoding="utf-8")
    openapi = tmp_path / "openapi.json"
    openapi.write_text('{"openapi":"3.1.0"}\n', encoding="utf-8")
    output = tmp_path / "package" / "frontend_assets"
    output.mkdir(parents=True)
    sentinel = output / "__init__.py"
    sentinel.write_text("# retained\n", encoding="utf-8")
    (output / "static").mkdir()
    (output / "static" / "stale.js").write_bytes(b"stale")

    identity = module["package_frontend_assets"](
        dist_root=dist,
        package_json=package_json,
        package_lock=package_lock,
        openapi=openapi,
        output_root=output,
    )

    assert identity.startswith("sha256-")
    assert sentinel.read_text(encoding="utf-8") == "# retained\n"
    assert not (output / "static" / "stale.js").exists()
    parsed = parse_manifest_bytes((output / "asset-manifest.json").read_bytes())
    verified = verify_asset_directory(parsed, output / "static")
    assert verified.manifest.identity == identity


def test_manifest_static_application_serves_only_verified_bytes_and_spa_routes(
    tmp_path: Path,
) -> None:
    assets = _verified(tmp_path / "dist")
    app = ManifestStaticApplication(assets)

    index = _request(app, "GET", "/")
    assert index.status_code == 200
    assert index.content == assets.content["index.html"]
    assert index.headers["cache-control"] == "no-cache"
    assert index.headers["x-content-type-options"] == "nosniff"
    assert index.headers["x-frame-options"] == "DENY"
    assert index.headers["referrer-policy"] == "no-referrer"
    assert (
        index.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report"
    )
    assert "content-security-policy-report-only" not in index.headers

    viewer = _request(app, "GET", "/viewer.html")
    assert viewer.status_code == 200
    assert viewer.content == assets.content["viewer.html"]
    assert viewer.headers["cache-control"] == "no-cache"
    assert viewer.headers["x-frame-options"] == "SAMEORIGIN"
    assert (
        viewer.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report; frame-ancestors 'self'"
    )

    script = _request(app, "GET", "/assets/app-a1.js")
    assert script.status_code == 200
    assert script.content == assets.content["assets/app-a1.js"]
    assert script.headers["cache-control"].endswith("immutable")
    assert script.headers["etag"].startswith('"')
    assert (
        script.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report"
    )

    head = _request(app, "HEAD", "/assets/app-a1.js")
    assert head.status_code == 200
    assert head.content == b""
    assert int(head.headers["content-length"]) == len(script.content)
    unchanged = _request(
        app,
        "GET",
        "/assets/app-a1.js",
        headers={"if-none-match": script.headers["etag"]},
    )
    assert unchanged.status_code == 304
    assert unchanged.content == b""
    assert unchanged.headers["x-frame-options"] == "DENY"
    assert (
        unchanged.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report"
    )

    deep_link = _request(
        app,
        "GET",
        "/runs/run-123",
        headers={"accept": "text/html"},
    )
    assert deep_link.status_code == 200
    assert deep_link.content == index.content
    assert (
        deep_link.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report"
    )
    private_url = (
        "https://epigenome.wustl.edu/cors/secret.example/api/v1/runs/private/bytes"
    )
    report = _request(
        app,
        "POST",
        "/csp-report",
        content=private_url.encode("utf-8"),
    )
    assert report.status_code == 204
    assert report.content == b""
    assert private_url.encode("utf-8") not in report.content
    assert (
        report.headers["content-security-policy"]
        == "connect-src 'self'; report-uri /csp-report"
    )
    assert _request(app, "GET", "/csp-report").status_code == 404
    assert (
        _request(app, "GET", "/settings", headers={"accept": "text/html"}).status_code
        == 404
    )
    assert _request(app, "GET", "/assets/missing.js").status_code == 404
    assert (
        _request(
            app, "GET", "/runs/run-123", headers={"accept": "application/json"}
        ).status_code
        == 404
    )
    assert _request(app, "POST", "/").status_code == 405

    # Serving remains bound to the verified in-memory bytes, not mutable paths.
    (tmp_path / "dist" / "index.html").write_bytes(b"tampered")
    assert _request(app, "GET", "/").content == index.content


def test_static_application_rejects_non_http_and_malformed_route_scopes(
    tmp_path: Path,
) -> None:
    app = ManifestStaticApplication(_verified(tmp_path / "dist"))

    assert _asgi_messages(app, {"type": "websocket"}) == [
        {"type": "websocket.close", "code": 1008}
    ]
    assert _asgi_messages(app, {"type": "lifespan"}) == []

    invalid_paths: tuple[object, ...] = (
        None,
        "/runs/control\x1f",
        "//runs/id",
        "/runs/id/",
        "/runs/../private",
    )
    for path in invalid_paths:
        messages = _asgi_messages(
            app,
            {
                "type": "http",
                "method": "GET",
                "path": path,
                "headers": (),
            },
        )
        assert messages[0]["status"] == 404
        assert messages[1] == {
            "type": "http.response.body",
            "body": b"Not found.\n",
        }


def test_static_application_supports_only_bounded_navigation_shapes_and_cache(
    tmp_path: Path,
) -> None:
    app = ManifestStaticApplication(_verified(tmp_path / "dist"))

    for path in (
        "/catalog",
        "/runs",
        "/workflows",
        "/workflows/encode-style/new-run",
        "/workflows/encode-style/configuration-drafts",
        "/artifacts/run-1/file-2",
    ):
        response = _request(app, "GET", path, headers={"accept": "text/html"})
        assert response.status_code == 200
        assert response.headers["cache-control"] == "no-cache"
    assert (
        _request(
            app,
            "GET",
            "/catalog/extra",
            headers={"accept": "text/html"},
        ).status_code
        == 404
    )
    assert (
        _request(
            app,
            "GET",
            "/runs/caller selected",
            headers={"accept": "text/html"},
        ).status_code
        == 404
    )
    favicon = _request(app, "GET", "/favicon.svg")
    assert favicon.status_code == 200
    assert favicon.headers["cache-control"] == "public, max-age=3600"


def test_deployed_factory_preserves_api_routes_and_serves_frontend_same_origin(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from fastapi import FastAPI
    import encode_pipeline.api.main as api_main

    class Closeable:
        def __init__(self) -> None:
            self.closed = False

        def close(self) -> None:
            self.closed = True

    captured: dict[str, object] = {}

    def create_test_api(**kwargs) -> FastAPI:
        captured.update(kwargs)
        api = FastAPI(title="HelixWeave API", version="0.3.0")

        @api.get("/api/v1/ping")
        async def ping() -> dict[str, bool]:
            return {"ok": True}

        if "validate_openapi" in kwargs:
            kwargs["validate_openapi"](api.openapi())
        api.state.run_queue = Closeable()
        api.state.persistence = Closeable()
        return api

    schema = create_test_api().openapi()
    assets = _verified(tmp_path / "dist", schema=schema)
    monkeypatch.setattr(api_main, "create_app", create_test_api)

    app = create_deployed_app(
        database_url=f"sqlite:///{tmp_path / 'runtime.db'}",
        workspace_root=tmp_path / "workspaces",
        project_root=REPOSITORY_ROOT,
        verified_assets=assets,
        api_contract_sha256=assets.manifest.api_contract_sha256,
    )
    try:
        ping = _request(app, "GET", "/api/v1/ping")
        assert ping.status_code == 200
        assert ping.json() == {"ok": True}
        assert _request(app, "GET", "/openapi.json").json() == schema
        assert _request(app, "GET", "/").content == assets.content["index.html"]
        assert (
            _request(
                app,
                "GET",
                "/workflows/bulk-rnaseq",
                headers={"accept": "text/html"},
            ).status_code
            == 200
        )
        assert app.state.frontend_asset_identity == assets.manifest.identity
        assert (
            app.state.frontend_api_contract_sha256
            == assets.manifest.api_contract_sha256
        )
        from encode_pipeline.persistence import open_existing_run_persistence
        from encode_pipeline.platform.registry import WorkflowRegistry

        assert captured["persistence_opener"] is open_existing_run_persistence
        assert isinstance(captured["registry"], WorkflowRegistry)
        assert captured["project_root"] == REPOSITORY_ROOT
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()


def test_deployed_factory_uses_the_fixed_environment_runtime_root(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from fastapi import FastAPI
    import encode_pipeline.api.main as api_main
    import encode_pipeline.services.defaults as service_defaults

    runtime_root = _runtime_root(tmp_path)
    assets = _verified(tmp_path / "dist", schema=FastAPI().openapi())
    registry = object()
    captured: dict[str, object] = {}

    def create_registry(**kwargs):
        captured["registry_project_root"] = kwargs["project_root"]
        captured["registry_environ"] = kwargs["environ"]
        return registry

    def create_test_api(**kwargs) -> FastAPI:
        captured.update(kwargs)
        app = FastAPI()
        kwargs["validate_openapi"](app.openapi())
        return app

    monkeypatch.setenv(ENCODE_RUNTIME_ROOT_ENVIRONMENT, str(runtime_root))
    monkeypatch.setattr(
        service_defaults,
        "create_default_workflow_registry",
        create_registry,
    )
    monkeypatch.setattr(api_main, "create_app", create_test_api)

    app = create_deployed_app(
        verified_assets=assets,
        api_contract_sha256=assets.manifest.api_contract_sha256,
    )

    assert captured["registry_project_root"] == runtime_root
    assert captured["registry_environ"] is os.environ
    assert captured["project_root"] == runtime_root
    assert captured["registry"] is registry
    assert app.state.frontend_asset_identity == assets.manifest.identity


@pytest.mark.parametrize(
    "runtime", ("missing", "relative", "incomplete", "missing-required")
)
def test_deployed_factory_rejects_untrusted_runtime_root_before_api_side_effects(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    runtime: str,
) -> None:
    import encode_pipeline.api.main as api_main

    assets = _verified(tmp_path / "dist")
    invoked = False

    def create_test_api(**_kwargs):
        nonlocal invoked
        invoked = True
        raise AssertionError("API factory must not be invoked")

    monkeypatch.setattr(api_main, "create_app", create_test_api)
    if runtime == "missing":
        monkeypatch.delenv(ENCODE_RUNTIME_ROOT_ENVIRONMENT, raising=False)
    elif runtime == "relative":
        monkeypatch.setenv(ENCODE_RUNTIME_ROOT_ENVIRONMENT, "relative/runtime")
    elif runtime == "incomplete":
        incomplete = tmp_path / "incomplete-runtime"
        incomplete.mkdir()
        monkeypatch.setenv(ENCODE_RUNTIME_ROOT_ENVIRONMENT, str(incomplete))
    else:
        incomplete = _runtime_root(tmp_path / "incomplete")
        (incomplete / "workflow" / "Snakefile").unlink()
        monkeypatch.setenv(ENCODE_RUNTIME_ROOT_ENVIRONMENT, str(incomplete))

    with pytest.raises(DeploymentError) as caught:
        create_deployed_app(
            verified_assets=assets,
            api_contract_sha256=assets.manifest.api_contract_sha256,
        )

    assert caught.value.issue.code == "ENCODE_RUNTIME_UNAVAILABLE"
    assert str(tmp_path) not in caught.value.issue.message
    assert invoked is False


def test_prepared_release_is_bound_to_the_frontend_build_inputs(
    frontend_release_dir,
) -> None:
    assets = load_frontend_asset_directory(frontend_release_dir)

    assert assets.manifest.frontend_version == "0.4.1"
    assert assets.content["index.html"].startswith(b"<!doctype html>")
    assert any(path.startswith("assets/") for path in assets.content)
    assert assets.manifest.api_contract_sha256 == canonical_json_sha256(
        (REPOSITORY_ROOT / "frontend" / "openapi.json").read_bytes()
    )
    assert (
        assets.manifest.package_lock_sha256
        == hashlib.sha256(
            (REPOSITORY_ROOT / "frontend" / "package-lock.json").read_bytes()
        ).hexdigest()
    )


@pytest.mark.parametrize(
    "path, content",
    [
        ("assets/unused.js", b"wuepgg"),
        ("worker.js", b"wuepgg3-track"),
        ("nested/notes.txt", b"https://epigenome.wustl.edu"),
        ("WUEPGG.txt", b"license"),
    ],
)
def test_packaging_rejects_excluded_viewer_anywhere_in_dist(tmp_path, path, content):
    dist = _write_build(tmp_path / "dist")
    member = dist / path
    member.parent.mkdir(exist_ok=True, parents=True)
    member.write_bytes(content)
    with pytest.raises(DeploymentError) as rejected:
        build_frontend_assets(
            dist, frontend_version="1", package_lock_bytes=b"{}", openapi_bytes=b"{}"
        )
    assert rejected.value.issue.code == "FRONTEND_ASSET_PACKAGE_INVALID"


def test_deployed_factory_rejects_old_schema_without_running_migrations(
    frontend_release_dir,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import sqlite3

    from encode_pipeline.persistence import runtime as persistence_runtime
    from encode_pipeline.persistence.runtime import (
        DatabaseSchemaNotReadyError,
        open_run_persistence,
    )

    database = tmp_path / "platform.db"
    prepared = open_run_persistence(f"sqlite:///{database}")
    prepared.close()
    with sqlite3.connect(database) as connection:
        connection.execute("UPDATE alembic_version SET version_num = ?", ("old",))
    monkeypatch.setattr(
        persistence_runtime,
        "upgrade_database",
        lambda _database_url: (_ for _ in ()).throw(
            AssertionError("supported service must not run Alembic")
        ),
    )
    assets = load_frontend_asset_directory(frontend_release_dir)

    with pytest.raises(DatabaseSchemaNotReadyError) as raised:
        create_deployed_app(
            database_url=f"sqlite:///{database}",
            workspace_root=tmp_path / "workspaces",
            project_root=REPOSITORY_ROOT,
            verified_assets=assets,
            api_contract_sha256=assets.manifest.api_contract_sha256,
        )

    assert raised.value.reason_code == "DATABASE_SCHEMA_NOT_CURRENT"
    with sqlite3.connect(database) as connection:
        assert connection.execute(
            "SELECT version_num FROM alembic_version"
        ).fetchone() == ("old",)


@pytest.mark.parametrize("configured", (None, "0" * 64))
def test_deployed_factory_rejects_api_contract_before_api_factory_side_effects(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    configured: str | None,
) -> None:
    import encode_pipeline.api.main as api_main

    assets = _verified(tmp_path / "dist")
    invoked = False

    def create_test_api(**_kwargs):
        nonlocal invoked
        invoked = True
        raise AssertionError("API factory must not be invoked")

    monkeypatch.setattr(api_main, "create_app", create_test_api)
    monkeypatch.delenv(API_CONTRACT_ENVIRONMENT, raising=False)

    with pytest.raises(DeploymentError) as caught:
        create_deployed_app(
            verified_assets=assets,
            api_contract_sha256=configured,
        )

    assert caught.value.issue.code == "FRONTEND_API_INCOMPATIBLE"
    assert invoked is False


@pytest.mark.parametrize(
    "peri_digest", [None, "0" * 64], ids=["legacy-manifest", "stale-peri-digest"]
)
def test_deployed_factory_rejects_incompatible_peri_before_opening_database(
    tmp_path, monkeypatch, peri_digest
):
    import encode_pipeline.persistence as persistence
    from encode_pipeline.platform.adapters import WorkflowInputs
    from encode_pipeline.platform.runs import RunStatus
    from encode_pipeline.services.defaults import create_default_run_service

    monkeypatch.setenv("HELIXWEAVE_ENABLE_PERI", "true")
    assets = build_frontend_assets(
        _write_build(tmp_path / "dist"),
        frontend_version="0.4.1",
        package_lock_bytes=b"{}",
        openapi_bytes=(REPOSITORY_ROOT / "frontend" / "openapi.json").read_bytes(),
        peri_api_contract_sha256=peri_digest,
    )
    database_url = f"sqlite:///{tmp_path / 'platform.db'}"
    with closing(persistence.open_run_persistence(database_url)) as prepared:
        service = create_default_run_service(repository=prepared.repository)
        run = service.create_run(
            "encode-style-chipseq-cuttag-atac-mnase", WorkflowInputs(config={})
        )
        service.transition_run(run.run_id, RunStatus.VALIDATING)
        status = prepared.repository.get_run(run.run_id).status
        events = prepared.repository.list_events(run.run_id)
        assert status is RunStatus.VALIDATING
        assert len(events) == 2

    open_existing = persistence.open_existing_run_persistence
    opener = Mock(wraps=open_existing)
    monkeypatch.setattr(persistence, "open_existing_run_persistence", opener)
    with pytest.raises(DeploymentError) as rejected:
        create_deployed_app(
            database_url=database_url,
            workspace_root=tmp_path / "workspaces",
            project_root=REPOSITORY_ROOT,
            verified_assets=assets,
            api_contract_sha256=assets.manifest.api_contract_sha256,
        )

    assert rejected.value.issue.code == "FRONTEND_API_INCOMPATIBLE"
    with closing(open_existing(database_url)) as reopened:
        assert reopened.repository.get_run(run.run_id).status is status
        assert reopened.repository.list_events(run.run_id) == events
    opener.assert_not_called()


@pytest.mark.parametrize("enabled", [False, True])
def test_deployed_wheel_supports_both_feature_states(
    tmp_path, frontend_release_dir, monkeypatch, enabled
):
    from encode_pipeline.persistence import open_run_persistence

    monkeypatch.setenv("HELIXWEAVE_ENABLE_PERI", str(enabled))
    database_url = f"sqlite:///{tmp_path / 'deployed.db'}"
    open_run_persistence(database_url).close()
    assets = load_frontend_asset_directory(frontend_release_dir)
    app = create_deployed_app(
        database_url=database_url,
        workspace_root=tmp_path / "ws",
        project_root=REPOSITORY_ROOT,
        verified_assets=assets,
        api_contract_sha256=assets.manifest.api_contract_sha256,
    )
    try:
        assert app.state.peri_enabled is enabled
        assert app.state.frontend_api_contract_sha256 == (
            assets.manifest.peri_api_contract_sha256
            if enabled
            else assets.manifest.api_contract_sha256
        )
        verify_frontend_api_contract(assets.manifest, app.openapi())
        if not enabled:
            for method, path in (
                ("POST", "/api/v1/workflows/test/agent/chat"),
                ("DELETE", "/api/v1/agent/authoring-sessions/test/connection"),
            ):
                assert _request(app, method, path).status_code == 404
    finally:
        app.state.run_queue.close()
        app.state.persistence.close()
