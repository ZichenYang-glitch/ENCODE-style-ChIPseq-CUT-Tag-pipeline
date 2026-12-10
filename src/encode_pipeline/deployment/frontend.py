"""Same-origin production application for verified precompiled frontend bytes."""

from __future__ import annotations

import os
from pathlib import Path
import re
from fastapi import FastAPI

from encode_pipeline.api.feature_flags import peri_enabled
from encode_pipeline.deployment.errors import fail
from encode_pipeline.frontend_assets import (
    VerifiedFrontendAssets,
    load_packaged_frontend_assets,
    verify_frontend_api_contract,
)
from encode_pipeline.frontend_assets.asgi import ManifestStaticApplication
from encode_pipeline.workers.settings import ENCODE_RUNTIME_ROOT_ENV


_SHA256 = re.compile(r"^[0-9a-f]{64}$")
API_CONTRACT_ENVIRONMENT = "HELIXWEAVE_ACTIVE_API_CONTRACT_SHA256"
ENCODE_RUNTIME_ROOT_ENVIRONMENT = ENCODE_RUNTIME_ROOT_ENV


def create_app(
    *,
    database_url: str | None = None,
    workspace_root: Path | None = None,
    project_root: Path | None = None,
    verified_assets: VerifiedFrontendAssets | None = None,
    api_contract_sha256: str | None = None,
) -> FastAPI:
    """Create the API and verified frontend at one origin.

    Package and release-bound API compatibility verification happen before the
    API factory can open or migrate its database.  The operator materializes the
    expected digest from the verified active platform release; callers cannot
    derive it by opening persistence first.
    """
    assets = verified_assets or load_packaged_frontend_assets()
    observed_contract = (
        os.environ.get(API_CONTRACT_ENVIRONMENT)
        if api_contract_sha256 is None
        else api_contract_sha256
    )
    enabled = peri_enabled()
    # The operator may pin the public release digest across runtime flag changes.
    active_contract = (
        assets.manifest.peri_api_contract_sha256 if enabled else None
    ) or assets.manifest.api_contract_sha256
    if (
        not isinstance(observed_contract, str)
        or _SHA256.fullmatch(observed_contract) is None
        or observed_contract
        not in (assets.manifest.api_contract_sha256, active_contract)
    ):
        raise fail(
            "FRONTEND_API_INCOMPATIBLE",
            "Frontend and API contracts are not compatible.",
        )

    from encode_pipeline.api.main import create_app as create_api_app
    from encode_pipeline.persistence import open_existing_run_persistence
    from encode_pipeline.services.defaults import create_default_workflow_registry

    runtime_root = _encode_runtime_root(project_root)
    registry = create_default_workflow_registry(
        project_root=runtime_root,
        environ=os.environ,
    )

    def validate_openapi(schema: dict[str, object]) -> None:
        if verify_frontend_api_contract(assets.manifest, schema) != active_contract:
            raise fail(
                "FRONTEND_API_INCOMPATIBLE",
                "Active API feature state differs from the release contract.",
            )

    app = create_api_app(
        database_url=database_url,
        workspace_root=workspace_root,
        project_root=runtime_root,
        persistence_opener=open_existing_run_persistence,
        registry=registry,
        enable_peri=enabled,
        validate_openapi=validate_openapi,
    )
    app.state.frontend_asset_identity = assets.manifest.identity
    app.state.frontend_api_contract_sha256 = active_contract
    app.mount("/", ManifestStaticApplication(assets), name="frontend")
    return app


def _encode_runtime_root(explicit: Path | None) -> Path:
    from_environment = explicit is None
    raw: object = (
        os.environ.get(ENCODE_RUNTIME_ROOT_ENVIRONMENT)
        if explicit is None
        else explicit
    )
    try:
        if isinstance(raw, Path):
            root = raw
        elif isinstance(raw, str):
            root = Path(raw)
        else:
            raise ValueError
        rendered = str(root)
        parents = root.parents
        if (
            not root.is_absolute()
            or rendered != str(Path(rendered))
            or root.is_symlink()
            or not root.is_dir()
            or root.resolve(strict=True) != root
            or (
                from_environment
                and (
                    len(parents) < 5
                    or root.name != "encode-runtime"
                    or parents[0].name != "contracts"
                    or parents[1].name != "payload"
                    or re.fullmatch(r"sha256-[0-9a-f]{64}", parents[2].name) is None
                    or parents[3].name != "encode"
                    or parents[4].name != "runtimes"
                )
            )
            or any(character in rendered for character in ("\x00", "\n", "\r"))
        ):
            raise ValueError
        required = (
            (root / "workflow" / "Snakefile", False),
            (root / "profiles" / "default", True),
            (root / "scripts", True),
        )
        if any(
            path.is_symlink() or not (path.is_dir() if directory else path.is_file())
            for path, directory in required
        ):
            raise ValueError
    except (OSError, TypeError, ValueError):
        raise fail(
            "ENCODE_RUNTIME_UNAVAILABLE",
            "The active ENCODE runtime is unavailable.",
            recoverable=True,
        ) from None
    return root


__all__ = [
    "API_CONTRACT_ENVIRONMENT",
    "ENCODE_RUNTIME_ROOT_ENVIRONMENT",
    "ManifestStaticApplication",
    "create_app",
]
