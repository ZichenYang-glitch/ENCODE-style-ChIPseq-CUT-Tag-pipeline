"""API v1 router aggregation."""

from __future__ import annotations

from fastapi import APIRouter, Depends

from encode_pipeline.api.dependencies import enforce_csrf, require_principal
from encode_pipeline.api.routes.agent import router as agent_router
from encode_pipeline.api.routes.authoring import (
    peri_router as authoring_peri_router,
)
from encode_pipeline.api.routes.authoring import (
    projects_router as authoring_projects_router,
)
from encode_pipeline.api.routes.authoring import router as authoring_router
from encode_pipeline.api.routes.artifacts import router as artifacts_router
from encode_pipeline.api.routes.artifact_publications import (
    router as artifact_publications_router,
)
from encode_pipeline.api.routes.auth import router as auth_router
from encode_pipeline.api.routes.archived_tracks import (
    router as archived_tracks_router,
)
from encode_pipeline.api.routes.catalog import peri_router as catalog_peri_router
from encode_pipeline.api.routes.catalog import router as catalog_router
from encode_pipeline.api.routes.peri_run_actions import (
    router as peri_run_actions_router,
)
from encode_pipeline.api.routes.preflight import router as preflight_router
from encode_pipeline.api.routes.qc_metrics import router as qc_metrics_router
from encode_pipeline.api.routes.registered_results import (
    router as registered_results_router,
)
from encode_pipeline.api.routes.result_context import router as result_context_router
from encode_pipeline.api.routes.runs import router as runs_router
from encode_pipeline.api.routes.workflows import router as workflows_router


def build_api_v1_router(*, enable_peri: bool = False) -> APIRouter:
    router = APIRouter()
    router.include_router(auth_router)
    member_dependencies = [Depends(require_principal), Depends(enforce_csrf)]
    router.include_router(workflows_router, dependencies=member_dependencies)
    router.include_router(
        authoring_projects_router,
        dependencies=member_dependencies,
    )
    router.include_router(authoring_router, dependencies=member_dependencies)
    if enable_peri:
        router.include_router(catalog_peri_router, dependencies=member_dependencies)
        router.include_router(agent_router, dependencies=member_dependencies)
        router.include_router(authoring_peri_router, dependencies=member_dependencies)
        router.include_router(
            peri_run_actions_router,
            dependencies=member_dependencies,
        )
    router.include_router(runs_router, dependencies=member_dependencies)
    router.include_router(preflight_router, dependencies=member_dependencies)
    router.include_router(artifacts_router, dependencies=member_dependencies)
    router.include_router(
        artifact_publications_router,
        dependencies=member_dependencies,
    )
    router.include_router(qc_metrics_router, dependencies=member_dependencies)
    router.include_router(catalog_router, dependencies=member_dependencies)
    router.include_router(
        archived_tracks_router,
        dependencies=member_dependencies,
    )
    router.include_router(
        registered_results_router,
        dependencies=member_dependencies,
    )
    router.include_router(
        result_context_router,
        dependencies=member_dependencies,
    )
    return router


api_v1_router = build_api_v1_router()
