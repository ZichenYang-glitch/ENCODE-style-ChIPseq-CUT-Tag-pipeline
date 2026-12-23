"""Default service composition for the bundled workflow adapter."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING

from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.services.validation import ValidationService


if TYPE_CHECKING:
    from pathlib import Path

    from encode_pipeline.services.command_builder import CommandBuilder
    from encode_pipeline.services.runs import RunService
    from encode_pipeline.services.run_repositories import RunRepository
    from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider
    from encode_pipeline.services.artifact_extraction import ArtifactExtractionService
    from encode_pipeline.services.qc_summary_indexing import QcSummaryIndexingService
    from encode_pipeline.services.reference_profile_runtime import (
        ReferenceProfileRuntimeResolver,
    )


def _configure_commands(registry: WorkflowRegistry, **coordinates: Path | None) -> None:
    """Only explicitly trusted command adapters receive operator paths."""
    if not isinstance(registry, WorkflowRegistry):
        raise ValueError("registry must be a WorkflowRegistry")
    for metadata in registry.list_metadata():
        adapter = registry.get(metadata.workflow_id)
        if registry.trusts_command_adapter(adapter):
            configure = getattr(adapter, "configure_execution", None)
            if configure is not None:
                configure(**coordinates)


def create_default_workflow_registry(
    *,
    project_root: Path | None = None,
    environ: Mapping[str, str] | None = None,
) -> WorkflowRegistry:
    """Return bundled adapters using package data, also for explicit project roots."""
    from encode_pipeline.platform.discovery import discover_registry

    registry = discover_registry(environ=environ)
    if project_root is not None:
        _configure_commands(registry, project_root=project_root)
    return registry


def create_default_validation_service(
    registry: WorkflowRegistry | None = None,
) -> ValidationService:
    """Return a fresh validation service wired to the default registry.

    Args:
        registry: Optional existing registry. When omitted, a fresh default
            registry is created.
    """
    if registry is None:
        registry = create_default_workflow_registry()
    return ValidationService(registry=registry)


def create_default_workflow_build_identity_provider(
    registry: WorkflowRegistry | None = None,
    *,
    project_root: Path | None = None,
) -> WorkflowBuildIdentityProvider:
    """Return a build identity provider for the bundled source tree."""
    from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider

    if registry is None:
        registry = create_default_workflow_registry(project_root=project_root)
    return WorkflowBuildIdentityProvider(registry, project_root=project_root)


def create_default_artifact_extraction_service(
    *,
    run_service: RunService,
    registry: WorkflowRegistry,
    build_identity_provider: WorkflowBuildIdentityProvider,
    workspace_root: Path,
) -> ArtifactExtractionService:
    """Return the platform-safe post-success artifact indexing service."""
    from encode_pipeline.services.artifact_extraction import ArtifactExtractionService

    return ArtifactExtractionService(
        run_service=run_service,
        registry=registry,
        build_identity_provider=build_identity_provider,
        workspace_root=workspace_root,
    )


def create_default_qc_summary_indexing_service(
    *,
    run_service: RunService,
    registry: WorkflowRegistry,
    build_identity_provider: WorkflowBuildIdentityProvider,
    workspace_root: Path,
) -> QcSummaryIndexingService:
    """Return the platform-safe post-success QC summary indexing service."""
    from encode_pipeline.services.qc_summary_indexing import (
        QcSummaryIndexingService,
    )

    return QcSummaryIndexingService(
        run_service=run_service,
        registry=registry,
        build_identity_provider=build_identity_provider,
        workspace_root=workspace_root,
    )


def create_default_run_service(
    registry: WorkflowRegistry | None = None,
    *,
    repository: "RunRepository | None" = None,
) -> "RunService":
    """Return a fresh run service wired to the default registry.

    Args:
        registry: Optional existing registry. When omitted, a fresh default
            registry is created.
        repository: Optional run storage backend. Omitted callers retain the
            lightweight in-memory service used by isolated domain tests.
    """
    from encode_pipeline.services.runs import RunService

    if registry is None:
        registry = create_default_workflow_registry()
    return RunService(registry=registry, repository=repository)


def create_default_command_builder(
    registry: WorkflowRegistry | None = None,
    *,
    project_root: Path | None = None,
    reference_profile_resolver: ReferenceProfileRuntimeResolver | None = None,
    snakemake_executable: Path | None = None,
    conda_prefix: Path | None = None,
) -> "CommandBuilder":
    """Return a fresh command builder wired to the default registry.

    Args:
        registry: Optional existing registry. When omitted, a fresh default
            registry is created.
        project_root: Optional absolute root containing ``workflow/Snakefile``.
            Omitted callers use the bundled project root.
    """
    from encode_pipeline.services.command_builder import CommandBuilder

    if registry is None:
        registry = create_default_workflow_registry()
    _configure_commands(
        registry,
        project_root=project_root,
        snakemake_executable=snakemake_executable,
        conda_prefix=conda_prefix,
    )
    return CommandBuilder(
        registry=registry,
        reference_profile_resolver=reference_profile_resolver,
    )
