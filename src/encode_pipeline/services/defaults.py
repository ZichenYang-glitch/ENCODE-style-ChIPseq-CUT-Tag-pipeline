"""Default service composition for the bundled workflow adapter."""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING

from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.services.validation import ValidationService


if TYPE_CHECKING:
    from pathlib import Path

    from encode_pipeline.services.command_builder import CommandBuilder
    from encode_pipeline.services.local_run_driver import LocalRunDriver
    from encode_pipeline.services.local_execution import (
        LocalExecutionService,
        ManagedInputVerifier,
    )
    from encode_pipeline.services.materialization import WorkspaceMaterializer
    from encode_pipeline.services.planning import ExecutionPlanner, WorkspacePlanner
    from encode_pipeline.services.runs import RunService
    from encode_pipeline.services.run_repositories import RunRepository
    from encode_pipeline.services.process_runner import ProcessRunner
    from encode_pipeline.services.stub_execution_driver import StubExecutionDriver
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


_TERMINAL_NOTIFIER_UNSET = object()


def create_default_run_service(
    registry: WorkflowRegistry | None = None,
    *,
    repository: "RunRepository | None" = None,
    terminal_notifier=_TERMINAL_NOTIFIER_UNSET,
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
    if terminal_notifier is _TERMINAL_NOTIFIER_UNSET:
        from encode_pipeline.platform.notifications import DisabledTerminalRunNotifier

        terminal_notifier = DisabledTerminalRunNotifier()
    elif terminal_notifier is None:
        raise ValueError("terminal_notifier must be explicitly composed")
    return RunService(
        registry=registry,
        repository=repository,
        terminal_notifier=terminal_notifier,
    )


def create_default_local_run_driver(
    run_service: RunService,
    *,
    workspace_root: Path | None = None,
    materializer: WorkspaceMaterializer | None = None,
    command_builder: CommandBuilder | None = None,
    process_runner: ProcessRunner | None = None,
) -> LocalRunDriver:
    """Return a local run driver wired to the given run service.

    Args:
        run_service: Required run service for lifeccle management.
        workspace_root: Parent directory for per-run workspace directories.
            Defaults to ``Path.home() / ".encode-pipeline" / "workspaces"``.
        materializer: Optional workspace materializer. Defaults to
            ``WorkspaceMaterializer()``.
        command_builder: Optional command builder. Defaults to
            ``create_default_command_builder()``.
        process_runner: Optional controlled subprocess runner.
    """
    from pathlib import Path

    from encode_pipeline.services.local_run_driver import LocalRunDriver
    from encode_pipeline.services.materialization import WorkspaceMaterializer

    if workspace_root is None:
        workspace_root = Path.home() / ".encode-pipeline" / "workspaces"
    if materializer is None:
        materializer = WorkspaceMaterializer()
    if command_builder is None:
        command_builder = create_default_command_builder()
    return LocalRunDriver(
        run_service=run_service,
        materializer=materializer,
        command_builder=command_builder,
        workspace_root=workspace_root,
        process_runner=process_runner,
    )


def create_default_local_execution_service(
    run_service: RunService,
    *,
    execution_planner: ExecutionPlanner,
    workspace_planner: WorkspacePlanner,
    command_builder: CommandBuilder,
    local_run_driver: LocalRunDriver,
    managed_input_verifier: ManagedInputVerifier,
) -> LocalExecutionService:
    """Return durable execution orchestration from worker-local dependencies."""
    from encode_pipeline.services.local_execution import LocalExecutionService

    return LocalExecutionService(
        run_service=run_service,
        execution_planner=execution_planner,
        workspace_planner=workspace_planner,
        command_builder=command_builder,
        local_run_driver=local_run_driver,
        managed_input_verifier=managed_input_verifier,
    )


def create_default_stub_execution_driver(
    run_service: RunService,
) -> StubExecutionDriver:
    """Return a stub execution driver wired to the given run service."""
    from encode_pipeline.services.stub_execution_driver import StubExecutionDriver

    return StubExecutionDriver(run_service=run_service)


def create_default_execution_planner(
    run_service: RunService,
) -> ExecutionPlanner:
    """Return an execution planner wired to the given run service."""
    from encode_pipeline.services.planning import ExecutionPlanner

    return ExecutionPlanner(run_service=run_service)


def create_default_workspace_planner(
    registry: WorkflowRegistry | None = None,
    *,
    reference_profile_resolver: ReferenceProfileRuntimeResolver | None = None,
) -> WorkspacePlanner:
    """Return a fresh workspace planner wired to the given registry."""
    from encode_pipeline.services.planning import WorkspacePlanner

    if registry is None:
        registry = create_default_workflow_registry()
    return WorkspacePlanner(
        registry=registry,
        reference_profile_resolver=reference_profile_resolver,
    )


def create_default_workspace_materializer() -> "WorkspaceMaterializer":
    """Return a fresh workspace materializer."""
    from encode_pipeline.services.materialization import WorkspaceMaterializer

    return WorkspaceMaterializer()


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
