"""Resolve run identities supplied by registered workflow adapters."""

from __future__ import annotations

from pathlib import Path

from packaging.utils import canonicalize_name

from encode_pipeline.platform.adapters import (
    WorkflowAdapter,
    WorkflowBuildIdentityProvidingAdapter,
)

from encode_pipeline.cli import SOURCE_CHECKOUT_ROOT
from encode_pipeline.platform.builds import IDENTITY_SCHEME, WorkflowBuildIdentity
from encode_pipeline.platform.registry import (
    WorkflowRegistry,
    declares_workflow_execution,
)
from encode_pipeline.platform.results import Issue, Result


class WorkflowBuildIdentityProvider:
    """Capture the build coordinates supplied by an admitted execution adapter."""

    def __init__(
        self,
        registry: WorkflowRegistry,
        *,
        project_root: Path | None = None,
    ) -> None:
        if not isinstance(registry, WorkflowRegistry):
            raise ValueError("registry must be a WorkflowRegistry")
        root = (
            SOURCE_CHECKOUT_ROOT or Path.cwd() if project_root is None else project_root
        )
        if not isinstance(root, Path) or not root.is_absolute():
            raise ValueError("project_root must be an absolute pathlib.Path")
        self._registry = registry
        self._project_root = root

    @property
    def project_root(self) -> Path:
        """Return the local source root used to read controlled files."""
        return self._project_root

    @property
    def registry(self) -> WorkflowRegistry:
        """Return the exact registry whose adapters provide build identities."""
        return self._registry

    def capture(self, workflow_id: str) -> Result[WorkflowBuildIdentity]:
        """Return the current build identity without leaking local paths."""
        try:
            adapter = self._registry.get(workflow_id)
        except (KeyError, ValueError):
            return Result.failure(
                [
                    Issue(
                        code="WORKFLOW_BUILD_WORKFLOW_NOT_FOUND",
                        message="Workflow build identity could not be resolved.",
                        severity="error",
                        path="workflow_id",
                        source="workflow_build_identity",
                    )
                ]
            )

        if not declares_workflow_execution(adapter) or not isinstance(
            adapter, WorkflowBuildIdentityProvidingAdapter
        ):
            return _source_unavailable()
        return self._capture_adapter_identity(adapter, registered=adapter)

    def capture_executable(
        self,
        workflow_id: str,
    ) -> Result[WorkflowBuildIdentity]:
        """Capture identity only while the registered execution is admitted."""
        try:
            adapter = self._registry.get(workflow_id)
        except (KeyError, ValueError):
            return _source_unavailable()
        from encode_pipeline.services.workflow_info import (
            resolve_workflow_availability,
        )

        if (
            resolve_workflow_availability(adapter, registry=self._registry).execution
            != "available"
        ):
            return _source_unavailable()
        return self.capture(workflow_id)

    def capture_resolved_executable(
        self,
        adapter: WorkflowAdapter,
    ) -> Result[WorkflowBuildIdentity]:
        """Capture one verified run-scoped adapter against registry coordinates."""
        if not isinstance(adapter, WorkflowAdapter):
            return _source_unavailable()
        try:
            registered = self._registry.get(adapter.metadata.workflow_id)
            compatible = (
                adapter.metadata.workflow_id == registered.metadata.workflow_id
                and adapter.metadata.version == registered.metadata.version
                and adapter.metadata.engines == registered.metadata.engines
                and set(registered.capabilities.supports).issubset(
                    adapter.capabilities.supports
                )
            )
        except (AttributeError, KeyError, TypeError, ValueError):
            return _source_unavailable()
        if not compatible:
            return _source_unavailable()

        from encode_pipeline.services.workflow_info import resolve_workflow_availability

        if resolve_workflow_availability(adapter).execution != "available":
            return _source_unavailable()
        if not isinstance(adapter, WorkflowBuildIdentityProvidingAdapter):
            return _source_unavailable()
        return self._capture_adapter_identity(adapter, registered=registered)

    @staticmethod
    def _capture_adapter_identity(
        adapter: WorkflowBuildIdentityProvidingAdapter,
        *,
        registered: WorkflowAdapter,
    ) -> Result[WorkflowBuildIdentity]:
        """Accept only a matching identity while hiding adapter internals."""
        try:
            adapter_result = adapter.capture_build_identity()
            if not isinstance(adapter_result, Result) or adapter_result.is_failure:
                return _source_unavailable()
            identity = adapter_result.value
            if not isinstance(identity, WorkflowBuildIdentity):
                return _source_unavailable()
            distribution = getattr(registered, "admitted_distribution", None)
            if distribution is not None and (
                identity.scheme != IDENTITY_SCHEME
                or not identity.plugin_name
                or canonicalize_name(identity.plugin_name) != distribution[0]
                or identity.adapter_version != distribution[1]
                or identity.sdk_api_version != registered.metadata.sdk_api_version
                or identity.authoring_schema_version
                != registered.schema().schema_version
            ):
                return _source_unavailable()
            metadata = adapter.metadata
            if (
                identity.workflow_id != metadata.workflow_id
                or identity.adapter_version != metadata.version
            ):
                return _source_unavailable()
        except Exception:
            return _source_unavailable()
        return Result.success(identity)


def _source_unavailable() -> Result[WorkflowBuildIdentity]:
    return Result.failure(
        [
            Issue(
                code="WORKFLOW_BUILD_SOURCE_UNAVAILABLE",
                message="The workflow build identity could not be verified.",
                severity="error",
                path="workflow",
                source="workflow_build_identity",
            )
        ]
    )
