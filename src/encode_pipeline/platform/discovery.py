"""Discover installed adapter distributions under deployment-owned admission policy."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from importlib import metadata
import logging
import os
import re

from packaging.utils import canonicalize_name

from encode_pipeline.platform.adapters import SDK_API_VERSION, WorkflowSchema
from encode_pipeline.platform.registry import WorkflowRegistry, normalize_adapter


@dataclass(frozen=True)
class BundledFactory:
    """Internal factory accepting explicitly composed deployment settings."""

    build: Callable[[Mapping[str, str] | None], object]
    trusted_commands: bool = False

    def __call__(self):
        return self.build(None)


class DiscoveryError(ValueError):
    """A controlled startup failure suitable for operator diagnostics."""


def _distribution(entry):
    name = getattr(getattr(entry, "dist", None), "name", None)
    return canonicalize_name(name) if isinstance(name, str) else None


def _names(value):
    return {name.strip() for name in value.split(",") if name.strip()}


def _load(entry, dist, values):
    try:
        target = entry.load()
        bundled = dist == "helixweave" and isinstance(target, BundledFactory)
        if bundled:
            plugin = target.build(values)
        elif isinstance(target, type) or not callable(
            getattr(target, "describe", None)
        ):
            plugin = target()
        else:
            plugin = target

        has_descriptor = callable(getattr(plugin, "describe", None))
        if not bundled and not has_descriptor:
            raise ValueError("External adapters must implement describe()")
        adapter = normalize_adapter(plugin)
        if not bundled:
            adapter.admitted_distribution = (dist, entry.dist.version)
        elif not has_descriptor and adapter.metadata.sdk_api_version is None:
            # Only legacy adapters supplied by the core factory inherit its SDK version.
            adapter.metadata = replace(
                adapter.metadata, sdk_api_version=SDK_API_VERSION
            )
        if isinstance(adapter.schema(), WorkflowSchema):
            return adapter, bundled and target.trusted_commands
    except Exception:
        pass
    raise DiscoveryError("ADAPTER_LOAD_FAILED")


def discover_registry(*, environ: Mapping[str, str] | None = None) -> WorkflowRegistry:
    """Admit installed adapters under comma-separated deployment allowlists."""
    values = os.environ if environ is None else environ
    distributions = {
        canonicalize_name(name)
        for name in _names(values.get("HELIXWEAVE_ALLOWED_ADAPTERS", "helixweave"))
    }
    names = values.get("HELIXWEAVE_ALLOWED_ENTRY_POINTS")
    allowed_entries = None if names is None else _names(names)
    workflows = values.get("HELIXWEAVE_ALLOWED_WORKFLOWS")
    allowed_ids = None if workflows is None else _names(workflows)
    adapters = []
    trusted = []
    seen = set()
    try:
        entries = metadata.entry_points(group="helixweave.adapters")
        for entry in sorted(entries, key=lambda ep: ep.name):
            dist = _distribution(entry)
            if dist not in distributions:
                logging.getLogger(__name__).warning("ADAPTER_DISTRIBUTION_UNAUTHORIZED")
                continue
            if allowed_entries is not None and entry.name not in allowed_entries:
                logging.getLogger(__name__).warning("ADAPTER_ENTRY_POINT_UNAUTHORIZED")
                continue
            adapter, trusted_commands = _load(entry, dist, values)
            version = getattr(adapter.metadata, "sdk_api_version", None)
            if (
                not isinstance(version, str)
                or not re.fullmatch(
                    r"(?:0|[1-9][0-9]*)(?:\.(?:0|[1-9][0-9]*)){2}", version
                )
                or version.split(".")[0] != SDK_API_VERSION.split(".")[0]
            ):
                raise DiscoveryError("ADAPTER_SDK_INCOMPATIBLE")
            distribution = getattr(adapter, "admitted_distribution", None)
            if distribution is not None and distribution[1] != adapter.metadata.version:
                raise DiscoveryError("ADAPTER_DISTRIBUTION_VERSION_MISMATCH")
            workflow_id = adapter.metadata.workflow_id
            if trusted_commands:
                trusted.append(adapter)
            if allowed_ids is not None and workflow_id not in allowed_ids:
                raise DiscoveryError("ADAPTER_WORKFLOW_UNAUTHORIZED")
            if workflow_id in seen:
                raise DiscoveryError("ADAPTER_WORKFLOW_DUPLICATE")
            seen.add(workflow_id)
            adapters.append(adapter)
        return WorkflowRegistry(adapters, trusted_command_adapters=trusted)
    except DiscoveryError:
        raise
    except Exception:
        pass
    raise DiscoveryError("ADAPTER_LOAD_FAILED")


def bundled_worker_policy():
    """Load only the worker policy shipped by the core distribution."""
    try:
        entries = metadata.entry_points(group="helixweave.worker_policy")
        matches = [entry for entry in entries if _distribution(entry) == "helixweave"]
        if len(matches) == 1:
            return matches[0].load()()
    except Exception:
        pass
    raise DiscoveryError("WORKER_POLICY_UNAVAILABLE")
