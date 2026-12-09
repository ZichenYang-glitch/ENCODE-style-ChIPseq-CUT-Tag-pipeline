"""Allowlisted upstream parameter projection."""

from collections.abc import Iterable, Mapping
from copy import deepcopy
from typing import Any

from encode_pipeline.platform.results import Issue

# Nextflow controls are not nf-core params, so the upstream schema cannot name
# them. Keeping an explicit deny set gives callers a stable failure class.
DANGEROUS_RUNTIME_PARAMETERS = frozenset(
    {
        "-c",
        "-resume",
        "cache",
        "cli_args",
        "command",
        "config",
        "config_file",
        "dag",
        "executor",
        "groovy_config",
        "launchDir",
        "launch_dir",
        "nextflow_args",
        "params_file",
        "plugin",
        "plugins",
        "profile",
        "raw_config",
        "report",
        "resume",
        "shell",
        "timeline",
        "tower",
        "trace",
        "wave",
        "with_tower",
        "workDir",
        "work_dir",
        "workdir",
    }
)


PLATFORM_MANAGED_PARAMETERS = frozenset({"input", "outdir", "genome"})


def parameter_conflicts(
    names: Iterable[str], *, managed: Iterable[str] = ()
) -> tuple[str, ...]:
    """Return requested names reserved by the engine or deployment."""
    return tuple(
        sorted(
            set(names).intersection(
                DANGEROUS_RUNTIME_PARAMETERS.union(PLATFORM_MANAGED_PARAMETERS, managed)
            )
        )
    )


def parameter_conflict_issue(*, path: str) -> Issue:
    return Issue(
        code="UPSTREAM_PARAMETER_CONFLICT",
        message="This parameter is managed by the runtime.",
        path=path,
    )


def project_advanced_properties(
    properties: Mapping[str, Any],
    allowlist: Iterable[str],
    *,
    managed: Iterable[str] = (),
) -> dict[str, Any]:
    names = tuple(sorted(allowlist))
    if parameter_conflicts(names, managed=managed):
        raise ValueError("Reserved upstream parameter in allowlist")
    return {name: _strip_upstream_annotations(properties[name]) for name in names}


def _strip_upstream_annotations(value: Any) -> Any:
    if not isinstance(value, dict):
        return deepcopy(value)
    omitted = {
        "default",
        "errorMessage",
        "exists",
        "fa_icon",
        "help_text",
        "hidden",
        "mimetype",
        "schema",
    }
    projected = {}
    for key, child in value.items():
        if key in omitted:
            continue
        if key in {
            "properties",
            "patternProperties",
            "dependentSchemas",
            "$defs",
            "definitions",
        }:
            projected[key] = {
                name: _strip_upstream_annotations(schema)
                for name, schema in child.items()
            }
        elif key in {"allOf", "anyOf", "oneOf", "prefixItems"}:
            projected[key] = [_strip_upstream_annotations(schema) for schema in child]
        elif key in {
            "not",
            "if",
            "then",
            "else",
            "items",
            "contains",
            "propertyNames",
            "additionalProperties",
            "unevaluatedProperties",
            "unevaluatedItems",
            "contentSchema",
        }:
            projected[key] = _strip_upstream_annotations(child)
        else:
            projected[key] = deepcopy(child)
    return projected
