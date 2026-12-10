"""Canonical public entry point for HelixWeave local commands."""

from __future__ import annotations

from collections.abc import Sequence
from importlib import import_module
from importlib.util import find_spec
import sys

from encode_pipeline.cli import admin
from encode_pipeline.cli import local_platform


def main(argv: Sequence[str] | None = None) -> int:
    """Dispatch supported commands without changing compatibility arguments."""
    arguments = list(sys.argv[1:] if argv is None else argv)
    if arguments and arguments[0] in {"validate", "run"}:
        from encode_pipeline.cli import workflow

        return workflow.main(arguments[0], arguments[1:])
    if arguments[:1] == ["admin"]:
        return admin.main(arguments[1:])
    if arguments[:1] == ["archive"]:
        from encode_pipeline.cli import archive

        return archive.main(arguments[1:])
    if arguments[:1] == ["catalog"]:
        from encode_pipeline.cli import catalog

        return catalog.main(arguments[1:])
    if arguments[:1] == ["local_platform"]:
        return local_platform.main(arguments[1:])
    if (
        arguments
        and not arguments[0].startswith("-")
        and find_spec("encode_pipeline.deployment")
    ):
        if arguments[0] == "bundle":
            return import_module("encode_pipeline.deployment.bundle_cli").main(
                arguments[1:]
            )
        deployment_cli = import_module("encode_pipeline.deployment.cli")
        if arguments[0] in deployment_cli.COMMANDS:
            return deployment_cli.main(arguments)
    return local_platform.main(arguments)


__all__ = ["main"]
