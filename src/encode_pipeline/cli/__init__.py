"""CLI entry points."""

from pathlib import Path

MODULE_COMMAND = "python -m encode_pipeline"
_PACKAGE_PARENT = Path(__file__).resolve().parents[2]
SOURCE_CHECKOUT_ROOT = _PACKAGE_PARENT.parent if _PACKAGE_PARENT.name == "src" else None
