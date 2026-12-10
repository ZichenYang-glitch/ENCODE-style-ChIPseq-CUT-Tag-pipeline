"""Public deployment feature flags."""

from __future__ import annotations

import os
from collections.abc import Mapping


ENABLE_PERI_ENV = "HELIXWEAVE_ENABLE_PERI"
_TRUE_VALUES = frozenset({"1", "true", "yes", "on"})


def peri_enabled(environ: Mapping[str, str] | None = None) -> bool:
    source = os.environ if environ is None else environ
    return source.get(ENABLE_PERI_ENV, "false").strip().lower() in _TRUE_VALUES
