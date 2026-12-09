"""Canonical assembly aliases for track navigation and existing archives."""

from __future__ import annotations


# These navigation labels are independent of the run's bound reference identity.
_SCAFFOLDS = {
    "hg19": "hg19",
    "grch37": "hg19",
    "hg38": "hg38",
    "grch38": "hg38",
    "mm9": "mm9",
    "mm10": "mm10",
    "grcm38": "mm10",
    "mm39": "mm39",
    "grcm39": "mm39",
}


def viewer_scaffold(assembly_label: str | None) -> str | None:
    """Return the canonical assembly alias for navigation, when one exists."""

    if not isinstance(assembly_label, str):
        return None
    return _SCAFFOLDS.get(assembly_label.strip().lower())
