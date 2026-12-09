"""Shared path and environment redaction rules for public metadata."""

import re


WINDOWS_ABSOLUTE_PATTERN = re.compile(r"^[A-Za-z]:[\\/]")
_ENVIRONMENT_ASSIGNMENT_PATTERN = re.compile(r"(?:^|\s)[A-Za-z_][A-Za-z0-9_]*=")
_EMBEDDED_POSIX_PATH_PATTERN = re.compile(r"(?<![A-Za-z0-9._-])/[^/\s]")


def has_control_character(value: str) -> bool:
    return any(ord(character) < 32 or ord(character) == 127 for character in value)


def is_unsafe_public_text(value: str) -> bool:
    lowered = value.lower()
    return (
        has_control_character(value)
        or value.startswith(("/", "~", "\\"))
        or "\\" in value
        or WINDOWS_ABSOLUTE_PATTERN.match(value) is not None
        or lowered.startswith("file:")
        or "://" in lowered
        or _ENVIRONMENT_ASSIGNMENT_PATTERN.search(value) is not None
        or _EMBEDDED_POSIX_PATH_PATTERN.search(value) is not None
    )
