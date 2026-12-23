"""Mailbox normalization for stored account preferences."""

import re

MAX_NOTIFICATION_EMAIL_LENGTH = 254
_EMAIL_LOCAL_PART = re.compile(r"^[A-Za-z0-9!#$%&'*+/=?^_`{|}~.-]+$")
_DNS_LABEL = re.compile(r"^[A-Za-z0-9](?:[A-Za-z0-9-]{0,61}[A-Za-z0-9])?$")


def normalize_notification_email(value: object) -> str:
    """Return one bounded ASCII mailbox used only as notification contact data."""

    if not isinstance(value, str):
        raise ValueError("notification email must be a string")
    if value != value.strip() or not value.isascii():
        raise ValueError("notification email must be canonical ASCII")
    if not 3 <= len(value) <= MAX_NOTIFICATION_EMAIL_LENGTH:
        raise ValueError("notification email has an invalid length")
    if any(character.isspace() or ord(character) < 32 for character in value):
        raise ValueError("notification email contains unsupported characters")
    if value.count("@") != 1:
        raise ValueError("notification email must be one mailbox")
    local_part, domain = value.rsplit("@", 1)
    if (
        not local_part
        or len(local_part) > 64
        or _EMAIL_LOCAL_PART.fullmatch(local_part) is None
        or local_part.startswith(".")
        or local_part.endswith(".")
        or ".." in local_part
        or not _valid_mail_domain(domain)
    ):
        raise ValueError("notification email must be one mailbox")
    return f"{local_part.casefold()}@{domain.casefold()}"


def _valid_mail_domain(value: str) -> bool:
    if not value or len(value) > 253 or value.startswith(".") or value.endswith("."):
        return False
    labels = value.split(".")
    return all(_DNS_LABEL.fullmatch(label) is not None for label in labels)
