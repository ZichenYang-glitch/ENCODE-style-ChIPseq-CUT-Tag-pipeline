"""Mailbox checks for historical accounts."""

import pytest

from encode_pipeline.platform.notifications import normalize_notification_email


@pytest.mark.parametrize(
    "value",
    (
        "Display Name <admin@example.test>",
        "admin@example.test\r\nBcc: stolen@example.test",
        "admin@@example.test",
        ".admin@example.test",
        "admin..user@example.test",
        "admin@example..test",
        "ad min@example.test",
        "δοκιμή@example.test",
    ),
)
def test_notification_email_rejects_identity_and_header_ambiguity(value: str) -> None:
    with pytest.raises(ValueError):
        normalize_notification_email(value)
