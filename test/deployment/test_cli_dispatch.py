"""Primary command routing for the optional operator package."""

import pytest

from encode_pipeline.cli import app, local_platform
from encode_pipeline.deployment import bundle_cli, cli


def test_primary_cli_dispatches_the_bundle_namespace(monkeypatch) -> None:
    observed: list[list[str]] = []
    monkeypatch.setattr(
        bundle_cli,
        "main",
        lambda arguments: observed.append(list(arguments)) or 21,
    )

    assert app.main(["bundle", "--help"]) == 21
    assert observed == [["--help"]]


@pytest.mark.parametrize(
    "arguments",
    [
        [
            "install",
            "--component",
            "platform",
            "--bundle",
            "/srv/helixweave/platform.tar",
        ],
        ["status"],
        ["doctor"],
        ["verify"],
        [
            "upgrade",
            "--component",
            "encode-runtime",
            "--bundle",
            "/srv/helixweave/encode-runtime.tar",
        ],
        [
            "rollback",
            "--component",
            "bulk-rnaseq-runtime",
            "--identity",
            f"sha256-{'a' * 64}",
        ],
    ],
)
def test_primary_cli_dispatches_supported_deployment_commands(
    monkeypatch,
    arguments: list[str],
) -> None:
    observed: list[list[str]] = []
    monkeypatch.setattr(
        cli,
        "main",
        lambda values: observed.append(list(values)) or 23,
    )
    monkeypatch.setattr(
        local_platform,
        "main",
        lambda _values: pytest.fail("deployment command reached compatibility CLI"),
    )

    assert app.main(arguments) == 23
    assert observed == [arguments]
