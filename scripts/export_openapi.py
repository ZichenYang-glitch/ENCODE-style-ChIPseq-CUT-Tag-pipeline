"""Export the FastAPI OpenAPI schema to a JSON file."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = REPOSITORY_ROOT / "src"
sys.path.insert(0, str(SOURCE_ROOT))
_require_checkout = runpy.run_path(
    str(Path(__file__).with_name("source_provenance.py"))
)["require_checkout"]
_require_checkout(REPOSITORY_ROOT)

from encode_pipeline.api.main import create_app  # noqa: E402
from encode_pipeline.frontend_assets import canonical_json_sha256  # noqa: E402
from encode_pipeline.workers.settings import (  # noqa: E402
    DEFAULT_JOB_TIMEOUT_SECONDS,
    DEFAULT_REDIS_API_READ_TIMEOUT_SECONDS,
    DEFAULT_REDIS_CONNECT_TIMEOUT_SECONDS,
    JOB_TIMEOUT_SECONDS_ENV,
    QUEUE_NAME_ENV,
    REDIS_API_READ_TIMEOUT_SECONDS_ENV,
    REDIS_CONNECT_TIMEOUT_SECONDS_ENV,
    REDIS_URL_ENV,
)


OPENAPI_REDIS_URL = "redis://127.0.0.1:6379/0"
OPENAPI_QUEUE_NAME = "encode-pipeline-openapi-export"


def _schema_bytes(*, enable_peri: bool | None) -> bytes:
    """Serialize the API schema using an isolated temporary database."""
    with TemporaryDirectory(prefix="encode-pipeline-openapi-") as temporary_dir:
        runtime_root = Path(temporary_dir)
        isolated_worker_environment = {
            REDIS_URL_ENV: OPENAPI_REDIS_URL,
            QUEUE_NAME_ENV: OPENAPI_QUEUE_NAME,
            JOB_TIMEOUT_SECONDS_ENV: str(DEFAULT_JOB_TIMEOUT_SECONDS),
            REDIS_CONNECT_TIMEOUT_SECONDS_ENV: str(
                DEFAULT_REDIS_CONNECT_TIMEOUT_SECONDS
            ),
            REDIS_API_READ_TIMEOUT_SECONDS_ENV: str(
                DEFAULT_REDIS_API_READ_TIMEOUT_SECONDS
            ),
        }
        with patch.dict(os.environ, isolated_worker_environment):
            app = create_app(
                enable_peri=enable_peri,
                database_url=f"sqlite:///{runtime_root / 'platform.db'}",
                workspace_root=runtime_root / "workspaces",
            )
        try:
            return (json.dumps(app.openapi(), indent=2) + "\n").encode("utf-8")
        finally:
            try:
                app.state.run_queue.close()
            finally:
                app.state.persistence.close()


def export_openapi(output_path: Path, peri_digest_output: Path | None = None) -> None:
    if peri_digest_output is None:
        output_path.write_bytes(_schema_bytes(enable_peri=None))
        return
    public_schema = _schema_bytes(enable_peri=False)
    peri_digest = canonical_json_sha256(_schema_bytes(enable_peri=True))
    output_path.write_bytes(public_schema)
    peri_digest_output.write_text(peri_digest + "\n", encoding="ascii")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Export FastAPI OpenAPI schema to JSON."
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("frontend/openapi.json"),
        help="Output JSON path (default: frontend/openapi.json)",
    )
    parser.add_argument(
        "--peri-digest-output",
        type=Path,
        help="Export the public schema and the enabled contract digest together.",
    )
    args = parser.parse_args()
    export_openapi(args.output, args.peri_digest_output)


if __name__ == "__main__":
    main()
