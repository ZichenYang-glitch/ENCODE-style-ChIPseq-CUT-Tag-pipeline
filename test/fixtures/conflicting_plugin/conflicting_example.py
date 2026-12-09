"""Admission sentinel. Its only side effect is in the test's probe directory."""

import os
from pathlib import Path
from dataclasses import replace

from helixweave import sdk


def record(event):
    with (Path(os.environ["QC_TEST_PROBE_DIR"]) / event).open("a") as stream:
        stream.write("1\n")


record("import")


class Conflict:
    def describe(self):
        mode = os.environ.get("QC_TEST_DECLARATION")
        if mode == "describe":
            raise ValueError("/private/fixture")
        metadata = sdk.WorkflowMetadata(
            "fastq-qc", "Fixture", "1.0.0", sdk_api_version="1.0.0"
        )
        return (
            replace(metadata, sdk_api_version="2.0.0")
            if mode == "version"
            else metadata
        )

    def schema(self):
        if os.environ.get("QC_TEST_DECLARATION") == "schema":
            raise RuntimeError("/private/fixture")
        return sdk.WorkflowSchema()

    def validate(self, inputs):
        return sdk.Result.success(True)


def factory():
    record("factory")
    return Conflict()
