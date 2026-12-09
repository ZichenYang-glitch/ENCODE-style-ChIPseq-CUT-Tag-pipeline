"""A wheel-discovered validation, execution, artifact and QC provider."""

from datetime import datetime, timezone
from decimal import Decimal
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import re
import sysconfig

import helixweave.sdk as sdk
from .runner import MAX_FASTQ_BYTES, OUTPUT, statistics


DISTRIBUTION = "helixweave-fastq-qc-example"
WORKFLOW = "fastq-qc"
EXECUTOR = "fastq-qc-example"
SAMPLE_ID = r"^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$"
SOURCE_TYPE = "fastq_qc_summary"


def _issue(path):
    return sdk.Issue("FASTQ_INPUT_INVALID", "Invalid FASTQ QC input.", path=path)


class FastqQcAdapter:
    def __init__(self):
        self.version = version(DISTRIBUTION)
        self.executable = Path(sysconfig.get_path("scripts")) / EXECUTOR
        self.captured_at = datetime.now(timezone.utc)

    def describe(self):
        return sdk.AdapterDescriptor(
            sdk.WorkflowMetadata(
                WORKFLOW, "FASTQ QC", self.version, engines=("python",)
            ),
            sdk.WorkflowCapabilities(
                ("execution", "artifact_extract", "qc_summary_extract")
            ),
            sdk_api_version=sdk.SDK_API_VERSION,
        )

    def schema(self):
        return sdk.WorkflowSchema(
            coverage=sdk.WorkflowSchemaCoverage("complete", "complete", "complete"),
            authoring_modes=sdk.WorkflowAuthoringModes(
                config=("schema_form", "yaml"),
                samples=("tsv_upload", "inline_table"),
                options=("schema_form",),
            ),
            input_modes=sdk.WorkflowInputModes(samples=("inline_rows",)),
            config_schema={
                "properties": {
                    "fastq": {
                        "type": "string",
                        "title": "Phred+33 FASTQ",
                        "minLength": 1,
                        "maxLength": MAX_FASTQ_BYTES,
                    }
                },
                "required": ["fastq"],
                "additionalProperties": False,
            },
            sample_schema={
                "minItems": 1,
                "maxItems": 1,
                "items": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["sample_id"],
                    "properties": {
                        "sample_id": {
                            "type": "string",
                            "title": "Sample ID",
                            "pattern": SAMPLE_ID,
                        }
                    },
                },
            },
            option_schema={"additionalProperties": False},
        )

    def validate(self, inputs):
        issues = []
        fastq = inputs.config.get("fastq")
        try:
            if not isinstance(fastq, str) or len(fastq) > MAX_FASTQ_BYTES:
                raise ValueError
            statistics(fastq.encode("ascii"))
        except ValueError:
            issues.append(_issue("config.fastq"))
        if set(inputs.config) - {"fastq"}:
            issues.append(_issue("config"))
        if inputs.options:
            issues.append(_issue("options"))
        if not isinstance(inputs.samples, (tuple, list)) or len(inputs.samples) != 1:
            issues.append(_issue("samples"))
        else:
            row = inputs.samples[0]
            if set(row) != {"sample_id"} or not re.fullmatch(
                SAMPLE_ID, row.get("sample_id", "")
            ):
                issues.append(_issue("samples[0].sample_id"))
        return sdk.Result.failure(issues) if issues else sdk.Result.success(True)

    def availability(self):
        if (
            platform.system() == "Linux"
            and platform.machine() == "x86_64"
            and platform.python_implementation() == "CPython"
            and platform.python_version() == "3.12.13"
            and self.executable.is_file()
            and os.access(self.executable, os.X_OK)
        ):
            return sdk.WorkflowAvailability()
        return sdk.WorkflowAvailability(
            execution="unavailable", reason_code="WORKFLOW_EXECUTION_UNAVAILABLE"
        )

    def capture_build_identity(self):
        return sdk.Result.success(
            sdk.WorkflowBuildIdentity(
                workflow_id=WORKFLOW,
                adapter_version=self.version,
                scheme="helixweave-identity-v1",
                logical_entrypoint=EXECUTOR,
                digest=None,
                captured_at=self.captured_at,
                sdk_api_version=sdk.SDK_API_VERSION,
                authoring_schema_version="1.0.0",
                workspace_schema_version="1.0.0",
                persistence_capability="structured-v1",
                plugin_name=DISTRIBUTION,
                upstream_release=self.version,
                engine_version=platform.python_version(),
                conda_lock_id=f"{DISTRIBUTION}/{self.version}/python-linux-64.lock",
            )
        )

    def plan_workspace(self, inputs, workspace):
        validation = self.validate(inputs)
        if validation.is_failure:
            return validation
        return sdk.Result.success(
            sdk.WorkspacePlan(
                directories=("results",),
                files=(("input.fastq", inputs.config["fastq"].encode("ascii")),),
            )
        )

    def build_command(self, plan, workspace):
        argv = (str(self.executable),)
        return sdk.Result.success(
            sdk.CommandSpec(
                argv=argv, preflight_argv=(*argv, "--check"), cwd=str(workspace)
            )
        )

    def extract_artifacts(self, inputs, workspace):
        if not (Path(workspace) / OUTPUT).is_file():
            return sdk.Result.failure(
                [sdk.Issue("FASTQ_QC_MISSING", "Missing FASTQ QC output.")]
            )
        return sdk.Result.success(
            (sdk.ExtractedArtifactCandidate(SOURCE_TYPE, OUTPUT, "application/json"),)
        )

    def qc_source_output_types(self):
        return (SOURCE_TYPE,)

    def extract_qc(self, inputs, sources):
        try:
            (source,) = sources
            if source.source.output_type != SOURCE_TYPE:
                raise ValueError
            metrics = json.loads(source.content, parse_float=Decimal)
            sample = inputs.samples[0]["sample_id"]
            values = (
                ("reads", "Reads", metrics["reads"], "count"),
                ("bases", "Bases", metrics["bases"], "count"),
                (
                    "gc_fraction",
                    "GC fraction",
                    Decimal(metrics["gc_percent"]) / 100,
                    "fraction",
                ),
                ("mean_q", "Mean Phred quality", metrics["mean_q"], "score"),
            )
            return sdk.Result.success(
                tuple(
                    sdk.ExtractedQcMetricCandidate(
                        key,
                        label,
                        Decimal(value),
                        unit,
                        "sample",
                        source.source.artifact_id,
                        sample_id=sample,
                    )
                    for key, label, value, unit in values
                )
            )
        except (KeyError, TypeError, ValueError, ArithmeticError):
            return sdk.Result.failure(
                [sdk.Issue("FASTQ_QC_INVALID", "Invalid FASTQ QC output.")]
            )
