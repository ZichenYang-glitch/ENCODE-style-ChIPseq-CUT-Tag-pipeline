"""ENCODE-style workflow adapter wrapper."""

from __future__ import annotations

import csv
import io
import json
import math
import re
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from copy import deepcopy
from datetime import datetime, timezone
from importlib.metadata import version as distribution_version
from pathlib import Path
from typing import TYPE_CHECKING, Any

import yaml

from helixweave.sdk import TrackArtifact, TrackDescriptor
from encode_pipeline.adapters.encode_tracks import describe as describe_track
from encode_pipeline.platform.builds import IDENTITY_SCHEME, WorkflowBuildIdentity
from encode_pipeline import __version__
from encode_pipeline.adapters.encode_authoring import MAX_CORES
from encode_pipeline.adapters.encode_execution import (
    EXECUTION_CONFIG_PATH,
    EncodeExecutionBinding,
    build_encode_command,
    execution_config_bytes,
)
from encode_pipeline.artifacts import (
    Artifact,
    artifacts_by_manifest_output_type,
    load_catalog,
)
from encode_pipeline.platform.adapters import (
    ARTIFACT_EXTRACT_CAPABILITY,
    COMMAND_CAPABILITY,
    INPUT_AUTHORING_CAPABILITY,
    INPUT_BUNDLE_IMPORT_CAPABILITY,
    MAX_SAMPLE_CELL_LENGTH,
    MAX_SAMPLE_COLUMN_NAME_LENGTH,
    MAX_SAMPLE_COLUMNS,
    MAX_SAMPLE_ROWS,
    QC_SUMMARY_EXTRACT_CAPABILITY,
    VALIDATION_CAPABILITY,
    WORKSPACE_PLAN_CAPABILITY,
    CommandSpec,
    DagPreview,
    ExtractedArtifactCandidate,
    ExtractedQcMetricCandidate,
    QcSourceDocument,
    WorkflowAvailability,
    WorkflowCapabilities,
    WorkflowInputs,
    WorkflowMetadata,
    WorkflowSchema,
    WorkspacePlan,
)
from encode_pipeline.platform.reference_profiles import (
    AdapterReferenceBindingIdentity,
    BoundWorkflowReference,
)
from encode_pipeline.platform.input_bundles import (
    InputBundleFileSetAlternatives,
    InputBundleMapping,
    WorkflowInputBundle,
    validate_input_bundle_relative_path,
)
from encode_pipeline.platform.results import Issue, Result
from encode_pipeline.platform.registry import WorkflowRegistry

if TYPE_CHECKING:
    from encode_pipeline.platform.input_registry import InputFileRevisionSelection


_WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"
_INPUT_BUNDLE_WORKFLOW_NAME = "encode-epigenomics"
_INPUT_BUNDLE_RENDER_CONTRACT = "encode-render-v3"
_MAX_INPUT_BUNDLE_YAML_DEPTH = 64
_MAX_INPUT_BUNDLE_YAML_NODES = 50_000

_WORKSPACE_SAMPLE_COLUMNS = (
    "sample",
    "fastq_1",
    "fastq_2",
    "layout",
    "assay",
    "target",
    "peak_mode",
    "genome",
    "bowtie2_index",
    "control_bam",
    "role",
    "control_sample",
    "experiment",
    "condition",
    "replicate",
    "biological_replicate",
    "technical_replicate",
)

_SAMPLE_DICT_TO_TSV = {
    "id": "sample",
    "fq1": "fastq_1",
    "fq2": "fastq_2",
    "layout": "layout",
    "assay": "assay",
    "target": "target",
    "peak_mode": "peak_mode",
    "genome": "genome",
    "bt2_idx": "bowtie2_index",
    "control_bam": "control_bam",
    "role": "role",
    "control_sample": "control_sample",
    "experiment": "experiment",
    "condition": "condition",
    "replicate": "replicate",
    "biological_replicate": "biological_replicate",
    "technical_replicate": "technical_replicate",
}


def _render_config_yaml(config: dict[str, Any]) -> bytes:
    """Serialize a validated config dict to canonical UTF-8 YAML bytes.

    Validation builds some nested mappings from sets of known keys. Sorting
    every mapping keeps preflight workspace bytes stable across API and worker
    processes with different Python hash seeds.
    """
    try:
        return yaml.safe_dump(
            config,
            default_flow_style=False,
            sort_keys=True,
            allow_unicode=True,
        ).encode("utf-8")
    except yaml.YAMLError as exc:
        raise ValueError("Config could not be serialized to YAML.") from exc


def _prepare_workspace_config(validated_config: dict[str, Any]) -> dict[str, Any]:
    """Return a workspace-local copy of the config with samples/outdir overrides."""
    workspace_config = dict(validated_config)
    workspace_config["samples"] = "config/samples.tsv"
    workspace_config["outdir"] = "results"
    return workspace_config


def _render_samples_tsv(sample_rows: list[dict[str, Any]]) -> bytes:
    """Serialize validated sample rows to canonical TSV bytes."""
    output = io.StringIO()
    writer = csv.DictWriter(
        output,
        fieldnames=_WORKSPACE_SAMPLE_COLUMNS,
        extrasaction="ignore",
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    for row in sample_rows:
        mapped: dict[str, str] = {}
        for src_key, tsv_col in _SAMPLE_DICT_TO_TSV.items():
            value = row.get(src_key)
            mapped[tsv_col] = "" if value is None else str(value)
        for value in mapped.values():
            if "\t" in value or "\n" in value or "\r" in value:
                raise ValueError(
                    "Sample value contains forbidden tab or newline character."
                )
        writer.writerow(mapped)
    return output.getvalue().encode("utf-8")


def _enforce_external_input_policy(
    validated_config: dict[str, Any],
    sample_rows: list[dict[str, Any]],
) -> Issue | None:
    """Fail fast if any external reference is a relative path."""
    sample_fields = ("fq1", "fq2", "bt2_idx", "control_bam")
    for index, row in enumerate(sample_rows):
        for field in sample_fields:
            value = row.get(field)
            if isinstance(value, str) and value and not Path(value).is_absolute():
                return Issue(
                    code="ENCODE_WORKSPACE_RELATIVE_EXTERNAL_PATH",
                    message="External input path must be absolute.",
                    severity="error",
                    path=f"samples[{index}].{_SAMPLE_DICT_TO_TSV[field]}",
                    source="adapter",
                    context={"field": _SAMPLE_DICT_TO_TSV[field]},
                )

    genome_resources = validated_config.get("genome_resources")
    if isinstance(genome_resources, Mapping):
        for genome in sorted(genome_resources.keys()):
            resource = genome_resources[genome]
            if not isinstance(resource, Mapping):
                continue
            for field in ("chrom_sizes", "blacklist", "gtf", "reference_fasta"):
                value = resource.get(field)
                if isinstance(value, str) and value and not Path(value).is_absolute():
                    return Issue(
                        code="ENCODE_WORKSPACE_RELATIVE_EXTERNAL_PATH",
                        message="External input path must be absolute.",
                        severity="error",
                        path=f"config.genome_resources.{genome}.{field}",
                        source="adapter",
                        context={"field": field},
                    )

    return None


_GENERIC_ADAPTER_MESSAGES = {
    "ENCODE_ADAPTER_UNSUPPORTED": "The requested feature is not supported by the current adapter.",
    "ENCODE_CONFIG_INVALID": "Workflow configuration is invalid.",
    "ENCODE_SAMPLES_INVALID": "Sample sheet is invalid.",
    "ENCODE_RESOURCES_INVALID": "Genome resources are invalid.",
    "ENCODE_OPTIONS_INVALID": "Adapter options are invalid.",
}

_DEFAULT_ADAPTER_VALIDATION_MESSAGE = "Workflow input validation failed."

_SEMANTIC_ENGINE_SWITCHES = (
    ("replicate_analysis", True),
    ("chipseq_idr", False),
)


def _sanitize_issue(issue: Issue) -> Issue:
    """Return a path-free, strictly bounded copy of a validate() issue."""
    safe_message = _GENERIC_ADAPTER_MESSAGES.get(
        issue.code, _DEFAULT_ADAPTER_VALIDATION_MESSAGE
    )
    return Issue(
        code=issue.code,
        message=safe_message,
        severity=issue.severity,
        path=issue.path,
        source=issue.source,
        technical_message=safe_message,
        hint=None,
        context={},
    )


def _translate_authoring_config(
    config: Mapping[str, Any],
) -> Result[dict[str, Any]]:
    """Translate semantic authoring switches on a private config copy."""
    translated = deepcopy(dict(config))
    for semantic_key, default in _SEMANTIC_ENGINE_SWITCHES:
        if semantic_key not in translated:
            translated[semantic_key] = default
            continue

        semantic_value = translated[semantic_key]
        # Scientific YAML and already validated snapshots use scalar switches.
        if isinstance(semantic_value, (bool, str)):
            continue
        if (
            not isinstance(semantic_value, Mapping)
            or set(semantic_value) != {"enabled"}
            or not isinstance(semantic_value["enabled"], bool)
        ):
            return Result.failure(
                [
                    Issue(
                        code="ENCODE_CONFIG_SEMANTIC_INVALID",
                        message="Workflow semantic configuration is invalid.",
                        severity="error",
                        path=f"config.{semantic_key}",
                        source="adapter",
                    )
                ]
            )

        translated[semantic_key] = semantic_value["enabled"]

    return Result.success(translated)


def _input_use_contract_issue() -> Issue:
    return Issue(
        code="INPUT_USE_CAPABILITY_UNAVAILABLE",
        message=(
            "The exact workflow input use does not support managed revision selection."
        ),
        severity="error",
        path="workflow_samples",
        source="adapter",
    )


class EncodeStyleWorkflowAdapter:
    """Adapter wrapper for the current ENCODE-style Snakemake workflow."""

    metadata = WorkflowMetadata(
        workflow_id=_WORKFLOW_ID,
        name="ENCODE-style ChIP-seq/CUT&Tag/ATAC/MNase",
        version=__version__ or "0.0.0",
        description=(
            "Adapter wrapper for the current ENCODE-style ChIP-seq, "
            "CUT&Tag, ATAC-seq, and MNase-seq workflow."
        ),
        engines=("snakemake",),
        tags=("chipseq", "cuttag", "atac", "mnase", "encode-style"),
    )
    capabilities = WorkflowCapabilities(
        supports=(
            VALIDATION_CAPABILITY,
            WORKSPACE_PLAN_CAPABILITY,
            COMMAND_CAPABILITY,
            INPUT_AUTHORING_CAPABILITY,
            "reference_binding",
            "workflow_sample_plan",
            INPUT_BUNDLE_IMPORT_CAPABILITY,
            ARTIFACT_EXTRACT_CAPABILITY,
            QC_SUMMARY_EXTRACT_CAPABILITY,
            "track_describe",
        )
    )

    def track_descriptors(
        self, artifacts: tuple[TrackArtifact, ...]
    ) -> tuple[TrackDescriptor, ...]:
        return tuple(
            track
            for artifact in artifacts
            if (track := describe_track(artifact)) is not None
        )

    def __init__(
        self,
        *,
        catalog: tuple[Artifact, ...] | list[Artifact] | None = None,
        catalog_path: str | None = None,
        execution: EncodeExecutionBinding | None = None,
    ) -> None:
        if catalog is not None and catalog_path is not None:
            raise ValueError("catalog and catalog_path are mutually exclusive")
        if execution is not None and not isinstance(execution, EncodeExecutionBinding):
            raise ValueError("execution must be an EncodeExecutionBinding")
        self._execution_binding = execution or EncodeExecutionBinding()
        loaded = load_catalog(catalog_path) if catalog is None else list(catalog)
        self._artifact_catalog = tuple(loaded)
        self._artifacts_by_manifest_type = artifacts_by_manifest_output_type(loaded)
        self._artifacts_by_id = {artifact.id: artifact for artifact in loaded}
        if len(self._artifacts_by_id) != len(loaded):
            raise ValueError("artifact catalog contains duplicate ids")

    def execution_availability(self) -> WorkflowAvailability:
        if self._engine_version() is None:
            return WorkflowAvailability(
                execution="unavailable", reason_code="WORKFLOW_EXECUTION_UNAVAILABLE"
            )
        return WorkflowAvailability()

    def _engine_version(self) -> str | None:
        executable = self._execution_binding.snakemake_executable
        try:
            if executable is None:
                engine_version = distribution_version("snakemake")
            else:
                # The managed runtime has its own Python and Conda package records.
                records = tuple(
                    (executable.parent.parent / "conda-meta").glob(
                        "snakemake-minimal-*.json"
                    )
                )
                if len(records) != 1:
                    raise ValueError("ambiguous runner metadata")
                record = json.loads(records[0].read_bytes())
                if record["name"] != "snakemake-minimal":
                    raise ValueError("unexpected runner package")
                engine_version = record["version"]
                if not isinstance(engine_version, str) or not engine_version.strip():
                    raise ValueError("missing runner version")
        except (OSError, ValueError, KeyError, TypeError, ImportError):
            return None
        return engine_version

    def capture_build_identity(self) -> Result[WorkflowBuildIdentity]:
        from encode_pipeline.adapters.encode_authoring import SCHEMA_VERSION
        from encode_pipeline.adapters.encode_execution import (
            EXECUTION_CONFIG_SCHEMA_VERSION,
        )

        engine_version = self._engine_version()
        if engine_version is None:
            return Result.failure(
                [
                    Issue(
                        code="ENCODE_RUNTIME_UNAVAILABLE",
                        message="Snakemake version could not be verified.",
                        source="adapter",
                        path="runtime",
                    )
                ]
            )
        return Result.success(
            WorkflowBuildIdentity(
                workflow_id=self.metadata.workflow_id,
                adapter_version=self.metadata.version,
                scheme=IDENTITY_SCHEME,
                digest=None,
                logical_entrypoint="workflow/Snakefile",
                sdk_api_version=self.metadata.sdk_api_version,
                authoring_schema_version=SCHEMA_VERSION,
                workspace_schema_version=EXECUTION_CONFIG_SCHEMA_VERSION,
                persistence_capability="sqlite.validated-snapshot-atomic-consume/v1",
                plugin_name="helixweave",
                upstream_release=self.metadata.version,
                engine_version=engine_version,
                conda_lock_id=f"helixweave/{self.metadata.version}/runner.lock",
                captured_at=datetime.now(timezone.utc),
            )
        )

    def schema(self) -> WorkflowSchema:
        """Return the versioned renderable authoring contract."""
        from encode_pipeline.adapters.encode_authoring import (
            build_encode_authoring_schema,
        )

        return build_encode_authoring_schema()

    def project_authoring_fields(self, schema_payload: Mapping[str, Any]):
        """Project the approved ENCODE suggestion fields from this schema."""
        from encode_pipeline.adapters.encode_authoring_projection import (
            project_encode_authoring,
        )

        return project_encode_authoring(self.metadata.workflow_id, schema_payload)

    def supports_workflow_sample_plan(self) -> bool:
        """ENCODE drafts require an explicit sample plan before validation."""

        return True

    def normalize_workflow_sample_plans(
        self,
        plans: Sequence[Mapping[str, Any]],
    ) -> list[dict[str, Any]]:
        """Apply ENCODE assay, layout, role, and read-pairing rules."""

        from encode_pipeline.adapters.encode_authoring_samples import (
            normalize_encode_workflow_sample_plans,
        )

        return normalize_encode_workflow_sample_plans(plans)

    def describe_workflow_sample_inputs(
        self,
        plans: Sequence[Mapping[str, Any]],
        *,
        sample_names: Mapping[str, str],
    ) -> tuple[InputFileRevisionSelection, ...]:
        """Describe managed reads in input-use order. Paths stay on the platform."""

        from encode_pipeline.adapters.encode_authoring_samples import (
            describe_encode_workflow_sample_inputs,
        )

        return describe_encode_workflow_sample_inputs(plans, sample_names=sample_names)

    def materialize_workflow_sample_rows(
        self,
        plans: Sequence[Mapping[str, Any]],
        *,
        sample_names: Mapping[str, str],
        input_paths: Mapping[str, str],
    ) -> Result[list[dict[str, str]]]:
        """Build ENCODE sample rows from platform-resolved names and paths."""

        from encode_pipeline.adapters.encode_authoring_samples import (
            materialize_encode_sample_rows,
        )

        return materialize_encode_sample_rows(
            plans,
            sample_names=sample_names,
            read_paths=input_paths,
        )

    def declare_input_uses(
        self,
        inputs: WorkflowInputs,
        validated: object,
    ) -> Result[object]:
        """Declare one managed regular file for each occupied sample read.

        Coordinates are the sample id and read number. The declaration does
        not copy filesystem paths. Execution handoff stays unqualified.
        """

        del validated
        from encode_pipeline.platform.input_registry import (
            AdapterInputUseContract,
            InputProvenanceMode,
            InputUseDeclaration,
        )

        samples = inputs.samples
        if not isinstance(samples, list) or not samples:
            return Result.failure([_input_use_contract_issue()])
        declarations: list[InputUseDeclaration] = []
        for row in samples:
            if not isinstance(row, Mapping):
                return Result.failure([_input_use_contract_issue()])
            sample = row.get("sample")
            if not isinstance(sample, str) or not sample:
                return Result.failure([_input_use_contract_issue()])
            for occurrence, column in ((1, "fastq_1"), (2, "fastq_2")):
                present = row.get(column) or ""
                if not isinstance(present, str):
                    return Result.failure([_input_use_contract_issue()])
                if not present:
                    continue
                try:
                    declarations.append(
                        InputUseDeclaration(
                            key=sample,
                            occurrence=occurrence,
                            capability_version="encode-sample-read-v1",
                            closure_contract_version="regular_file_v1",
                            allowed_provenance_modes=(
                                InputProvenanceMode.MANAGED_REVISION_V1,
                                InputProvenanceMode.TRANSITIONAL_UNMANAGED_V1,
                            ),
                        )
                    )
                except (TypeError, ValueError):
                    return Result.failure([_input_use_contract_issue()])
        if not declarations:
            return Result.failure([_input_use_contract_issue()])
        try:
            contract = AdapterInputUseContract(
                adapter_contract_version="encode-sample-reads-v1",
                declarations=tuple(declarations),
                allows_mixed=False,
            )
        except (TypeError, ValueError):
            return Result.failure([_input_use_contract_issue()])
        return Result.success(contract)

    def locate_managed_input_path(
        self,
        inputs: WorkflowInputs,
        *,
        key: str,
        occurrence: int,
    ) -> str:
        """Return the inline path this validation will read for one read coordinate."""

        column = {1: "fastq_1", 2: "fastq_2"}.get(occurrence)
        samples = inputs.samples
        if column is None or not isinstance(samples, list):
            raise ValueError("managed read coordinate is invalid")
        for row in samples:
            if not isinstance(row, Mapping) or row.get("sample") != key:
                continue
            value = row.get(column) or ""
            if not isinstance(value, str) or not value.startswith("/"):
                raise ValueError("managed read path is invalid")
            return value
        raise ValueError("managed read coordinate is missing")

    def import_input_bundle(
        self,
        bundle: WorkflowInputBundle,
    ) -> Result[InputBundleMapping]:
        """Map one verified Omics Intake public Bundle into fresh authoring inputs."""
        if not isinstance(bundle, WorkflowInputBundle):
            return _input_bundle_failure("ENCODE_INPUT_BUNDLE_INVALID")
        if bundle.workflow_name != _INPUT_BUNDLE_WORKFLOW_NAME:
            return _input_bundle_failure("ENCODE_INPUT_BUNDLE_WORKFLOW_UNSUPPORTED")
        if bundle.render_contract != _INPUT_BUNDLE_RENDER_CONTRACT:
            return _input_bundle_failure("ENCODE_INPUT_BUNDLE_RENDER_UNSUPPORTED")
        try:
            mapping = _map_input_bundle(bundle)
        except _EncodeInputBundleError as error:
            return _input_bundle_failure(error.code)
        except Exception:
            return _input_bundle_failure("ENCODE_INPUT_BUNDLE_INVALID")
        return Result.success(mapping)

    def validate(self, inputs: WorkflowInputs) -> Result[object]:
        """Validate inputs using current package behavior.

        The success value shape is adapter-private. Platform code must not
        depend on ``{"config": ..., "samples": ...}``.
        """
        return self._validate_resolved_inputs(inputs)

    def _validate_resolved_inputs(self, inputs: WorkflowInputs) -> Result[object]:
        option_issue = _validate_options(inputs.options)
        if option_issue is not None:
            return Result.failure([option_issue])
        strict_inputs = bool(inputs.options.get("strict_inputs", False))
        config_result = _translate_authoring_config(inputs.config)
        if config_result.is_failure:
            return Result.failure(config_result.issues)
        config = config_result.value
        if isinstance(inputs.samples, list):
            result = _validate_inline_inputs(
                config,
                inputs.samples,
                strict_inputs=strict_inputs,
            )
        else:
            if isinstance(inputs.samples, (str, Path)):
                config["samples"] = str(inputs.samples)
            result = _validate_scientific_inputs(
                config,
                strict_inputs=strict_inputs,
                sanitize_errors=False,
            )
        if result.is_failure:
            return result

        validated_config = result.value["config"]
        samples = result.value["samples"]
        policy_issue = _enforce_external_input_policy(validated_config, samples)
        if policy_issue is not None:
            return Result.failure([policy_issue])
        return Result.success(result.value, issues=config_result.issues + result.issues)

    def verify_reference_profile_binding(
        self,
        payload: Mapping[str, object],
    ) -> Result[AdapterReferenceBindingIdentity]:
        """Verify one operator-private ENCODE reference binding."""
        from encode_pipeline.adapters.encode_references import (
            verify_encode_reference_profile_binding,
        )

        return verify_encode_reference_profile_binding(payload)

    def bind_reference_profile(
        self,
        inputs: WorkflowInputs,
        payload: Mapping[str, object],
    ) -> Result[BoundWorkflowReference]:
        """Resolve one exact binding into fresh path-private execution inputs."""
        from encode_pipeline.adapters.encode_references import (
            resolve_encode_reference_profile,
        )

        resolved = resolve_encode_reference_profile(inputs, payload)
        if resolved.is_failure:
            return Result.failure(resolved.issues)
        assert resolved.value is not None
        bound_inputs, identity = resolved.value
        bound_adapter = type(self)(
            catalog=self._artifact_catalog, execution=self._execution_binding
        )
        return Result.success(
            BoundWorkflowReference(
                inputs=bound_inputs,
                adapter=bound_adapter,
                identity=identity,
            )
        )

    def preview_dag(self, inputs: WorkflowInputs) -> Result[DagPreview]:
        """Return unsupported until DAG preview is wired through the adapter."""
        return _unsupported_method("preview_dag")

    def plan_workspace(
        self,
        inputs: WorkflowInputs,
        workspace: str | Path,
    ) -> Result[WorkspacePlan]:
        """Plan workspace directories and files for the ENCODE workflow."""
        validated = self.validate(inputs)
        if validated.is_failure:
            return Result.failure(
                [
                    issue
                    if issue.code == "ENCODE_WORKSPACE_RELATIVE_EXTERNAL_PATH"
                    else _sanitize_issue(issue)
                    for issue in validated.issues
                ]
            )

        validated_value = validated.value
        validated_config = validated_value["config"]
        sample_rows = validated_value["samples"]

        workspace_config = _prepare_workspace_config(validated_config)

        try:
            config_yaml = _render_config_yaml(workspace_config)
        except ValueError:
            return Result.failure(
                [
                    Issue(
                        code="ENCODE_WORKSPACE_RENDER_FAILED",
                        message="Config could not be rendered to YAML.",
                        severity="error",
                        path="config",
                        source="adapter",
                    )
                ]
            )

        try:
            samples_tsv = _render_samples_tsv(sample_rows)
        except ValueError:
            return Result.failure(
                [
                    Issue(
                        code="ENCODE_WORKSPACE_RENDER_FAILED",
                        message="Samples could not be rendered to TSV.",
                        severity="error",
                        path="samples",
                        source="adapter",
                    )
                ]
            )

        workspace_plan = WorkspacePlan(
            directories=("logs", "results"),
            files=(
                ("config/config.yaml", config_yaml),
                ("config/samples.tsv", samples_tsv),
            ),
        )
        workspace_plan = WorkspacePlan(
            directories=workspace_plan.directories,
            files=workspace_plan.files
            + (
                (
                    EXECUTION_CONFIG_PATH,
                    execution_config_bytes(
                        workspace_plan, inputs.options.get("cores", 1)
                    ),
                ),
            ),
        )

        return Result.success(
            workspace_plan,
            issues=[
                *validated.issues,
                Issue(
                    code="ENCODE_WORKSPACE_PLANNING_COMPLETE",
                    message="Workspace plan created.",
                    severity="info",
                    path="workspace_plan",
                    source="adapter",
                    context={"file_count": 3, "directory_count": 2},
                ),
            ],
        )

    def build_command(
        self,
        plan: WorkspacePlan,
        workspace: str | Path,
    ) -> Result[CommandSpec]:
        """Build the ENCODE-owned command from the private workspace contract."""
        return build_encode_command(plan, workspace, binding=self._execution_binding)

    def extract_artifacts(
        self,
        inputs: WorkflowInputs,
        workspace: str | Path,
    ) -> Result[tuple[ExtractedArtifactCandidate, ...]]:
        """Map the existing manifest vocabulary to regular-file candidates."""
        if not isinstance(inputs, WorkflowInputs):
            return _artifact_extraction_failure("ENCODE_ARTIFACT_INPUTS_INVALID")
        try:
            from encode_pipeline.config.errors import ValidationError
            from encode_pipeline.manifest.make import (
                build_manifest_rows,
                resolve_manifest_namespaces,
            )

            workspace_path = Path(workspace).absolute()
            config_value = yaml.safe_load(
                (workspace_path / "config" / "config.yaml").read_text(encoding="utf-8")
            )
            if not isinstance(config_value, dict):
                raise ValueError("workspace config is not a mapping")
            manifest_config = deepcopy(config_value)
            raw_outdir = workspace_path / "results"
            manifest_config["outdir"] = str(raw_outdir)
            manifest_config.pop("analysis_outdir", None)
            samples_path = workspace_path / "config" / "samples.tsv"
            manifest_config["samples"] = str(samples_path)
            _, analysis_outdir, _blacklist_mode = resolve_manifest_namespaces(
                manifest_config
            )
            manifest_config["analysis_outdir"] = str(analysis_outdir)
            analysis_outdir = Path(analysis_outdir)
            rows, _missing, _not_applicable = build_manifest_rows(
                manifest_config,
                samples_path=str(samples_path),
            )
        except (OSError, ValueError, ValidationError, yaml.YAMLError):
            return _artifact_extraction_failure("ENCODE_ARTIFACT_MANIFEST_FAILED")

        candidates: list[ExtractedArtifactCandidate] = []
        runtime_metadata = _artifact_runtime_metadata(config_value)
        normalization = _effective_bamcoverage_normalization(config_value)
        try:
            for row in rows:
                output_type = row.get("output_type")
                if not isinstance(output_type, str) or not output_type:
                    raise ValueError("manifest output type is invalid")
                artifact = self._catalog_artifact_for_output_type(output_type)
                status = row.get("status")
                if status not in {"present", "missing", "not_applicable"}:
                    raise ValueError("manifest status is invalid")
                if status != "present" or artifact.path_template.endswith("/"):
                    continue
                relative_path = (
                    Path(str(row.get("path", "")))
                    .relative_to(workspace_path)
                    .as_posix()
                )
                candidates.append(
                    ExtractedArtifactCandidate(
                        output_type=output_type,
                        relative_path=relative_path,
                        mime_type=_artifact_mime_type(relative_path),
                        metadata=_artifact_candidate_metadata(
                            artifact,
                            row,
                            runtime_metadata,
                            analysis_branch=_artifact_branch(
                                artifact,
                                relative_path,
                                workspace_path,
                                raw_outdir,
                                analysis_outdir,
                            ),
                            normalization=normalization,
                        ),
                    )
                )

            manifest_path = analysis_outdir / "multiqc/result_manifest.tsv"
            if manifest_path.exists():
                artifact = self._artifacts_by_id["result_manifest"]
                relative_manifest = manifest_path.relative_to(workspace_path).as_posix()
                candidates.append(
                    ExtractedArtifactCandidate(
                        output_type="result_manifest",
                        relative_path=relative_manifest,
                        mime_type="text/tab-separated-values",
                        metadata=_artifact_candidate_metadata(
                            artifact,
                            {},
                            runtime_metadata,
                            analysis_branch=_artifact_branch(
                                artifact,
                                relative_manifest,
                                workspace_path,
                                raw_outdir,
                                analysis_outdir,
                            ),
                            normalization=normalization,
                        ),
                    )
                )
        except (KeyError, TypeError, ValueError):
            return _artifact_extraction_failure("ENCODE_ARTIFACT_CATALOG_MISMATCH")

        return Result.success(
            tuple(
                sorted(
                    candidates, key=lambda item: (item.output_type, item.relative_path)
                )
            )
        )

    def _catalog_artifact_for_output_type(self, output_type: str) -> Artifact:
        exact = self._artifacts_by_manifest_type.get(output_type)
        if exact is not None:
            return exact
        matches = []
        for template, artifact in self._artifacts_by_manifest_type.items():
            if "<N>" not in template:
                continue
            pattern = re.escape(template).replace(re.escape("<N>"), r"[1-9]\d*")
            if re.fullmatch(pattern, output_type):
                matches.append(artifact)
        if len(matches) != 1:
            raise ValueError("manifest output type has no unique catalog mapping")
        return matches[0]

    def qc_source_output_types(self) -> tuple[str, ...]:
        """Return exact persisted artifact types accepted by the QC parser."""
        from encode_pipeline.adapters.encode_qc import QC_SOURCE_OUTPUT_TYPES

        return QC_SOURCE_OUTPUT_TYPES

    def extract_qc_metrics(
        self,
        inputs: WorkflowInputs,
        sources: tuple[QcSourceDocument, ...],
    ) -> Result[tuple[ExtractedQcMetricCandidate, ...]]:
        """Map platform-vetted summary bytes to neutral numeric metrics."""
        if not isinstance(inputs, WorkflowInputs):
            return _qc_summary_failure()
        try:
            from encode_pipeline.adapters.encode_qc import parse_encode_qc_sources

            return Result.success(parse_encode_qc_sources(sources))
        except (TypeError, UnicodeError, ValueError):
            return _qc_summary_failure()


_INPUT_BUNDLE_MESSAGES = {
    "ENCODE_INPUT_BUNDLE_INVALID": ("The ENCODE input Bundle artifacts are invalid."),
    "ENCODE_INPUT_BUNDLE_WORKFLOW_UNSUPPORTED": (
        "The input Bundle targets a different workflow contract."
    ),
    "ENCODE_INPUT_BUNDLE_RENDER_UNSUPPORTED": (
        "The input Bundle render contract is not supported."
    ),
    "ENCODE_INPUT_BUNDLE_PATH_UNSAFE": (
        "The input Bundle contains a non-portable workflow path."
    ),
    "ENCODE_INPUT_BUNDLE_REFERENCE_UNVERIFIED": (
        "A workflow data path lacks a verified Bundle file binding."
    ),
}


class _EncodeInputBundleError(ValueError):
    def __init__(self, code: str) -> None:
        super().__init__(code)
        self.code = code


class _InputBundleConfigLoader(yaml.SafeLoader):
    """Bounded loader for the external, digest-verified render artifact."""

    def __init__(self, stream: str) -> None:
        super().__init__(stream)
        self._bundle_depth = 0
        self._bundle_nodes = 0

    def compose_node(self, parent, index):
        if self.check_event(yaml.AliasEvent):
            raise yaml.YAMLError("input Bundle YAML aliases are not supported")
        self._bundle_depth += 1
        self._bundle_nodes += 1
        if (
            self._bundle_depth > _MAX_INPUT_BUNDLE_YAML_DEPTH
            or self._bundle_nodes > _MAX_INPUT_BUNDLE_YAML_NODES
        ):
            raise yaml.YAMLError("input Bundle YAML exceeds structural limits")
        try:
            return super().compose_node(parent, index)
        finally:
            self._bundle_depth -= 1

    def construct_mapping(self, node, deep=False):
        self.flatten_mapping(node)
        keys: set[str] = set()
        for key_node, _value_node in node.value:
            key = self.construct_object(key_node, deep=deep)
            if not isinstance(key, str) or key in keys:
                raise yaml.YAMLError(
                    "input Bundle YAML mapping keys must be unique strings"
                )
            keys.add(key)
        return super().construct_mapping(node, deep=deep)


def _map_input_bundle(bundle: WorkflowInputBundle) -> InputBundleMapping:
    config = _decode_input_bundle_config(bundle)
    sample_rows = _decode_input_bundle_samples(bundle)
    required_files: set[str] = set()
    required_file_sets: dict[str, InputBundleFileSetAlternatives] = {}
    consumed_fastqs: Counter[str] = Counter()

    for row in sample_rows:
        role = row.get("role", "")
        row["fastq_1"] = _map_verified_input_file(
            bundle,
            row.get("fastq_1", ""),
            role=role,
            read_number=1,
            required_files=required_files,
            consumed_fastqs=consumed_fastqs,
        )
        fastq_2 = row.get("fastq_2", "")
        if fastq_2:
            row["fastq_2"] = _map_verified_input_file(
                bundle,
                fastq_2,
                role=role,
                read_number=2,
                required_files=required_files,
                consumed_fastqs=consumed_fastqs,
            )
        bowtie2_index = row.get("bowtie2_index", "")
        mapped_index, index_file_sets = _map_bowtie2_index(
            bundle,
            bowtie2_index,
        )
        row["bowtie2_index"] = mapped_index
        index_prefix = _input_bundle_relative_path(bowtie2_index)
        existing = required_file_sets.setdefault(index_prefix, index_file_sets)
        if existing != index_file_sets:
            raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")
        control_bam = row.get("control_bam", "")
        if control_bam:
            row["control_bam"] = _map_project_file(
                bundle,
                control_bam,
                required_files=required_files,
            )
        if row.get("genome") != bundle.genome:
            raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")

    bundle_fastqs = Counter(
        item.relative_path
        for item in bundle.files
        if item.file_format in {"fastq", "fq"}
    )
    if consumed_fastqs != bundle_fastqs:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_REFERENCE_UNVERIFIED")

    genome_resources = config.get("genome_resources")
    if isinstance(genome_resources, Mapping):
        for resource in genome_resources.values():
            if not isinstance(resource, dict):
                continue
            for field in ("chrom_sizes", "blacklist", "gtf", "reference_fasta"):
                value = resource.get(field)
                if value:
                    resource[field] = _map_project_file(
                        bundle,
                        value,
                        required_files=required_files,
                    )

    return InputBundleMapping(
        inputs=WorkflowInputs(
            config=config,
            samples=sample_rows,
            options={"strict_inputs": True},
        ),
        required_project_files=tuple(sorted(required_files)),
        required_project_file_sets=tuple(
            required_file_sets[prefix] for prefix in sorted(required_file_sets)
        ),
    )


def _decode_input_bundle_config(bundle: WorkflowInputBundle) -> dict[str, Any]:
    try:
        content = bundle.artifact("workflow_config").content.decode("utf-8")
        value = yaml.load(content, Loader=_InputBundleConfigLoader)
    except (KeyError, UnicodeError, yaml.YAMLError) as error:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID") from error
    if not isinstance(value, dict) or not _is_json_safe(value):
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")
    if value.get("samples") != "./samples.encode.tsv":
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")
    if value.get("outdir") != "results":
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")
    config = deepcopy(value)
    config.pop("samples")
    config.pop("outdir")
    return config


def _decode_input_bundle_samples(
    bundle: WorkflowInputBundle,
) -> list[dict[str, str]]:
    try:
        content = bundle.artifact("sample_sheet").content.decode("utf-8")
        reader = csv.DictReader(io.StringIO(content, newline=""), delimiter="\t")
        if tuple(reader.fieldnames or ()) != _WORKSPACE_SAMPLE_COLUMNS:
            raise ValueError("unexpected sample columns")
        if len(reader.fieldnames or ()) > MAX_SAMPLE_COLUMNS or any(
            len(name) > MAX_SAMPLE_COLUMN_NAME_LENGTH
            for name in (reader.fieldnames or ())
        ):
            raise ValueError("sample columns exceed platform limits")
        rows: list[dict[str, str]] = []
        for row in reader:
            if len(rows) >= MAX_SAMPLE_ROWS or None in row:
                raise ValueError("sample rows exceed platform limits")
            normalized: dict[str, str] = {}
            for key, value in row.items():
                if value is None or len(value) > MAX_SAMPLE_CELL_LENGTH:
                    raise ValueError("sample cell exceeds platform limits")
                if any(character in value for character in ("\x00", "\t", "\n", "\r")):
                    raise ValueError("sample cell contains a control character")
                normalized[key] = value
            rows.append(normalized)
    except (KeyError, UnicodeError, csv.Error, ValueError) as error:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID") from error
    if not rows:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_INVALID")
    return rows


def _map_verified_input_file(
    bundle: WorkflowInputBundle,
    value: object,
    *,
    role: str,
    read_number: int,
    required_files: set[str],
    consumed_fastqs: Counter[str],
) -> str:
    relative_path = _input_bundle_relative_path(value)
    try:
        binding = bundle.file_for_path(relative_path)
    except (ValueError, KeyError) as error:
        raise _EncodeInputBundleError(
            "ENCODE_INPUT_BUNDLE_REFERENCE_UNVERIFIED"
        ) from error
    if (
        binding is None
        or binding.file_format not in {"fastq", "fq"}
        or binding.role != role
        or binding.read_number != read_number
    ):
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_REFERENCE_UNVERIFIED")
    required_files.add(relative_path)
    consumed_fastqs[relative_path] += 1
    return str(bundle.project_path(relative_path))


def _map_project_file(
    bundle: WorkflowInputBundle,
    value: object,
    *,
    required_files: set[str],
) -> str:
    relative_path = _input_bundle_relative_path(value)
    required_files.add(relative_path)
    return str(bundle.project_path(relative_path))


def _map_bowtie2_index(
    bundle: WorkflowInputBundle,
    value: object,
) -> tuple[str, InputBundleFileSetAlternatives]:
    from encode_pipeline.config.defaults import BT2_LARGE, BT2_STANDARD

    prefix = _input_bundle_relative_path(value)
    alternatives = tuple(
        tuple(sorted(template.format(prefix=prefix) for template in templates))
        for templates in (BT2_STANDARD, BT2_LARGE)
    )
    return (
        str(bundle.project_path(prefix)),
        InputBundleFileSetAlternatives(alternatives=alternatives),
    )


def _input_bundle_relative_path(value: object) -> str:
    if not isinstance(value, str) or not value:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_PATH_UNSAFE")
    try:
        return validate_input_bundle_relative_path(value)
    except ValueError as error:
        raise _EncodeInputBundleError("ENCODE_INPUT_BUNDLE_PATH_UNSAFE") from error


def _is_json_safe(value: object) -> bool:
    if value is None or isinstance(value, (str, bool, int)):
        return True
    if isinstance(value, float):
        return math.isfinite(value)
    if isinstance(value, list):
        return all(_is_json_safe(item) for item in value)
    if isinstance(value, Mapping):
        return all(
            isinstance(key, str) and _is_json_safe(item) for key, item in value.items()
        )
    return False


def _input_bundle_failure(code: str) -> Result[InputBundleMapping]:
    return Result.failure(
        [
            Issue(
                code=code,
                message=_INPUT_BUNDLE_MESSAGES.get(
                    code,
                    _INPUT_BUNDLE_MESSAGES["ENCODE_INPUT_BUNDLE_INVALID"],
                ),
                severity="error",
                path="bundle",
                source="adapter",
                context={},
            )
        ]
    )


def _write_inline_samples_tsv(
    path: Path,
    sample_rows: list[dict[str, str]],
) -> None:
    """Write raw external-column rows for the canonical scientific loader."""
    if not sample_rows:
        raise ValueError("inline sample rows must be non-empty")
    allowed_columns = frozenset(_WORKSPACE_SAMPLE_COLUMNS)
    for row in sample_rows:
        if not set(row).issubset(allowed_columns):
            raise ValueError("inline sample row contains an unknown column")
        for value in row.values():
            if any(character in value for character in ("\x00", "\t", "\n", "\r")):
                raise ValueError("inline sample cell contains a control character")

    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=_WORKSPACE_SAMPLE_COLUMNS,
            extrasaction="raise",
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in sample_rows:
            writer.writerow(
                {column: row.get(column, "") for column in writer.fieldnames}
            )


def _validate_inline_inputs(
    config: dict[str, Any],
    sample_rows: list[dict[str, str]],
    *,
    strict_inputs: bool,
) -> Result[dict[str, Any]]:
    """Validate inline rows through one private temporary TSV bridge."""
    try:
        with tempfile.TemporaryDirectory(
            prefix="encode-platform-inline-samples-"
        ) as temporary_root:
            samples_path = Path(temporary_root) / "samples.tsv"
            _write_inline_samples_tsv(samples_path, sample_rows)
            config["samples"] = str(samples_path)
            result = _validate_scientific_inputs(
                config,
                strict_inputs=strict_inputs,
                sanitize_errors=True,
            )
    except (OSError, ValueError, csv.Error):
        return _inline_samples_failure()

    if result.is_failure:
        return result
    validated_config = dict(result.value["config"])
    validated_config.pop("samples", None)
    return Result.success(
        {
            "config": validated_config,
            "samples": result.value["samples"],
        },
        issues=result.issues,
    )


def _validate_scientific_inputs(
    config: dict[str, Any],
    *,
    strict_inputs: bool,
    sanitize_errors: bool,
) -> Result[dict[str, Any]]:
    """Run the existing config, sample, and resource validators unchanged."""
    from encode_pipeline.config.reproducibility import idr_sample_flags_from_validated
    from encode_pipeline.config.validate import (
        ValidationError,
        validate_bowtie2_insert_bounds,
        validate_config,
        validate_execution_support,
        validate_picard_reference_resources,
        validate_tss_annotation_resources,
    )
    from encode_pipeline.samples.admission import (
        validate_reference_control_admission,
    )
    from encode_pipeline.samples.load import load_and_validate_samples
    from encode_pipeline.samples.mixed_replicates import (
        mixed_replicate_notice,
        resolve_mixed_replicate_routes,
    )

    # Platform reference-capable runs inject genome_resources before this
    # point. They may not downgrade admission via caller config.
    platform_admission = bool(config.get("genome_resources"))
    requested_reference_mode = config.get("reference_mode")
    requested_external_control_policy = config.get("external_control_policy")
    if platform_admission:
        config = dict(config)
        config["reference_mode"] = "strict"
        config["external_control_policy"] = "validate"

    try:
        validated_config = validate_config(config)
    except ValidationError as exc:
        return _scientific_validation_failure(
            exc,
            code="ENCODE_CONFIG_INVALID",
            source="config",
            path="config",
            sanitize=sanitize_errors,
        )

    try:
        validate_execution_support(validated_config)
    except ValidationError as exc:
        return _scientific_validation_failure(
            exc,
            code="ENCODE_EXECUTION_UNSUPPORTED",
            source="config",
            path="config",
            sanitize=sanitize_errors,
        )

    flags = idr_sample_flags_from_validated(validated_config)
    try:
        samples = load_and_validate_samples(
            validated_config["samples"],
            use_control=validated_config["use_control"],
            chipseq_idr_enabled=flags["chipseq_narrow"],
            mixed_replicate_config=validated_config,
            strict_inputs=strict_inputs,
            reproducibility_idr_atac_narrow=flags["atac_narrow"],
            reproducibility_idr_cuttag_narrow=flags["cuttag_narrow"],
            reproducibility_idr_chipseq_broad=flags["chipseq_broad"],
            reproducibility_idr_cuttag_broad=flags["cuttag_broad"],
        )
    except ValidationError as exc:
        return _scientific_validation_failure(
            exc,
            code="ENCODE_SAMPLES_INVALID",
            source="samples",
            path="samples",
            sanitize=sanitize_errors,
        )

    try:
        validate_bowtie2_insert_bounds(validated_config, samples)
    except ValidationError as exc:
        return _scientific_validation_failure(
            exc,
            code="ENCODE_CONFIG_INVALID",
            source="config",
            path="config",
            sanitize=sanitize_errors,
        )

    try:
        validate_picard_reference_resources(validated_config, samples)
        validate_tss_annotation_resources(validated_config, samples)
        # reference_mode stays lenient unless the caller or platform asks
        # for strict admission. External control_bam is rejected on every
        # run, including a bare bundle without genome_resources.
        validate_reference_control_admission(
            samples,
            validated_config,
            reference_mode=validated_config["reference_mode"],
            external_control_policy=validated_config["external_control_policy"],
            error_cls=ValidationError,
        )
    except ValidationError as exc:
        admission_failure = platform_admission or "control_bam" in str(exc)
        return _scientific_validation_failure(
            exc,
            code="ENCODE_REFERENCE_ADMISSION_INVALID"
            if admission_failure
            else "ENCODE_RESOURCES_INVALID",
            source="samples" if admission_failure else "config",
            path="samples" if admission_failure else "config.genome_resources",
            sanitize=sanitize_errors,
        )

    issues: list[Issue] = []
    routes = resolve_mixed_replicate_routes(samples, validated_config, flags)
    if routes:
        issues.append(
            Issue(
                code="ENCODE_MIXED_REPLICATE_METHODS",
                message=(
                    "Per-group MACS3 reproducibility is active. The run record lists the method and "
                    "biological replicate count for each routed experiment."
                    if sanitize_errors
                    else mixed_replicate_notice(routes)
                ),
                severity="warning",
                source="samples",
                path="samples",
            )
        )
    if not validated_config["use_control"] and any(
        sample.get("role") == "control"
        or sample.get("control_sample")
        or sample.get("control_bam")
        for sample in samples
    ):
        issues.append(
            Issue(
                code="ENCODE_SAMPLE_WARNING",
                message=(
                    "use_control=False: control rows and "
                    "control_sample/control_bam references in the sample sheet "
                    "will be ignored."
                ),
                severity="warning",
                source="samples",
                path="samples",
            )
        )
    if platform_admission and (
        requested_reference_mode not in (None, "strict")
        or requested_external_control_policy not in (None, "validate")
    ):
        issues.append(
            Issue(
                code="ENCODE_PLATFORM_ADMISSION_ENFORCED",
                message=(
                    "Platform admission enforces reference_mode=strict and "
                    "external_control_policy=validate."
                ),
                severity="warning",
                source="adapter",
                path="config",
            )
        )
    return Result.success(
        {"config": validated_config, "samples": samples}, issues=issues
    )


def _scientific_validation_failure(
    exc: Exception,
    *,
    code: str,
    source: str,
    path: str,
    sanitize: bool,
) -> Result[dict[str, Any]]:
    issue = _issue_from_exception(exc, code=code, source=source, path=path)
    return Result.failure([_sanitize_issue(issue) if sanitize else issue])


def _inline_samples_failure() -> Result[dict[str, Any]]:
    return Result.failure(
        [
            _sanitize_issue(
                Issue(
                    code="ENCODE_SAMPLES_INVALID",
                    message="Sample sheet is invalid.",
                    source="samples",
                    path="samples",
                )
            )
        ]
    )


def _validate_options(options: dict[str, object]) -> Issue | None:
    unsupported = sorted(
        str(key) for key in options if key not in {"strict_inputs", "cores"}
    )
    if unsupported:
        return Issue(
            code="ENCODE_OPTIONS_INVALID",
            message="Unsupported adapter options were provided.",
            source="adapter",
            path="options",
            context={"unsupported_options": unsupported},
        )

    if "strict_inputs" in options and not isinstance(options["strict_inputs"], bool):
        return Issue(
            code="ENCODE_OPTIONS_INVALID",
            message="strict_inputs must be a boolean",
            source="adapter",
            path="options.strict_inputs",
        )
    if "cores" in options:
        cores = options["cores"]
        if type(cores) is not int or not 1 <= cores <= MAX_CORES:
            return Issue(
                code="ENCODE_OPTIONS_INVALID",
                message=f"cores must be an integer between 1 and {MAX_CORES}",
                source="adapter",
                path="options.cores",
            )
    return None


_ARTIFACT_RUNTIME_METADATA_KEYS = (
    "blacklist_mode",
    "organelle_mode",
    "duplicate_backend",
    "duplicate_analysis",
    "control_mode",
    "reference_mode",
    "external_control_policy",
)


def _artifact_runtime_metadata(config: Mapping[str, object]) -> dict[str, object]:
    metadata: dict[str, object] = {}
    for key in _ARTIFACT_RUNTIME_METADATA_KEYS:
        value = config.get(key)
        if isinstance(value, str) and value:
            metadata[key] = value
    blacklist_mode = config.get("blacklist_mode")
    metadata["analysis_branch"] = (
        "analysis_filtered" if blacklist_mode == "analysis" else "raw"
    )
    return metadata


def _effective_bamcoverage_normalization(config: Mapping[str, object]) -> str:
    tools = config.get("tool_parameters")
    if isinstance(tools, Mapping):
        bamcoverage = tools.get("bamcoverage")
        if isinstance(bamcoverage, Mapping):
            value = bamcoverage.get("normalize_using")
            if isinstance(value, str) and value:
                return value
    return "CPM"


_RAW_ONLY_ARTIFACT_IDS = {"final_bam", "final_bai"}
_BAMCOVERAGE_NORMALIZED_ARTIFACT_IDS = {
    "cpm_bigwig",
    "analysis_filtered_cpm_bigwig",
    "mnase_dyad_bigwig",
    "mnase_mono_bigwig",
    "pooled_mnase_dyad_bigwig",
    "pooled_mnase_mono_bigwig",
}
_READ_COVERAGE_ARTIFACT_IDS = {
    "cpm_bigwig",
    "analysis_filtered_cpm_bigwig",
    "mnase_mono_bigwig",
    "pooled_mnase_mono_bigwig",
}


def _artifact_branch(
    artifact: Artifact,
    relative_path: str,
    workspace_path: Path,
    raw_outdir: Path,
    analysis_outdir: Path,
) -> str:
    artifact_id = str(getattr(artifact, "id", ""))
    if artifact_id in _RAW_ONLY_ARTIFACT_IDS or analysis_outdir == raw_outdir:
        return "raw"
    try:
        relative_root = analysis_outdir.relative_to(workspace_path).as_posix()
    except ValueError:
        return "raw"
    return (
        "analysis_filtered" if relative_path.startswith(relative_root + "/") else "raw"
    )


def _artifact_candidate_metadata(
    artifact: Artifact,
    row: Mapping[str, object],
    runtime_metadata: Mapping[str, object] | None = None,
    *,
    analysis_branch: str | None = None,
    normalization: str | None = None,
) -> dict[str, object]:
    metadata: dict[str, object] = {
        "catalog_id": artifact.id,
        "scope": artifact.scope,
        "level": artifact.level,
    }
    for key in (
        "sample_id",
        "experiment_id",
        "assay",
        "target",
        "genome",
        "method",
        "qc_flag",
    ):
        value = row.get(key)
        if isinstance(value, str) and value:
            metadata[key] = value
    if runtime_metadata:
        for key, value in runtime_metadata.items():
            if isinstance(value, str) and value:
                metadata[key] = value
    if analysis_branch:
        metadata["analysis_branch"] = analysis_branch
    genome = row.get("genome")
    if isinstance(genome, str) and genome:
        metadata["reference_assembly"] = genome
    artifact_id = str(getattr(artifact, "id", ""))
    if "fragment" in artifact_id:
        metadata["coverage_unit"] = "fragment"
        metadata["normalization"] = "CPM"
    elif artifact_id in _READ_COVERAGE_ARTIFACT_IDS:
        metadata["coverage_unit"] = "read"
    if (
        normalization
        and artifact_id in _BAMCOVERAGE_NORMALIZED_ARTIFACT_IDS
        and "fragment" not in artifact_id
    ):
        metadata["normalization"] = normalization
    return metadata


def _artifact_mime_type(relative_path: str) -> str:
    lowered = relative_path.lower()
    if lowered.endswith(".tsv"):
        return "text/tab-separated-values"
    if lowered.endswith(".json"):
        return "application/json"
    if lowered.endswith(".html"):
        return "text/html"
    if lowered.endswith((".bed", ".bedgraph", ".narrowpeak", ".broadpeak")):
        return "text/plain"
    return "application/octet-stream"


def _artifact_extraction_failure(code: str) -> Result[Any]:
    return Result.failure(
        [
            Issue(
                code=code,
                message="Workflow artifacts could not be discovered.",
                severity="error",
                path="artifacts",
                source="adapter",
            )
        ]
    )


def _qc_summary_failure() -> Result[Any]:
    return Result.failure(
        [
            Issue(
                code="ENCODE_QC_SUMMARY_INVALID",
                message="Workflow QC summaries could not be interpreted.",
                severity="error",
                path="qc_metrics",
                source="adapter",
            )
        ]
    )


def _issue_from_exception(
    exc: Exception,
    *,
    code: str,
    source: str,
    path: str,
) -> Issue:
    return Issue.from_exception(
        exc,
        code=code,
        source=source,
        path=path,
    )


def _unsupported_method(method: str) -> Result[Any]:
    return Result.failure(
        [
            Issue(
                code="ENCODE_ADAPTER_UNSUPPORTED",
                message=f"{method} is not supported by the current adapter.",
                source="adapter",
                path=method,
                context={"method": method},
            )
        ]
    )


def configure_encode_execution(
    registry: WorkflowRegistry,
    *,
    project_root: Path | None = None,
    snakemake_executable: Path | None = None,
    conda_prefix: Path | None = None,
) -> None:
    """Bind operator coordinates at composition without replacing registry instances."""
    if not isinstance(registry, WorkflowRegistry):
        raise ValueError("registry must be a WorkflowRegistry")
    binding = EncodeExecutionBinding(
        project_root=project_root,
        snakemake_executable=snakemake_executable,
        conda_prefix=conda_prefix,
    )
    for metadata in registry.list_metadata():
        adapter = registry.get(metadata.workflow_id)
        if registry.trusts_command_adapter(adapter) and isinstance(
            adapter, EncodeStyleWorkflowAdapter
        ):
            adapter._execution_binding = binding
