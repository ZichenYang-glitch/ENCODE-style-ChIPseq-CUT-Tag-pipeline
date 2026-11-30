"""Versioned authoring contract for the ENCODE-style workflow adapter."""

from __future__ import annotations

from copy import deepcopy

from encode_pipeline.platform.adapters import (
    JSON_SCHEMA_DIALECT,
    MAX_SAMPLE_CELL_LENGTH,
    MAX_SAMPLE_COLUMNS,
    MAX_SAMPLE_ROWS,
    WorkflowAuthoringModes,
    WorkflowInputLimits,
    WorkflowInputModes,
    WorkflowSchema,
    WorkflowSchemaCoverage,
)


SCHEMA_VERSION = "3.2.0"
MAX_CORES = 1024
_SCHEMA_ID_ROOT = (
    "https://encode-pipeline.org/schemas/encode-style-chipseq-cuttag-atac-mnase"
)


def build_encode_authoring_schema() -> WorkflowSchema:
    """Return a fresh versioned authoring contract for the ENCODE adapter."""
    return WorkflowSchema(
        schema_version=SCHEMA_VERSION,
        schema_dialect=JSON_SCHEMA_DIALECT,
        coverage=WorkflowSchemaCoverage(
            config="partial",
            samples="complete",
            options="complete",
        ),
        authoring_modes=WorkflowAuthoringModes(
            config=("schema_form", "yaml"),
            samples=("tsv_upload", "inline_table"),
            options=("schema_form",),
        ),
        input_modes=WorkflowInputModes(
            config=("object",),
            samples=("inline_rows", "server_path"),
            options=("object",),
        ),
        limits=WorkflowInputLimits(),
        config_schema=_config_schema(),
        sample_schema=_sample_schema(),
        option_schema=_option_schema(),
    )


def _document_id(surface: str) -> str:
    return f"{_SCHEMA_ID_ROOT}/{surface}/{SCHEMA_VERSION}"


def _boolean_or_string_schema(*, default: bool) -> dict[str, object]:
    return {
        "oneOf": [
            {"type": "boolean"},
            {"type": "string", "enum": ["true", "false"]},
        ],
        "default": default,
    }


def _semantic_switch_schema(
    *,
    title: str,
    description: str,
    default: bool,
) -> dict[str, object]:
    return {
        "type": "object",
        "title": title,
        "description": description,
        "default": {"enabled": default},
        "properties": {
            "enabled": {
                "type": "boolean",
                "title": f"{title} enabled",
                "default": default,
            }
        },
        "required": ["enabled"],
        "additionalProperties": False,
    }


def _config_schema() -> dict[str, object]:
    qc_properties = {
        key: _boolean_or_string_schema(default=default)
        for key, default in (
            # Canonical blacklist filtering defaults to analysis; the legacy
            # qc.blacklist_filter alias is accepted by the backend but is not
            # injected by the authoring form.
            ("frip", True),
            ("library_complexity", True),
            ("nrf_pbc", True),
            ("signal_tracks", True),
            ("summary", True),
            ("cuttag_fragment_size", True),
            ("cross_correlation", False),
            ("preseq_complexity", False),
            ("picard_metrics", False),
            ("tss_enrichment", False),
        )
    }
    qc_properties["cross_correlation_target_type"] = {
        "type": "string",
        "enum": ["auto", "tf", "histone"],
        "default": "auto",
        "description": "Run-wide ChIP target override; non-ChIP remains diagnostic.",
    }
    schema: dict[str, object] = {
        "$schema": JSON_SCHEMA_DIALECT,
        "$id": _document_id("config"),
        "title": "ENCODE-style workflow configuration",
        "description": (
            "A partial form contract covering the deterministic local profile. "
            "Advanced YAML keys remain backend-authoritative. Samples are "
            "submitted through the sibling samples input."
        ),
        "type": "object",
        "properties": {
            "outdir": {
                "type": "string",
                "const": "results",
                "default": "results",
                "description": "Platform-owned run output directory.",
            },
            "threads": {"type": "integer", "minimum": 1, "default": 8},
            "mapq": {"type": "integer", "minimum": 0, "default": 30},
            "binsize": {"type": "integer", "minimum": 1, "default": 10},
            "config_schema_version": {
                "type": "string",
                "enum": ["1.0.0", "2.0.0"],
                "default": "1.0.0",
                "description": (
                    "Canonical config compatibility version. An omitted "
                    "version resolves to 1.0.0 and uses the same analysis path."
                ),
            },
            "blacklist_mode": {
                "type": "string",
                "enum": ["off", "copies", "analysis"],
                "default": "analysis",
                "description": (
                    "off=raw; copies=QC copies; analysis=filtered analysis branch."
                ),
            },
            "organelle_mode": {
                "type": "string",
                "enum": ["auto", "exclude", "report", "keep"],
                "default": "auto",
            },
            "duplicate_backend": {
                "type": "string",
                "enum": ["picard"],
                "default": "picard",
                "description": (
                    "Picard MarkDuplicates is the only duplicate marker. "
                    "It marks duplicates and writes metrics."
                ),
            },
            "duplicate_analysis": {
                "type": "string",
                "enum": ["auto", "exclude", "retain"],
                "default": "auto",
            },
            "control_mode": {
                "type": "string",
                "enum": ["matched"],
                "default": "matched",
                "description": (
                    "FASTQ controls are matched per biological replicate. "
                    "Experiment-level pooling is a separate output."
                ),
            },
            "reference_mode": {
                "type": "string",
                "enum": ["legacy", "strict"],
                "default": "legacy",
            },
            "external_control_policy": {
                "type": "string",
                "enum": ["warn", "validate"],
                "default": "warn",
            },
            "fragment_cpm": {
                "type": "string",
                "enum": ["off", "auto", "on"],
                "default": "auto",
                "description": (
                    "Additive fragment-level CPM track. auto emits it for "
                    "ATAC-seq, MNase-seq, and known histone CUT&Tag. "
                    "ChIP-seq stays read-level. off disables the extra track."
                ),
            },
            "tss_fragment_profile": {
                "type": "boolean",
                "default": False,
                "description": (
                    "Opt-in fragment-occupancy TSS profile; requires "
                    "fragment_cpm != off and a GTF."
                ),
            },
            "trim": _boolean_or_string_schema(default=True),
            "extend_reads": {
                "oneOf": [
                    {"type": "string", "enum": ["auto", "yes", "no"]},
                    {"type": "string", "pattern": "^[1-9][0-9]*$"},
                ],
                "default": "auto",
            },
            "use_control": {
                "oneOf": [
                    {"type": "boolean"},
                    {
                        "type": "string",
                        "enum": ["true", "false", "yes", "no", "1", "0"],
                    },
                ],
                "default": False,
            },
            "multiqc": _boolean_or_string_schema(default=True),
            "replicate_analysis": _semantic_switch_schema(
                title="Replicate analysis",
                description=(
                    "Enable replicate-aware pooled outputs for experiments with "
                    "biological replicates."
                ),
                default=True,
            ),
            "chipseq_idr": _semantic_switch_schema(
                title="ChIP-seq IDR",
                description=(
                    "Enable narrow-peak ChIP-seq IDR for eligible experiments "
                    "with exactly two biological replicates."
                ),
                default=False,
            ),
            "reproducibility": {
                "type": "object",
                "properties": {
                    "enabled": _boolean_or_string_schema(default=False),
                    "mixed_replicate_policy": {
                        "type": "string",
                        "enum": ["strict", "per_group_fallback"],
                        "description": (
                            "In a fresh run, opt into two-replicate IDR and "
                            "three-replicate consensus for enabled narrow-peak methods."
                        ),
                    },
                    "consensus": {
                        "type": "object",
                        "properties": {
                            "enabled": _boolean_or_string_schema(default=True),
                            "min_replicates": {
                                "oneOf": [
                                    {"type": "integer", "minimum": 2},
                                    {
                                        "type": "string",
                                        # Historical strict configs use int(text). The
                                        # mixed policy checks its narrower quorum on validation.
                                        "pattern": r"^\s*\+?(?:0_?)*(?:[2-9]|[1-9](?:_?[0-9])+)\s*$",
                                    },
                                ],
                            },
                        },
                        "additionalProperties": True,
                    },
                    "idr": {
                        "type": "object",
                        "properties": {
                            mode: _boolean_or_string_schema(default=False)
                            for mode in ("atac_narrow", "cuttag_narrow")
                        },
                        "additionalProperties": True,
                    },
                },
                "additionalProperties": True,
            },
            "qc": {
                "type": "object",
                "default": {},
                "properties": qc_properties,
                "additionalProperties": True,
            },
        },
        "additionalProperties": True,
    }
    return deepcopy(schema)


def _sample_schema() -> dict[str, object]:
    text = {"type": "string", "maxLength": MAX_SAMPLE_CELL_LENGTH}
    required_text = {
        "type": "string",
        "minLength": 1,
        "maxLength": MAX_SAMPLE_CELL_LENGTH,
    }
    optional_positive_integer = {
        "type": "string",
        "pattern": "^(?:|[1-9][0-9]*)$",
        "maxLength": MAX_SAMPLE_CELL_LENGTH,
    }
    properties: dict[str, object] = {
        "sample": {
            **required_text,
            "pattern": "^[A-Za-z0-9_.-]+$",
            "description": "Unique sample identifier.",
        },
        "fastq_1": {**required_text, "description": "Absolute R1 FASTQ path."},
        "fastq_2": {**text, "description": "Absolute R2 FASTQ path for PE data."},
        "layout": {"type": "string", "enum": ["PE", "SE"]},
        "assay": {
            "type": "string",
            "enum": ["chipseq", "cuttag", "atac", "mnase"],
        },
        "target": deepcopy(required_text),
        "peak_mode": {
            "type": "string",
            "enum": ["narrow", "broad", "nucleosome"],
        },
        "control_bam": deepcopy(text),
        "role": {
            "type": "string",
            "enum": ["", "treatment", "control"],
            "default": "treatment",
        },
        "control_sample": deepcopy(text),
        "experiment": deepcopy(text),
        "condition": deepcopy(text),
        "replicate": deepcopy(optional_positive_integer),
        "biological_replicate": deepcopy(optional_positive_integer),
        "technical_replicate": deepcopy(optional_positive_integer),
    }
    return {
        "$schema": JSON_SCHEMA_DIALECT,
        "$id": _document_id("samples"),
        "title": "ENCODE-style sample rows",
        "description": (
            "Canonical authoring rows covering every external sample column. "
            "The scientific validator remains authoritative for compatible "
            "legacy spellings."
        ),
        "type": "array",
        "minItems": 1,
        "maxItems": MAX_SAMPLE_ROWS,
        "items": {
            "type": "object",
            "minProperties": 1,
            "maxProperties": MAX_SAMPLE_COLUMNS,
            "required": [
                "sample",
                "fastq_1",
                "layout",
                "assay",
                "target",
                "peak_mode",
            ],
            "properties": properties,
            "additionalProperties": False,
        },
    }


def _option_schema() -> dict[str, object]:
    return {
        "$schema": JSON_SCHEMA_DIALECT,
        "$id": _document_id("options"),
        "title": "ENCODE-style adapter options",
        "type": "object",
        "properties": {
            "strict_inputs": {
                "type": "boolean",
                "default": False,
                "description": "Validate FASTQ and Bowtie2 index file existence.",
            },
            "cores": {
                "type": "integer",
                "minimum": 1,
                "maximum": MAX_CORES,
                "default": 1,
                "description": "Maximum CPU cores available to this workflow run.",
            },
        },
        "additionalProperties": False,
    }
