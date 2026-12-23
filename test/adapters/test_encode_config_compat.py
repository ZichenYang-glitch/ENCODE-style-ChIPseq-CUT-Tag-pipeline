"""Check the legacy platform's rendering without coupling native tests to it."""

import yaml

from encode_pipeline.adapters.encode import (
    EncodeStyleWorkflowAdapter,
    _prepare_workspace_config,
    _render_config_yaml,
)
from encode_pipeline.adapters.encode_authoring import (
    SCHEMA_VERSION,
    build_encode_authoring_schema,
)
from encode_pipeline.config.validate import validate_config
from encode_pipeline.platform.adapters import WorkflowInputs


SAMPLES_HEADER = (
    "sample\tfastq_1\tfastq_2\tlayout\tassay\ttarget\tpeak_mode\tgenome\t"
    "bowtie2_index\n"
)
SAMPLES_ROW = "S1\tR1.fq\tR2.fq\tPE\tchipseq\tT\tnarrow\ths\tidx\n"


def _workspace_round_trip(tmp_path, **overrides):
    samples = tmp_path / "samples.tsv"
    samples.write_text(SAMPLES_HEADER + SAMPLES_ROW, encoding="utf-8")
    validated = validate_config({"samples": str(samples), "use_control": False, **overrides})
    workspace_config = _prepare_workspace_config(validated)
    rendered = yaml.safe_load(_render_config_yaml(workspace_config))
    # Resolve the workspace-relative samples path before re-validating.
    rendered["samples"] = validated["samples"]
    return validated, validate_config(rendered)


def test_workspace_round_trip_preserves_idr_parameters(tmp_path):
    validated, revalidated = _workspace_round_trip(
        tmp_path,
        chipseq_idr=False,
        idr={"threshold": 0.2, "rank": "signal.value", "seed": 123},
        reproducibility={"enabled": True, "idr": {"chipseq_narrow": True}},
    )
    assert revalidated["chipseq_idr"] is True
    assert revalidated["idr"] == validated["idr"]


def test_workspace_render_roundtrip_is_idempotent(tmp_path):
    validated, revalidated = _workspace_round_trip(tmp_path, config_schema_version="2.0.0")

    keys = (
        "config_schema_version",
        "blacklist_mode",
        "duplicate_analysis",
        "organelle_mode",
        "control_mode",
        "duplicate_backend",
        "reference_mode",
        "external_control_policy",
        "fragment_cpm",
        "tss_fragment_profile",
    )
    assert "analysis_profile" not in revalidated
    assert "remove_dup" not in revalidated
    for key in keys:
        assert revalidated[key] == validated[key], key
    assert revalidated["qc"]["blacklist_filter"] is validated["qc"]["blacklist_filter"]


def test_workspace_round_trip_preserves_analysis_mode(tmp_path):
    blacklist = tmp_path / "blacklist.bed"
    blacklist.write_text("chr1\t0\t10\n", encoding="utf-8")
    resources = {
        "hs": {
            "effective_genome_size": "hs",
            "blacklist": str(blacklist),
        }
    }
    validated, revalidated = _workspace_round_trip(
        tmp_path,
        blacklist_mode="analysis",
        genome_resources=resources,
    )
    assert revalidated["blacklist_mode"] == "analysis"
    assert revalidated["qc"]["blacklist_filter"] is False


def test_authoring_schema_exposes_the_single_path():
    schema = build_encode_authoring_schema()
    assert schema.schema_version == SCHEMA_VERSION
    properties = schema.config_schema["properties"]

    for key in (
        "config_schema_version",
        "blacklist_mode",
        "organelle_mode",
        "duplicate_backend",
        "duplicate_analysis",
        "control_mode",
        "reference_mode",
        "external_control_policy",
        "fragment_cpm",
        "tss_fragment_profile",
    ):
        assert key in properties
    assert "analysis_profile" not in properties
    assert "remove_dup" not in properties

    assert properties["config_schema_version"]["default"] == "1.0.0"
    assert properties["blacklist_mode"]["default"] == "analysis"
    assert properties["organelle_mode"]["default"] == "auto"
    assert properties["duplicate_backend"]["default"] == "picard"
    assert properties["duplicate_backend"]["enum"] == ["picard"]
    assert properties["duplicate_analysis"]["default"] == "auto"
    assert properties["control_mode"]["default"] == "matched"
    assert properties["control_mode"]["enum"] == ["matched"]
    assert properties["fragment_cpm"]["default"] == "auto"
    assert "blacklist_filter" not in properties["qc"]["properties"]


def test_bowtie2_max_insert_workspace_materialization_roundtrip_is_stable(tmp_path):
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        SAMPLES_HEADER
        + "S1\t/abs/S1_1.fq.gz\t/abs/S1_2.fq.gz\tPE\tcuttag\tH3K27ac\tnarrow\ths\t/abs/bt2/GRCh38\n",
        encoding="utf-8",
    )
    adapter = EncodeStyleWorkflowAdapter()
    plan = adapter.plan_workspace(
        WorkflowInputs(
            config={
                "samples": str(samples_tsv),
                "threads": 1,
                "blacklist_mode": "off",
                "genome_resources": {"hs": {"effective_genome_size": "hs"}},
                "tool_parameters": {
                    "bowtie2": {
                        "extra_args": '--rg "SM:$RUN_SAMPLE" -X 950',
                    }
                },
            },
            samples=str(samples_tsv),
        ),
        tmp_path / "workspace",
    )
    assert plan.is_success
    files = dict(plan.value.files)
    rendered_cfg = yaml.safe_load(files["config/config.yaml"])
    assert rendered_cfg["tool_parameters"]["bowtie2"]["max_insert"] == 950
    assert (
        rendered_cfg["tool_parameters"]["bowtie2"]["extra_args"]
        == '--rg "SM:$RUN_SAMPLE"'
    )
    rendered_cfg["samples"] = str(samples_tsv)
    revalidated = validate_config(rendered_cfg)
    assert (
        revalidated["tool_parameters"]["bowtie2"]
        == rendered_cfg["tool_parameters"]["bowtie2"]
    )
