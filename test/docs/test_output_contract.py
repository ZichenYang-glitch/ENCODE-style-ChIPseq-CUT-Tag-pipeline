"""Executable drift checks for the documented output contract."""

import re
from pathlib import Path

from encode_pipeline.artifacts import artifacts_by_id, load_catalog


REPO_ROOT = Path(__file__).resolve().parents[2]
INVENTORY_PATH = REPO_ROOT / "src" / "encode_pipeline" / "artifacts" / "artifact-inventory.yaml"
OUTPUT_CONTRACT_PATH = REPO_ROOT / "docs" / "output-contract.md"


def _parse_current_output_rows(text):
    start = text.find("## Current Output Types")
    end = text.find("## Manifest Field Schema")
    if start == -1 or end == -1 or end <= start:
        return {}, []

    rows = {}
    duplicates = []
    pattern = re.compile(r"\|\s*`([^`]+)`\s*\|[^|]*\|[^|]*\|\s*`([^`]+)`\s*\|")
    # Tables under #### subheadings inherit the scope of the ### section.
    for section in re.split(r"(?m)^### ", text[start:end]):
        heading, _, body = section.partition("\n")
        for artifact_id, path in pattern.findall(body):
            if artifact_id in rows:
                duplicates.append(artifact_id)
            rows[artifact_id] = (heading, path)
    return rows, duplicates


def _parse_current_output_producers(text):
    start = text.find("## Current Output Types")
    end = text.find("## Manifest Field Schema")
    if start == -1 or end == -1 or end <= start:
        return {}

    pattern = re.compile(
        r"\|\s*`([^`]+)`\s*\|\s*([^|]+?)\s*\|\s*([^|]+?)\s*\|\s*`[^`]+`\s*\|"
    )
    return {
        artifact_id: {"tool": tool.strip(), "rule": rule.strip()}
        for artifact_id, tool, rule in pattern.findall(text[start:end])
    }


def _normalize_documented_path(path):
    return path.replace("<exp>", "<experiment>")


def test_output_contract_keeps_parseable_section_boundaries():
    text = OUTPUT_CONTRACT_PATH.read_text(encoding="utf-8")

    assert "## Current Output Types" in text
    assert "## Manifest Field Schema" in text
    assert text.index("## Current Output Types") < text.index(
        "## Manifest Field Schema"
    )


def test_output_contract_distinguishes_inventory_and_manifest_columns():
    text = OUTPUT_CONTRACT_PATH.read_text(encoding="utf-8")
    headers = re.findall(r"^\|\s*([^|]+?)\s*\|\s*(?:method|Gated by)\s*\|", text, re.M)
    assert set(headers) == {"Inventory ID"}
    assert re.search(r"^\|\s*`output_type`\s*\|.*`manifest_output_type`", text, re.M)


def test_manifest_lookup_examples_match_artifact_inventory():
    text = OUTPUT_CONTRACT_PATH.read_text(encoding="utf-8")
    guide = " ".join(text.partition("## Current Output Types")[0].split())
    inventory = artifacts_by_id(load_catalog(str(INVENTORY_PATH)))
    assert inventory["frip"].config_gate in guide.replace("`", "")

    examples = re.findall(r"`(\w+)` → `([^`]+)`(?: → `([^`]+)`)?", guide)
    ids = {artifact_id for artifact_id, _, _ in examples}
    assert {"frip", "qc_summary", "biorep_final_bam", "biorep_final_bai"} <= ids
    for artifact_id, mapping, expanded in examples:
        expected = inventory[artifact_id].manifest_output_type
        assert mapping == (expected if expected is not None else "null"), artifact_id
        if "<N>" in mapping:
            assert expanded == mapping.replace("<N>", "1"), artifact_id
        else:
            assert not expanded, artifact_id


def test_output_contract_table_matches_artifact_inventory():
    text = OUTPUT_CONTRACT_PATH.read_text(encoding="utf-8")
    documented, duplicates = _parse_current_output_rows(text)
    inventory = artifacts_by_id(load_catalog(str(INVENTORY_PATH)))

    assert documented, "No output rows parsed from docs/output-contract.md"
    assert not duplicates, f"Duplicate documented inventory IDs: {sorted(duplicates)}"

    documented_ids = set(documented)
    inventory_ids = set(inventory)
    assert documented_ids == inventory_ids, (
        f"Only in output contract: {sorted(documented_ids - inventory_ids)}; "
        f"only in artifact inventory: {sorted(inventory_ids - documented_ids)}"
    )

    mismatches = {}
    for artifact_id, (heading, path) in documented.items():
        artifact = inventory[artifact_id]
        assert artifact.scope in re.findall(r"\w+", heading.lower()), (
            f"{artifact_id} has scope {artifact.scope!r} but is listed under {heading!r}"
        )
        path = _normalize_documented_path(path)
        if path != artifact.path_template:
            mismatches[artifact_id] = {
                "documented": path,
                "inventory": artifact.path_template,
            }
    assert not mismatches, f"Output path template drift: {mismatches}"


def test_output_contract_idr_producers_match_artifact_inventory():
    documented = _parse_current_output_producers(
        OUTPUT_CONTRACT_PATH.read_text(encoding="utf-8")
    )
    inventory = artifacts_by_id(load_catalog(str(INVENTORY_PATH)))
    idr_ids = {
        "atac_macs3_narrow_idr_final_peak",
        "atac_macs3_narrow_idr_summary",
        "cuttag_macs3_narrow_idr_final_peak",
        "cuttag_macs3_narrow_idr_summary",
        "chipseq_macs3_broad_idr_final_peak",
        "chipseq_macs3_broad_idr_summary",
        "cuttag_macs3_broad_idr_final_peak",
        "cuttag_macs3_broad_idr_summary",
    }

    assert idr_ids <= documented.keys()
    mismatches = {
        artifact_id: {
            "documented": documented[artifact_id],
            "inventory": {
                "tool": inventory[artifact_id].tool,
                "rule": inventory[artifact_id].producing_rule,
            },
        }
        for artifact_id in sorted(idr_ids)
        if documented[artifact_id]
        != {
            "tool": inventory[artifact_id].tool,
            "rule": inventory[artifact_id].producing_rule,
        }
    }
    assert not mismatches, f"IDR producer metadata drift: {mismatches}"
