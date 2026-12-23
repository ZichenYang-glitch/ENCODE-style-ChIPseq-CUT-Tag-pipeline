"""Installed implementation identity tests for the bulk RNA-seq runtime."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
import json
from pathlib import Path, PurePosixPath
import shutil

import pytest

import encode_pipeline.adapters.bulk_rnaseq.execution as execution_module
from encode_pipeline.adapters.bulk_rnaseq import (
    BulkRnaSeqExecutionBinding,
    BulkRnaSeqTranscriptomeBinding,
    BulkRnaSeqWorkflowAdapter,
    RuntimeAssetBinding,
)
from encode_pipeline.adapters.bulk_rnaseq.execution_identity import (
    EXECUTION_PERSISTENCE_CONTRACT_PATH,
    ExecutionImplementationQualification,
    qualify_execution_implementation,
    verify_execution_implementation,
)
from encode_pipeline.adapters.bulk_rnaseq.qualification import (
    DEFAULT_EXECUTION_QUALIFICATION_FILE,
    canonical_qualification_bytes,
    load_default_execution_qualification,
    qualification_document,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
QUALIFICATION_PATH = (
    PROJECT_ROOT
    / "src/encode_pipeline/contracts/nfcore_rnaseq"
    / DEFAULT_EXECUTION_QUALIFICATION_FILE
)


def _copy_contract(project):
    path = project / EXECUTION_PERSISTENCE_CONTRACT_PATH
    path.parent.mkdir(parents=True)
    shutil.copyfile(PROJECT_ROOT / EXECUTION_PERSISTENCE_CONTRACT_PATH, path)
    return project / "src/encode_pipeline"


def test_qualification_is_independent_of_cross_layer_sources(tmp_path):
    root = _copy_contract(tmp_path)
    expected = verify_execution_implementation()
    assert expected.is_success
    assert verify_execution_implementation(package_root=root).value == expected.value
    for relative in (
        "services/workflow_info.py",
        "adapters/hitrac_preprocess/qualification.py",
        "persistence/alembic/versions/20261126_40.py",
    ):
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("# independently changed")
    assert verify_execution_implementation(package_root=root).value == expected.value


def test_committed_source_qualification_is_canonical_path_free_and_exact():
    implementation = verify_execution_implementation()
    assert implementation.is_success
    document = json.loads(QUALIFICATION_PATH.read_bytes())

    assert QUALIFICATION_PATH.read_bytes() == canonical_qualification_bytes(document)
    assert QUALIFICATION_PATH.name == "default-execution-qualification-1.1.0.json"
    assert document["schema_version"] == "1.1.0"
    result = load_default_execution_qualification(implementation.value)

    assert result.is_success
    assert result.value is not None
    assert result.value.implementation.matches(implementation.value)
    assert (
        result.value.implementation.persistence_contract_version
        == implementation.value.persistence_contract.contract_version
    )
    assert (
        result.value.implementation.persistence_contract_sha256
        == implementation.value.persistence_contract.sha256
    )
    command = document["adapter_command_contract"]
    assert command["build_identity_scheme"] == "helixweave-identity-v1"
    assert (
        command["workspace_build_digest_scheme"]
        == execution_module.BUILD_IDENTITY_SCHEME
    )
    serialized = json.dumps(document)
    persistence = document["execution_implementation"]["persistence_contract"]
    assert persistence["path"] == EXECUTION_PERSISTENCE_CONTRACT_PATH
    assert persistence["version"] == "1.5.0"
    assert set(persistence["schema_projection"]) == {"scheme", "sha256", "tables"}
    assert "required_schema" not in persistence
    assert str(PROJECT_ROOT) not in serialized
    assert "/tmp/" not in serialized
    assert "HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT" not in serialized


def test_persistence_contract_change_changes_identity_and_stales_qualification(
    tmp_path: Path,
):
    original = verify_execution_implementation()
    assert original.is_success

    project = tmp_path / "changed-persistence-contract"
    package_root = _copy_contract(project)
    contract_path = project.joinpath(
        *PurePosixPath(EXECUTION_PERSISTENCE_CONTRACT_PATH).parts
    )
    contract = json.loads(contract_path.read_bytes())
    contract["contract_version"] = "1.3.1"
    contract_path.write_bytes(
        json.dumps(
            contract,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")
        + b"\n"
    )

    changed = verify_execution_implementation(
        package_root=package_root,
    )

    assert changed.is_success
    assert (
        changed.value.persistence_contract.sha256
        != original.value.persistence_contract.sha256
    )
    assert changed.value.persistence_contract.contract_version == "1.3.1"
    stale = load_default_execution_qualification(
        changed.value,
        content=QUALIFICATION_PATH.read_bytes(),
    )
    assert stale.is_failure
    assert stale.errors[0].code == "BULK_RNASEQ_EXECUTION_QUALIFICATION_INVALID"


@pytest.mark.parametrize(
    "mutation",
    ("schema-version", "missing-capability", "missing-revision"),
)
def test_persistence_contract_coordinate_mutation_fails_closed(
    tmp_path: Path,
    mutation: str,
):
    project = tmp_path / mutation
    package_root = _copy_contract(project)
    contract_path = project.joinpath(
        *PurePosixPath(EXECUTION_PERSISTENCE_CONTRACT_PATH).parts
    )
    contract = json.loads(contract_path.read_bytes())
    if mutation == "schema-version":
        contract["schema_version"] = "1.3.0"
    elif mutation == "missing-capability":
        contract["capabilities"].remove("sqlite.run-recovery-administration/v1")
    else:
        contract["required_revisions"].remove("20260809_13")
    contract_path.write_bytes(
        json.dumps(
            contract,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")
        + b"\n"
    )

    result = verify_execution_implementation(
        package_root=package_root,
    )

    assert result.is_failure
    assert result.errors[0].code == "BULK_RNASEQ_EXECUTION_IMPLEMENTATION_INVALID"
    assert result.errors[0].technical_message is None
    assert result.errors[0].context == {}


def test_source_qualification_rejects_stale_malformed_or_extended_documents():
    implementation = verify_execution_implementation()
    assert implementation.is_success
    exact = qualification_document(implementation.value)
    stale = deepcopy(exact)
    stale["execution_implementation"]["persistence_contract"]["sha256"] = "0" * 64
    extended = deepcopy(exact)
    extended["private_runtime_path"] = str(PROJECT_ROOT)
    corrupted = deepcopy(exact)
    corrupted["record_sha256"] = "2" * 64
    malformed_documents = (
        b'{"schema_version":"1.1.0","schema_version":"1.1.0"}',
        canonical_qualification_bytes(stale),
        canonical_qualification_bytes(extended),
        canonical_qualification_bytes(corrupted),
    )

    for content in malformed_documents:
        result = load_default_execution_qualification(
            implementation.value,
            content=content,
        )
        assert result.is_failure
        assert result.errors[0].code == "BULK_RNASEQ_EXECUTION_QUALIFICATION_INVALID"
        public = json.dumps(result.to_dict())
        assert str(PROJECT_ROOT) not in public
        assert "0" * 64 not in public
        assert "2" * 64 not in public
        assert result.errors[0].technical_message is None
        assert result.errors[0].context == {}


def test_execution_implementation_qualification_requires_every_coordinate():
    implementation = verify_execution_implementation()
    assert implementation.is_success
    exact = ExecutionImplementationQualification.from_verified(implementation.value)

    admitted = qualify_execution_implementation(implementation.value, exact)

    assert admitted.is_success
    assert admitted.value is implementation.value
    mismatches = (
        replace(exact, persistence_contract_version="9.9.9"),
        replace(exact, persistence_contract_sha256="0" * 64),
    )
    for mismatch in mismatches:
        result = qualify_execution_implementation(implementation.value, mismatch)
        assert result.is_failure
        assert result.errors[0].code == "BULK_RNASEQ_EXECUTION_IMPLEMENTATION_INVALID"
        assert "0" * 64 not in json.dumps(result.to_dict())

    assert qualify_execution_implementation(implementation.value, object()).is_failure


def test_capture_fails_before_assets_when_implementation_is_invalid(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    current = verify_execution_implementation()
    assert current.is_success
    qualification = ExecutionImplementationQualification.from_verified(current.value)
    invalid = verify_execution_implementation(package_root=tmp_path)
    assert invalid.is_failure
    monkeypatch.setattr(
        execution_module,
        "verify_execution_implementation",
        lambda: invalid,
    )

    def unexpected_asset_verification(_binding):
        raise AssertionError("assets must not be read after implementation mismatch")

    monkeypatch.setattr(
        execution_module,
        "_acquire_runtime_assets",
        unexpected_asset_verification,
    )
    binding = BulkRnaSeqExecutionBinding(
        assets=RuntimeAssetBinding(root=(tmp_path / "runtime").resolve()),
        transcriptome=BulkRnaSeqTranscriptomeBinding(
            reference_id="tiny-ref",
            fasta_sha256="a" * 64,
            gtf_sha256="b" * 64,
            transcript_fasta=(tmp_path / "transcripts.fa").resolve(),
            transcript_fasta_sha256="c" * 64,
        ),
        implementation_qualification=qualification,
    )

    result = BulkRnaSeqWorkflowAdapter(execution=binding).capture_build_identity()

    assert result.is_failure
    assert result.errors[0].code == "BULK_RNASEQ_EXECUTION_IMPLEMENTATION_INVALID"
    assert str(tmp_path) not in json.dumps(result.to_dict())
