"""Distribution evidence for pinned nf-core/rnaseq contract resources."""

from __future__ import annotations

import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile


REPO_ROOT = Path(__file__).resolve().parents[2]
RESOURCE_ROOT = "encode_pipeline/contracts/nfcore_rnaseq"
UPSTREAM_EXPECTED = {
    "nextflow-schema-3.26.0.json": (
        60_620,
        "8f2f84a25c0aec65a18234cf01acdd74f2385e8dfac8417e4bad23a70bfb4388",
    ),
    "samplesheet-schema-3.26.0.json": (
        3_218,
        "013b669b1a3d38709f548a2548350ecdabb3f2ba578f2b7de843105e2ce87a7d",
    ),
    "LICENSE-3.26.0.txt": (
        1_075,
        "49147db9f580fc819494d436920fd8db97589e67989d8a82d5d18a4deb8d49f9",
    ),
}
RUNTIME_EXPECTED = {
    "source-manifest-3.26.0.json": (
        177_796,
        "dc75d105ad26b381197268ef67c44da3107b694e788a3c693237924a86ead774",
    ),
    "container-inventory-3.26.0.json": (
        17_516,
        "3cae9f36c2b872958dd82b2233cc178aa53fe7ab6111f7bdb0346f8e2bbbe9cf",
    ),
    "container-process-audit-3.26.0.json": (
        30_545,
        "606c5c7613e82f589103aafe26c5b5edb101fb98ba4c9dc8843a8599fd76ae7d",
    ),
    "container-availability-lock-1.0.0.schema.json": (
        3_931,
        "1774c6dfbdefbb8d03ca99a76ad88e893a07bc913d2534855911353d210fa636",
    ),
    "runtime-identity-3.26.0.json": (
        5613,
        "62cf06b9612239cd799bb458135194206b3a76ca0209fb9dd6ad56e35ac3bcee",
    ),
    "results-contract-3.26.0.json": (
        26_889,
        "a099f495de027a385580cf14e2316b7e96ea6d67b971af02f3180cbf751e859f",
    ),
}
EXPECTED = {**UPSTREAM_EXPECTED, **RUNTIME_EXPECTED}
SOURCE_OWNED_EXECUTION_CONTRACTS = (
    "execution-persistence-contract-1.5.0.json",
    "default-execution-qualification-1.1.0.json",
)


def test_wheel_ships_exact_pinned_nfcore_contracts(tmp_path: Path) -> None:
    build_root = tmp_path / "source"
    build_root.mkdir()
    for filename in (
        "pyproject.toml",
        "README.md",
        "LICENSE",
        "THIRD_PARTY_NOTICES",
        "MANIFEST.in",
    ):
        shutil.copy2(REPO_ROOT / filename, build_root / filename)
    shutil.copytree(
        REPO_ROOT / "src",
        build_root / "src",
        ignore=shutil.ignore_patterns("*.egg-info", "__pycache__", "*.pyc"),
    )
    wheel_root = tmp_path / "wheel"
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "wheel",
            "--no-index",
            "--no-deps",
            "--no-build-isolation",
            "--wheel-dir",
            str(wheel_root),
            str(build_root),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    wheels = tuple(wheel_root.glob("helixweave-*.whl"))
    assert len(wheels) == 1

    with zipfile.ZipFile(wheels[0]) as archive:
        for filename, (size, digest) in EXPECTED.items():
            content = archive.read(f"{RESOURCE_ROOT}/{filename}")
            assert len(content) == size
            assert hashlib.sha256(content).hexdigest() == digest
        provenance = json.loads(archive.read(f"{RESOURCE_ROOT}/provenance.json"))
        # Only the combined checkout compares the frozen wheel to the platform.
        # A standalone platform build must never look inside the Python tree.
        pack = REPO_ROOT / "packs/bulk-rnaseq"
        contracts = REPO_ROOT / "contracts/nfcore_rnaseq"
        for filename in (
            "source-manifest-3.26.0.json",
            "container-process-audit-3.26.0.json",
            "results-contract-3.26.0.json",
            "runtime-identity-3.26.0.json",
            "provenance.json",
        ):
            assert (contracts / filename).read_bytes() == archive.read(f"{RESOURCE_ROOT}/{filename}")
        for item in provenance["files"]:
            assert (pack / "upstream" / item["path"]).read_bytes() == archive.read(
                f"{RESOURCE_ROOT}/{item['vendored_as']}"
            )
        inventory = "container-inventory-3.26.0.json"
        assert (pack / "site" / inventory).read_bytes() == archive.read(f"{RESOURCE_ROOT}/{inventory}")
        assert (
            f"{RESOURCE_ROOT}/execution-implementation-manifest-1.0.0.json"
            not in archive.namelist()
        )
        source_owned_contracts = {
            filename: archive.read(f"{RESOURCE_ROOT}/{filename}")
            for filename in SOURCE_OWNED_EXECUTION_CONTRACTS
        }
        qualification = json.loads(
            source_owned_contracts["default-execution-qualification-1.1.0.json"]
        )
        persistence_contract = json.loads(
            source_owned_contracts["execution-persistence-contract-1.5.0.json"]
        )
        assert (
            f"{RESOURCE_ROOT}/execution-persistence-contract-1.4.0.json"
            not in archive.namelist()
        )
        record_names = [
            name for name in archive.namelist() if name.endswith(".dist-info/RECORD")
        ]
        assert len(record_names) == 1
        record = {
            row[0]: (row[1], row[2])
            for row in csv.reader(
                io.StringIO(archive.read(record_names[0]).decode("utf-8"))
            )
        }

    assert provenance["release"] == "3.26.0"
    assert provenance["commit"] == "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4"
    assert {entry["sha256"] for entry in provenance["files"]} == {
        digest for _, digest in UPSTREAM_EXPECTED.values()
    }
    assert persistence_contract["schema_version"] == "1.5.0"
    assert persistence_contract["contract_version"] == "1.5.0"
    assert (
        "sqlite.run-recovery-administration/v1" in persistence_contract["capabilities"]
    )
    assert persistence_contract["minimum_supported_revision"] == "20261209_41"
    assert "20261209_41" in persistence_contract["required_revisions"]
    assert "20260809_13" in persistence_contract["required_revisions"]
    assert not (
        REPO_ROOT / "src" / RESOURCE_ROOT / "execution-persistence-contract-1.4.0.json"
    ).exists()
    for filename, content in source_owned_contracts.items():
        repository_content = (REPO_ROOT / "src" / RESOURCE_ROOT / filename).read_bytes()
        assert content == repository_content
        archive_path = f"{RESOURCE_ROOT}/{filename}"
        encoded_digest = (
            base64.urlsafe_b64encode(hashlib.sha256(content).digest())
            .rstrip(b"=")
            .decode("ascii")
        )
        assert record[archive_path] == (
            f"sha256={encoded_digest}",
            str(len(content)),
        )
    implementation = qualification["execution_implementation"]
    assert (
        implementation["persistence_contract"]["version"]
        == (persistence_contract["contract_version"])
    )
    assert (
        implementation["persistence_contract"]["sha256"]
        == hashlib.sha256(
            source_owned_contracts["execution-persistence-contract-1.5.0.json"]
        ).hexdigest()
    )
