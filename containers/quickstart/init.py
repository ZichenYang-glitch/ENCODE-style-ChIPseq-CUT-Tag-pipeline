"""Initialize the loopback-only Docker Compose demonstration."""

from __future__ import annotations

import hashlib
import csv
import json
import os
from collections.abc import Mapping
from pathlib import Path
import secrets

import yaml

from encode_pipeline.cli.results_visibility_fixture import (
    prepare_results_visibility_fixture,
)
from encode_pipeline.persistence import (
    create_session_factory,
    open_run_persistence,
)
from encode_pipeline.persistence.authentication import (
    SqlAlchemyAuthenticationRepository,
)
from encode_pipeline.persistence.runtime import DATABASE_URL_ENV
from encode_pipeline.services.authentication_service import (
    AccountAdministrationService,
)
from encode_pipeline.services.defaults import create_default_workflow_registry
from encode_pipeline.services.private_reference_profiles import (
    load_private_reference_profile_config,
)
from encode_pipeline.services.reference_profiles import ReferenceProfileService


QUICKSTART_ROOT_ENV = "HELIXWEAVE_QUICKSTART_ROOT"
WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"


def _prepare_reference_profile(root: Path, persistence) -> str:
    reference_root = root / "reference"
    resources = {}
    for name, suffix, content in (
        ("reference_fasta", "fa", b">chr1\nACGT\n"),
        ("gtf", "gtf", b'chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id "g1";\n'),
        ("chrom_sizes", "sizes", b"chr1\t4\n"),
        ("blacklist", "bed", b"chr1\t1\t2\n"),
    ):
        path = reference_root / f"{name}.{suffix}"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        resources[name] = {
            "path": str(path),
            "sha256": hashlib.sha256(content).hexdigest(),
        }
    prefix = reference_root / "bowtie2" / "GRCh38"
    index_files = {}
    for suffix in (
        ".1.bt2",
        ".2.bt2",
        ".3.bt2",
        ".4.bt2",
        ".rev.1.bt2",
        ".rev.2.bt2",
    ):
        path = Path(f"{prefix}{suffix}")
        path.parent.mkdir(parents=True, exist_ok=True)
        content = suffix.encode("ascii")
        path.write_bytes(content)
        index_files[suffix] = hashlib.sha256(content).hexdigest()
    config_path = root / "reference-profiles.json"
    config_path.write_text(
        json.dumps(
            {
                "schema_version": "helixweave-reference-profiles-v1",
                "profiles": {
                    "quickstart-grch38": {
                        "bindings": {
                            WORKFLOW_ID: {
                                "schema_version": "encode-reference-binding-v1",
                                "assembly": "GRCh38",
                                "effective_genome_size": "hs",
                                "genome_resources": resources,
                                "bowtie2_index": {
                                    "prefix": str(prefix),
                                    "files": index_files,
                                },
                            }
                        }
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    registry = create_default_workflow_registry(
        project_root=root / "demo-project",
        environ={},
    )
    service = ReferenceProfileService(
        repository=persistence.reference_profile_repository,
        private_config_provider=lambda: load_private_reference_profile_config(
            config_path
        ),
        adapter_provider=registry.get,
    )
    for summary in service.list():
        if summary.safe_key == "quickstart-grch38" and summary.enabled:
            return summary.revision_id
    summary = service.register(
        safe_key="quickstart-grch38",
        display_name="GRCh38 quickstart",
        organism="Homo sapiens",
        assembly="GRCh38",
        config_key="quickstart-grch38",
    )
    enabled = service.enable(summary.profile_id, revision_id=summary.revision_id)
    return enabled.revision_id


def main(environ: Mapping[str, str] | None = None) -> int:
    source = os.environ if environ is None else environ
    root = Path(source.get(QUICKSTART_ROOT_ENV, "/data"))
    if not root.is_absolute() or root == Path("/"):
        raise ValueError("quickstart root must be an absolute non-root directory")
    root.mkdir(parents=True, exist_ok=True)
    inputs = prepare_results_visibility_fixture(
        root / "demo-project",
        repository_root=None,
    )
    public_config = dict(inputs.results_config)
    public_config.pop("genome_resources", None)
    with inputs.samples_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = [
            name
            for name in (reader.fieldnames or ())
            if name not in {"genome", "bowtie2_index"}
        ]
        rows = [
            {name: value for name, value in row.items() if name in fieldnames}
            for row in reader
        ]
    with inputs.samples_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    (root / "demo-config.yaml").write_text(
        yaml.safe_dump(public_config, sort_keys=True),
        encoding="utf-8",
    )

    persistence = open_run_persistence(source[DATABASE_URL_ENV])
    try:
        authentication_repository = SqlAlchemyAuthenticationRepository(
            create_session_factory(persistence.engine)
        )
        authentication = AccountAdministrationService(
            repository=authentication_repository
        )
        if not authentication_repository.has_enabled_administrator():
            password = secrets.token_urlsafe(24)
            authentication.bootstrap_initial_administrator("admin", password)
            print("Initial administrator: admin", flush=True)
            print(f"Initial administrator password: {password}", flush=True)
        else:
            print("Administrator setup is already complete.", flush=True)
        reference_revision = _prepare_reference_profile(root, persistence)
    finally:
        persistence.close()
    (root / "demo-inputs.json").write_text(
        json.dumps(
            {
                "workflowId": inputs.workflow_id,
                "configPath": str(root / "demo-config.yaml"),
                "samplesPath": str(inputs.samples_path),
                "referenceProfileRevisionId": reference_revision,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"Demo inputs: {root / 'demo-inputs.json'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
