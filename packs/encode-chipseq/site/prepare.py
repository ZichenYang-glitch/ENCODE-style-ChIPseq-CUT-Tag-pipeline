"""Prepare a separate ENCODE Pack for site review. Never edit a deployment."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import yaml

PACK = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(args):
    dest = args.destination.parent.resolve() / args.destination.name
    native = args.native.resolve()
    entries = {}
    for name in ("workflow/Snakefile", "scripts/make_manifest.py"):
        path = native / name
        if not path.is_file() or path.resolve() != path:
            raise ValueError(f"missing regular native entry {name} in the approved checkout")
        entries[name] = digest(path)

    # Only this revision's resources come from the site. Never merge the
    # checkout's analysis defaults, sample paths or tool parameters.
    config = yaml.safe_load(args.config.read_text())
    resources = config.get("genome_resources") if isinstance(config, dict) else None
    resource = resources.get(args.reference) if isinstance(resources, dict) else None
    if not isinstance(resource, dict) or not resource.get("effective_genome_size"):
        raise ValueError("missing genome_resources for the selected reference")
    for key in ("blacklist", "chrom_sizes", "gtf", "reference_fasta"):
        if resource.get(key):
            resource[key] = str((native / resource[key]).resolve())

    declaration = yaml.safe_load((PACK / "workflow.yaml").read_text())
    delivery = PACK / declaration["engine"]["entrypoint"]
    delivery_digest = digest(delivery)
    if delivery_digest != declaration["upstream"]["revision"]:
        raise ValueError("delivery entry differs from the preview declaration")
    binding = {
        "checkout": str(native),
        "entries": entries,
        "genome_resources": {args.reference: resource},
        "delivery": delivery_digest,
    }
    with tempfile.TemporaryDirectory(dir=dest.parent) as directory:
        stage = Path(directory)
        shutil.copytree(PACK / "upstream", stage / "upstream")
        shutil.copyfile(PACK / "dictionary.json", stage / "dictionary.json")
        workflow = stage / "workflow"
        workflow.mkdir()
        shutil.copyfile(delivery, workflow / "delivery.smk")
        settings = workflow / "native.json"
        settings.write_text(json.dumps(binding, indent=2, sort_keys=True) + "\n")
        entry = workflow / "Snakefile"
        entry.write_text(
            f'BINDING_SHA256 = "{digest(settings)}"\n'
            + (PACK / "site/Snakefile").read_text()
        )
        declaration["version"] = "1.0.0-alpha.3"
        declaration["name"] = "ENCODE-style ChIP-seq / CUT&Tag (organelle QC)"
        declaration["upstream"]["revision"] = digest(entry)
        declaration["engine"]["runtime_profile"] = "encode-organelle"
        (stage / "workflow.yaml").write_text(yaml.safe_dump(declaration, sort_keys=False))
        subprocess.run(
            [args.helixweave.resolve(), "pack", "compile", stage, "--write", "--json"],
            stdout=subprocess.DEVNULL,
            check=True,
        )
        preview = json.loads((PACK / "pack.lock.json").read_text())
        lock = json.loads((stage / "pack.lock.json").read_text())
        for key in ("contract_sha256", "result_contract_sha256"):
            if lock[key] != preview[key]:
                raise ValueError(f"unexpected change to {key}")
        shutil.copytree(stage, dest)  # Never overlay a previous installation.
    candidate = {
        "PackDir": str(dest),
        "PackLockSHA256": digest(dest / "pack.lock.json"),
        "SiteProfile": "<approved-snakemake-profile>",
        "ReferenceRevisions": [args.reference],
        "EngineParams": {"outdir": "results"},
    }
    print(json.dumps(candidate, indent=2))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--helixweave", required=True, type=Path)
    parser.add_argument("--native", required=True, type=Path, help="approved 0.4.1 checkout")
    parser.add_argument("--config", required=True, type=Path, help="site genome_resources YAML")
    parser.add_argument("--reference", required=True, help="approved reference version and genome key")
    parser.add_argument("destination", type=Path, help="new private Pack directory")
    try:
        prepare(parser.parse_args())
    except (OSError, ValueError, subprocess.CalledProcessError, yaml.YAMLError) as error:
        parser.error(str(error))
