#!/usr/bin/env python3
"""Audit the committed dependency resolutions, public source, dist and wheels."""

from __future__ import annotations

import argparse
import base64
from collections import defaultdict
from email.parser import BytesParser
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tomllib
from urllib.parse import quote, urlsplit
from zipfile import ZipFile

from packaging.licenses import canonicalize_license_expression
from packaging.requirements import Requirement
from packaging.utils import canonicalize_name
import yaml

from export_public_repo import EXCLUSIONS, excluded
from package_frontend_assets import build_frontend_assets


DATA = Path("scripts/public_release_data")
STATIC = "encode_pipeline/frontend_assets/static/"
MANIFEST = "encode_pipeline/frontend_assets/asset-manifest.json"
UI_NOTICES = "THIRD_PARTY_NOTICES.txt"
APPTAINER_RUNNER = "containers/Apptainer.runner.def"
PERMITTED = set(
    "0BSD Apache-2.0 BlueOak-1.0.0 BSD-2-Clause BSD-3-Clause CC-BY-4.0 "
    "ISC MIT MIT-0 MPL-2.0 PSF-2.0 Python-2.0 Unlicense Zlib".split()
)


def read_json(path: Path):
    return json.loads(path.read_bytes())


def public_license(value: str) -> str:
    expression = canonicalize_license_expression(value)
    terms = set(re.findall(r"[\w.-]+", expression)) - {"AND", "OR"}
    if not terms <= PERMITTED:
        raise ValueError(f"unapproved distribution license: {value}")
    return expression


def component(name, version, ref, license_id, layer, *, kind="library", url=None):
    item = {
        "type": kind,
        "name": name,
        "version": version,
        "bom-ref": ref,
        "properties": [{"name": "helixweave:layer", "value": layer}],
    }
    if license_id:
        item["licenses"] = [{"expression": license_id}]
    if url:
        item["externalReferences"] = [{"type": "distribution", "url": url}]
    if ref.startswith("pkg:"):
        item["purl"] = ref
    return item


def python_components(root, project):
    lock = read_json(root / DATA / "python.json")
    packages = lock["packages"]
    groups = {
        "core": project["project"]["dependencies"],
        **project["project"]["optional-dependencies"],
        "build": project["build-system"]["requires"],
    }
    layers = defaultdict(set)
    edges = defaultdict(set)
    roots = set()
    for group, requirements in groups.items():
        pending = [(None, spec, "") for spec in requirements]
        visited = set()
        while pending:
            parent, spec, extra = pending.pop()
            req = Requirement(spec)
            if req.marker and not req.marker.evaluate(
                {**lock["environment"], "extra": extra}
            ):
                continue
            name = canonicalize_name(req.name)
            row = packages.get(name)
            if not row or req.url or not req.specifier.contains(row["version"]):
                raise ValueError(
                    f"Python lock does not satisfy {spec!r} for {parent or group}"
                )
            layers[name].add(group)
            if parent:
                edges[parent].add(name)
            else:
                roots.add(name)
            for child_extra in req.extras | {""}:
                if (name, child_extra) not in visited:
                    visited.add((name, child_extra))
                    pending.extend(
                        (name, child, child_extra) for child in row["requires_dist"]
                    )
    if packages.keys() != layers.keys():
        raise ValueError("Python lock contains unreachable packages")
    refs = {name: f"pkg:pypi/{name}@{row['version']}" for name, row in packages.items()}
    components = []
    for name, row in packages.items():
        if urlsplit(
            row["url"]
        ).hostname != "files.pythonhosted.org" or not re.fullmatch(
            r"[0-9a-f]{64}", row["sha256"]
        ):
            raise ValueError(f"unreviewed Python artifact: {name}")
        item = component(
            name,
            row["version"],
            refs[name],
            public_license(row["license"]),
            "python/" + ",".join(sorted(layers[name])),
            url=row["url"],
        )
        item["hashes"] = [{"alg": "SHA-256", "content": row["sha256"]}]
        components.append(item)
    graph = {refs[k]: {refs[n] for n in edges[k]} for k in refs}
    graph["helixweave"] = {refs[n] for n in roots}
    return components, graph


def npm_components(root):
    manifest = read_json(root / "frontend/package.json")
    lock = read_json(root / "frontend/package-lock.json")
    packages = lock["packages"]
    root_record = packages[""]
    for field in (
        "name",
        "version",
        "dependencies",
        "devDependencies",
        "optionalDependencies",
        "peerDependencies",
    ):
        if (
            root_record.get(field) != manifest.get(field)
            or lock["lockfileVersion"] != 3
        ):
            raise ValueError(f"frontend manifest and lock differ: {field}")
    items = []
    edges = {}
    for path, record in packages.items():
        dependencies = {
            **record.get("dependencies", {}),
            **record.get("optionalDependencies", {}),
            **record.get("peerDependencies", {}),
        }
        if not path:
            dependencies.update(record.get("devDependencies", {}))
        resolved = set()
        for name in dependencies:
            base = path
            while base and f"{base}/node_modules/{name}" not in packages:
                base = base.rpartition("node_modules/")[0].rstrip("/")
            child = f"{base + '/' if base else ''}node_modules/{name}"
            if child in packages:
                resolved.add("npm:" + child)
            elif name not in record.get("optionalDependencies", {}) and not record.get(
                "peerDependenciesMeta", {}
            ).get(name, {}).get("optional"):
                raise ValueError(f"unresolved npm dependency: {path} -> {name}")
        edges["npm:" + path] = resolved
        if not path:
            continue
        name = record.get("name", path.rsplit("node_modules/", 1)[-1])
        algorithm, _, digest = record.get("integrity", "").partition("-")
        if (
            algorithm != "sha512"
            or urlsplit(record["resolved"]).hostname != "registry.npmjs.org"
        ):
            raise ValueError(f"unreviewed npm source: {path}")
        checksum = base64.b64decode(digest, validate=True)
        if len(checksum) != 64:
            raise ValueError(f"invalid npm integrity: {path}")
        item = component(
            name,
            record["version"],
            "npm:" + path,
            public_license(record.get("license", "")),
            "npm/build" if record.get("dev") else "npm/runtime",
            url=record["resolved"],
        )
        item["purl"] = f"pkg:npm/{quote(name, safe='/')}@{record['version']}"
        item["hashes"] = [{"alg": "SHA-512", "content": checksum.hex()}]
        items.append(item)
    return items, edges


def apptainer_runner_inputs(root, policy):
    lines = [
        line.strip()
        for line in (root / APPTAINER_RUNNER).read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if lines != policy["apptainer_runner"]:
        raise ValueError(f"container dependency definition changed: {APPTAINER_RUNNER}")
    (image,) = (
        line.removeprefix("From: ") for line in lines if line.startswith("From: ")
    )
    source, destination = lines[lines.index("%files") + 1].split()
    install = lines[lines.index("%post") + 1].split()
    if install[install.index("--file") + 1] != destination:
        raise ValueError("Apptainer runner must install its copied explicit lock")
    return image, Path(source)


def container_components(root, policy, release_version):
    # Review the artifact coordinates and the dependency-bearing Docker instructions.
    # A new downloader, unreviewed COPY, stage, or base must acquire an inventory.
    images = set()
    directory = root / "containers"
    recipes = {
        p.relative_to(directory).as_posix() for p in directory.rglob("Dockerfile*")
    }
    if recipes != policy["recipes"].keys():
        raise ValueError("unreviewed container recipe")
    for filename, approved in policy["recipes"].items():
        raw = (root / "containers" / filename).read_text().replace("\\\n", " ")
        instructions = [
            " ".join(line.split())
            for line in raw.splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
        observed = [
            line
            for line in instructions
            if line.split()[0].upper() in {"ADD", "COPY", "RUN", "FROM", "ONBUILD"}
        ]
        if observed != approved:
            raise ValueError(f"container dependency definition changed: {filename}")
        images.update(line.split()[1] for line in observed if line.startswith("FROM "))
    apptainer_image, apptainer_lock = apptainer_runner_inputs(root, policy)
    images.add(apptainer_image)
    services = yaml.safe_load((root / "docker-compose.yml").read_bytes())["services"]
    for service in services.values():
        if "image" in service:
            images.add(service["image"])
        if "build" in service and service["build"] not in [
            {"context": ".", "dockerfile": f"containers/{name}"}
            for name in policy["recipes"]
        ]:
            raise ValueError("unreviewed Compose build definition")
    if images != policy["images"].keys():
        raise ValueError("container image inventory differs from definitions")
    items = []
    for image in sorted(images):
        name, version = image.rsplit(":", 1)
        item = component(
            name,
            version,
            "image:" + image,
            None,
            "external base image",
            kind="container",
        )
        item["description"] = policy["images"][image]
        items.append(item)
    records = read_json(root / DATA / "conda-licenses.json")
    used = defaultdict(set)
    apptainer_dependencies = {"image:" + apptainer_image}
    for path in sorted(
        {
            Path("workflow/envs/runner.lock"),
            Path("workflow/envs/ci-fast.lock"),
            apptainer_lock,
        }
    ):
        lock = (root / path).read_text().splitlines()
        coordinates = [s for s in lock if s and not s.startswith("#")]
        if coordinates[:1] != ["@EXPLICIT"] or len(coordinates) < 2:
            raise ValueError(f"invalid explicit lock: {path}")
        for url in coordinates[1:]:
            if url not in records or urlsplit(url).hostname != "conda.anaconda.org":
                raise ValueError(f"unreviewed Conda artifact in {path}: {url}")
            used[url].add(path)
    if used.keys() != records.keys():
        raise ValueError("stale Conda license records")
    for url, roles in used.items():
        path = urlsplit(url).path
        stem = Path(path).name.removesuffix(".tar.bz2").removesuffix(".conda")
        name, version, build = stem.rsplit("-", 2)
        license_id = canonicalize_license_expression(records[url])
        if (
            license_id.startswith("LicenseRef-")
            and license_id != "LicenseRef-Public-Domain"
        ):
            raise ValueError(f"unrecognized Conda license: {name} {license_id}")
        if license_id not in policy["conda_licenses"]:
            raise ValueError(f"unreviewed Conda license: {license_id}")
        ref = f"pkg:conda/{name}@{version}?build={build}&subdir={path.split('/')[-2]}"
        if apptainer_lock in roles:
            apptainer_dependencies.add(ref)
        items.append(
            component(
                name,
                version,
                ref,
                license_id,
                "external Conda/" + ",".join(sorted(lock.stem for lock in roles)),
                url=url,
            )
        )
    runner = component(
        "HelixWeave Apptainer runner",
        release_version,
        APPTAINER_RUNNER,
        None,
        "first-party container definition",
        kind="container",
    )
    runner["properties"].append(
        {"name": "helixweave:explicit-lock", "value": apptainer_lock.as_posix()}
    )
    return [*items, runner], {APPTAINER_RUNNER: apptainer_dependencies}


def inventory(root, policy):
    project = tomllib.loads((root / "pyproject.toml").read_text())
    if project["project"]["license"] != "MIT":
        raise ValueError("public project must declare MIT")
    py, python_edges = python_components(root, project)
    npm, npm_edges = npm_components(root)
    frontend_name = "helixweave-frontend"
    frontend = component(
        frontend_name,
        read_json(root / "frontend/package.json")["version"],
        "npm:",
        "MIT",
        "first party",
        kind="application",
    )
    boundary, container_edges = container_components(
        root, policy, project["project"]["version"]
    )
    vendored = component(
        "nf-core/rnaseq contracts",
        "3.26.0",
        "nf-core/rnaseq-contracts",
        "MIT",
        "vendored contract",
        url="https://github.com/nf-core/rnaseq/tree/3.26.0",
    )
    python_edges["helixweave"].update(["npm:", vendored["bom-ref"], APPTAINER_RUNNER])
    items = sorted(
        [*py, *npm, *boundary, frontend, vendored], key=lambda v: v["bom-ref"]
    )
    return {
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "version": 1,
        "metadata": {
            "component": component(
                "helixweave",
                project["project"]["version"],
                "helixweave",
                "MIT",
                "first party",
                kind="application",
            )
        },
        "components": items,
        "dependencies": [
            {"ref": key, "dependsOn": sorted(value)}
            for key, value in sorted(
                (python_edges | npm_edges | container_edges).items()
            )
        ],
    }


def notices(bom, ui_notices):
    header = [
        "HelixWeave third-party notices",
        "",
        "Qualified Linux x86-64 Python 3.12 resolution and frontend lock, including build tools.",
        "External Conda environments and base images are reported separately in the CycloneDX SBOM.",
        f"Frontend copyright and permission notices ship in {UI_NOTICES} (SHA-256 {sha256(ui_notices).hexdigest()}).",
        "",
        "Scope | Package | Version | License",
    ]
    rows = []
    for item in bom["components"]:
        layer = item["properties"][0]["value"]
        if layer.startswith(("python/", "npm/", "vendored")):
            rows.append(
                " | ".join(
                    [
                        layer,
                        item["name"],
                        item["version"],
                        item["licenses"][0]["expression"],
                    ]
                )
            )
    return "\n".join(header + sorted(set(rows))) + "\n"


class ContentAudit:
    def __init__(self, policy):
        self.pattern = re.compile(policy["forbidden"].encode("ascii"), re.IGNORECASE)
        self.references = {
            key: {s.encode() for s in entry["lines"]}
            for key, entry in policy["references"].items()
        }

    def check(self, name: str, content: bytes):
        if Path(name).name in {"package.json", "package-lock.json"} and name not in {
            "frontend/package.json",
            "frontend/package-lock.json",
        }:
            raise ValueError(f"unreviewed npm package manifest: {name}")
        if self.pattern.search(name.encode()):
            raise ValueError(f"forbidden release filename: {name}")
        if self.pattern.search(content):
            allowed = self.references.get(name, set())
            if any(
                line.strip() not in allowed and self.pattern.search(line)
                for line in content.splitlines()
            ):
                raise ValueError(f"forbidden release content: {name}")
        for match in re.finditer(
            rb"(?im)^\s*(?:[#*/<! -]+\s*)?SPDX-License-Identifier:\s*([^\r\n]+)",
            content,
        ):
            public_license(
                match[1].decode().removesuffix("*/").removesuffix("-->").strip()
            )
        if re.match(r"(?i)^(?:licen[cs]e|copying)(?:[.-]|$)", Path(name).name):
            if (
                b"Permission is hereby granted, free of charge" not in content
                and b"SPDX-License-Identifier:" not in content
            ):
                raise ValueError(f"unrecognized license file: {name}")


def source_files(root):
    if (root / ".git").exists():
        output = subprocess.check_output(
            ["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z"],
            cwd=root,
        )
        return [root / os.fsdecode(p) for p in output.split(b"\0") if p]
    return [p for p in root.rglob("*") if p.is_file() or p.is_symlink()]


def audit_source(root, audit, *, candidate):
    if candidate:
        for pattern in EXCLUSIONS:
            for path in root.glob(pattern):
                raise ValueError(f"private path in candidate: {path.relative_to(root)}")
    for path in source_files(root):
        name = path.relative_to(root).as_posix()
        if excluded(name):
            if candidate:
                raise ValueError(f"private path in candidate: {name}")
            continue
        if path.is_symlink():
            if not path.resolve(strict=True).is_relative_to(root):
                raise ValueError(f"external source link: {name}")
            continue
        if name == (DATA / "policy.json").as_posix():
            continue  # The reviewed signatures and their literal reference sites.
        if name == (DATA / "conda-licenses.json").as_posix():
            # License values are validated by container_components; scan their coordinates too.
            audit.check(name, "\n".join(read_json(path)).encode())
            continue
        audit.check(name, path.read_bytes())


def audit_wheel(root, wheel, audit, assets):
    static = {}
    with ZipFile(wheel) as archive:
        names = archive.namelist()
        if len(set(names)) != len(names):
            raise ValueError("duplicate wheel member")
        (metadata_name,) = (n for n in names if n.endswith(".dist-info/METADATA"))
        metadata = BytesParser().parsebytes(archive.read(metadata_name))
        project = tomllib.loads((root / "pyproject.toml").read_text())["project"]
        expected = {Requirement(s) for s in project["dependencies"]}
        for extra, requirements in project["optional-dependencies"].items():
            expected.update(
                Requirement(f'{s}; extra == "{extra}"') for s in requirements
            )
        if (
            metadata["Name"] != project["name"]
            or metadata["Version"] != project["version"]
            or metadata["License-Expression"] != "MIT"
            or {Requirement(s) for s in metadata.get_all("Requires-Dist", [])}
            != expected
        ):
            raise ValueError("wheel metadata differs from reviewed project")
        info = metadata_name.rpartition("/")[0] + "/"
        for name in names:
            content = archive.read(name)
            if Path(name).is_absolute() or ".." in Path(name).parts:
                raise ValueError(f"unexpected wheel path: {name}")
            if name.startswith(info) and name.removeprefix(info) not in {
                "METADATA",
                "WHEEL",
                "entry_points.txt",
                "RECORD",
                "top_level.txt",
                "licenses/LICENSE",
                "licenses/THIRD_PARTY_NOTICES",
            }:
                raise ValueError(f"unexpected distribution member: {name}")
            if name.startswith(STATIC):
                static[name.removeprefix(STATIC)] = content
            elif name != MANIFEST and not name.startswith(info):
                source = root / "src" / name
                if (
                    excluded("src/" + name)
                    or not source.is_file()
                    or source.read_bytes() != content
                ):
                    raise ValueError(f"unreviewed wheel member: {name}")
            audit.check("src/" + name, content)
        if assets and static.get(UI_NOTICES) != assets.content[UI_NOTICES]:
            raise ValueError(
                "UI wheel third-party notices differ from the verified build"
            )
        if (MANIFEST in names) != (assets is not None) or static != (
            assets.content if assets else {}
        ):
            raise ValueError("wheel frontend closure differs from requested build")
        if assets and archive.read(MANIFEST) != assets.manifest.to_bytes():
            raise ValueError("wheel manifest differs from the verified frontend build")
        if archive.read(info + "licenses/LICENSE") != (root / "LICENSE").read_bytes():
            raise ValueError("wheel license differs from source")
        if (
            archive.read(info + "licenses/THIRD_PARTY_NOTICES")
            != (root / "THIRD_PARTY_NOTICES").read_bytes()
        ):
            raise ValueError("wheel third-party notices differ from source")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parents[1]
    )
    parser.add_argument("--sbom", type=Path)
    parser.add_argument("--write-notices", action="store_true")
    parser.add_argument(
        "--source-only",
        action="store_true",
        help="Check source and dependency inventories only",
    )
    parser.add_argument("--core-wheel", type=Path)
    parser.add_argument("--ui-wheel", type=Path)
    parser.add_argument("--dist", type=Path)
    args = parser.parse_args(argv)
    artifacts = [args.core_wheel, args.ui_wheel, args.dist]
    if (args.source_only and any(artifacts)) or (
        not args.source_only and not all(artifacts)
    ):
        parser.error(
            "provide both wheels and the production dist, or select --source-only"
        )
    root = args.root.resolve(strict=True)
    policy = read_json(root / DATA / "policy.json")
    audit = ContentAudit(policy)
    bom = inventory(root, policy)
    audit_source(root, audit, candidate=not args.source_only)
    frontend = root / "frontend"
    ui_notices = (frontend / "notices" / UI_NOTICES).read_bytes()
    package_lock = (frontend / "package-lock.json").read_bytes()
    if ui_notices.splitlines()[1:2] != [
        f"npm package-lock.json SHA-256 {sha256(package_lock).hexdigest()}".encode()
    ]:
        raise ValueError("frontend third-party notices do not match the npm lock")
    expected = notices(bom, ui_notices)
    target = root / "THIRD_PARTY_NOTICES"
    if args.write_notices:
        target.write_text(expected, encoding="utf-8")
    elif target.read_bytes() != expected.encode():
        raise ValueError("stale THIRD_PARTY_NOTICES")
    if not args.source_only:
        peri = frontend / "openapi.peri.sha256"
        assets = build_frontend_assets(
            args.dist,
            frontend_version=read_json(frontend / "package.json")["version"],
            package_lock_bytes=package_lock,
            openapi_bytes=(frontend / "openapi.json").read_bytes(),
            peri_api_contract_sha256=peri.read_text().strip()
            if peri.is_file()
            else None,
        )
        if assets.content.get(UI_NOTICES) != ui_notices:
            raise ValueError(
                "frontend dist third-party notices differ from reviewed license texts"
            )
        for name, content in assets.content.items():
            audit.check(name, content)
        audit_wheel(root, args.core_wheel, audit, None)
        audit_wheel(root, args.ui_wheel, audit, assets)
    if args.sbom:
        args.sbom.write_text(
            json.dumps(bom, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    print(
        f"Audited {len(bom['components'])} components ({'source only' if args.source_only else 'source, dist and both wheels'})."
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as error:
        sys.exit(str(error))
