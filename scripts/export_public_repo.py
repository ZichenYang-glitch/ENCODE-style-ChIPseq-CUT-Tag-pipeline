#!/usr/bin/env python3
"""Export a local HelixWeave candidate from one committed tree (Python 3.12+)."""

from __future__ import annotations

import argparse
from fnmatch import fnmatchcase
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
from urllib.parse import unquote, urlsplit


# The operator schemas, scripts and contract tests are consumers of the same
# private deployment system. Historical evidence checks require the internal docs.
EXCLUSIONS = (
    "scripts/peri_a0*",
    "docs/development",
    "src/encode_pipeline/deployment",
    "test/deployment",
    "src/encode_pipeline/frontend_assets/static",
    "src/encode_pipeline/frontend_assets/asset-manifest.json",
    "src/encode_pipeline/contracts/deployment",
    "scripts/bootstrap_helixweave_operator.py",
    "scripts/prepare_deployment_gate.py",
    "test/packaging/test_operator_distribution.py",
    "test/scripts/test_peri_a0_reproduce_plan.py",
    "scripts/check_scientific_workflow_evidence.py",
    "test/scripts/test_scientific_workflow_evidence.py",
    "test/docs/test_internal_development_guides.py",
)
# Current public entry points for topics also covered in internal handbooks.
PUBLIC_GUIDES = {
    "adapter-conformance.md": "docs/architecture/adapter-sdk-v1-spec.md",
    "local-platform-runtime.md": "README.md#source-checkout-trial",
    "hitrac-preprocess-operations.md": "config/hitrac_preprocess/README.md",
    "harness.md": "README.md#development-and-testing",
    "coverage-policy.md": ".github/workflows/ci.yml",
    "development-workflow.md": "AGENTS.md",
    "local-trial-server-readiness-gap.md": "README.md#current-limits",
    "public-release-m1-spec.md": "docs/release-checks/public-export.md",
}
_MARKDOWN = re.compile(
    r"(?P<fence>^(?P<delimiter>`{3,}|~{3,})[^\n]*\n.*?^(?P=delimiter)[ \t]*$)"
    r"|!?\[(?P<label>[^\]\n]*)\]\((?P<dest><[^>]+>|[^)\s]+)(?:[ \t]+\"[^\"]*\")?\)"
    r"|(?P<ref>^\s*\[[^\]\n]+\]:[ \t]*)(?P<refdest><[^>]+>|\S+)"
    r"|`(?P<code>[^`\n]+)`",
    re.MULTILINE | re.DOTALL,
)


def excluded(relative: str) -> bool:
    return any(
        fnmatchcase(relative, pattern) or relative.startswith(pattern + "/")
        for pattern in EXCLUSIONS
    )


def public_markdown(path: Path, root: Path) -> str:
    def replace(match: re.Match[str]) -> str:
        original = match[0]
        if match["fence"]:
            return original
        code = match["code"]
        if code:
            relative = re.split(r"[:#]", code, maxsplit=1)[0].rstrip("/")
            if excluded(relative):
                return f"{Path(relative).name} (internal)"
            return original
        raw = match["dest"] or match["refdest"]
        parsed = urlsplit(raw.strip("<>"))
        if parsed.scheme or parsed.netloc or not parsed.path:
            return original
        target = (path.parent / unquote(parsed.path)).resolve()
        relative = target.relative_to(root).as_posix()
        if not excluded(relative):
            if not target.exists():
                raise ValueError(f"broken link in {path.relative_to(root)}: {raw}")
            return original
        guide = PUBLIC_GUIDES.get(target.name)
        if guide:
            destination, _, anchor = guide.partition("#")
            if not (root / destination).is_file():
                raise ValueError(f"missing public guide {destination}")
            url = os.path.relpath(root / destination, path.parent)
            return original.replace(raw, url + ("#" + anchor if anchor else ""))
        if match["ref"]:
            raise ValueError(f"reference definition needs a public guide: {relative}")
        return match["label"].strip("`").split("/")[-1] + " (internal)"

    markdown = path.read_text(encoding="utf-8")
    markdown = re.sub(
        r"(?ms)^<!-- lab-distribution -->\n.*?^<!-- /lab-distribution -->\n\n?",
        "",
        markdown,
    )
    return _MARKDOWN.sub(replace, markdown)


def calibrate(root: Path) -> None:
    project = root / "pyproject.toml"
    metadata = project.read_text()
    metadata = re.sub(
        r'^"encode_pipeline\.(?:contracts\.deployment|deployment\.templates)" = .*\n',
        "",
        metadata,
        flags=re.MULTILINE,
    )
    # Keep any future exclusions that also apply to the public tree.
    metadata = re.sub(
        r'^    (?:# Explicit frozen Peri A0.*|"scripts/peri_a0.*)\n',
        "",
        metadata,
        flags=re.MULTILINE,
    )
    project.write_text(metadata.replace("extend-exclude = [\n]\n", ""))
    manifest = root / "MANIFEST.in"
    if manifest.is_file():
        # The generated UI files are absent at export, but must enter a later sdist.
        manifest.write_text(
            "".join(
                line
                for line in manifest.read_text().splitlines(keepends=True)
                if line.split()
                != ["include", "scripts/bootstrap_helixweave_operator.py"]
            )
        )
    attributes = root / ".gitattributes"
    if attributes.is_file():
        attributes.write_text(
            "".join(
                line
                for line in attributes.read_text().splitlines(keepends=True)
                if not any(excluded(token) for token in line.split())
            )
        )
    for path in sorted(root.rglob("*.md")):
        rendered = public_markdown(path, root)
        path.write_text(rendered, encoding="utf-8")


def export(repository: Path, revision: str, destination: Path) -> dict:
    if os.path.lexists(destination):
        raise ValueError(f"destination already exists: {destination}")
    sha = subprocess.check_output(
        ["git", "rev-parse", "--verify", "--end-of-options", revision + "^{commit}"],
        cwd=repository,
        text=True,
    ).strip()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temporary:
        stage = Path(temporary).resolve()
        root = stage / "tree"
        root.mkdir()
        archive = stage / "source.tar"
        subprocess.run(
            [
                "git",
                "archive",
                "--format=tar",
                "-o",
                str(archive),
                sha,
                "--",
                ".",
                *[f":(exclude){pattern}" for pattern in EXCLUSIONS],
            ],
            cwd=repository,
            check=True,
        )
        with tarfile.open(archive) as source:
            source.extractall(root, filter="data")
        calibrate(root)
        entries = list(root.rglob("*"))
        residual = [
            p.relative_to(root).as_posix()
            for p in entries
            if excluded(p.relative_to(root).as_posix())
        ]
        if residual:
            raise ValueError(f"excluded paths in public export: {residual}")
        for path in entries:
            if path.is_symlink() and not path.resolve(strict=True).is_relative_to(root):
                raise ValueError(
                    f"external link in public export: {path.relative_to(root)}"
                )
        receipt = {
            "source_commit": sha,
            "excluded": list(EXCLUSIONS),
            "file_count": sum(p.is_file() or p.is_symlink() for p in entries),
            "excluded_paths_present": residual,
            "markdown_links_checked": True,
        }
        root.rename(destination)
    return receipt


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--commit", default="HEAD")
    parser.add_argument("--output", type=Path, default=Path("helixweave"))
    args = parser.parse_args()
    print(
        json.dumps(
            export(Path(__file__).resolve().parents[1], args.commit, args.output),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
