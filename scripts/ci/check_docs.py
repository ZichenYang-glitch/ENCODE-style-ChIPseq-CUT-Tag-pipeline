"""Resolve repository-relative destinations in active CommonMark documents."""

from pathlib import Path
from urllib.parse import unquote, urlsplit

from markdown_it import MarkdownIt

from gate import output, tracked

FROZEN = "560565346103b3e5702e54c7b612080955e08a85"
ACTIVE = {
    "docs/development/development-workflow.md",
    "docs/development/frontend-visual-direction.md",
    "docs/development/workflow-platform-agent-roadmap.md",
    "docs/development/mixed-replicate-reproducibility-contract.md",
    "docs/development/hitrac-preprocess-contract.md",
    "docs/architecture/platform-overview.md",
    "docs/architecture/bulk-rnaseq-adapter-decision.md",
    "docs/architecture/omics-intake-bundle-consumption.md",
    "docs/development/real-execution-harness.md",
    "docs/development/upstream-coupling-ledger.md",
    "docs/development/public-release-m1-spec.md",
    "docs/developer/no-hardcoding.md",
    "docs/developer/add-output-or-assay-checklist.md",
}


def check():
    parser = MarkdownIt("commonmark").enable("table")
    changed = set(
        output("git", "diff", "--name-only", "-z", FROZEN, "--", "*.md").split("\0")
    )
    errors = []
    for doc in tracked("*.md"):
        if not (
            doc.parent in (Path("."), Path("docs"))
            or doc.parts[0] == "containers"
            or str(doc) in ACTIVE
            or doc.name.endswith("-v1-spec.md")
            or str(doc) in changed
        ):
            continue
        for block in parser.parse(doc.read_text()):
            if not block.children:
                continue
            line = block.map[0] + 1
            for token in block.children:
                if token.type in {"softbreak", "hardbreak"}:
                    line += 1
                    continue
                dest = token.attrGet("href") or token.attrGet("src")
                if not dest:
                    continue
                url = urlsplit(dest)
                if url.scheme or url.netloc or not url.path:
                    continue
                target = (doc.parent / unquote(url.path)).resolve()
                if not target.is_relative_to(Path.cwd()) or not target.exists():
                    errors.append(f"{doc}:{line}: {dest}")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    check()
