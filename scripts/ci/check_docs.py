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
            or str(doc) in ACTIVE
            or doc.name.endswith("-v1-spec.md")
            or str(doc) in changed
        ):
            continue
        for block in parser.parse(doc.read_text()):
            for token in block.children or ():
                dest = token.attrGet("href") or token.attrGet("src")
                if not dest:
                    continue
                url = urlsplit(dest)
                if url.scheme or url.netloc or not url.path:
                    continue
                target = (doc.parent / unquote(url.path)).resolve()
                if not target.is_relative_to(Path.cwd()) or not target.exists():
                    errors.append(f"{doc}:{block.map[0] + 1}: {dest}")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    check()
