"""Measure the Vite entry's static import closure and every delivered dist file."""

import gzip
import json
from pathlib import Path


def check(root):
    manifest_path = root / ".vite/manifest.json"
    manifest = json.loads(manifest_path.read_text())
    all_sizes = {
        str(p.relative_to(root)): len(gzip.compress(p.read_bytes(), mtime=0))
        for p in root.rglob("*")
        if p.is_file() and p != manifest_path
    }
    visited, files = set(), set()

    def visit(key):
        if key in visited:
            return
        visited.add(key)
        chunk = manifest[key]
        files.update([chunk["file"], *chunk.get("css", [])])
        for dep in chunk.get("imports", []):
            visit(dep)

    if not manifest["index.html"].get("isEntry"):
        raise SystemExit("Missing index.html entry")
    visit("index.html")
    initial = sum(all_sizes[p] for p in files)
    total = sum(all_sizes.values())
    for name, size in sorted(all_sizes.items()):
        print(f"{name}: {(root / name).stat().st_size} raw, {size} gzip")
    print(f"First load: {initial} gzip bytes. Full distribution: {total} gzip bytes.")
    if total > 3_000_000 or initial > 650_000 or total >= 1_500_000:
        raise SystemExit("SPA gzip budget exceeded")


if __name__ == "__main__":
    check(Path("frontend/dist"))
