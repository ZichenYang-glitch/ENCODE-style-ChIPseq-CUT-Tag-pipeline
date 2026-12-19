"""Print one ENCODE Bowtie2 prefix declaration for offline review."""

import argparse
import hashlib
import json
from pathlib import Path

from prepare import IDENT_RE, REFERENCE_CONTRACT, valid_reference_path


def declaration(root, prefix, name, version, assembly):
    if not IDENT_RE.fullmatch(name) or not IDENT_RE.fullmatch(version) or not assembly.strip():
        raise ValueError("expected a reference name, version ID and assembly")
    if not valid_reference_path(prefix) or any(c in prefix for c in ":?#\r\n\t"):
        raise ValueError("expected a root-relative Bowtie2 prefix")
    root = root.absolute()
    index = root / prefix
    if index.parent.resolve(strict=True) != index.parent:
        raise ValueError("expected an unlinked index directory")
    files = sorted(p for p in index.parent.iterdir()
                   if p.name.startswith(index.name + ".") and p.suffix in (".bt2", ".bt2l"))
    suffixes = ("1", "2", "3", "4", "rev.1", "rev.2")
    if len(files) != 6 or files != [Path(f"{index}.{s}{files[0].suffix}") for s in suffixes]:
        raise ValueError("expected six matching .bt2 or .bt2l files")
    members = []
    for path in files:
        if path.is_symlink() or not path.is_file() or path.stat().st_nlink != 1:
            raise ValueError("expected unlinked regular index files")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                digest.update(chunk)
            members.append(dict(slot="index", relative_path=str(path.relative_to(root)),
                                size_bytes=stream.tell(), sha256=digest.hexdigest()))
    # The member schema contains only fixed ASCII keys, strings and exact
    # integer byte counts. Use compact sorted UTF-8 for its JCS digest.
    encoded = json.dumps(members, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()
    return dict(name=name, version=version, assembly=assembly, contract=REFERENCE_CONTRACT,
                slots={"index": dict(kind="prefix", relative_path=prefix)}, members=members,
                closure_sha256=hashlib.sha256(encoded).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--reference-root", type=Path, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--assembly", required=True)
    args = parser.parse_args()
    try:
        result = declaration(args.reference_root, args.prefix, args.name, args.version, args.assembly)
    except (OSError, RuntimeError, ValueError) as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))
