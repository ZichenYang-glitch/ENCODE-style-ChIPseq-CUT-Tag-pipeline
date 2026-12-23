"""Derivative identity, byte ranges, and browser session states."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from encode_pipeline.services.browser_bytes import (
    BrowserByteError,
    iter_plan_bytes,
    parse_byte_range,
)
from encode_pipeline.services.browser_store import (
    BrowserStoreError,
    derivative_directory,
    iter_descriptor,
    open_derivative,
    read_derivative_summary,
    write_derivative,
)


def _fds() -> set[int]:
    return {int(name) for name in os.listdir("/proc/self/fd") if name.isdigit()}


def _derivative_descriptors() -> list[str]:
    found: list[str] = []
    for name in os.listdir("/proc/self/fd"):
        try:
            linked = os.readlink(f"/proc/self/fd/{name}")
        except OSError:
            continue
        if "browser-derivatives" in linked:
            found.append(linked)
    return found


def _store(
    tmp_path: Path, *, data: bytes = b"display-bytes", index: bytes = b"index-bytes"
):
    provenance = {
        "kind": "peak",
        "source_revision": "rev-1",
        "data_size": len(data),
        "index_size": len(index),
    }
    public = write_derivative(
        tmp_path,
        "run-1",
        "artifact-peak",
        "rev-1",
        data=data,
        index=index,
        provenance=provenance,
    )
    return public


def test_stored_derivative_reads_back_and_releases_its_descriptors(
    tmp_path: Path,
) -> None:
    data = b"display-bytes"
    index = b"index-bytes"
    before = _fds()
    public = _store(tmp_path, data=data, index=index)
    assert "device" not in public
    assert "index_stamp" not in public
    opened = open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)
    assert b"".join(iter_descriptor(opened.descriptor, 0, opened.size)) == data
    opened.close()
    opened.close()
    indexed = open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=True)
    assert b"".join(iter_descriptor(indexed.descriptor, 0, indexed.size)) == index
    indexed.close()
    assert _fds() == before


def test_changed_missing_linked_or_invalid_derivatives_are_refused(
    tmp_path: Path,
) -> None:
    before = _fds()
    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    data_path = directory / "track.gz"
    replacement = directory / "replacement"
    replacement.write_bytes(b"replaced-display")
    os.replace(replacement, data_path)
    with pytest.raises(BrowserStoreError, match="derivative_changed"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    summary = json.loads((directory / "provenance.json").read_text(encoding="ascii"))
    summary["data_size"] = int(summary["data_size"]) + 1
    (directory / "provenance.json").write_text(
        json.dumps(summary),
        encoding="ascii",
    )
    with pytest.raises(BrowserStoreError, match="derivative_changed"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    (directory / "track.gz").unlink()
    with pytest.raises(BrowserStoreError, match="derivative_missing"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    target = directory / "elsewhere"
    target.write_bytes(b"other")
    data_path = directory / "track.gz"
    data_path.unlink()
    data_path.symlink_to(target.name)
    with pytest.raises(BrowserStoreError, match="derivative_missing"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    (directory / "provenance.json").write_bytes(b"\xff")
    with pytest.raises(BrowserStoreError, match="derivative_invalid"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    summary = json.loads((directory / "provenance.json").read_text(encoding="ascii"))
    summary.pop("device")
    (directory / "provenance.json").write_text(
        json.dumps(summary),
        encoding="ascii",
    )
    with pytest.raises(BrowserStoreError, match="derivative_changed"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)

    summary["index_stamp"] = "not-a-stamp"
    (directory / "provenance.json").write_text(json.dumps(summary), encoding="ascii")
    with pytest.raises(BrowserStoreError, match="derivative_invalid"):
        open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=True)

    link = tmp_path / "linked-root"
    link.symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(BrowserStoreError, match="derivative_invalid"):
        write_derivative(
            link,
            "run-2",
            "artifact-peak",
            "rev-2",
            data=b"a",
            index=b"b",
            provenance={"kind": "peak"},
        )
    assert _fds() == before


def test_summary_reader_ignores_missing_linked_and_broken_provenance(
    tmp_path: Path,
) -> None:
    assert read_derivative_summary(tmp_path, "missing", "artifact", "rev") is None
    _store(tmp_path)
    directory = derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1")
    summary = read_derivative_summary(tmp_path, "run-1", "artifact-peak", "rev-1")
    assert summary is not None
    assert "inode" not in summary
    provenance = directory / "provenance.json"
    provenance.unlink()
    provenance.symlink_to(directory / "track.gz")
    assert read_derivative_summary(tmp_path, "run-1", "artifact-peak", "rev-1") is None
    provenance.unlink()
    provenance.write_text("[]", encoding="ascii")
    assert read_derivative_summary(tmp_path, "run-1", "artifact-peak", "rev-1") is None


def test_truncated_open_derivative_is_not_a_short_success(tmp_path: Path) -> None:
    before = _fds()
    payload = b"display-bytes"
    _store(tmp_path, data=payload)
    opened = open_derivative(tmp_path, "run-1", "artifact-peak", "rev-1", index=False)
    os.truncate(
        derivative_directory(tmp_path, "run-1", "artifact-peak", "rev-1") / "track.gz",
        0,
    )
    with pytest.raises(BrowserStoreError, match="derivative_changed"):
        b"".join(iter_descriptor(opened.descriptor, 0, opened.size))
    opened.close()
    assert _fds() == before


def test_byte_parser_rejects_empty_and_inverted_ranges() -> None:
    assert parse_byte_range(None, 4) is None
    with pytest.raises(BrowserByteError, match="invalid_range"):
        parse_byte_range("bytes=-", 0)
    with pytest.raises(BrowserByteError, match="unsatisfiable_range"):
        parse_byte_range("bytes=3-1", 4)
    selected = parse_byte_range("bytes=-2", 4)
    assert selected is not None
    assert (selected.start, selected.end) == (2, 3)

    class _Plan:
        def __init__(self) -> None:
            self._content = b"ab"
            self.size_bytes = 4
            self.closed = False

        def close(self) -> None:
            self.closed = True

    plan = _Plan()
    with pytest.raises(BrowserByteError, match="short_read"):
        list(iter_plan_bytes(plan, None))
    assert plan.closed
