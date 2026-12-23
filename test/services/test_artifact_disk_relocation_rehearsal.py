"""IRENE-33: resume a scratch-to-durable copy without changing the saved link."""

from __future__ import annotations

import errno
import json
import os
from pathlib import Path
import shutil
import threading

import pytest

from encode_pipeline.platform.adapters import (
    ExtractedArtifactCandidate,
    WorkflowInputs,
)
from encode_pipeline.platform.result_generations import (
    build_artifact_descriptor_revision,
    build_artifact_path_identity,
)
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services.artifact_disk_relocation import (
    MAX_RELOCATION_BYTES,
    PUBLIC_BYTES_MISMATCH,
    PUBLIC_PERMISSION_MISMATCH,
    PUBLIC_UNAVAILABLE,
    ArtifactDiskRelocation,
    ArtifactDiskRelocationError,
    DownloadRelocation,
    RelocationJournal,
    lookup_switched_download,
)
from encode_pipeline.services import artifact_downloads as artifact_downloads_module
from encode_pipeline.services import artifact_disk_relocation as relocation_module
from encode_pipeline.services.artifact_extraction import ArtifactExtractionService
from test_artifact_extraction import ArtifactAdapter, _project

RELATIVE_PATH = "results/browser/sample_peaks.narrowPeak"
SOURCE_CONTENT = b"chr1\t100\t200\tpeak-a\t50\t+\nchr1\t300\t450\tpeak-b\t80\t+\n"
REPLACEMENT_CONTENT = b"chr1\t100\t200\tpeak-Z\t99\t+\nchr1\t300\t450\tpeak-Y\t99\t+\n"
SOURCE_MODE = 0o640
OUTPUT_TYPE = "macs3_peak"


class _InterruptCommit(ArtifactDiskRelocation):
    """Leave a partial durable file and stop before the copy stage commits."""

    def _commit_payload(self, destination: Path, content: bytes, mode: int) -> None:
        del content, mode
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.with_name(destination.name + ".partial").write_bytes(b"PARTIAL")
        raise OSError(errno.EIO, "interrupted")


def _current_binding(path: Path) -> tuple[str, str]:
    infos: list[os.stat_result] = []
    current = Path("/")
    for component in path.parts[1:]:
        current /= component
        infos.append(os.stat(current, follow_symlinks=False))
    file_info = infos[-1]
    file_identity = (
        file_info.st_dev,
        file_info.st_ino,
        file_info.st_mode,
        file_info.st_nlink,
        file_info.st_uid,
        file_info.st_gid,
        file_info.st_size,
        file_info.st_mtime_ns,
        file_info.st_ctime_ns,
    )
    revision = build_artifact_descriptor_revision(
        output_type=OUTPUT_TYPE,
        relative_path=RELATIVE_PATH,
        descriptor_identity=":".join(str(value) for value in file_identity),
    )
    path_identity = build_artifact_path_identity(
        parent_identities=tuple(
            (info.st_dev, info.st_ino, info.st_mode) for info in infos[:-1]
        ),
        file_identity=file_identity,
    )
    return revision, path_identity


def test_scratch_change_before_copy_does_not_publish(tmp_path: Path) -> None:
    source_root = tmp_path / "scratch"
    durable_root = tmp_path / "durable"
    target = source_root / "run-1" / RELATIVE_PATH
    target.parent.mkdir(parents=True)
    target.write_bytes(SOURCE_CONTENT)
    os.chmod(target, SOURCE_MODE)
    revision, path_identity = _current_binding(target)
    relocation = ArtifactDiskRelocation(
        source_root=source_root,
        durable_root=durable_root,
    )
    relocation.capture(
        run_id="run-1",
        artifact_id="artifact-1",
        generation="artifactgen-" + "ab" * 32,
        revision=revision,
        relative_path=RELATIVE_PATH,
        output_type=OUTPUT_TYPE,
        path_identity=path_identity,
        expected_size=len(SOURCE_CONTENT),
        content=SOURCE_CONTENT,
        mode=SOURCE_MODE,
    )
    target.write_bytes(b"changed\n")
    os.chmod(target, SOURCE_MODE)

    try:
        relocation.resume(run_id="run-1", artifact_id="artifact-1")
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_source_changed"
    else:
        raise AssertionError("changed scratch bytes were copied")

    assert relocation.load("run-1", "artifact-1").stage == "copying"
    payload = relocation.payload_file("run-1", "artifact-1")
    assert not payload.exists()
    payload.parent.mkdir(parents=True, exist_ok=True)
    payload.write_bytes(b"PARTIAL")
    decision = lookup_switched_download(
        durable_root,
        run_id="run-1",
        artifact_id="artifact-1",
        generation="artifactgen-" + "ab" * 32,
        revision=revision,
        relative_path=RELATIVE_PATH,
        size_bytes=len(SOURCE_CONTENT),
    )
    assert decision.kind == "absent"


def _capture_small(tmp_path: Path) -> tuple[ArtifactDiskRelocation, RelocationJournal]:
    source_root = tmp_path / "scratch"
    durable_root = tmp_path / "durable"
    target = source_root / "run-1" / RELATIVE_PATH
    target.parent.mkdir(parents=True)
    target.write_bytes(SOURCE_CONTENT)
    os.chmod(target, SOURCE_MODE)
    revision, path_identity = _current_binding(target)
    relocation = ArtifactDiskRelocation(
        source_root=source_root,
        durable_root=durable_root,
    )
    journal = relocation.capture(
        run_id="run-1",
        artifact_id="artifact-1",
        generation="artifactgen-" + "ab" * 32,
        revision=revision,
        relative_path=RELATIVE_PATH,
        output_type=OUTPUT_TYPE,
        path_identity=path_identity,
        expected_size=len(SOURCE_CONTENT),
        content=SOURCE_CONTENT,
        mode=SOURCE_MODE,
    )
    return relocation, journal


def test_directory_layers_reject_symlinks_before_writing_outside(
    tmp_path: Path,
) -> None:
    outside = tmp_path / "outside"
    outside.mkdir()
    durable = tmp_path / "durable"
    durable.mkdir()
    (durable / "journals").symlink_to(outside, target_is_directory=True)
    source_root = tmp_path / "scratch"
    target = source_root / "run-1" / RELATIVE_PATH
    target.parent.mkdir(parents=True)
    target.write_bytes(SOURCE_CONTENT)
    os.chmod(target, SOURCE_MODE)
    revision, path_identity = _current_binding(target)
    relocation = ArtifactDiskRelocation(
        source_root=source_root,
        durable_root=durable,
    )
    try:
        relocation.capture(
            run_id="run-1",
            artifact_id="artifact-1",
            generation="artifactgen-" + "ab" * 32,
            revision=revision,
            relative_path=RELATIVE_PATH,
            output_type=OUTPUT_TYPE,
            path_identity=path_identity,
            expected_size=len(SOURCE_CONTENT),
            content=SOURCE_CONTENT,
            mode=SOURCE_MODE,
        )
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_source_unavailable"
    else:
        raise AssertionError("journal write followed a symlinked journals directory")
    assert list(outside.iterdir()) == []

    (durable / "journals").unlink()
    relocation, _journal = _capture_small(tmp_path / "payload-case")
    payload_root = tmp_path / "payload-case" / "durable" / "payload" / "run-1"
    payload_root.mkdir(parents=True)
    (payload_root / "results").symlink_to(outside, target_is_directory=True)
    try:
        relocation.resume(run_id="run-1", artifact_id="artifact-1")
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_source_unavailable"
    else:
        raise AssertionError("copy followed a symlinked results directory")
    assert list(outside.iterdir()) == []
    assert (
        tmp_path / "payload-case" / "scratch" / "run-1" / RELATIVE_PATH
    ).read_bytes() == (SOURCE_CONTENT)


def test_switched_fifo_fails_without_blocking(tmp_path: Path) -> None:
    relocation, journal = _capture_small(tmp_path)
    assert relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "copied"
    assert (
        relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "verified"
    )
    assert (
        relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "switched"
    )
    payload = relocation.payload_file("run-1", "artifact-1")
    payload.unlink()
    os.mkfifo(payload)
    holder: dict[str, object] = {}

    def read() -> None:
        try:
            holder["decision"] = lookup_switched_download(
                tmp_path / "durable",
                run_id="run-1",
                artifact_id="artifact-1",
                generation=journal.generation,
                revision=journal.revision,
                relative_path=RELATIVE_PATH,
                size_bytes=journal.size_bytes,
            )
        except Exception as exc:  # noqa: BLE001 - the thread must not hang the test
            holder["error"] = exc

    worker = threading.Thread(target=read, daemon=True)
    worker.start()
    worker.join(2)
    assert not worker.is_alive()
    assert "error" not in holder
    decision = holder["decision"]
    assert getattr(decision, "kind") == "reject"
    assert getattr(decision, "reason_code") == PUBLIC_UNAVAILABLE


def test_capture_rejects_oversized_file_before_reading_it(
    tmp_path: Path,
    monkeypatch,
) -> None:
    reads: list[int] = []

    def refuse_read(nodes, expected_size: int) -> bytes:
        del nodes
        reads.append(expected_size)
        raise AssertionError("relocation read past the size cap")

    monkeypatch.setattr(
        artifact_downloads_module,
        "_read_bounded_content",
        refuse_read,
    )
    scratch = tmp_path / "scratch"
    durable = tmp_path / "durable"
    project = scratch / "project"
    _project(project)
    candidate = ExtractedArtifactCandidate(
        output_type="macs3_peak",
        relative_path=RELATIVE_PATH,
        mime_type="text/tab-separated-values",
        metadata={"catalog_id": "macs3_peak", "scope": "project"},
    )
    adapter = ArtifactAdapter((candidate,))
    adapter.identity_root = project
    registry = WorkflowRegistry([adapter])
    from encode_pipeline.services.defaults import (
        create_default_run_service,
        create_default_workflow_build_identity_provider,
    )
    from encode_pipeline.services.artifact_downloads import ArtifactDownloadService

    run_service = create_default_run_service(registry)
    builds = create_default_workflow_build_identity_provider(
        registry, project_root=project
    )
    workspace = scratch / "workspaces"
    downloads = ArtifactDownloadService(
        run_service=run_service, workspace_root=workspace, relocation_root=durable
    )
    run_id = run_service.create_run("fake", WorkflowInputs(config={})).run_id
    run_service.transition_run(run_id, RunStatus.VALIDATING)
    identity = builds.capture("fake").value
    run_service.complete_preflight(run_id, identity)
    for status in (RunStatus.QUEUED, RunStatus.RUNNING, RunStatus.SUCCEEDED):
        run_service.transition_run(run_id, status)
    source = workspace / run_id / RELATIVE_PATH
    source.parent.mkdir(parents=True)
    source.write_bytes(b"")
    os.truncate(source, MAX_RELOCATION_BYTES + 1)
    os.chmod(source, SOURCE_MODE)
    extraction = ArtifactExtractionService(
        run_service=run_service,
        registry=registry,
        build_identity_provider=builds,
        workspace_root=workspace,
    )
    extracted = extraction.extract(run_id)
    assert extracted.is_success, extracted.issues
    artifact = extracted.value[0]
    generation = run_service.get_result_state(run_id).artifact_generation
    assert generation is not None
    try:
        downloads.capture_relocation(
            ArtifactDiskRelocation(
                source_root=workspace,
                durable_root=durable,
            ),
            run_id=run_id,
            artifact_id=artifact.artifact_id,
            expected_generation=generation,
            expected_revision=artifact.revision,
        )
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_too_large"
    else:
        raise AssertionError("oversized artifact was copied")
    assert reads == []
    journal = durable / "journals" / run_id / f"{artifact.artifact_id}.json"
    assert not journal.exists()


def _switch_small(tmp_path: Path) -> tuple[ArtifactDiskRelocation, RelocationJournal]:
    relocation, journal = _capture_small(tmp_path)
    for stage in ("copied", "verified", "switched"):
        assert (
            relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == stage
        )
    return relocation, journal


def _lookup_small(tmp_path: Path, journal: RelocationJournal) -> DownloadRelocation:
    return lookup_switched_download(
        tmp_path / "durable",
        run_id="run-1",
        artifact_id="artifact-1",
        generation=journal.generation,
        revision=journal.revision,
        relative_path=RELATIVE_PATH,
        size_bytes=journal.size_bytes,
    )


def test_verify_and_download_do_not_follow_managed_symlinks(tmp_path: Path) -> None:
    relocation, journal = _capture_small(tmp_path)
    assert relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "copied"
    durable = tmp_path / "durable"
    outside_payload = tmp_path / "outside-payload"
    copied = outside_payload / "run-1" / RELATIVE_PATH
    copied.parent.mkdir(parents=True)
    copied.write_bytes(SOURCE_CONTENT)
    os.chmod(copied, SOURCE_MODE)
    payload = durable / "payload"
    held = durable / "payload-real"
    payload.rename(held)
    payload.symlink_to(outside_payload, target_is_directory=True)
    try:
        relocation.resume(run_id="run-1", artifact_id="artifact-1")
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_source_unavailable"
    else:
        raise AssertionError("verify followed a symlinked payload directory")
    payload.unlink()
    held.rename(payload)
    assert (
        relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "verified"
    )
    assert (
        relocation.resume(run_id="run-1", artifact_id="artifact-1").stage == "switched"
    )

    leaked = tmp_path / "leaked-payload"
    leaked_file = leaked / "run-1" / RELATIVE_PATH
    leaked_file.parent.mkdir(parents=True)
    leaked_file.write_bytes(b"chr1\t1\t2\toutside\t1\t+\n")
    os.chmod(leaked_file, SOURCE_MODE)
    payload.rename(held)
    payload.symlink_to(leaked, target_is_directory=True)
    decision = _lookup_small(tmp_path, journal)
    assert decision.kind == "reject"
    assert decision.reason_code == PUBLIC_UNAVAILABLE
    assert b"outside" not in decision.content
    payload.unlink()
    held.rename(payload)
    assert _lookup_small(tmp_path, journal).kind == "serve"

    outside_journals = tmp_path / "outside-journals"
    shutil.copytree(durable / "journals", outside_journals)
    journals = durable / "journals"
    journals_held = durable / "journals-real"
    journals.rename(journals_held)
    journals.symlink_to(outside_journals, target_is_directory=True)
    followed = _lookup_small(tmp_path, journal)
    assert followed.kind == "reject"
    assert followed.reason_code == PUBLIC_UNAVAILABLE
    try:
        relocation.load("run-1", "artifact-1")
    except ArtifactDiskRelocationError as exc:
        assert exc.reason_code == "relocation_journal_invalid"
    else:
        raise AssertionError("resume read followed a symlinked journals directory")


def test_switched_journal_fifo_fails_without_blocking(tmp_path: Path) -> None:
    _relocation, journal = _switch_small(tmp_path)
    journal_path = tmp_path / "durable" / "journals" / "run-1" / "artifact-1.json"
    journal_path.unlink()
    os.mkfifo(journal_path)
    holder: dict[str, object] = {}

    def read() -> None:
        try:
            holder["decision"] = _lookup_small(tmp_path, journal)
        except Exception as exc:  # noqa: BLE001 - the thread must not hang the test
            holder["error"] = exc

    worker = threading.Thread(target=read, daemon=True)
    worker.start()
    worker.join(2)
    assert not worker.is_alive()
    assert "error" not in holder
    decision = holder["decision"]
    assert getattr(decision, "kind") == "reject"
    assert getattr(decision, "reason_code") == PUBLIC_UNAVAILABLE


@pytest.mark.parametrize(
    "damage",
    [
        b"\xff",
        b"[1]",
        {"scheme": "unsupported"},
        {"stage": "unknown"},
        {"generation": "unversioned"},
        {"artifact_id": "another-artifact"},
        {"relative_path": "results"},
        {"size_bytes": True},
        {"size_bytes": -1},
        {"mode": 0o1000},
        {"content_sha256": "invalid"},
    ],
)
def test_switched_download_rejects_an_invalid_journal_seal(
    tmp_path: Path, damage
) -> None:
    relocation, journal = _switch_small(tmp_path)
    journal_path = (
        tmp_path
        / "durable"
        / "journals"
        / journal.run_id
        / f"{journal.artifact_id}.json"
    )
    valid = journal_path.read_bytes()
    if isinstance(damage, bytes):
        journal_path.write_bytes(damage)
    else:
        journal_path.write_text(
            json.dumps(json.loads(valid) | damage), encoding="utf-8"
        )

    decision = _lookup_small(tmp_path, journal)
    assert (decision.kind, decision.reason_code, decision.content) == (
        "reject",
        PUBLIC_UNAVAILABLE,
        b"",
    )
    with pytest.raises(ArtifactDiskRelocationError) as failure:
        relocation.resume(run_id=journal.run_id, artifact_id=journal.artifact_id)
    assert failure.value.reason_code in {
        "relocation_identity_invalid",
        "relocation_journal_invalid",
    }
    journal_path.write_bytes(valid)
    assert _lookup_small(tmp_path, journal).content == SOURCE_CONTENT


@pytest.mark.parametrize("fault", ["missing-source", "permission", "revision", "path"])
def test_capture_refuses_mismatched_index_evidence_without_creating_journal(
    tmp_path: Path, fault
) -> None:
    source_root = tmp_path / "scratch"
    durable_root = tmp_path / "durable"
    source = source_root / "run-1" / RELATIVE_PATH
    source.parent.mkdir(parents=True)
    source.write_bytes(SOURCE_CONTENT)
    source.chmod(SOURCE_MODE)
    revision, path_identity = _current_binding(source)
    args = {
        "run_id": "run-1",
        "artifact_id": "artifact-1",
        "generation": "artifactgen-" + "ab" * 32,
        "revision": revision,
        "relative_path": RELATIVE_PATH,
        "output_type": OUTPUT_TYPE,
        "path_identity": path_identity,
        "expected_size": len(SOURCE_CONTENT),
        "content": SOURCE_CONTENT,
        "mode": SOURCE_MODE,
    }
    capture = ArtifactDiskRelocation(source_root=source_root, durable_root=durable_root)
    if fault == "missing-source":
        source.unlink()
        reason = "relocation_source_unavailable"
    elif fault == "permission":
        args["mode"] = SOURCE_MODE ^ 0o020
        reason = "relocation_source_changed"
    elif fault == "revision":
        args["revision"] = "artifactrev-" + "ee" * 32
        reason = "relocation_indexed_revision_mismatch"
    else:
        other = source.with_name("other-file")
        other.write_bytes(SOURCE_CONTENT)
        _, args["path_identity"] = _current_binding(other)
        reason = "relocation_path_identity_mismatch"
    with pytest.raises(ArtifactDiskRelocationError) as failure:
        capture.capture(**args)
    assert failure.value.reason_code == reason
    assert not (durable_root / "journals" / "run-1" / "artifact-1.json").exists()


@pytest.mark.parametrize(
    ("change", "reason"),
    [
        ("short-read", PUBLIC_BYTES_MISMATCH),
        ("resize", PUBLIC_BYTES_MISMATCH),
        ("rewrite", PUBLIC_BYTES_MISMATCH),
        ("chmod", PUBLIC_PERMISSION_MISMATCH),
    ],
)
def test_switched_download_rechecks_the_seal_during_a_read(
    tmp_path: Path, monkeypatch, change, reason
) -> None:
    relocation, journal = _switch_small(tmp_path)
    payload = relocation.payload_file(journal.run_id, journal.artifact_id)
    observed = payload.stat()
    read_exact = relocation_module._read_exact
    changed = False

    def read_during_change(descriptor, size):
        nonlocal changed
        current = os.fstat(descriptor)
        if changed or (current.st_dev, current.st_ino) != (
            observed.st_dev,
            observed.st_ino,
        ):
            return read_exact(descriptor, size)

        changed = True
        if change == "short-read":
            payload.write_bytes(b"")
            return read_exact(descriptor, size)
        content = read_exact(descriptor, size)
        if change == "resize":
            payload.write_bytes(b"shorter")
        elif change == "rewrite":
            payload.write_bytes(REPLACEMENT_CONTENT)
        else:
            payload.chmod(SOURCE_MODE ^ 0o020)
        return content

    monkeypatch.setattr(relocation_module, "_read_exact", read_during_change)
    response = _lookup_small(tmp_path, journal)
    assert changed is True
    assert (response.kind, response.reason_code, response.content) == (
        "reject",
        reason,
        b"",
    )
    assert relocation.load(journal.run_id, journal.artifact_id).stage == "switched"


def test_durable_permission_mismatch_blocks_switch_until_restored(
    tmp_path: Path,
) -> None:
    relocation, journal = _capture_small(tmp_path)
    identity = {"run_id": journal.run_id, "artifact_id": journal.artifact_id}
    assert relocation.resume(**identity).stage == "copied"
    payload = relocation.payload_file(**identity)
    payload.chmod(SOURCE_MODE ^ 0o020)
    with pytest.raises(ArtifactDiskRelocationError) as failure:
        relocation.resume(**identity)
    assert failure.value.reason_code == "relocation_permission_mismatch"
    assert relocation.load(**identity).stage == "copied"
    payload.chmod(SOURCE_MODE)
    assert relocation.resume(**identity).stage == "verified"
    assert relocation.resume(**identity).stage == "switched"
    with pytest.raises(ArtifactDiskRelocationError) as failure:
        relocation.copy(**identity)
    assert failure.value.reason_code == "relocation_already_switched"
    assert _lookup_small(tmp_path, journal).content == SOURCE_CONTENT
