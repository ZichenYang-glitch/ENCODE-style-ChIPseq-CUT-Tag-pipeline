"""Focused composition contracts for the private real-execution runner."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from encode_pipeline.services.managed_containers import ManagedContainerCleaner
from conftest import InterruptedExecution

from .support import (
    GateSettings,
    build_acceptance_process_runner,
)


def _assert_full_trace_contract(trace_path: Path) -> None:
    content = trace_path.read_bytes()
    if not content or len(content) > 16 * 1024 * 1024:
        raise AssertionError("full acceptance trace is missing or outside its bound")
    lines = content.decode("utf-8", errors="strict").splitlines()
    header = lines[0].split("\t")
    try:
        name_index = header.index("name")
        status_index = header.index("status")
    except ValueError:
        raise AssertionError("full acceptance trace fields are incomplete") from None
    rows = [line.split("\t") for line in lines[1:] if line]
    if not rows or any(len(row) != len(header) for row in rows):
        raise AssertionError("full acceptance trace rows are malformed")
    if any(row[status_index] != "COMPLETED" for row in rows):
        raise AssertionError("full acceptance trace contains an incomplete process")
    processes = tuple(row[name_index].split(" (", 1)[0] for row in rows)
    for required in ("STAR_ALIGN", "SALMON_QUANT", "FASTQC", "SORTMERNA"):
        assert any(name.endswith(f":{required}") for name in processes)
    assert not any(
        name.endswith(
            (
                ":STAR_GENOMEGENERATE",
                ":SALMON_INDEX",
                ":SORTMERNA_INDEX",
                ":MAKE_TRANSCRIPTS_FASTA",
                ":RSEM_PREPAREREFERENCE",
            )
        )
        for name in processes
    )


def _docker_coordinates(tmp_path: Path) -> tuple[Path, Path]:
    executable = tmp_path / "bin" / "docker"
    executable.parent.mkdir()
    executable.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    executable.chmod(0o755)
    socket_path = tmp_path / "docker.sock"
    socket_path.write_text("test-only socket coordinate\n", encoding="utf-8")
    return executable, socket_path


def _write_full_trace(path: Path, processes: tuple[str, ...]) -> None:
    path.write_text(
        "name\tstatus\n"
        + "".join(f"NFCORE_RNASEQ:{name}\tCOMPLETED\n" for name in processes),
        encoding="utf-8",
    )


def test_full_trace_accepts_tagged_required_processes(tmp_path: Path) -> None:
    trace = tmp_path / "trace.txt"
    _write_full_trace(
        trace,
        (
            "STAR_ALIGN (PE1)",
            "SALMON_QUANT (PE1)",
            "FASTQC (PE1)",
            "SORTMERNA (PE1)",
        ),
    )

    _assert_full_trace_contract(trace)


@pytest.mark.parametrize(
    "process",
    ("STAR_GENOMEGENERATE", "SALMON_INDEX", "SORTMERNA_INDEX"),
)
def test_full_trace_rejects_runtime_index_builds(
    tmp_path: Path,
    process: str,
) -> None:
    trace = tmp_path / "trace.txt"
    _write_full_trace(
        trace,
        (
            "STAR_ALIGN (SE1)",
            "SALMON_QUANT (SE1)",
            "FASTQC (SE1)",
            "SORTMERNA (SE1)",
            f"{process} (tiny)",
        ),
    )

    with pytest.raises(AssertionError):
        _assert_full_trace_contract(trace)


def test_acceptance_process_runner_binds_unshare_docker_and_timeout(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    docker_executable, docker_socket = _docker_coordinates(tmp_path)
    monkeypatch.setattr(
        ManagedContainerCleaner,
        "_endpoint_identities",
        lambda _self: ((1, 2, 3), (4, 5, 6)),
    )
    settings = GateSettings(
        runtime_root=(tmp_path / "runtime").resolve(),
        fixture_manifest=(tmp_path / "fixture.json").resolve(),
        docker_executable=docker_executable,
        docker_socket=docker_socket,
    )
    binding = SimpleNamespace(
        assets=SimpleNamespace(
            network_isolation_executable=Path("/usr/bin/unshare"),
            docker_executable=docker_executable,
            docker_socket=docker_socket,
        )
    )

    runner = build_acceptance_process_runner(
        settings=settings,
        binding=binding,
        timeout_seconds=37,
        passthrough_exceptions=(InterruptedExecution,),
    )

    assert runner._allowed_executables == ("/usr/bin/unshare",)
    assert runner._timeout_seconds == 37.0
    assert runner._passthrough_exceptions == (InterruptedExecution,)
    cleaner = runner._managed_container_cleaner
    assert cleaner is not None
    assert cleaner.executable == docker_executable
    assert cleaner.unix_socket == docker_socket


def test_acceptance_process_runner_rejects_docker_binding_drift(
    tmp_path: Path,
) -> None:
    docker_executable, docker_socket = _docker_coordinates(tmp_path)
    settings = GateSettings(
        runtime_root=(tmp_path / "runtime").resolve(),
        fixture_manifest=(tmp_path / "fixture.json").resolve(),
        docker_executable=docker_executable,
        docker_socket=docker_socket,
    )
    binding = SimpleNamespace(
        assets=SimpleNamespace(
            network_isolation_executable=Path("/usr/bin/unshare"),
            docker_executable=tmp_path / "other" / "docker",
            docker_socket=docker_socket,
        )
    )

    try:
        build_acceptance_process_runner(
            settings=settings,
            binding=binding,
            timeout_seconds=37,
        )
    except ValueError as error:
        assert (
            str(error) == "execution binding Docker endpoint differs from gate settings"
        )
    else:
        raise AssertionError("Docker binding drift was accepted")
