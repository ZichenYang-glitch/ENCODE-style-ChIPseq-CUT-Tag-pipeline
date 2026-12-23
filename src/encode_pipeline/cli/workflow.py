"""Scriptable validation and snapshot execution in a prepared local deployment."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from contextlib import (
    ExitStack,
    contextmanager,
    nullcontext,
    redirect_stderr,
    redirect_stdout,
)
import csv
import ctypes
import json
import os
from pathlib import Path
import sys

import yaml

from encode_pipeline.cli import MODULE_COMMAND
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.snapshots import canonical_workflow_inputs_json


class InputError(ValueError):
    """Public error with a fixed code, independent of submitted values."""


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        # argparse messages may echo the entire input (including credentials).
        raise InputError("CLI_ARGUMENT_INVALID")


def _parser(command: str) -> _Parser:
    parser = _Parser(
        prog=f"{MODULE_COMMAND} {command}",
        allow_abbrev=False,
        description="Use the prepared local database and the worker's deployment settings.",
    )
    parser.add_argument(
        "--database-url",
        help="Prepared SQLite database URL (ENCODE_PIPELINE_DATABASE_URL).",
    )
    parser.add_argument(
        "--workspace-root",
        help="Absolute worker workspace directory (ENCODE_PIPELINE_WORKSPACE_ROOT).",
    )
    parser.add_argument(
        "--json", action="store_true", help="Emit compact single-line JSON."
    )
    if command == "validate":
        parser.add_argument("--workflow", required=True, help="Registered workflow ID.")
        parser.add_argument(
            "--config",
            required=True,
            type=Path,
            help="Workflow configuration file (JSON or YAML).",
        )
        parser.add_argument(
            "--samples",
            type=Path,
            help="Inline sample rows from a TSV with headers or a JSON array.",
        )
        parser.add_argument(
            "--options", type=Path, help="Workflow options file (JSON or YAML)."
        )
        parser.add_argument(
            "--reference-profile-revision-id",
            help="Prepared reference revision for workflows that require one.",
        )
    else:
        parser.add_argument(
            "--snapshot", required=True, help="Immutable vsnap ID from validate."
        )
        parser.add_argument(
            "--tags",
            default="{}",
            help="JSON object of string tags. Supply identical tags when resuming.",
        )
        parser.add_argument(
            "--wait",
            action="store_true",
            help="Wait for a terminal state. SIGINT and SIGTERM request cancellation.",
        )
    return parser


def _mapping(path):
    with path.open(encoding="utf-8") as stream:
        return (
            json.load(stream)
            if path.suffix.lower() == ".json"
            else yaml.safe_load(stream)
        )


def _samples(path):
    if path is None:
        return None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        if path.suffix.lower() == ".json":
            rows = json.load(stream)
            if not isinstance(rows, list):
                raise ValueError
            return rows
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        names = reader.fieldnames
        if not names or len(set(names)) != len(names):
            raise ValueError
        return list(reader)


def _inputs(args):
    try:
        inputs = WorkflowInputs(
            config=_mapping(args.config),
            samples=_samples(args.samples),
            options={} if args.options is None else _mapping(args.options),
        )
        canonical_workflow_inputs_json(inputs)
        return inputs
    except (OSError, ValueError, TypeError, csv.Error, yaml.YAMLError, RecursionError):
        raise InputError("CLI_INPUT_INVALID") from None


def _tags(raw):
    try:
        tags = json.loads(raw)
        if not isinstance(tags, dict) or not all(
            isinstance(value, str) for value in tags.values()
        ):
            raise ValueError
        return tags
    except ValueError:
        raise InputError("CLI_TAGS_INVALID") from None


@contextmanager
def _quiet_runtime():
    # Python streams can be replaced by a caller. Native probes and their
    # children instead inherit descriptors 1 and 2.
    with ExitStack() as stack:
        sink = stack.enter_context(open(os.devnull, "w"))
        # libc FILE buffers are independent of Python streams. Flush once for
        # the caller and once while both plugin descriptors still point at sink.
        flush_native = ctypes.CDLL(None).fflush
        flush_native.argtypes = [ctypes.c_void_p]
        flush_native.restype = ctypes.c_int
        flush_native(None)
        for stream, fd in ((sys.stdout, 1), (sys.stderr, 2)):
            stream.flush()
            saved = os.dup(fd)
            stack.callback(os.close, saved)
            stack.callback(os.dup2, saved, fd, inheritable=os.get_inheritable(fd))
            stack.callback(stream.flush)
            os.dup2(sink.fileno(), fd)
        stack.callback(flush_native, None)
        stack.enter_context(redirect_stdout(sink))
        stack.enter_context(redirect_stderr(sink))
        yield


def main(command: str, argv: Sequence[str]) -> int:
    args = None
    try:
        args = _parser(command).parse_args(argv)
        with _quiet_runtime() if args.json else nullcontext():
            # Help and compatibility commands can run without the API extra.
            from encode_pipeline.cli import workflow_runtime

            inputs = _inputs(args) if command == "validate" else _tags(args.tags)
            payload = workflow_runtime.execute(args, inputs)
    except InputError as exc:
        payload = {"ok": False, "issues": [{"code": exc.args[0]}]}
    except Exception:
        # Driver, database and adapter exceptions can include private payloads.
        payload = {"ok": False, "issues": [{"code": "CLI_RUNTIME_UNAVAILABLE"}]}
    print(
        json.dumps(
            payload, separators=(",", ":") if args is None or args.json else None
        )
    )
    return 0 if payload["ok"] else 1
