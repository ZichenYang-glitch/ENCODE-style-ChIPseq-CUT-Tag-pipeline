"""Compose local CLI operations from the same services and settings as workers."""

from __future__ import annotations

from contextlib import ExitStack, closing
import os
import re
import signal
import time

from encode_pipeline.cli import workflow_preflight as preflight
from encode_pipeline.cli.workflow import InputError
from encode_pipeline.persistence.runtime import (
    DATABASE_URL_ENV,
    DatabaseSchemaNotReadyError,
)
from encode_pipeline.platform.adapters import WorkflowInputs
from encode_pipeline.platform.runs import RunStatus
from encode_pipeline.services import validated_inputs as snapshots
from encode_pipeline.services import run_submission as submission
from encode_pipeline.services.run_cancellation import (
    RunCancellationConflictError,
    RunCancellationService,
    RunCancellationUnavailableError,
)
from encode_pipeline.services.validation import ValidationService
from encode_pipeline.workers.rq_queue import RqRunQueue
from encode_pipeline.workers.runtime import open_worker_runtime
from encode_pipeline.workers.settings import WORKSPACE_ROOT_ENV, load_worker_settings


_ERROR_CODES = {
    snapshots.ValidatedSnapshotNotFoundError: "VALIDATED_SNAPSHOT_NOT_FOUND",
    snapshots.ValidatedSnapshotExpiredError: "VALIDATED_SNAPSHOT_EXPIRED",
    snapshots.ValidatedSnapshotStaleError: "VALIDATED_SNAPSHOT_STALE",
    snapshots.ValidatedSnapshotReplayConflictError: "VALIDATED_SNAPSHOT_REPLAY_CONFLICT",
    snapshots.ValidatedSnapshotDataInvalidError: "VALIDATED_SNAPSHOT_DATA_INVALID",
    snapshots.ValidatedSnapshotBuildUnavailableError: "VALIDATED_SNAPSHOT_BUILD_UNAVAILABLE",
    snapshots.ValidatedSnapshotExecutionUnavailableError: "WORKFLOW_EXECUTION_UNAVAILABLE",
    submission.RunExecutionUnavailableError: "WORKFLOW_EXECUTION_UNAVAILABLE",
    submission.RunBuildIdentityMissingError: "RUN_WORKFLOW_BUILD_IDENTITY_MISSING",
    submission.RunWorkflowBuildChangedError: "RUN_WORKFLOW_BUILD_CHANGED",
    submission.RunStartConflictError: "RUN_START_CONFLICT",
    submission.RunSubmissionUnavailableError: "RUN_QUEUE_UNAVAILABLE",
    submission.RunNotReadyError: "RUN_NOT_READY",
    RunCancellationConflictError: "RUN_CANCELLATION_CONFLICT",
}


def _issue(issue):
    code = (
        issue.code
        if re.fullmatch(r"[A-Z][A-Z0-9_]{0,127}", issue.code)
        else "WORKFLOW_ISSUE"
    )
    return {"code": code, "severity": issue.severity.value}


def _validate(runtime, args, inputs):
    service = snapshots.ValidatedInputService(
        registry=runtime.registry,
        validation_service=ValidationService(runtime.registry),
        build_identity_provider=runtime.build_identity_provider,
        repository=runtime.persistence.repository,
        reference_profile_binding_service=runtime.reference_profile_binding_service,
    )
    result = service.validate(
        args.workflow,
        inputs,
        reference_profile_revision_id=args.reference_profile_revision_id,
    )
    snapshot = result.value
    payload = {
        "ok": result.is_success,
        "snapshot_id": None,
        "issues": [_issue(issue) for issue in result.issues],
    }
    if result.is_success:
        payload["workflow_id"] = runtime.registry.get(
            args.workflow
        ).metadata.workflow_id
    if snapshot:
        payload.update(
            snapshot_id=snapshot.snapshot_id,
            payload_digest=snapshot.payload_digest,
            expires_at=snapshot.expires_at.isoformat(),
        )
    return payload


def _consume(runtime, snapshot_id, tags):
    try:
        snapshot = runtime.run_service.snapshot_for_consumption(snapshot_id)
    except KeyError:
        raise snapshots.ValidatedSnapshotNotFoundError from None
    except (ValueError, TypeError):
        raise snapshots.ValidatedSnapshotDataInvalidError from None
    creation = snapshots.ValidatedRunCreationService(
        run_service=runtime.run_service,
        build_identity_provider=runtime.build_identity_provider,
        reference_profile_binding_service=runtime.reference_profile_binding_service,
    )
    return creation.create_run(snapshot.workflow_id, snapshot_id, tags=tags).record


def _run(runtime, args, tags, stack):
    interrupted = False

    def request_cancel(signum, frame):
        nonlocal interrupted
        interrupted = True

    if args.wait:
        for sig in (signal.SIGINT, signal.SIGTERM):
            previous = signal.signal(sig, request_cancel)
            stack.callback(signal.signal, sig, previous)

    queue = stack.enter_context(closing(RqRunQueue(runtime.settings)))
    record = _consume(runtime, args.snapshot, tags)
    run_id = record.run_id
    path = preflight.lock_path(runtime, args.snapshot)
    helper = None
    cancellation_sent = False
    while not record.status.is_terminal:
        if helper is not None and helper.poll() is not None:
            if helper.returncode:
                raise InputError("CLI_PREFLIGHT_UNAVAILABLE")
            helper = None
        if interrupted and not cancellation_sent:
            try:
                RunCancellationService(runtime.run_service, queue).cancel_run(
                    run_id, reason="Cancellation requested by CLI signal."
                )
                cancellation_sent = True
            except RunCancellationUnavailableError:
                # Intent is durable. Retry an unconfirmed stop while still running.
                time.sleep(1)
        elif preflight.needs_preflight(record):
            if helper is None:
                helper = preflight.launch(runtime, run_id, path)
            time.sleep(0.25)
        elif record.status is RunStatus.PLANNED:
            preflight.finish(path)
            submission.RunSubmissionService(
                run_service=runtime.run_service,
                run_queue=queue,
                build_identity_provider=runtime.build_identity_provider,
                reference_profile_resolver=runtime.reference_profile_resolver,
            ).start_run(run_id)
        elif not args.wait and record.status in {RunStatus.QUEUED, RunStatus.RUNNING}:
            break
        else:
            time.sleep(0.25)
        record = runtime.run_service.get_run(run_id)

    preflight.finish(path)
    if helper is not None:
        helper.wait()
    return _run_output(record, runtime.run_service.get_result_state(run_id))


def _run_output(record, state):
    run_id = record.run_id
    issues = []
    if record.status in {RunStatus.FAILED, RunStatus.CANCELLED}:
        issues.append(
            _issue(record.error)
            if record.error
            else {"code": f"RUN_{record.status.value.upper()}"}
        )
    return {
        "ok": not issues,
        "issues": issues,
        "run_id": run_id,
        "status": record.status.value,
        # Indexing can finish after the terminal transition. The collection
        # pointers remain usable even if no generation exists at observation time.
        "artifacts": f"/api/v1/runs/{run_id}/artifacts",
        "qc_summary": f"/api/v1/runs/{run_id}/qc-metrics",
        "result_generations": {
            "artifact_generation": state.artifact_generation,
            "qc_generation": state.qc_generation,
            "qc_artifact_generation": state.qc_artifact_generation,
        },
    }


def execute(args, inputs_or_tags):
    environ = dict(os.environ)
    if args.database_url is not None:
        environ[DATABASE_URL_ENV] = args.database_url
    if args.workspace_root is not None:
        environ[WORKSPACE_ROOT_ENV] = args.workspace_root
    try:
        with ExitStack() as stack:
            runtime = stack.enter_context(
                open_worker_runtime(load_worker_settings(environ))
            )
            if isinstance(inputs_or_tags, WorkflowInputs):
                return _validate(runtime, args, inputs_or_tags)
            return _run(runtime, args, inputs_or_tags, stack)
    except DatabaseSchemaNotReadyError as exc:
        raise InputError(exc.reason_code) from None
    except tuple(_ERROR_CODES) as exc:
        raise InputError(_ERROR_CODES[type(exc)]) from None
