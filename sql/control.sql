-- name: SessionUser :one
SELECT s.*, u.disabled_at FROM auth_sessions s JOIN users u USING(user_id) WHERE session_id=?;

-- name: Permission :one
SELECT owner_id, acl_json, deletion_state FROM runs WHERE run_id=?;

-- name: ReadRun :one
SELECT * FROM runs WHERE run_id=?;

-- name: ActiveRuns :many
SELECT run_id FROM runs WHERE active_attempt_id IS NOT NULL ORDER BY run_id;

-- name: ReadAttempt :one
SELECT * FROM run_attempts WHERE run_id=? AND attempt_id=?;

-- name: LastAttempt :one
SELECT * FROM run_attempts WHERE run_id=? ORDER BY attempt_no DESC LIMIT 1;

-- name: FindOperation :one
SELECT * FROM run_attempts WHERE run_id=? AND operation_key=?;

-- name: ReadDraft :one
SELECT * FROM input_snapshots WHERE owner_id=? AND workflow_id=? AND kind='draft';

-- name: ReadDraftIdentity :one
SELECT snapshot_id, revision, pack_contract_sha256,
       CAST(coalesce(json_extract(canonical_payload, '$.pack_lock_sha256'), '') AS TEXT) AS pack_lock
FROM input_snapshots WHERE owner_id=? AND workflow_id=? AND kind='draft';

-- name: ReadSnapshot :one
SELECT * FROM input_snapshots WHERE snapshot_id=? AND owner_id=? AND kind='snapshot';

-- name: RunByKey :one
SELECT * FROM runs WHERE owner_id=? AND create_key=?;

-- name: SaveState :execrows
UPDATE runs SET state=?, revision=revision+1, owner_epoch=?, active_attempt_id=?,
 cancel_requested_at=?, cancel_reason=?, cache_state=?, cache_gc_id=?, cache_expires_at=?,
 projected_generation=? WHERE run_id=? AND revision=? AND deletion_state='active';

-- name: UpdateAttempt :execrows
UPDATE run_attempts SET state=?,isolation_level=?,lease_owner=?,lease_until=?, claimed_at=?,launch_permitted_at=?,
 finished_at=?,exit_code=?,exit_signal=?,failure_phase=?,cancel_requested_at=?,cancel_reason=?,cancel_ack_at=?,
 handle_version=?,handle_json=?,jobs_inventory_complete=?,cleanup_state=?,engine_session_id=?
 WHERE run_id=? AND attempt_id=? AND owner_epoch=? AND finished_at IS NULL;

-- name: InsertAttempt :exec
INSERT INTO run_attempts (run_id,attempt_id,attempt_no,operation_key,request_sha256,
 resumed_from_attempt_id,resume_session,requested_isolation,state,owner_epoch,created_at,dispatched_at,engine_kind,engine_version,cache_key,
 cache_envelope_sha256,launch_root_ref,work_root_ref,executor_mode,engine_executor,site_id,site_profile_sha256,
 resource_request,isolation_level,cleanup_scope,cleanup_scope_id,cleanup_endpoint_id,cleanup_state,jobs_inventory_complete)
 VALUES (?,?,?,?,?,?,?,?,'reserved',?,?,?,?,?,?,?,?,?,'local','local',?,?,?,?,?,?,?,'not_started',0);

-- name: ReadGeneration :one
SELECT * FROM run_generations WHERE run_id=? AND generation=?;

-- name: PendingGeneration :one
SELECT * FROM run_generations WHERE run_id=? AND state='publishing';

-- name: Targets :many
SELECT * FROM run_generations WHERE run_id=? ORDER BY generation;

-- name: PinCount :one
SELECT count(*) FROM generation_pins WHERE run_id=? AND generation=?;


-- name: DueCaches :many
SELECT run_id,revision FROM runs WHERE deletion_state='active' AND active_attempt_id IS NULL
AND cache_state='ready' AND cache_expires_at<=? AND state IN ('succeeded','failed','retryable','cancelled')
ORDER BY cache_expires_at LIMIT 128;

-- name: DueGenerations :many
SELECT r.run_id,r.revision,g.generation,g.manifest_sha256 FROM runs r JOIN run_generations g USING(run_id)
WHERE r.deletion_state='active' AND r.active_attempt_id IS NULL AND r.state IN ('succeeded','failed','cancelled')
AND r.retention_policy='ephemeral' AND r.retention_expires_at<=sqlc.arg(at)
AND g.retention_policy='ephemeral' AND g.retention_expires_at<=sqlc.arg(at)
AND g.state='retained' AND g.generation<>r.projected_generation
AND NOT EXISTS(SELECT 1 FROM generation_pins p WHERE p.run_id=r.run_id AND p.generation=g.generation)
ORDER BY g.retention_expires_at LIMIT 128;

-- name: ReadJobs :many
SELECT role,ownership,scheduler,cluster_or_server,native_id,scheduler_submit_time,native_epoch,
raw_state,terminal_at,exit_code,exit_signal FROM attempt_jobs WHERE attempt_id=? ORDER BY ref_id;

-- name: InterruptedValidations :many
SELECT r.run_id, i.workflow_id, i.payload_sha256,
       CASE WHEN r.owner_id = i.owner_id AND i.kind = 'snapshot' THEN i.canonical_payload ELSE '' END AS canonical_payload
FROM runs AS r JOIN input_snapshots AS i ON r.snapshot_id = i.snapshot_id
WHERE r.state = 'validating';
