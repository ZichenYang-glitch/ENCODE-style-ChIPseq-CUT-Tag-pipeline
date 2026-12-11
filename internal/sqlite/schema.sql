CREATE TABLE users (
    user_id TEXT PRIMARY KEY NOT NULL, login_name TEXT NOT NULL UNIQUE,
    password_hash TEXT NOT NULL, role TEXT NOT NULL, disabled_at TEXT
);
CREATE TABLE auth_sessions (
    session_id TEXT PRIMARY KEY NOT NULL, user_id TEXT NOT NULL REFERENCES users,
    token_hash TEXT NOT NULL UNIQUE, issued_at TEXT NOT NULL,
    expires_at TEXT NOT NULL, revoked_at TEXT
);
CREATE TABLE reference_revisions (
    profile_id TEXT NOT NULL, revision_id TEXT NOT NULL,
    root_ref TEXT NOT NULL, manifest_sha256 TEXT NOT NULL,
    is_current INTEGER NOT NULL CHECK (is_current IN (0, 1)),
    PRIMARY KEY (profile_id, revision_id)
);
CREATE UNIQUE INDEX one_reference_head ON reference_revisions(profile_id)
    WHERE is_current = 1;
CREATE TABLE input_snapshots (
    snapshot_id TEXT PRIMARY KEY NOT NULL, owner_id TEXT NOT NULL REFERENCES users,
    workflow_id TEXT NOT NULL DEFAULT '', revision INTEGER NOT NULL DEFAULT 1 CHECK(revision >= 1),
    kind TEXT NOT NULL DEFAULT 'snapshot' CHECK(kind IN ('draft','snapshot')), source_draft_id TEXT REFERENCES input_snapshots,
    canonical_payload TEXT NOT NULL, payload_sha256 TEXT NOT NULL,
    pack_contract_sha256 TEXT NOT NULL, reference_set_json TEXT NOT NULL,
    created_at TEXT NOT NULL, expires_at TEXT NOT NULL
);
CREATE UNIQUE INDEX one_workflow_draft ON input_snapshots(owner_id,workflow_id) WHERE kind='draft';
CREATE TABLE runs (
    run_id TEXT PRIMARY KEY NOT NULL, owner_id TEXT NOT NULL REFERENCES users,
    acl_json TEXT NOT NULL, create_key TEXT NOT NULL,
    snapshot_id TEXT NOT NULL UNIQUE REFERENCES input_snapshots,
    state TEXT NOT NULL CHECK (state IN (
        'created','validating','planned','queued','running','cancelling','reconciling',
        'verifying','verification_failed','publishing','retryable','succeeded','failed','cancelled')),
    revision INTEGER NOT NULL, owner_epoch INTEGER NOT NULL,
    active_attempt_id TEXT, projected_generation TEXT,
    cancel_requested_at TEXT, cancel_reason TEXT,
    cache_state TEXT NOT NULL CHECK (cache_state IN ('ready','held','evicting','purged')),
    cache_gc_id TEXT, cache_expires_at TEXT,
    retention_policy TEXT NOT NULL DEFAULT 'standard'
        CHECK (retention_policy IN ('ephemeral','standard','pinned')),
    retention_expires_at TEXT,
    deletion_state TEXT NOT NULL DEFAULT 'active'
        CHECK (deletion_state IN ('active','deleting','deleted')),
    deleted_at TEXT, created_at TEXT NOT NULL,
    UNIQUE (owner_id, create_key),
    CHECK (retention_policy <> 'ephemeral' OR retention_expires_at IS NOT NULL),
    CHECK ((cache_state = 'held') = (active_attempt_id IS NOT NULL)),
    CHECK ((cache_state = 'evicting') = (cache_gc_id IS NOT NULL)),
    FOREIGN KEY (run_id, active_attempt_id, owner_epoch)
        REFERENCES run_attempts(run_id, attempt_id, owner_epoch),
    FOREIGN KEY (run_id, projected_generation) REFERENCES run_generations
);
CREATE TABLE run_attempts (
    attempt_id TEXT PRIMARY KEY NOT NULL, run_id TEXT NOT NULL REFERENCES runs,
    requested_isolation TEXT NOT NULL DEFAULT 'unknown', resume_session TEXT, request_sha256 TEXT NOT NULL DEFAULT '', attempt_no INTEGER NOT NULL, resumed_from_attempt_id TEXT, operation_key TEXT NOT NULL,
    state TEXT NOT NULL CHECK (state IN (
        'reserved','launching','running','cancelling','reconciling','verifying',
        'verification_failed','publishing','succeeded','failed','interrupted','cancelled')),
    owner_epoch INTEGER NOT NULL,
    lease_owner TEXT, lease_until TEXT, created_at TEXT NOT NULL,
    dispatched_at TEXT, claimed_at TEXT, launch_permitted_at TEXT, finished_at TEXT,
    exit_code INTEGER, exit_signal INTEGER, failure_phase TEXT,
    cancel_requested_at TEXT, cancel_reason TEXT, cancel_ack_at TEXT,
    engine_kind TEXT NOT NULL, engine_version TEXT NOT NULL, engine_session_id TEXT,
    cache_key TEXT NOT NULL, cache_envelope_sha256 TEXT NOT NULL,
    launch_root_ref TEXT NOT NULL, work_root_ref TEXT NOT NULL,
    executor_mode TEXT NOT NULL, engine_executor TEXT NOT NULL, scheduler_kind TEXT,
    site_id TEXT NOT NULL, cluster TEXT, site_profile_sha256 TEXT NOT NULL,
    submit_host TEXT, resource_request TEXT NOT NULL, isolation_level TEXT NOT NULL,
    cleanup_scope TEXT NOT NULL, cleanup_scope_id TEXT NOT NULL, cleanup_endpoint_id TEXT NOT NULL,
    cleanup_state TEXT NOT NULL, handle_version INTEGER, handle_json TEXT,
    jobs_inventory_complete INTEGER NOT NULL CHECK (jobs_inventory_complete IN (0, 1)),
    CHECK ((finished_at IS NOT NULL) = (state IN ('succeeded','failed','interrupted','cancelled'))),
    CHECK ((handle_version IS NULL) = (handle_json IS NULL)),
    UNIQUE (run_id, attempt_no), UNIQUE (run_id, operation_key),
    UNIQUE (run_id, owner_epoch), UNIQUE (run_id, attempt_id),
    UNIQUE (run_id, attempt_id, owner_epoch),
    FOREIGN KEY (run_id, resumed_from_attempt_id) REFERENCES run_attempts(run_id, attempt_id)
);
CREATE UNIQUE INDEX one_open_attempt ON run_attempts(run_id) WHERE finished_at IS NULL;
CREATE TABLE attempt_jobs (
    ref_id TEXT PRIMARY KEY NOT NULL, attempt_id TEXT NOT NULL REFERENCES run_attempts,
    submission_key TEXT NOT NULL, role TEXT NOT NULL, parent_ref TEXT,
    task_key TEXT, task_attempt INTEGER, ownership TEXT NOT NULL,
    scheduler TEXT NOT NULL, cluster_or_server TEXT NOT NULL,
    native_id TEXT, scheduler_submit_time TEXT, native_epoch TEXT,
    raw_state TEXT, observed_at TEXT, terminal_at TEXT, exit_code INTEGER, exit_signal INTEGER,
    UNIQUE (attempt_id, submission_key), UNIQUE (attempt_id, ref_id),
    FOREIGN KEY (attempt_id, parent_ref) REFERENCES attempt_jobs(attempt_id, ref_id)
);
CREATE TABLE run_generations (
    run_id TEXT NOT NULL REFERENCES runs, generation TEXT NOT NULL, prev_g TEXT,
    attempt_id TEXT NOT NULL, owner_epoch INTEGER NOT NULL,
    manifest_sha256 TEXT NOT NULL, state TEXT NOT NULL
        CHECK (state IN ('publishing','retained','pruning','retiring','deleting','deleted')),
    retention_policy TEXT NOT NULL DEFAULT 'standard'
        CHECK (retention_policy IN ('ephemeral','standard','pinned')),
    retention_expires_at TEXT, gc_id TEXT, prune_id TEXT,
    published_at TEXT, deleted_at TEXT, PRIMARY KEY (run_id, generation),
    CHECK (retention_policy <> 'ephemeral' OR retention_expires_at IS NOT NULL),
    FOREIGN KEY (run_id, prev_g) REFERENCES run_generations,
    FOREIGN KEY (run_id, attempt_id, owner_epoch)
        REFERENCES run_attempts(run_id, attempt_id, owner_epoch)
);
CREATE UNIQUE INDEX one_publish_intent ON run_generations(run_id) WHERE state = 'publishing';
CREATE TABLE generation_pins (
    pin_id TEXT PRIMARY KEY NOT NULL, run_id TEXT NOT NULL, generation TEXT NOT NULL,
    kind TEXT NOT NULL CHECK (kind IN ('reader','session','handoff')),
    holder_ref TEXT NOT NULL, artifact_revision TEXT, acquired_at TEXT NOT NULL, expires_at TEXT,
    FOREIGN KEY (run_id, generation) REFERENCES run_generations
);
CREATE INDEX pins_by_generation ON generation_pins(run_id, generation);
CREATE TABLE run_artifacts (
    run_id TEXT NOT NULL, generation TEXT NOT NULL, artifact_id TEXT NOT NULL,
    relative_path TEXT NOT NULL, role TEXT NOT NULL, size_bytes INTEGER NOT NULL,
    sha256 TEXT NOT NULL,
    availability TEXT NOT NULL DEFAULT 'present'
        CHECK (availability IN ('present','pruned')),
    pruned_at TEXT, PRIMARY KEY (run_id, generation, artifact_id),
    FOREIGN KEY (run_id, generation) REFERENCES run_generations
);
CREATE TABLE run_qc_metrics (
    run_id TEXT NOT NULL, generation TEXT NOT NULL, metric_id TEXT NOT NULL,
    source_artifact_id TEXT NOT NULL, value_text TEXT NOT NULL, unit TEXT NOT NULL,
    PRIMARY KEY (run_id, generation, metric_id),
    FOREIGN KEY (run_id, generation, source_artifact_id) REFERENCES run_artifacts
);
CREATE TABLE security_audit_events (
    seq INTEGER PRIMARY KEY, event_key TEXT NOT NULL UNIQUE, kind TEXT NOT NULL,
    actor_id TEXT REFERENCES users, run_id TEXT REFERENCES runs, attempt_id TEXT,
    revision INTEGER, generation TEXT, artifact_id TEXT, operation_id TEXT,
    operation_key TEXT, request_sha256 TEXT, lifecycle_payload TEXT,
    occurred_at TEXT NOT NULL, detail_code TEXT NOT NULL,
    CHECK (kind <> 'lifecycle_intent' OR
        (run_id IS NOT NULL AND operation_id IS NOT NULL AND operation_key IS NOT NULL
         AND request_sha256 IS NOT NULL AND lifecycle_payload IS NOT NULL)),
    FOREIGN KEY (run_id, attempt_id) REFERENCES run_attempts(run_id, attempt_id)
);
CREATE UNIQUE INDEX one_lifecycle_key ON security_audit_events(run_id, operation_key)
    WHERE kind = 'lifecycle_intent';
CREATE UNIQUE INDEX one_lifecycle_intent ON security_audit_events(run_id, operation_id)
    WHERE kind = 'lifecycle_intent';
