# HelixWeave Local Runtime

The HelixWeave local runtime stores canonical run lifecycle state in
file-backed SQLite. Redis and RQ provide only an out-of-process scheduling
boundary: queued payloads contain a stable run ID, while each worker reopens the
database and rebuilds the registry and execution dependencies for that run.
SQLite stores the canonical assignment, dispatch marker, and atomic worker claim.
RQ's unique job ID prevents duplicate scheduling while a reusable Redis job
record exists, but it is not the lifecycle truth or the final idempotency guard.
A job ID reused for another run is rejected, and a stale or unsuccessful RQ job
is reported instead of being treated as a successful enqueue.

## Distribution and trial asset boundary

The `helixweave` wheel and sdist provide the import package, primary and
compatibility CLIs, migrations, contracts, deployment resources, and canonical
precompiled frontend. The sdist also contains the exact release-owned
workflow/profile/script source manifest consumed by the ENCODE runtime builder.
Neither artifact bundles scientific environments, OCI images, JDK/Nextflow,
references, indexes, FASTQ, caches, results, databases, or credentials.
The source-checkout `config/config.yaml` and
`config/blacklist/hg38-blacklist.v2.bed` are examples for checkout-local runs;
installed or runtime-bound deployments must provide their own reference and
blacklist resources and must not assume those checkout-relative paths exist.

The official v0.4.0 assets are the wheel, sdist, and `SHA256SUMS` only.
`helixweave bundle --help` exposes the offline producer for the three existing
deployment transports. It consumes the release artifacts plus explicit
operator-prepared inputs and performs no sudo, download, host discovery, or
private data read. Bundles remain local operator transports; see the
[release checklist](../../RELEASE_CHECKLIST.md#public-offline-bundle-producer).

See the [local trial checklist](../local-trial-checklist.md) for clean
installation, both workflow journeys, browser viewports, evidence, and cleanup.
The upgrade procedure below targets the v0.4.0 schema head `20260827_15`.
Later heads are recorded in the
[server readiness gap](local-trial-server-readiness-gap.md).

## Run locally

### One-command HelixWeave stack

From a verified source checkout, create the local locked environment once. The environment lives under
the ignored `.local/` directory and is never part of a commit:

```bash
micromamba create -p .local/envs/ci-fast --file workflow/envs/ci-fast.lock
./.local/envs/ci-fast/bin/python -m pip install --no-index --no-deps \
  --no-build-isolation -e ".[api]"
./.local/envs/ci-fast/bin/python -m pip check
./.local/envs/ci-fast/bin/python -I -S scripts/checkout_bootstrap.py \
  --repository-root . verify-checkout
npm --prefix frontend ci
export PATH="$PWD/.local/envs/ci-fast/bin:$PATH"
./.local/envs/ci-fast/bin/python -I -S scripts/checkout_bootstrap.py \
  --repository-root . local-platform --doctor
```

The provenance check must precede source-checkout validation. It rejects stale
editable installs from sibling worktrees without changing or uninstalling
anything; see [Python source provenance](source-provenance.md).

The source-checkout compatibility script and installed entry points still use the
same package-owned implementation. From a trusted installed environment,
`helixweave --doctor`, `python -m encode_pipeline --doctor`, and
`python scripts/run_local_platform.py --doctor` remain equivalent. The
maintained source-checkout verification command uses the clean bootstrap above
so provenance is proven before the product import. A deployed wheel serves its
packaged frontend without Node; scientific execution still requires a
separately admitted ENCODE or Bulk runtime bundle.

The doctor checks Python `>=3.10,<3.13`, runtime and API imports, Snakemake
`>=8.0,<9`, Redis server 7 or newer, Node.js 22 or newer, npm, and the
frontend install. It reports availability and reason codes for each workflow
in the current registry. A missing optional Bulk RNA-seq binding is reported as
`not_configured` or `unavailable` but does not make the core platform doctor
fail: Bulk RNA-seq authoring and validation remain available while execution
stays fail-closed. A missing required platform dependency, malformed registry,
or incomplete core toolchain is fatal. The doctor exits before opening ports or
creating runtime data and does not print environment values, credentials,
private payloads, or filesystem paths.

After the doctor succeeds, one foreground command starts the complete
HelixWeave stack:

```bash
helixweave
```

Open `http://127.0.0.1:5173`. The supervisor starts or reuses local Redis,
FastAPI on port 8000, one independent RQ worker, and Vite on port 5173. It
uses one shared file-backed database and workspace tree:

```text
.local/platform-demo/platform.db
.local/platform-demo/workspaces/
.local/platform-demo/logs/{redis,api,worker,frontend}.log
```

Press Ctrl-C once to terminate the API, worker, any RQ work horse and normal
descendants, Vite, and a Redis process that the launcher started. An already
running Redis at `redis://127.0.0.1:6379/0` is reused and is not stopped or
flushed. The default queue is `encode-pipeline-demo`; Redis remains scheduling
metadata only, while the SQLite file remains canonical.

The launcher runs the same toolchain checks as the doctor.
It normally verifies the local `redis-server` binary before startup. When that
binary is absent, an explicitly configured, already-running Redis is accepted
only after a bounded server-version check confirms Redis 7 or newer; otherwise
startup fails before creating runtime data. The launcher performs bounded
readiness checks for Redis, the API, the registered worker, and the frontend;
startup failures name the failed service and point to its local log without
printing Redis credentials. The API and registered worker reach readiness
before Vite is exposed, so browser clients cannot race the backend during
startup.

Use explicit flags for an isolated demo or non-default ports:

```bash
helixweave \
  --runtime-root /tmp/encode-platform-demo \
  --redis-url redis://127.0.0.1:6380/0 \
  --queue-name encode-platform-demo \
  --api-port 8010 \
  --frontend-port 4173
```

Vite proxies `/api` to the configured API port. The launcher sets the narrow
`VITE_API_PROXY_TARGET` value for that process; it does not enable broad CORS.

### Cursor Cloud and other hosted development checkouts

Use the **One-command HelixWeave stack** steps above in each new checkout. The
checkout owns its locked Python prefix and frontend install. Check the Node
version against `.nvmrc` and run the checkout doctor before starting services.
The doctor reports which tools the host actually supplies, including Redis.
For a platform-only session, the doctor can report an unconfigured optional
Bulk runtime while the ordinary platform checks pass.

When the hosted terminal and browser run on different machines, forward the
frontend port printed by the launcher within your private workspace. Open
that forwarded URL after the API and worker report readiness. The Vite proxy
reaches the API inside the workspace.

For a fresh disposable demo that needs a first administrator, use the same
absolute SQLite URL as the launcher. With the default runtime root, run the
following in the checkout root and enter the password at the terminal prompt.

```bash
helixweave admin --database-url "sqlite:///$PWD/.local/platform-demo/platform.db" \
  account bootstrap --username lab-admin
```

For an existing database, use the project's documented upgrade procedure for
its schema before starting a worker against it. A hosted image or a previous
session can have a different toolchain and runtime root.

### One-command input-to-results demo

An opt-in deterministic project exercises the complete browser authoring and
results path without scientific data or bioinformatics tools:

```bash
helixweave --input-authoring-demo
```

Open the printed `http://127.0.0.1:5173` URL. The launcher also prints the path
to `.local/results-visibility-demo/results-visibility-inputs.json`. In the
workflow page, choose **Author inputs**, paste the JSON `resultsConfig` into
advanced YAML mode (JSON is valid YAML), and import the TSV at `samplesPath`.
The config deliberately has no `samples` path: the browser reads the TSV and
sends inline sample rows through the adapter-owned contract. In Review, use
Validate inputs and Create run; on the durable run URL, wait for preflight and
then use Start run. The real worker and Snakemake process move the canonical run
through RUNNING to SUCCEEDED, then produce eight persisted QC metrics, a sample
QC summary artifact, and a result manifest. The QC source action opens the
persisted artifact detail, whose Download action returns the exact workspace
bytes. `--results-visibility-demo` remains a compatible alias for existing
local scripts.

This mode uses a separate durable root:

```text
.local/results-visibility-demo/platform.db
.local/results-visibility-demo/workspaces/
.local/results-visibility-demo/results-visibility-project/
.local/results-visibility-demo/results-visibility-inputs.json
.local/results-visibility-demo/logs/{redis,api,worker,frontend}.log
```

Its default RQ queue is `encode-pipeline-results-demo`, distinct from the
ordinary `encode-pipeline-demo` queue even when both use the same local Redis.

The controlled project is replaced on restart only when its ownership sentinel
matches. SQLite and workspaces are retained. An unowned directory is never
deleted. The ordinary launcher still uses the repository's scientific workflow
and `.local/platform-demo/`; the demo flag does not add a test branch to the
scientific Snakefile, manifest generator, artifact catalog, or QC parser.

Press Ctrl-C once to stop the demo stack and all worker/Snakemake descendants.
The prerequisites and configurable Redis/API/frontend ports are the same as
for the ordinary launcher.

### Manual processes

Install the API extra, make Redis available, and start the FastAPI factory:

```bash
python -m pip install -e ".[api]"
uvicorn encode_pipeline.api.main:create_app --factory --reload
```

The API extra installs the platform runtime, Redis client, and RQ worker. It
does not install the scientific environment. Run the worker in an environment
where the `snakemake` executable is on `PATH`; the bundled workflow continues
to manage its rule-specific tools through its existing Snakemake configuration.

By default, the application uses:

```text
~/.encode-pipeline/platform.db
~/.encode-pipeline/workspaces/
redis://localhost:6379/0
RQ queue: encode-pipeline
```

The app factory applies the bundled Alembic migrations before accepting
requests. Run records, events, stdout/stderr chunks, and artifact references
survive a normal API process restart.

The API and worker must receive the same absolute database and workspace paths.
The Redis URL may include credentials, so it must not be copied into public run
events or issues:

```bash
export ENCODE_PIPELINE_DATABASE_URL="sqlite:////absolute/path/platform.db"
export ENCODE_PIPELINE_WORKSPACE_ROOT="/absolute/path/workspaces"
export ENCODE_PIPELINE_REDIS_URL="redis://localhost:6379/0"
export ENCODE_PIPELINE_REDIS_CONNECT_TIMEOUT_SECONDS="2"
export ENCODE_PIPELINE_REDIS_API_READ_TIMEOUT_SECONDS="5"
export ENCODE_PIPELINE_QUEUE_NAME="encode-pipeline"
export ENCODE_PIPELINE_JOB_TIMEOUT_SECONDS="604800"

# Terminal 1
uvicorn encode_pipeline.api.main:create_app --factory

# Terminal 2, with the same environment
encode-worker
```

Only file-backed SQLite URLs are supported in this phase. An in-memory SQLite
database is deliberately rejected because it cannot preserve state across the
migration, API, and worker connections. Relative SQLite and workspace paths are
also rejected so processes with different working directories cannot silently
open different state.

### v0.3.0 to v0.4.0 database upgrade

The released v0.3.0 database head is Alembic revision `20260717_08`; the v0.4.0
head is `20260827_15`. Revision 08 is the only release-upgrade baseline.
Earlier prerelease revisions do not add another supported coordinate.

Before upgrading, stop the supervisor, API, and worker so no process can mutate
the database. Set two explicit absolute paths. The source must already be a
regular, non-symlink file; the backup must not exist:

```bash
PLATFORM_DB=/absolute/path/platform.db
PLATFORM_BACKUP=/absolute/path/platform-v0.3.0-schema08-backup.db
python - "$PLATFORM_DB" "$PLATFORM_BACKUP" <<'PY'
import os
from pathlib import Path
import sqlite3
import sys

source_input = Path(sys.argv[1]).expanduser()
backup_input = Path(sys.argv[2]).expanduser()
if source_input.is_symlink():
    raise SystemExit("source database must not be a symlink")
source = source_input.resolve(strict=True)
if not source.is_file():
    raise SystemExit("source database must be a regular file")
if backup_input.exists() or backup_input.is_symlink():
    raise SystemExit("backup destination must not exist")
backup_parent = backup_input.parent.resolve(strict=True)
backup = backup_parent / backup_input.name
if source == backup:
    raise SystemExit("source and backup must be different files")

created = False
try:
    descriptor = os.open(
        backup,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL,
        0o600,
    )
    os.close(descriptor)
    created = True
    with sqlite3.connect(f"{source.as_uri()}?mode=ro", uri=True) as database:
        if database.execute("PRAGMA integrity_check").fetchone() != ("ok",):
            raise RuntimeError("source integrity check failed")
        revision = database.execute(
            "SELECT version_num FROM alembic_version"
        ).fetchone()
        if revision != ("20260717_08",):
            raise RuntimeError("source schema revision is unsupported")
        with sqlite3.connect(backup) as destination:
            database.backup(destination)
    with sqlite3.connect(f"{backup.as_uri()}?mode=ro", uri=True) as database:
        if database.execute("PRAGMA integrity_check").fetchone() != ("ok",):
            raise RuntimeError("backup integrity check failed")
        if database.execute(
            "SELECT version_num FROM alembic_version"
        ).fetchone() != revision:
            raise RuntimeError("backup schema revision changed")
except Exception:
    if created:
        backup.unlink(missing_ok=True)
    raise

print(f"backup complete: source revision {revision[0]}")
PY
```

This read-only URI check cannot create a missing source database, and the
exclusive backup creation cannot overwrite an existing file. Run the bundled
migration explicitly against the same source before restarting services:

```bash
python - "$PLATFORM_DB" <<'PY'
from pathlib import Path
import sqlite3
import sys

from encode_pipeline.persistence.migrations import upgrade_database

source_input = Path(sys.argv[1]).expanduser()
if source_input.is_symlink():
    raise SystemExit("source database must not be a symlink")
source = source_input.resolve(strict=True)
if not source.is_file():
    raise SystemExit("source database must be a regular file")

with sqlite3.connect(f"{source.as_uri()}?mode=ro", uri=True) as database:
    if database.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise SystemExit("source integrity check failed")
    before = database.execute(
        "SELECT version_num FROM alembic_version"
    ).fetchone()
if before != ("20260717_08",):
    raise SystemExit("source schema revision is unsupported")

upgrade_database(f"sqlite:///{source}")

with sqlite3.connect(f"{source.as_uri()}?mode=ro", uri=True) as database:
    if database.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise SystemExit("upgraded database integrity check failed")
    after = database.execute(
        "SELECT version_num FROM alembic_version"
    ).fetchone()
if after != ("20260827_15",):
    raise SystemExit("database did not reach the v0.4.0 schema")
print(f"database upgrade verified: {before[0]} -> {after[0]}")
PY
```

The application factory also upgrades on startup, but the explicit operation
keeps backup and migration evidence separate from service readiness. The
release fixture proves the complete schema-08 product record survives schema
15 without invented result revision evidence.

There is no online downgrade contract. A pre-PONR failure may restore the
verified backup before a v0.4 writer starts. v0.3.0 predates deployment slots
and is not a slot rollback target; compatible deployment rollback is proven
only between schema-15 bundles. After a v0.4 writer starts, selecting the
schema-08 backup with v0.4 must fail closed. Do not use Alembic downgrade
against a live/newer database or describe this as lossless downgrade.

### Optional Bulk RNA-seq execution binding

`bulk-rnaseq` input authoring requires no local scientific runtime. The API and
worker receive the same pinned runtime coordinates plus the same private
Reference Profile configuration:

```bash
export HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT="/absolute/pinned-runtime"
export ENCODE_PIPELINE_MANAGED_DOCKER_EXECUTABLE="/usr/bin/docker"
export ENCODE_PIPELINE_MANAGED_DOCKER_SOCKET="/var/run/docker.sock"
export ENCODE_PIPELINE_REFERENCE_PROFILE_CONFIG="/operator/private/reference-profiles.yaml"
```

Optional `ENCODE_PIPELINE_BULK_CONTAINER_UID` and
`ENCODE_PIPELINE_BULK_CONTAINER_GID` select the numeric user and group inside
bulk task containers. Each accepts only ASCII decimal digits representing a
non-negative integer; empty values, signs, whitespace, and other malformed
values make execution unavailable. If omitted, each independently defaults to
the API/worker process's `os.getuid()` or `os.getgid()`, preserving rootful
deployment behavior. Set the same coordinates for the API and worker.

For rootless Docker where container root maps to the deployment host user,
configure both explicitly:

```bash
export ENCODE_PIPELINE_BULK_CONTAINER_UID="0"
export ENCODE_PIPELINE_BULK_CONTAINER_GID="0"
```

This renders `--user=0:0` directly; no Docker argument-rewriting shim is needed.
The managed Docker executable and socket remain separate deployment coordinates.

The runtime binding is deliberately reference-unbound. An administrator uses
the existing CLI to register an append-only revision, verify it without
mutation, and enable one exact revision for new validations and runs:

```bash
DATABASE_URL="sqlite:////absolute/path/platform.db"
REFERENCE_CONFIG="/operator/private/reference-profiles.yaml"

helixweave admin --database-url "$DATABASE_URL" \
  --reference-profile-config "$REFERENCE_CONFIG" \
  reference-profile register \
  --safe-key grch38 --display-name "GRCh38" \
  --organism "Homo sapiens" --assembly GRCh38 \
  --config-key grch38-prepared

helixweave admin --database-url "$DATABASE_URL" \
  --reference-profile-config "$REFERENCE_CONFIG" \
  reference-profile verify <revision-id>
helixweave admin --database-url "$DATABASE_URL" \
  --reference-profile-config "$REFERENCE_CONFIG" \
  reference-profile enable <profile-id> --revision-id <revision-id>
```

The private YAML/JSON document uses schema
`helixweave-reference-profiles-v1`; each `profiles.<config-key>.bindings` entry
contains one or both adapter-owned `encode-style` and `bulk-rnaseq` binding
payloads. Those payloads hold absolute paths and expected SHA-256 identities.
Operators may prepare those assets outside HelixWeave with tools such as
genomepy; the platform does not download, build, discover, or upgrade them.
They remain operator-private and are never projected through the HTTP API.
`reference-profile list` returns path-free catalog metadata, `disable` blocks
new validation/create/start operations, and historical snapshots and runs keep
their exact immutable revision evidence. The legacy
`HELIXWEAVE_BULK_RNASEQ_TRANSCRIPTOME_BINDING_MANIFEST` coordinate remains an
optional compatibility input; it is not a user-selectable reference and does
not replace an enabled Reference Profile for a new run.

The runtime must be the fixed nf-core/rnaseq 3.26.0 closure: immutable source
commit `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`, Nextflow 25.04.3, Amazon
Corretto 21.0.7.6.1, nf-schema 2.5.1, admitted OCI images, reference/STAR/Salmon
indexes, and any configured SortMeRNA database/index. Execution stays offline
with the adapter-owned hard config and no-pull/no-network Docker controls.
Partial or drifted runtime coordinates, an unavailable/disabled profile, or a
drifted private binding keep new execution unavailable; their values and paths
are not returned by the API.

OCI archives, JDKs, references, indexes, and fixture payloads are deployment
assets and must not be committed. The controlled tiny fixture proves execution,
cleanup, lifecycle, artifact, and QC contracts only; it does not establish
biological validity or production-scale performance.

The Redis timeout values must be positive finite numbers. The API queue client
uses the two-second connection timeout and five-second command read timeout by
default. The synchronous start and running-cancel routes run in FastAPI's worker
threadpool, so a slow or unavailable Redis endpoint cannot block the server
event loop. A start timeout returns the public-safe
`503 RUN_QUEUE_UNAVAILABLE` response; a stop timeout returns the equally
sanitized, retryable `503 RUN_CANCELLATION_UNAVAILABLE`. The worker connection
uses the same finite
connection timeout but deliberately does not inherit the API read timeout. RQ
sets the worker socket read timeout from its longer blocking dequeue interval,
so an idle worker can wait for work without being disconnected every five
seconds.

`encode-worker --burst` processes the jobs currently in the configured queue
and exits. It is intended for integration tests and operational checks; the
normal local worker stays running.

`ENCODE_PIPELINE_JOB_TIMEOUT_SECONDS` is the workflow deadline enforced by the
worker's `ProcessRunner` (seven days by default); it is not the outer RQ timeout.
RQ sets its job timeout to a fixed 300-second startup allowance, plus that
workflow deadline, plus a fixed 30-second cleanup grace. RQ starts this outer
timer immediately around `Job.perform`, so the startup segment covers bounded
platform work inside the job before `ProcessRunner` has spawned the workflow:
runtime composition, persistence/reference revalidation, workspace and command
construction, and process startup. It does not include queue wait, worker-fork,
or RQ's `prepare_job_execution` step. The 300-second value is a platform-owned,
finite single-host allowance, not a user workflow setting or a performance
benchmark. It bounds the protected single-host startup windows observed across
the successful and slowed Gate runs (the slowed pre-container window approached
five minutes) without changing the workflow's own timeout.

The production `encode-worker` uses a phase-aware `DurableWorker`. Its
death-penalty adapter leaves RQ's configured exception unchanged and converts a
`JobTimeoutException` to `WorkerHardTimeout` only when the timeout signal is
actually delivered while the worker is inside the wrapped `job._execute` main
phase. `WorkerHardTimeout` derives directly from `BaseException`, not
`Exception`, so application `except Exception` handlers cannot accidentally
normalize or swallow that outer deadline. Job preparation, surrounding
`Job.perform` bookkeeping, and success, failure, or stopped callbacks remain
outside the main phase and retain RQ's native timeout behavior. Other RQ timeout
exception types are also left unchanged.

The runtime dependency is restricted to the RQ 2.10 minor series
(`rq>=2.10,<2.11`) because the phase boundary currently relies on the private
`Job._execute` hook. A compatibility canary verifies that exact dispatch
contract plus RQ's public stop-command signature, stopped-callback signature,
work-horse process-group setup, and `killpg` behavior. CI runs real Redis
independent-process SIGALRM and process-cancellation tests.
Any RQ minor upgrade must deliberately update that guard and pass the real
signal test before the supported range is widened.

When the workflow deadline expires, the separate cleanup segment in that outer
window lets the worker terminate the directly spawned Snakemake process, perform
a best-effort drain of output that is immediately available, and persist the
durable failure before RQ applies its own timeout. The post-termination drain
stops at the first of
256 KiB, eight non-blocking selector iterations, or 50 milliseconds; a
descendant that keeps a pipe open cannot extend that bounded drain.

If the outer RQ timeout is delivered, the timeout exception passes through the
process and execution layers. The worker makes a best-effort SQLite transition
to `failed` with reason code `WORKER_JOB_TIMEOUT`, then re-raises the original
`WorkerHardTimeout` so RQ also records the job failure. The database mapping can
itself fail, so this is not a substitute for later operational reconciliation.
The grace does not extend the workflow's execution budget. User cancellation is
a separate RQ stop-command path described below; it terminates the RQ horse
process group rather than relying on `ProcessRunner`'s direct-child cleanup.

RQ result metadata is retained for one day and failure metadata for seven days.
These are scheduling-retention settings only; durable run state and events
remain in SQLite.

## Submission and execution lifecycle

Preflight remains an explicit prerequisite. A successful preflight validates
the adapter inputs, materializes the per-run workspace, completes a Snakemake
dry-run, and leaves the run in `planned`. Execution is then submitted explicitly:

```bash
curl -X POST "http://127.0.0.1:8000/api/v1/runs/${RUN_ID}/start"
```

`POST /api/v1/runs/{run_id}/start` returns `202` only after the queue has
accepted the run's stable job identity and SQLite records a dispatch marker and
the `queued` transition. Runs that have not completed preflight return `409`.
An unavailable queue returns `503` with `RUN_QUEUE_UNAVAILABLE`; a missing
workflow build identity returns `409` with
`RUN_WORKFLOW_BUILD_IDENTITY_MISSING`; and a queue/job identity or lifecycle
conflict returns `409` with `RUN_START_CONFLICT`. Public errors do not include
Redis URLs, credentials, command lines, or workspace paths.

The normal lifecycle is:

```text
PLANNED --start--> QUEUED --worker claim--> RUNNING --> SUCCEEDED | FAILED
                                                   \--stop acknowledged--> CANCELLED
```

### Durable workflow build identity

SQLite records the adapter's structured build identity on validated snapshots
and successful preflights. It includes the plugin and workflow versions,
contract versions, engine version, and a Conda lock or native container image
coordinate. Historical digest-based run and snapshot records retain their
original scheme and digest.

ENCODE reads the version from the scientific source package under the selected
workflow root. A Git checkout also records its HEAD commit. An installed
runtime records its published workflow archive revision with the version in
`upstream_release`. Its deployment package index supplies the runner's
`lock_sha256`. For a checkout, the adapter uses the Snakemake executable on
`PATH` or the explicitly bound executable. It compares the selected prefix's
Conda archive filenames and recorded MD5s with the explicit locks. Conda's
recorded install command can identify the selected filename when several
locks resolve to the same packages. A missing or ambiguous match makes ENCODE
unavailable. This check reads package-manager provenance. File contents inside
an installed Conda package and uncommitted checkout edits are outside its scope.

To reproduce snapshot drift with two existing Conda prefixes, set the paths
below to environments created from this checkout's `runner.lock` and
`ci-fast.lock`. The regression reads both prefixes, validates ENCODE against
the first, attempts consumption against the second, then consumes the original
snapshot after restoring the first runner.

```bash
export TEST_ENCODE_RUNNER_PREFIX=/path/to/runner-prefix
export TEST_ENCODE_CI_FAST_PREFIX=/path/to/ci-fast-prefix
export PATH="$TEST_ENCODE_CI_FAST_PREFIX/bin:$PATH"
../.venv/bin/python -I -S scripts/checkout_bootstrap.py --repository-root . pytest \
  test/api/test_encode_build_identity.py -q
```

Preflight captures the identity before planning and again after the Snakemake
dry-run. Source drift between those captures fails the run with
`PREFLIGHT_WORKFLOW_BUILD_CHANGED`. On success, the `validating -> planned`
transition, identity row, and final preflight event are committed in one SQLite
transaction. A legacy `planned` run without an identity is rejected by the start endpoint with
`409 RUN_WORKFLOW_BUILD_IDENTITY_MISSING`.

After a worker has validated the durable run/job assignment and converged the
run to `queued`, but before it claims the assignment, enters `running`, or
starts a process, it captures the reconstructed adapter's build coordinates. A
missing identity, unreadable local source, or mismatch becomes a durable
`failed` run with `RUN_WORKFLOW_BUILD_IDENTITY_MISSING`,
`RUN_WORKFLOW_BUILD_IDENTITY_UNAVAILABLE`, or
`RUN_WORKFLOW_BUILD_IDENTITY_MISMATCH`, respectively. The assignment remains
unclaimed and Snakemake is not started. The API and worker compose the command
builder and identity provider from the same explicit project source root, so
the verified logical entrypoint is the one used to build the command.

The RQ payload contains only `run_id`, serialized with RQ's JSON serializer.
The worker reopens SQLite, rebuilds the default registry and service graph,
reconstructs the execution plan from the persisted inputs, and verifies that
the materialized workspace still matches that plan. It does not receive an
adapter, service, configuration object, or other process-local instance from
the API. After atomically claiming the SQLite assignment, it executes the
rebuilt Snakemake command and records the terminal state. A missing or modified
workspace, command-construction error, process startup error, timeout, non-zero
exit, or handled worker exception becomes a durable `failed` run with a stable,
public-safe reason code.

SQLite remains canonical throughout this sequence. RQ status can help an
operator inspect scheduling, but API reads, restart recovery, duplicate-worker
suppression, events, logs, and terminal outcomes all use SQLite state.

## Worker initialization failure repair

Runtime bootstrap, dependency composition, and adapter reconstruction can fail
before the normal execution service is usable. The worker then makes a
best-effort attempt to reopen the canonical SQLite database without depending
on the adapter registry. It mutates the run only when the persisted assignment
strictly matches the dequeued run ID, job ID, `rq` backend, and queue name. With
that ownership proof, the fallback can repair a missing dispatch marker,
converge a still-`planned` run through `queued`, and durably transition the run
to `failed` with reason code `WORKER_INITIALIZATION_FAILED`. Identity drift or
an unrelated lifecycle state is left unchanged.

This repair still depends on reaching the canonical database. If the configured
database URL is invalid, unavailable, or points somewhere that does not contain
the matching assignment, the worker cannot truthfully write canonical state.
RQ records the job failure, but SQLite may remain at its previous state and
requires operator investigation or a later reconciliation path. The worker does
not fabricate a recovery from Redis metadata or mark a different database as
authoritative.

## Submission failure windows and idempotency

Submission deliberately separates a durable reservation from confirmed
dispatch so each crash window has an explicit meaning:

- Before enqueue, SQLite may contain a `planned` run and an assignment without
  `dispatched_at`. This is a reservation, not worker ownership. It survives an
  API restart and a retry reuses the same job ID.
- If Redis cannot confirm enqueue, the API does not synthesize `queued`. The
  reservation normally remains `planned` and retryable. A concurrent worker may
  already have advanced SQLite, so clients should treat the returned run and a
  subsequent `GET` as authoritative rather than infer state from the HTTP error
  alone.
- If Redis accepted the job but the API stopped before persisting the marker or
  transition, the worker can persist `dispatched_at`, atomically move
  `planned` to `queued`, and then claim the assignment. Retrying start converges
  on the same RQ job identity.
- Once `queued` and `dispatched_at` are durable, an API restart preserves the
  run without asking Redis. Once the worker claim is durable, a later API
  restart also preserves `running`.
- Repeated start requests reuse the stable assignment and cannot append a
  second `queued` event. A duplicate worker invocation sees `claimed_at` and
  returns without executing Snakemake again. A backend job whose run ID,
  function, queue, or stable job ID conflicts with SQLite is rejected.

These rules cover API failure and retry races. A hard worker crash after an
atomic claim still leaves durable evidence that the worker owned the run, but
there is no heartbeat or lease reconciler yet; the API does not guess that the
claimed job is dead.

## Restart semantics

Restart recovery follows durable ownership instead of treating every active run
the same:

- `validating` is currently API-owned preflight work. An API restart marks it
  `failed` with `RUN_INTERRUPTED_BY_API_RESTART`.
- `queued` is worker-owned only when its RQ assignment has a persisted
  `dispatched_at` marker. `running` requires the stronger `claimed_at` marker,
  which is written atomically with the worker's first durable event. An API
  restart preserves those records without querying Redis.
- An assignment row alone is only a reservation. A `queued` or `running` run
  without the marker required for its state is an orphaned legacy or invalid
  record. It is marked `failed` with
  `RUN_ORPHANED_AFTER_API_RESTART`.
- `created`, `planned`, and terminal runs remain unchanged.

Recovery checks ownership and writes the failed state plus one
`run_recovered_after_restart` event in a single SQLite write transaction.
Re-running recovery is idempotent. A claim marker proves the hand-off occurred;
it does not prove that a worker is still alive. Worker crash/heartbeat
reconciliation is deliberately not guessed by the API process.

## Explicit administrator recovery

`helixweave admin run` provides the local host-operator recovery surface. The
browser/API also enforce the trusted-LAN administrator/member role boundary;
that role model is not hosted multi-tenancy.
Each command requires an explicit file-backed SQLite URL. Mutations additionally
require the expected lifecycle status and the exact opaque job, backend, and
queue identity printed by diagnosis:

```bash
helixweave admin --database-url sqlite:////var/lib/helixweave/platform.db \
  run diagnose RUN_ID

helixweave admin --database-url sqlite:////var/lib/helixweave/platform.db \
  run fail RUN_ID --expected-status running \
  --job-id JOB_ID --backend rq --queue-name QUEUE_NAME \
  --notifications-env-file /etc/helixweave/notifications.env

helixweave admin --database-url sqlite:////var/lib/helixweave/platform.db \
  run requeue RUN_ID --expected-status queued \
  --job-id JOB_ID --backend rq --queue-name QUEUE_NAME
```

The supported deployed `run fail` invocation is run with the host authority
needed to read the root-owned mode-`0600` notification environment. The CLI
reads only the closed terminal-email key set for that one terminal mutation;
it does not export those values, and diagnose/requeue never read the file.

Diagnosis opens SQLite read-only and reports only lifecycle, opaque assignment
identity, marker booleans, bounded queue evidence, result-indexing state, and
stable reason codes. It never prints run inputs, workspace or database paths,
Redis connection details, worker/process identities, environment values, or
raw exceptions.

Requeue is deliberately narrower than retry. It republishes the same stable
assignment only when the run is queued, dispatch is durable, no worker has ever
claimed the assignment, cancellation is absent, and the exact RQ job is missing
or terminal. SQLite records the one-time request before Redis is changed and
records confirmation afterward, so a crash retries the same identity without
clearing monotonic markers. The exact replacement carries a request-bound,
path-free RQ marker, and exact worker entry or terminal callbacks durably close
the confirmation before pre-claim failure; Redis TTL expiry therefore cannot
strand an accepted request. A claimed or running run is never requeued.

Administrator failure allows an unclaimed queued assignment only when its job
is missing or exact-terminal. A claimed run requires exact-terminal evidence
and an assignment-bound managed-container scope whose endpoint identity exactly
matches the configured cleaner. The worker records that opaque pair from the
final `CommandSpec` only under its newly acquired exact claim and before
starting the scientific process; recovery uses the
persisted scope rather than recomputing it from the administrator's current
workspace. Legacy claimed assignments without that binding, endpoint drift,
cleaner unavailability, or cleanup failure are diagnostic-only and refuse
mutation. The same is true for a missing claimed job, a live or unproven
started owner, queue identity drift, queue unavailability, or pending
cancellation acknowledgement. Only after cleanup succeeds may the SQLite
status and public-safe audit event commit atomically.
No operation can create succeeded state, result generations, QC, artifact
publications, or other scientific evidence.

For a machine-readable health summary, `helixweave --doctor --json` adds
path-free counts for database/assignment, queue, terminal callback, result
indexing, and cleanup gaps. The normal prose doctor remains unchanged.

## Persistent process logs and environment isolation

The process runner drains stdout and stderr concurrently and appends bounded
line chunks to the run log tables while Snakemake is executing. Logs written
before a later process failure remain readable through
`GET /api/v1/runs/{run_id}/logs`; they are not stored in Redis or deferred until
the terminal transition. The default capture and persistence limit is
10,000,000 bytes per stream for one invocation. Additional output is drained to
avoid blocking the child, but is truncated with a structured warning. A log
persistence callback failure terminates the direct child and is mapped to a
durable execution failure.

Snakemake receives a reduced environment containing the runtime values needed
to locate the toolchain and trust store, such as `PATH`, selected Conda values,
locale, home, temporary-directory, and TLS certificate settings. Platform,
agent, cloud, source-control, and model-provider credentials are not inherited.
A `CommandSpec` is also rejected if it attempts to override a protected secret
name. In particular, the SQLite and Redis connection settings used by the API
and worker are not copied into the scientific subprocess environment.

## Deterministic worker E2E

`test/profiles/platform_worker_tiny/` is the platform execution profile. It has
one control-only sample while `use_control` is disabled, so the bundled
workflow resolves to a deterministic `all` job without invoking bioinformatics
tools or reading large scientific inputs. This is intentionally an engine and
lifecycle check, not a substitute for the scientific workflow tests.

`test/workers/test_tiny_execution_e2e.py` uses a real Redis queue, file-backed
SQLite, a separate `encode-worker --burst` process, and the real Snakemake
executable. It proves create → preflight → start, closes and reopens the API
before worker execution, observes `queued` survive restart, and then verifies
`queued` → `running` → `succeeded`, the durable dispatch and claim markers, RQ
completion, and persisted Snakemake log markers. Run it with:

```bash
ENCODE_PIPELINE_TEST_REDIS_URL=redis://localhost:6379/0 \
  PYTHONPATH=src python -m pytest -m platform_real_execution \
  test/workers/test_tiny_execution_e2e.py -v
```

`test/workers/test_cancellation_e2e.py` creates a deterministic, long-running
tiny Snakefile under a temporary controlled project root. It uses the same real
Redis, real Snakemake executable, file-backed SQLite, and independent
`DurableWorker` boundary. The test records the Snakemake/helper/child PIDs and
shared RQ horse process group, requests cancellation through HTTP, then proves
that the group is gone, no completion marker exists, logs remain persisted,
SQLite is `cancelled`, and RQ reports `STOPPED` in its failed-job registry.
Together with `test/workers/test_redis_process_integration.py`, these tests are
marked `platform_real_execution`. They run in the non-required
`platform-real-execution` job on manual dispatch, nightly schedule, and
published release—not in pull-request `fast-checks`.

Ordinary local deterministic-suite runs exclude the platform-real marker. An
explicit local platform-real run may skip when the dedicated Redis test URL is
absent. CI always supplies that URL and Redis service; once enabled,
`snakemake` and POSIX process groups are mandatory, and the JUnit gate rejects
any skip or xfail. Real scientific data execution remains covered by the
separate Snakemake profiles and scientific execution harness.

The required browser E2E uses the same controlled results project as the demo,
but an invocation-owned temporary database, workspace, queue, and service
sessions. It proves real validate → create → preflight → start → SUCCEEDED,
non-empty QC persistence, QC-source artifact navigation, exact safe download,
confirmed empty and redacted indexing-failure states, deep-link reload, mobile
cancellation, and bounded cleanup. This remains a platform integration gate;
scientific correctness remains in the existing workflow tests.

## Running cancellation semantics

The cancel route still moves `created`, `validating`, `planned`, or `queued`
runs immediately to `cancelled`. A queued RQ job may still dequeue, but its
worker rechecks SQLite and exits without starting `ProcessRunner` or Snakemake.

A running run has no synthetic `cancelling` status. Cancellation proceeds in
two durable phases:

1. SQLite atomically stores `cancellation_requested_at` and the first
   `cancellation_reason` on the claimed execution assignment, together with one
   `cancellation_requested` event. The run remains `running`; `ended_at` and the
   public run record's `cancellation_reason` remain unset.
2. The synchronous API route strictly matches the run/job/backend/queue and RQ
   job function, arguments, origin, started status, worker identity, and
   registered module-level stopped callback. It then calls RQ 2.10's public
   `send_stop_job_command`. A successful publish returns HTTP `202` while
   SQLite remains active; if acknowledgement or natural completion commits
   before the response is assembled, the route instead returns the canonical
   terminal snapshot with HTTP `200`. Publication itself is never treated as
   process-termination acknowledgement.
3. RQ kills and waits for the work horse process group. Snakemake and its normal
   descendants stay in that group because `ProcessRunner` does not create a new
   session. Only the parent's `on_stopped(job, connection)` callback can
   atomically store `cancellation_acknowledged_at`, move the expected
   `running` row to `cancelled`, set `ended_at` and the persisted reason, and
   append the single terminal event.

Repeated HTTP requests preserve the first intent and event but resend the stop
command while the run remains active, because Redis Pub/Sub delivery is not a
durable acknowledgement. Repeated callbacks are no-ops. Natural success or
failure and stop acknowledgement race through SQLite's expected-status write;
whichever terminal commit wins is preserved, so no second terminal event can be
created. A valid stopped callback without user cancellation intent atomically
moves an exactly matched `planned`, `queued`, or `running` execution to `failed`
with reason `WORKER_STOP_WITHOUT_CANCELLATION`, rather than impersonating a user
cancellation or leaving an RQ-stopped job active in SQLite.

An assignment/configuration conflict returns `409 RUN_CANCELLATION_CONFLICT`
without sending a stop. Redis, RQ, OS, missing-job, stale-job, or callback
identity failures return sanitized, retryable
`503 RUN_CANCELLATION_UNAVAILABLE`; an intent may remain durable for a later
retry, but SQLite is never changed to `cancelled` on that error. A pre-PR125 job
without the stopped callback is deliberately not killed.

After a successful RQ stop, the scheduling metadata is `STOPPED` and the job is
present in RQ's failed-job registry; API lifecycle reads still use SQLite. If
the stopped callback cannot reach SQLite after the process group is gone, the
run can remain `running` with a durable intent and requires operator diagnosis.
Heartbeat/lease reconciliation is intentionally not invented here.

Multi-tenancy, high availability, HPC scheduling, object storage, dynamic
workflow discovery, and automatic QC thresholds/conclusions remain outside
this local runtime.
