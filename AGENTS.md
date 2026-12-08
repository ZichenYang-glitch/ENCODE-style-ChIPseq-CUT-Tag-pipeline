# Repository Guidance

## Mission

This repository contains HelixWeave—a workflow-neutral, local/small-team omics
platform—and its bundled scientific adapters (starting with the ENCODE-style
ChIP-seq, CUT&Tag, ATAC-seq, and MNase-seq Snakemake workflow). The codebase is
evolving toward a pure-MIT public core for local trusted execution and
provenance plus a `helixweave.sdk` plugin ecosystem: during M1, existing
internal modules under `src/encode_pipeline/` stay in place while new top-level
public surfaces will be added under `helixweave.sdk` and `helixweave.testing`
(Stage 2 planned top-level packages).

Keep this file limited to durable defaults. Current priorities and delivery
sequence belong in `docs/development/workflow-platform-agent-roadmap.md`.

Use a lightweight, risk-driven workflow. Do not invoke Superpowers or external
Agency/swarm-style process frameworks by default. Subagents may handle
independent exploration, test or log analysis, disjoint implementation, or
read-only review when useful. Avoid duplicate work and overlapping writes; the
primary agent owns synthesis, integration, and verification.

## Architecture Boundaries

- `helixweave.sdk` and `helixweave.testing` (M1 Stage 2 planned public plugin
  contract and conformance facade) will become the sole public surface for
  external and refactored adapters, while internal implementation modules remain
  under `src/encode_pipeline/` during M1:
  - `src/encode_pipeline/platform/` owns workflow-neutral domain contracts.
  - `src/encode_pipeline/services/` owns workflow-neutral orchestration.
  - `src/encode_pipeline/api/` translates HTTP requests and responses; routes
    should stay thin.
  - `src/encode_pipeline/persistence/` owns SQLAlchemy repositories and Alembic
    migrations.
  - `src/encode_pipeline/workers/` owns Redis/RQ execution mechanics.
  - `src/encode_pipeline/adapters/` owns bundled workflow-specific schemas,
    validation, workspace planning, commands, and artifact/QC extraction.
- `workflow/` owns Snakemake rules and scientific behavior.
- `frontend/` owns workflow/run UX and consumes the generated API client.

Preserve these invariants:

- SQLite is the canonical lifecycle and result-metadata store. Redis/RQ is a
  queue and worker boundary, not a second lifecycle source of truth.
- Platform code must not depend on adapter-private validation payloads,
  workflow rule names, sample columns, or output paths.
- Generic API and frontend code must support adapter-owned schema contracts;
  never hard-code the current ENCODE schema version or limits as universal.
- Validated snapshots, durable job identity, lifecycle transitions, and
  cancellation acknowledgement are contracts. Change them deliberately.
- Scientific behavior stays in the adapter or workflow unless it is truly
  reusable across adapters.

M1 architectural red lines (enforced on `refactor/public-core` and downstream
work):

1. **SDK-only boundary**: External and refactored adapters may import only
   `helixweave.sdk` and `helixweave.testing`. Core, registry, CLI, and browser
   services must not hard-code specific workflow IDs or import adapter-private
   implementations.
2. **Minimal-hashing principle**: Do not add cross-layer or cross-adapter
   source-tree SHA-256 self-locks, host binary/tool-directory byte locks,
   Alembic migration byte-inventory locks, allowlist wheel hashes, or mandatory
   full-file hashing of large sequencing inputs/outputs on the execution hot
   path. Core retains only the `ValidatedInputSnapshot` canonical input digest;
   other layers record versions, Git commits, or container-native digests.
3. **Pure-MIT public surface**: The public core, frontend dependencies, and
   distributed wheels must never bundle non-commercial components (such as
   `wuepgg`) or commit large compiled frontend static artifacts into Git. Lab
   viewers attach through an optional external extension slot.
4. **Core persistence isolation**: Peri/AI write paths and lab-private archiving
   must not add coupling into Core run-creation or cancellation paths. In M1,
   they are disabled by default via configuration flags while retaining
   historical tables and migration compatibility.
5. **Self-contained package resources**: Runtime-required resources (such as
   `artifact-inventory.yaml` and demo/fixture profiles) must load from packaged
   resources rather than hard-coding runtime reads from `docs/` or `test/`.

## Change Discipline

Follow the [development workflow](docs/development/development-workflow.md) for
planning, specification depth, implementation handoff, and review. Use its
documentation guidance when scope, architecture, or user-facing behavior changes.

Search and read the relevant implementation and tests before editing. Prefer
established project seams, mature upstream projects, and applicable standards
before adding an abstraction.

- Make the smallest coherent change that solves the request.
- Keep each PR centered on one real consumer outcome. A new shared abstraction
  must have a real non-test consumer in the same PR; do not fold opportunistic
  refactors into the change.
- Do not combine unrelated refactors, formatting, or roadmap work.
- Small changes need no standalone plan document.
- For medium changes, keep a short in-session plan.
- Write a focused ADR or design note only for material changes to architecture,
  persistence, public contracts, worker semantics, or cross-repo integration.
- Explicit user instructions override roadmap sequencing. Surface conflicts
  instead of silently widening or redirecting scope.

## Contract Rules

- Never hand-edit `frontend/src/api/generated/`.
- When backend OpenAPI changes, run the frontend `openapi:regenerate` script
  and inspect both the specification and generated-client diff.
- Persistence schema changes require an Alembic revision and upgrade coverage
  from the supported prior schema.
- Treat workflow authoring schemas, artifact/QC models, and public error
  envelopes as versioned contracts.
- Preserve fail-closed path handling and redaction. Do not expose workspace
  paths, environment values, exception text, or private payloads through APIs.

## Testing

Run the minimum tests that provide credible evidence for the changed behavior.
Start at the lowest relevant layer and broaden according to blast radius.

- Add tests for real behavior or contracts, not duplicate coverage at every
  unit/API/browser layer.
- Broaden validation for lifecycle, persistence, worker, migration, OpenAPI,
  generated-client, artifact/QC, shared adapter, or browser-flow changes.
- For scientific workflow changes, run the relevant validator, DAG dry-run,
  snapshot, or tiny execution tests.
- Do not weaken assertions, add skips, or delete coverage merely to make a
  change pass.
- Run the full suites only when the change is cross-cutting, a release gate or
  CI requires them, or the user explicitly requests them.
- Historical Protected Bulk Gate SHA evidence recorded on `main` applies only
  to those corresponding historical commits and must never be carried forward as
  blanket evidence for refactored code. On `refactor/public-core` and exported
  public releases, release gating relies on the 4-layer lightweight identity
  model, out-of-tree plugin `AdapterConformanceSuite` checks, and native-CLI
  result parity on public datasets.
- Trust the pinned nf-core workflow for its internal scientific implementation.
  HelixWeave verifies the pinned identity and its own adapter, offline-execution,
  lifecycle, artifact/QC, API, and browser integration boundaries; do not
  recreate the upstream workflow's internal test system here.

Common commands, run from the repository root:

```bash
python3 -I -S scripts/checkout_bootstrap.py --repository-root . \
  pytest <targeted paths> -v
python3 -m ruff check <changed paths>
python3 -m ruff format --check <changed paths>
python3 -I -S scripts/checkout_bootstrap.py --repository-root . \
  validate --config config/config.yaml
snakemake -s workflow/Snakefile --configfile config/config.yaml -n

npm --prefix frontend test -- --run
npm --prefix frontend run typecheck
npm --prefix frontend run build
npm --prefix frontend run openapi:regenerate
```

Use `npm --prefix frontend run test:e2e` only for relevant browser/runtime
changes. See `docs/development/local-platform-runtime.md` for the real local
stack and its doctor/demo commands.

## Workspace And Git Safety

- Preserve pre-existing user changes, including changes in files you edit.
- Never reset, overwrite, or delete user work, local data, results, secrets,
  environments, or runtime state without explicit authorization.
- Do not merge, push, rebase, tag, rewrite history, or delete branches unless
  the user explicitly requests that action.
- Prefer an isolated worktree when the root tree is dirty or PR work needs a
  clean base.
- Shared environments contain only locked dependencies. Never install
  HelixWeave editable or leave a temporary checkout path in shared
  site-packages. For source-checkout verification, create a task-local
  environment from the locked dependencies, install that exact checkout in
  the task-local environment, and invoke it through the canonical bootstrap.
- Clean up only processes and temporary files that your own work created.

## Commit Attribution

- The human author/committer remains the person making the commit.
- Credit every AI model or agent that materially participated in the commit,
  including implementation, tests, documentation, review, or decision support.
  Review-only participation still counts.
- Each participating AI model or agent uses its own default co-author trailer
  exactly as emitted by its tool; do not override or restrict it.
- For Codex, use this trailer when it participated and its tool did not already
  inject one:

  ```text
  Co-Authored-By: Codex <noreply@openai.com>
  ```

- Include only participants that actually participated; omit the others.

## Definition Of Done

A change is done when its requested behavior is implemented, relevant tests
and contract checks pass, `git diff --check` is clean, and any services started
for verification are stopped. Report tests that were not run and remaining
risks plainly. Do not claim scientific or end-to-end validation beyond the
evidence actually executed.
