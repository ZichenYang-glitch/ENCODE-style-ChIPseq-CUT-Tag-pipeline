# Repository Guidance

## Mission

HelixWeave is a local-first, air-gap-ready control plane for trusted upstream
omics batch processing. The active architecture on `refactor/go-core` is a
static Go binary with an embedded workbench, three separately authoritative
storage planes, and five open plugin families. The Python
`refactor/public-core` branch is frozen at
`560565346103b3e5702e54c7b612080955e08a85` as the scientific comparison
baseline, not as the target control-plane architecture.

Keep this file limited to durable engineering defaults. Milestones, delivery
sequence, anti-scope, and release policy belong in
[the product roadmap](docs/development/workflow-platform-agent-roadmap.md).
Contract details live in the architecture specifications linked from
[the architecture overview](docs/architecture/platform-overview.md).

Use a lightweight, risk-driven workflow. Do not invoke external process
frameworks by default. Subagents may handle genuinely independent exploration,
test or log analysis, disjoint implementation, or read-only review when useful.
Avoid duplicate work and overlapping writes; the primary agent owns synthesis,
integration, and verification.

## Go Package DAG

`cmd/helixweave` is the only composition root. The following table is the
complete allowlist for direct imports among module-local packages. An
unregistered package or edge is a build-gate failure, not a request for an
implicit exception.

| Package | Allowed module-local imports | Ownership |
| --- | --- | --- |
| `internal/safefs` | none | Volume admission, root FDs, safe file and atomic operations |
| `internal/proctree` | none | Shim, process identity, containment, and drain evidence |
| `internal/pack` | `internal/safefs` | Pack compilation, parameter firewall, and generic declarations |
| `internal/bundle` | `internal/safefs` | Scientific bundle verification, sealing, and handoff |
| `internal/auth` | `internal/safefs` | Identity, ACL, scoped tokens, and the consumer-owned `AuthStore` interface |
| `internal/hook` | `internal/proctree`, `internal/safefs`, `internal/pack` | Four-verb oneshot protocol and interpreter admission |
| `internal/track` | `internal/bundle`, `internal/safefs` | Bounded display tracks, indexes, and streaming reads |
| `internal/runner` | `internal/proctree`, `internal/safefs`, `internal/pack`, `internal/hook` | Executor drivers, launch, resume, observation, and reconciliation |
| `internal/run` | `internal/runner`, `internal/bundle`, `internal/pack`, `internal/hook` | Lifecycle, transactions, recovery, publication, and deletion arbitration |
| `internal/sqlite` | `internal/run`, `internal/auth` | SQLite implementation of consumer-owned stores and projections |
| `internal/httpapi` | `internal/auth`, `internal/run`, `internal/bundle`, `internal/pack`, `internal/hook`, `internal/track` | Thin HTTP transport and public projections |
| `cmd/helixweave` | all eleven `internal/*` packages above | Composition root, CLI, embed, and concrete store wiring |

Preserve these invariants:

- Only `internal/sqlite` may import the SQLite driver. Domain packages define
  narrow store interfaces; they never import a concrete database driver.
- Only `cmd/helixweave` may import `internal/httpapi` and wire the concrete
  SQLite implementation. No `internal/*` package may import `cmd/*`.
- `internal/httpapi` must not import `internal/sqlite`; HTTP remains a transport
  over authenticated domain operations.
- Do not create catch-all packages named `core`, `common`, `models`, or `util`.
  Use short domain names and keep types with their owner.
- Workflow-specific scientific policy belongs in a Pack or external plugin.
  Generic code must not branch on a particular downstream project, intake
  release, assay, sample column, or private output layout.
- The engine and hooks never write the immutable generation root. Execution,
  control state, and scientific generations retain their separate ownership.

The table above mirrors the authoritative matrix in
[the storage and lifecycle specification](docs/architecture/go-core-storage-lifecycle-v1-spec.md).
CI must derive the dependency policy from that matrix, run
`go list -deps -json` as a blocking check, and enforce the same boundaries with
`depguard`. Unknown packages, reverse imports, and dependency cycles fail
closed.

## Go Engineering Discipline

- Build the delivery binary with `CGO_ENABLED=0` and `-trimpath`; verify the
  resulting ELF has no dynamic interpreter or shared-library dependency.
- Run `go test ./...` normally and `go test -race ./...` in a separate cgo-enabled
  job. Never treat the race job as optional when concurrency code changes.
- Use a pinned `golangci-lint` version, gofmt, `go mod tidy` zero-drift, and
  `go mod verify`. Generate `sqlc` and OpenAPI bindings, then require a clean
  diff instead of hand-editing generated output.
- Aim for **15,000 physical LOC** of handwritten production Go. CI reports
  growth above that target as a warning. Count tracked non-test `.go`
  files under the command and internal trees after gofmt, including blank lines,
  comments, CLI code, and any hand-edited generated file.
- LOC accounting is fail-closed: reject symlinks, production `//line`
  directives, unknown packages, extra modules or workspace-file escapes, and
  business logic moved into handwritten SQL, templates, sidecars, or scripts to
  evade the budget. A generated-file exception must be individually registered
  and exactly reproducible. Tests, third-party code, frontend, Pack declarations,
  and external hooks are reported separately, not silently omitted from review.
- Review growth for duplicate checks, redundant mappings, and unused options.
  Keep readable code and checks that protect sample attribution, scientific
  results, authentication, containment, and byte integrity. No offsetting
  deletions are required.
- Go and frontend production dependencies share the strict license allowlist
  `MIT`, `Apache-2.0`, `ISC`, and `BSD-3-Clause`; unknown licenses and exceptions
  fail closed. Keep lockfiles, notices, and SBOM evidence reproducible.
- Target **<650 KB gzip** for first-load JS and CSS. The published
  [S4 size gate](docs/architecture/frontend-and-agent-plugin-v1-spec.md)
  admits **≤650 KB gzip**. The full SPA budget is **<1.5 MB gzip**, with
  3 MB as the absolute CI ceiling. AgentDock and
  optional viewers stay lazy and isolated. An independent product website is not
  embedded and does not consume these budgets.

## Change Discipline

Follow the [development workflow](docs/development/development-workflow.md) for
planning, specification depth, implementation handoff, and review. Update the
relevant contract before changing behavior governed by it.

Read the relevant code and tests before editing. Before building or rewriting
a general-purpose capability, check existing code, the standard library,
current dependencies, applicable standards and public upstream interfaces.
For remaining gaps, look for mature open-source modules before writing a
custom implementation. Prefer direct use or a thin adapter. Follow the
[reuse and review guidance](docs/development/development-workflow.md#优先复用成熟开源实现)
when choosing a dependency or justifying custom code.

- Make the smallest coherent change that solves the request.
- Keep each PR centered on one real consumer outcome. A new shared abstraction
  must have a real non-test consumer in the same PR; do not fold opportunistic
  refactors into the change.
- Do not combine unrelated refactors, formatting, or roadmap work.
- Small changes need no standalone plan document. For medium changes, keep a
  short in-session plan.
- Write or revise a focused specification for material changes to architecture,
  persistence, public contracts, execution semantics, scientific interpretation,
  or cross-repo integration.
- Explicit user instructions override roadmap sequencing. Surface conflicts
  instead of silently widening or redirecting scope.

## Contract Rules

- Keep the 11-package DAG, 12-table control schema, Run/Attempt/Generation
  identities, four-verb hook protocol, BundleHandoff, and public error envelopes
  versioned and deliberately reviewed.
- The SPA OpenAPI contract is 36 paths / 41 operations, including the optional
  Agent path and counting HEAD separately. Regenerate the client after contract
  changes and require zero drift; never hand-edit generated client files.
- Privileged deletion reuses existing Run/Generation route resources. Keep its
  operator contract separate from the SPA operation budget rather than adding
  duplicate paths or silently changing the SPA count.
- Preserve fail-closed path handling, redaction, scoped authorization, and
  request idempotency. Do not expose controlled roots, environment values,
  credentials, exception text, or private payloads through APIs or Agent tools.
- Immutable generations are never edited in place. Pruning records `pruned`
  without rewriting the old manifest; deletion uses pins, drain proof, audit,
  and tombstones as specified in the storage contract.
- Preserve the three frozen scientific pipelines and their transitive
  dependencies until each corresponding Go Pack passes its G2 scientific
  equivalence gate.

## Testing

Run the minimum tests that provide credible evidence for the changed behavior,
then broaden according to blast radius. Add tests for real behavior or
contracts, not duplicate coverage at every layer. Do not weaken assertions, add
skips, or delete coverage merely to make a change pass.

For Go changes, start with the owning package, then run the full static build,
tests, race checks, lint, DAG, LOC, and affected black-box contract suites.
Lifecycle or storage changes require the relevant crash, cancellation, resume,
pin, pruning, and deletion fault injection. Pack changes require language-neutral
conformance and the affected scientific fixtures. Frontend changes require
typecheck, unit tests, production build, size and license checks, plus targeted
browser tests.

Common commands once the Go tree exists:

```bash
CGO_ENABLED=0 go build -trimpath ./cmd/helixweave
go test ./...
go test -race ./...
go list -deps -json ./...
golangci-lint run
```

Run `python3 scripts/ci/check_docs.py` with markdown-it-py installed and
`git diff --check` for documentation changes. The Go CI workflow also runs
actionlint and the CI policy tests. For changes to the native comparison
pipelines, use the [scientific qualification guide](docs/development/real-execution-harness.md)
and record the executed inputs, modes and outcomes.

## Team Responsibilities

The `helixweave重构` team owns the GPT-led `refactor/go-core` work.

- **Tibo** decides architecture, coordinates assignments, handles difficult
  backend work, and owns integration and technical acceptance from G1 through
  G2 and subsequent quality reviews. The maintainer approves the UI prototype.
- **durandal** leads Go backend implementation. **HW-Design** leads the frontend.
- **HW-Bio** leads bioinformatics contracts and user documentation, and checks
  domain semantics with support from **kk**.
- **HW-Go** supports system verification. **HW-Workbench** covers interaction
  and browser regressions.
- **HW-Review** leads independent acceptance for the exact candidate, checks
  critical findings and records the verdict, evidence and untested scope.
  **Peri** assists with black-box tests, fault injection and reproduction.
  Apply the same criteria to findings from either reviewer. Authors recuse
  themselves. If needed, Tibo assigns another uninvolved Codex Max reviewer.

Use Codex `gpt-6.3-astra` at `max` for Tibo, durandal, HW-Design and HW-Review,
and `xhigh` for HW-Bio. Keep the refactor lean and exclude Grok. Verify the
actual model across aliases and runtimes.

Give each deliverable one Codex owner and pair them with a different model
when useful. **gimi** (Gemini `gemini-4-neon-xhigh`) can contribute to frontend
and backend design, implementation, testing, and review. The Gemini
architecture reviewer checks both for duplicate work and machine-specific
assumptions. Record ownership and handoffs in the Multica issue. Use separate
worktrees for concurrent changes and name one writer per file. Subagents can
verify a focused concern inside the assignment. Tibo resolves design tradeoffs
and coordinates independent acceptance.

Route other HelixWeave work to `helixweave team`. Tibo leads design, delegation,
and final technical review. GPT on Codex handles routine implementation.

## Workspace And Git Safety

- Preserve pre-existing user changes, including changes in files you edit.
- Never reset, overwrite, or delete user work, local data, results, secrets,
  environments, or runtime state without explicit authorization.
- Do not merge, push, rebase, tag, rewrite history, or delete branches unless
  the user explicitly requests that action.
- Prefer an isolated worktree when the root tree is dirty or PR work needs a
  clean base. Never touch `main` or the frozen Python branch for Go-era work.
- Shared environments contain only locked dependencies. Never install the
  project editable or leave temporary checkout paths in shared site-packages.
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
