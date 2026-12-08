# Workflow Adapter Conformance

The adapter conformance suite is the release-time contract gate for workflow
adapters. It complements runtime platform validation; it does not make adapter
filesystem output trusted.

## Use the suite

Install the project development dependencies so JSON Schema 2020-12 validation
is available, then create one adapter-owned test fixture:

```python
from encode_pipeline.testing import (
    AdapterConformanceCase,
    verify_adapter_conformance,
)


def test_adapter_conformance(adapter_case: AdapterConformanceCase) -> None:
    verify_adapter_conformance(adapter_case)
```

`AdapterConformanceCase` requires:

- the adapter instance;
- valid and invalid `WorkflowInputs`;
- a fresh absolute path for pure workspace planning;
- an adapter-prepared absolute artifact workspace;
- any platform-vetted `QcSourceDocument` fixtures.

The fixture owns scientific input and output meaning. The shared runner owns
only workflow-neutral contract checks.

Adapter-controlled descriptors, methods, and schema serialization are invoked
through a bounded diagnostic boundary. Failures expose only the contract
coordinate and do not chain the adapter's original exception into a traceback.

## Capability rules

The current platform vocabulary is:

- `validation`
- `dag_preview`
- `workspace_plan`
- `command`
- `input_authoring`
- `artifact_extract`
- `qc_summary_extract`

Names are exact, unique lowercase tokens. Unknown names fail adapter
construction rather than appearing as inert API promises.

For a declared callable capability, the adapter must return a successful
`Result` containing the corresponding platform value type. For an undeclared
base-protocol capability, the method must return a structured failure. The QC
capability is optional at the protocol level, so its declaration and
`QcSummaryExtractingAdapter` implementation must agree.

All adapters exposed through the current authoring platform declare
`input_authoring` and return a fresh, stable, valid JSON Schema 2020-12 contract.

## What the suite proves

The suite checks metadata, schema, validation, DAG preview, workspace planning,
command construction, artifact candidates, QC candidates, and capability
truthfulness. A test-only minimal adapter proves that the registry,
workflow-info, validation, workspace-planning, artifact-indexing, and
QC-indexing services do not require an ENCODE workflow-ID branch.

Artifact and QC platform services still enforce lifecycle state, build
identity, path containment, regular-file and size rules, candidate types, and
atomic persistence. Conformance never bypasses those runtime checks.

> **Scope note**: The `encode_pipeline.testing` fixture requirements
> (`planning_workspace`, `artifact_workspace`), failure-stub rule for undeclared
> base-protocol capabilities, mandatory `input_authoring` expectation, and full
> capability-suite checks in the three sections above describe the **pre-SDK
> baseline (`0c4d817b`)** only. For the **M1 Stage 2** contract (`helixweave.testing`),
> see `Current deployment limit` below and the
> [Adapter SDK v1 spec](../architecture/adapter-sdk-v1-spec.md).

## Bundled workflow support

| Workflow ID | Authoring | Local execution | Engine / upstream |
| :--- | :--- | :--- | :--- |
| `encode-style-chipseq-cuttag-atac-mnase` | Available | Existing bundled local composition | Snakemake |
| `bulk-rnaseq` | Available even without runtime assets | Available only after the complete operator binding passes live admission | Nextflow; nf-core/rnaseq 3.26.0 at `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4` |
| `hitrac-preprocess` | Available | `not_configured` until qualified artifact/QC publication is implemented | tracPre2 preprocessing; pinned cLoops2/tracPre2 `git-v0.0.5` at `de6cc732fa00b408551b9f4272933640c08447f1` |

The workflow list/detail API publishes the adapter schema version, safe
upstream identity, authoring capabilities, and a path-free execution state.
An absent or rejected bulk runtime is `not_configured` or `unavailable`; it is
never reported as runnable. API create/start and the worker recheck the same
server-owned authority, so a UI button is not the security boundary.

## Current deployment limit

On the **pre-SDK baseline (`0c4d817b`)**, `encode_pipeline.testing` enforces the
rules documented above: `AdapterConformanceCase` requires `planning_workspace`
and `artifact_workspace`, undeclared base-protocol methods must exist and return
structured failures, exposed authoring adapters declare `input_authoring`, and the
suite exercises DAG preview, workspace planning, command construction, artifact
extraction, and QC extraction. The local `CommandBuilder` and
`WorkflowBuildIdentityProvider` remain composed for this repository's bundled
ENCODE Snakemake source, so that baseline conformance seam does not admit an
arbitrary external package into the durable worker.

Starting in **M1 Stage 2** (via the planned `helixweave.testing` facade),
[Adapter SDK v1 spec](../architecture/adapter-sdk-v1-spec.md) supersedes those
baseline conformance requirements:

- Only `describe()`, `schema()`, and `validate()` are mandatory;
- Capabilities are grouped and dispatched by explicit declaration in
  `WorkflowCapabilities.supports` — undeclared capabilities (including
  `workspace_plan`, `command`, `artifact_extract`, `qc_summary_extract`,
  `dag_preview`, and `input_authoring`) are never invoked and **do not require
  failure stubs or unused workspace/artifact fixtures**;
- `AdapterConformanceSuite` checks only the 3 mandatory members plus whichever
  optional capability groups the adapter explicitly declares;
- Dynamic discovery uses Python standard
  `importlib.metadata.entry_points(group="helixweave.adapters")` with a
  package-name-first deployment allowlist, SDK major-version check, and
  fail-closed duplicate/load-failure handling (superseding the deferred status
  in the earlier
  [selection decision](../architecture/bulk-rnaseq-adapter-decision.md)). Do not
  add a custom module scanner.
