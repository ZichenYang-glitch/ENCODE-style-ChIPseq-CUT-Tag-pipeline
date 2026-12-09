# Workflow adapter conformance

External adapters import their contract types from `helixweave.sdk`. A
validation-only adapter implements `describe()`, `schema()`, and
`validate(inputs)`. Set `sdk_api_version` in the descriptor returned by
`describe()` to the version the plugin implements (for example, `"1.0.0"`).
The registry calls `schema()` during admission. A release test can exercise
the public contract with two input fixtures.

```python
from helixweave.testing import AdapterConformanceCase, verify_adapter_conformance


def test_adapter_contract(adapter, valid_inputs, invalid_inputs):
    verify_adapter_conformance(
        AdapterConformanceCase(adapter, valid_inputs, invalid_inputs)
    )
```

Declare optional operations in `WorkflowCapabilities.supports`. Supply an
absent absolute `planning_workspace` for execution planning, an adapter-prepared
`artifact_workspace` for artifact extraction, and vetted `qc_sources` for QC
extraction. The plugin owns scientific interpretation. The platform checks
workspace containment, binds files, and persists accepted results.

## Install and admit a plugin

Register a zero-argument factory or an adapter instance in the plugin's
distribution metadata.

```toml
[project.entry-points."helixweave.adapters"]
example = "example_adapter:make_adapter"
```

Set `HELIXWEAVE_ALLOWED_ADAPTERS` to a comma-separated list of installed
distribution names. Include `helixweave` to enable the bundled workflows.
The default list contains only `helixweave`. Names use PEP 503 normalization.
Deployments can also restrict entry point names before import with
`HELIXWEAVE_ALLOWED_ENTRY_POINTS` and declared workflow IDs after import with
`HELIXWEAVE_ALLOWED_WORKFLOWS`. Each registry requires unique workflow IDs
and a compatible SDK major version.

For external execution, configure `HELIXWEAVE_ALLOWED_EXECUTABLES` on the
worker with absolute executable paths separated by the OS path separator.
Execution requires a current build identity matching the admitted distribution
name and version. Include the selected Conda lock identifier or native
container image digest in that identity. For a single image, set
`container_digest` to `sha256:` followed by 64 lowercase hex digits, optionally
prefixed by the image name and `@`. For multiple images, each entry in
`container_images` takes the same form and may start with `process=` to identify
its consumer. All supplied image coordinates must be digest-pinned, including
when the identity also records a Conda lock. Set the matching plugin policies
in both managed service environments.

The complete public contract is in the [Adapter SDK v1 specification](../architecture/adapter-sdk-v1-spec.md).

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
