# Omics Intake integration

HelixWeave accepts the common `IntakeDraftV1` format. A producer or external
Intake plugin translates its own files into a draft. The host checks the
draft and local file bindings before confirmation. An upstream readiness
flag grants no access to local files.

The [Pack and Hook specification](workflow-pack-and-hook-v1-spec.md) defines
the boundary. The [draft reader](../../internal/pack/intake.go) and
[workbench](../../internal/httpapi/draft.go) use the same contract. This
change adds no converter for Omics Intake files.

## Retired Python preview

The former `InputBundleImportService` inspected a producer-specific
`intake-bundle.json` in memory. It supported only Omics Intake 0.2 and the
`encode-render-v3` mapping. It had no CLI, workbench or stored-result reader
as a consumer. Its schema, adapter capability and mapper have retired together.
Existing result bundles, the Go handoff format and stored records are unchanged.

For the historical specification and schema, inspect this document and
`src/encode_pipeline/contracts/omics_intake/` at commit
`8b9495602bcd561020be16a96af065a1672d55c1`. Scripts that imported that private
Python service directly would need to stay on the earlier implementation
until their producer supports the common draft format.
