# Adding an assay or output

1. Record the expected inputs, output units, attribution and failure conditions in the native scientific contract. Include a small input with an independently checkable expected result.
2. Declare the assay parameters, result dictionary and output roles in the Pack. For the native ENCODE comparison workflow, update the [artifact inventory](../../src/encode_pipeline/artifacts/artifact-inventory.yaml) and the [output contract](../output-contract.md) together.
3. Put workflow-specific interpretation in the Pack or its four-verb hook. Exercise the affected success and failure cases in conformance and compare the candidate with the frozen native workflow on identical inputs.
4. Review changes to sample, replicate, coordinate, count and missing-value semantics with the scientific reviewer. Record both measured outputs and cases still awaiting qualification.

See the [Pack and hook specification](../architecture/workflow-pack-and-hook-v1-spec.md) for the wire contract.
