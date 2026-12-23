# FASTQ QC example plugin

The independent `helixweave-fastq-qc-example` distribution exposes the
`fastq-qc` workflow through the `helixweave.adapters` entry point. It accepts
one sample ID and up to 64 KiB of unwrapped, four-line Phred+33 FASTQ text.
This example exercises the Python SDK with inputs like these.

```json
{
  "config": {"fastq": "@read1\nACGN\n+\nIIII\n"},
  "samples": [{"sample_id": "library-a"}]
}
```

Preflight checks the staged FASTQ. Starting the run writes
`results/fastq_qc.json` with the read count, base count, GC percentage and
base-weighted mean Phred score. All bases, including N, count toward the GC
denominator. The QC index reports GC as a fraction and binds each metric
to the downloadable JSON artifact.

## Reproduce the installed-wheel checks

This plugin is a standalone Python SDK example. The Linux workbench loads
Workflow Packs. It does not load Python adapter entry points.

From the repository root, use the pinned environment to build the SDK,
example and conflict probe wheels. The rehearsal creates a temporary venv,
runs the plugin self-tests and checks discovery, conflicts and upgrades.

```sh
micromamba create --yes --prefix "$PWD/.local/sdk-ci" --file workflow/envs/ci-fast.lock
.local/sdk-ci/bin/python -I test/sdk_wheels/rehearse.py
```

For offline installation, set `PIP_NO_INDEX=1` and point `PIP_FIND_LINKS` at an
absolute wheelhouse containing the dependencies of `helixweave` and `pytest`
for the pinned interpreter.
