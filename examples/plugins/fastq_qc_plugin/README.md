# FASTQ QC example plugin

The independent `helixweave-fastq-qc-example` distribution exposes the
`fastq-qc` workflow through the `helixweave.adapters` entry point. It accepts
one sample ID and up to 64 KiB of unwrapped, four-line Phred+33 FASTQ text.
For example, submit the following body to `POST /api/v1/workflows/fastq-qc/validate`.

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

## Install and authorize the example

From the Core checkout on Linux x86-64, use CPython 3.12.13 as pinned in
the example's packaged lock. Install the API and plugin into the same active
venv and use its environment for both the API and the Worker.

```sh
python -m pip install '.[api]' ./examples/plugins/fastq_qc_plugin
export HELIXWEAVE_ALLOWED_ADAPTERS=helixweave,helixweave-fastq-qc-example
export HELIXWEAVE_ALLOWED_EXECUTABLES="$VIRTUAL_ENV/bin/fastq-qc-example"
```

## Reproduce the installed-wheel acceptance tests

Run the following from the Core checkout with Node from `.nvmrc`,
micromamba and `redis-server` available. The test creates a temporary venv,
builds the Core, example and conflict probe wheels, installs them, and runs
authenticated HTTP calls with a private Redis socket and an RQ Worker process.
It feeds the live schema to the frontend's existing `readWorkbenchSchema`
function. The final output includes the two input digests, QC values, wheel
upgrade decisions and SQLite upgrade and restore results.

```sh
micromamba create --yes --prefix "$PWD/.local/sdk-ci" --file workflow/envs/ci-fast.lock
npm --prefix frontend ci --no-audit --no-fund
.local/sdk-ci/bin/python test/sdk_wheels/rehearse.py
```

Use `--redis-server /absolute/path/to/redis-server` to select the Redis binary.
For an offline installation, set `PIP_NO_INDEX=1` and `PIP_FIND_LINKS` to an
absolute wheelhouse containing the dependencies of `helixweave[api]` and
`pytest` for the pinned interpreter. The default deterministic pytest suite
runs the wheel cases against its locked dependencies with an in-memory Redis
test double. The standalone command above also runs the existing 96-case
identity drift matrix against the installed Core.
