# Environment Guide

This workflow uses a small runner environment plus Snakemake-managed
rule-specific tool environments. The goal is to make the first install fast and
keep heavy or conflicting tools isolated.

For the shortest setup path, create only the runner environment first:

```bash
micromamba create -n chipseq-runner --file workflow/envs/runner.lock
micromamba activate chipseq-runner
```

Then run Snakemake with `--use-conda`:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml -n --use-conda
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 16 --use-conda
```

Snakemake creates the rule environments it needs on first use and reuses them
on later runs.

## Locked Environments

Every `workflow/envs/*.yml` has a matching `workflow/envs/*.lock` file generated
with [conda-lock](https://github.com/conda/conda-lock) in **explicit** format.
Snakemake's default `--use-conda` installation solves the rule YAML. An
explicit install from a `.lock` reproduces the exact package builds in that
file. The ENCODE FastQC, Trim Galore and core environments all specify
FastQC 0.13.0 exactly, so both installation paths select the tested release.
For a FastQC upgrade, update those three environments together and verify that
MultiQC reads both the raw and trimmed reports.

We evaluated `conda-lock` against `pixi` on the five most constrained
environments (`chipseq`, `idr`, `macs3`, `deeptools`, `picard`) on `linux-64`.
`conda-lock` resolved all of them, including `idr.yml` with its `python <3.10`
constraint. We render the lockfiles in explicit format so they can be installed
with `micromamba create --file` directly, without requiring `conda-lock` at
install time. For this reason the project uses `conda-lock`.

To install from a lockfile:

```bash
micromamba create -n chipseq --file workflow/envs/chipseq.lock
```

Or with conda:

```bash
conda create -n chipseq --file workflow/envs/chipseq.lock
```

## Updating an Environment

1. Edit the source YAML (`workflow/envs/<name>.yml`) to express the new intent.
2. Regenerate the lockfile:

   ```bash
   name=fastqc
   conda-lock lock -f "workflow/envs/$name.yml" -p linux-64 --kind explicit \
       --filename-template "workflow/envs/$name.lock"
   ```

3. Commit both the `.yml` and the `.lock`.

Review the YAML and lockfile diffs together and install the regenerated lock
in a fresh environment to verify the selected builds locally.

| File | Used for |
|------|----------|
| `workflow/envs/runner.yml` | First install and local workflow entry point; lockfile is `runner.lock` |
| `workflow/envs/ci-fast.yml` | Checkout-specific Python test environment; lockfile is `ci-fast.lock` |
| `workflow/envs/ci-lint.yml` | Local Ruff, snakefmt, and Snakemake lint tools; lockfile is `ci-lint.lock` |
| `workflow/envs/chipseq.yml` | Core runtime for tiny real-execution harness; lockfile is `chipseq.lock` |
| `workflow/envs/fastqc.yml` | FastQC with pinned OpenJDK 17 |
| `workflow/envs/trim.yml` | Trim Galore and cutadapt |
| `workflow/envs/align.yml` | Bowtie2 alignment and samtools conversion |
| `workflow/envs/samtools.yml` | samtools and bedtools operations |
| `workflow/envs/macs3.yml` | MACS3 peak calling and bedGraph signal rules |
| `workflow/envs/deeptools.yml` | deepTools `bamCoverage`, `computeMatrix`, and `plotProfile` |
| `workflow/envs/multiqc.yml` | MultiQC report aggregation |
| `workflow/envs/idr.yml` | IDR, isolated because Bioconda IDR currently requires `python <3.10` |
| `workflow/envs/seacr.yml` | SEACR, isolated because it brings an R runtime |
| `workflow/envs/python.yml` | Python helper rules, including PyYAML for result manifest generation |

All environment files use `conda-forge`, `bioconda`, and `nodefaults`.

## Why Not One Big Environment?

A single all-in-one environment is convenient in small projects, but it became
fragile here:

- IDR has older Python constraints in Bioconda.
- SEACR brings R.
- MultiQC brings a broad reporting stack.
- FastQC brings Java.
- deepTools and MACS3 bring modern Python scientific dependencies.

Putting all of those into one solve made installation slow and brittle. The
split layout lets each rule use the smallest compatible environment.

## What Happens on First Run?

The first `--use-conda` run may still spend time creating tool environments.
That is expected. The difference is that the first install no longer has to
solve every tool at once.

Typical behavior:

- First setup: install `chipseq-runner`.
- First dry-run or run with `--use-conda`: Snakemake prepares required rule
  environments.
- Later runs: Snakemake reuses the cached environments unless the env YAML
  changes.

By default, Snakemake stores rule environments under `.snakemake/conda/` in the
work directory. The directory is generated output and should not be committed.

## Common Commands

Create the runner:

```bash
micromamba create -n chipseq-runner --file workflow/envs/runner.lock
micromamba activate chipseq-runner
```

Dry-run with rule environments:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml -n --use-conda
```

Run with rule environments:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml --cores 16 --use-conda
```

Use a custom Snakemake environment cache location:

```bash
snakemake -s workflow/Snakefile --configfile config/config.yaml \
  --cores 16 --use-conda --conda-prefix /path/to/snakemake-conda-envs
```

Remove the local runner environment:

```bash
micromamba env remove -n chipseq-runner
```

Remove project-local Snakemake rule environments:

```bash
rm -rf .snakemake/conda
```

## Python package dependencies

The Linux kit runs without installing the Python project. The three native
Python entry points share one direct dependency, PyYAML. External executables
remain separate.

Use `.[legacy]` for the comparison adapters, the Bulk RNA-seq staging script
and historical database tools. This extra includes `jsonschema`. For a source
checkout running those tests with pip, install `.[dev,legacy]`. The locked
comparison environment below remains unchanged, including its pinned copies of
`mypy` and `diff-cover`. Neither tool is required by the current pip dev extra.

## Local scientific verification

From the repository root, create a Python environment for this checkout and
install the source tree into it. This command exercises the ENCODE DAG and
selected Hi-TrAC and Bulk RNA-seq contracts.

```bash
micromamba create -n helixweave-checkout --file workflow/envs/ci-fast.lock
micromamba activate helixweave-checkout
python -m pip install --no-deps --no-build-isolation -e .
python -I -S scripts/checkout_bootstrap.py --repository-root . pytest \
  test/test_dag_snapshots.py test/adapters/test_hitrac_pairs.py \
  test/adapters/test_bulk_rnaseq_results_contract.py
```

Use the same checkout launcher for real-tool tests once the runtime for the
selected workflow is ready.

| Workflow | Local prerequisites | Arguments after `--repository-root . pytest` |
| --- | --- | --- |
| ENCODE | Put the tools from `chipseq.lock` and the rule-specific environments on the tool search path. Set `MULTIQC` to the executable from `multiqc.lock` for the staged FastQC check. | `-m real_execution test/real_execution` |
| Hi-TrAC | Supply `HELIXWEAVE_HITRAC_RUNTIME_BINDING`, `HELIXWEAVE_HITRAC_REFERENCE_BINDING`, `HELIXWEAVE_HITRAC_REFERENCE_SHA256`, and `HELIXWEAVE_HITRAC_TINY_INPUTS`. See the [Hi-TrAC contract](development/hitrac-preprocess-contract.md). | `-m real_execution test/hitrac_qualification` |
| Bulk RNA-seq | Prepare the pinned offline nf-core/rnaseq 3.26.0 runtime and tiny fixture manifest. Set `HELIXWEAVE_REQUIRE_BULK_RNASEQ_REAL_EXECUTION=1` and the runtime, fixture and managed Docker settings required by the [real-execution harness](../test/bulk_rnaseq_real_execution/support.py). | `-m bulk_rnaseq_real_execution test/bulk_rnaseq_real_execution` |

For G2 data sets, native comparisons and acceptance thresholds, see the
[scientific qualification guide](development/real-execution-harness.md).

## Pull request checks on `refactor/go-core`

The [Go CI workflow](../.github/workflows/go-ci.yml) runs for pull requests
targeting this branch and for pushes to it. Its `go-core-gate` requires all
eight prerequisite jobs to succeed.

- `docs` checks workflow syntax, Markdown links, the proposed Git diff, Go
  line-count policy, and the CI policy tests.
- `contracts` verifies the tracked API contract and generated code.
- `go-frontend` installs the npm lockfile, typechecks, runs Vitest, and checks
  the build, licenses, notices, viewer isolation, and bundle size.
- `go-static`, `go-quality`, and `go-race` run their Go build and test steps
  once the root Go module exists.
- `pack-and-fault-pr` and `browser` check which implementation is present and
  exercise the corresponding Pack, fault, and browser scenarios as they land.

## Troubleshooting

If `snakemake` is not found, activate the runner:

```bash
micromamba activate chipseq-runner
```

If a rule environment fails after an env YAML change, remove the Snakemake
environment cache and retry:

```bash
rm -rf .snakemake/conda
snakemake -s workflow/Snakefile --configfile config/config.yaml -n --use-conda
```

If Conda channel mixing appears in logs, prefer strict channel priority:

```bash
conda config --set channel_priority strict
```

If downloads are slow, rerun the same command. Conda and micromamba reuse
partial package caches where possible, so a second attempt often resumes much
faster than the first.
