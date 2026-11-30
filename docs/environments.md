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

The CI `lock-check` workflow fails if a YAML is modified without a matching
`.lock` file.

| File | Used for |
|------|----------|
| `workflow/envs/runner.yml` | First install and local workflow entry point; lockfile is `runner.lock` |
| `workflow/envs/ci-fast.yml` | GitHub Actions Python tests, coverage, API runtime, and browser backend; lockfile is `ci-fast.lock` |
| `workflow/envs/ci-lint.yml` | GitHub Actions Ruff, snakefmt, and Snakemake lint tools; lockfile is `ci-lint.lock` |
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

## Tiny Real Execution

The tiny scientific real-execution harness intentionally uses the core
`chipseq` runtime instead of creating all rule-specific environments:

```bash
micromamba create -n chipseq --file workflow/envs/chipseq.lock
micromamba activate chipseq
python3 -m pytest -m real_execution \
  test/real_execution -v
```

This tier covers focused samtools contracts plus real preprocessing and signal
generation on synthetic data. The `chipseq` environment includes pytest and the
core tools. For the staged FastQC report check, set `MULTIQC` to the executable
installed from `workflow/envs/multiqc.lock`.

## CI Behavior

GitHub Actions keeps deterministic and real execution separate:

- `fast-checks` uses `workflow/envs/ci-fast.lock`. Pull requests run one fast
  unit/contract/validator/DAG-smoke pytest selection as two deterministic
  path-hash shards combined into one coverage artifact. Pushes to `main`,
  manual dispatches, nightly schedules, and releases run one complete
  deterministic selection in the same sharded form and environment.
- `platform-real-execution` uses `workflow/envs/ci-fast.lock` plus a real Redis
  service for Redis/RQ, SIGALRM, cancellation, and tiny Snakemake contracts.
- `real-execution` uses `workflow/envs/chipseq.lock` for the complete
  `test/real_execution` scientific tier.
- `container-smoke` builds the runner image and exercises `profiles/default`.
- `lint` uses `workflow/envs/ci-lint.lock` without installing the project or
  resolving tools from a live package index.

The three real jobs run only on manual dispatch, nightly schedule, or published
release, and are not recommended required PR checks. Their pytest entry points
are fail-closed and require zero skips and zero xfails in CI.

Full rule-specific environments are primarily for real user runs with
`--use-conda`.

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
