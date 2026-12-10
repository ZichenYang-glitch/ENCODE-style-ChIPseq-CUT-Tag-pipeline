# HelixWeave

**Local omics analysis, from reviewed inputs to durable evidence.**

[![CI](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/workflows/ci.yml)
[![Lint](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/workflows/lint.yml/badge.svg?branch=main)](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/workflows/lint.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

HelixWeave is a local, workflow-neutral omics analysis platform. Its bundled
registry includes ENCODE-style epigenomics, Bulk RNA-seq (nf-core/rnaseq
3.26.0), and Hi-TrAC preprocessing.

It is built for a workstation or a small trusted team: author inputs from an
adapter-owned schema, validate them into an immutable snapshot, execute a
durable local run, and review logs, QC, and artifacts in the browser.

HelixWeave is the product name, the Python distribution is `helixweave`, and
the primary CLI is `helixweave`. The `encode_pipeline` import namespace,
existing `encode-*` commands, workflow IDs, and repository slug remain
compatibility identities for v0.4.0.

![HelixWeave artifact workbench showing a succeeded deterministic run, indexed artifacts, and safe download details](docs/assets/helixweave-artifact-workbench.png)

_A real deterministic platform demo. It exercises the persisted run, artifact,
and download path; it is not a scientific-data validation result._

## How it works

```mermaid
flowchart LR
    Browser[Browser] --> API[FastAPI]
    API --> Services[Workflow-neutral services]
    Services <--> SQLite[(SQLite lifecycle truth)]
    Services -->|durable run ID| Queue[Redis / RQ handoff]
    Queue --> Worker[RQ worker]
    Worker --> Adapter[Workflow adapter]
    Adapter --> Engine[Snakemake / Nextflow]
    Engine --> Files[Workspace artifacts and QC files]
    Files --> Extract[Adapter artifact and QC extraction]
    Extract --> Services
    Worker -->|claim, logs, terminal state| SQLite
```

SQLite is the canonical store for lifecycle and indexed result metadata.
Redis/RQ is the execution boundary, not a second source of lifecycle truth.
Scientific rules and file semantics remain owned by the selected adapter and
workflow.

## What works today

| Track | Journey | Current implementation |
| :--- | :--- | :--- |
| **Platform** | Author → validate → run → results | Schema-driven config/sample authoring, structured validation, immutable validated snapshots, durable execution, run history, logs, QC, artifacts, and downloads. |
| **ENCODE adapter** | FASTQ/config → Snakemake → scientific outputs | ChIP-seq, CUT&Tag, ATAC-seq, and MNase-seq policies, environments, DAGs, artifacts, and QC extraction. |
| **Bulk RNA-seq adapter** | Samples/config → nf-core/rnaseq → scientific outputs | Schema-driven authoring and validation are always available; execution uses the admitted, offline nf-core/rnaseq 3.26.0 runtime and produces indexed artifacts and QC. |
| **Hi-TrAC adapter** | Paired FASTQ → BEDPE and QC summary | Local execution requires a verified runtime binding and reference profile. See [Hi-TrAC operations](docs/development/hitrac-preprocess-operations.md). |

| Capability | Available now |
| :--- | :--- |
| Input authoring | Adapter-owned JSON Schema drives supported config fields, samples, options, and review. Advanced YAML and TSV import remain available. |
| Peri draft suggestions | A local owner can [enable a bound Peri model](integrations/peri-bound/README.md) for one explicitly authorized integer field, with per-grant request, token and spending limits. |
| Validation | Server validation returns structured issues and an immutable, expiring validated snapshot for run creation. |
| Lifecycle | File-backed SQLite persists runs, events, logs, assignments, cancellation intent, and result metadata across API restarts. |
| Local execution | Redis/RQ hands a durable run identity to an independent worker that executes the adapter-selected Snakemake or Nextflow process. |
| Run control | Preflight, explicit start, progress, live persisted logs, and acknowledged process-group cancellation. |
| Evidence | Filterable run history, indexed artifacts, fail-closed downloads, and a QC workbench with source-artifact navigation. |
| Genome tracks | In a run’s indexed artifacts, select **View tracks** to inspect track metadata, prepare a derivative, or download its data and index. |
| Historical tracks | In **Catalog**, select a project and experiment, choose **View version** on a sealed result. Download links use the data and index pinned to that version. [Historical track access](docs/development/experiment-archive-track-history.md) |
| Laboratory access | Administrator-managed member accounts, trusted-LAN sessions, CSRF protection, and per-user terminal notification preferences. |
| Operations | Reference Profiles, artifact publication, exact-identity run recovery, and offline systemd deployment install/verify/upgrade/rollback. |

The default registry contains all bundled workflows. The platform contracts
remain workflow-neutral; onboarding any additional workflow still requires an
explicit adapter and deployment integration.

In a run's track catalog, `track_type` identifies the source format. When a download
is ready, `content_format` identifies the records served at `content_path`.
For BEDPE paired-end tags, preparation produces BGZF-compressed `longrange` records
and a separate tabix index.

Set `HELIXWEAVE_VIEWER_URL` on the API process to enable **Open in external viewer**.
Use a public HTTP(S) URL on a separate hostname, optionally with a path prefix.
HelixWeave cookies are host-wide, so a viewer on the same hostname (including a
different port) gets no link. Credentials, query strings and fragments also disable
the link. On click, the sidecar receives public IDs in the fragment (`#run=…` or `#project=…&experiment=…&archive=…`). It manages its own
authentication. The UI never passes track URLs, session tokens or filesystem paths.

A clean Python checkout builds a Core-only wheel. To include the UI, run
`npm --prefix frontend ci` and `npm --prefix frontend run build` before
`python -m pip wheel --no-deps .`. To also ship a prepared source distribution,
run `python scripts/package_frontend_assets.py` before `python -m build`.

## Local trial

### Docker Compose quickstart

With Docker and Docker Compose installed, start the complete local stack from the
repository root:

```bash
docker compose up
```

The first run builds the API/worker and frontend images, migrates the persistent
SQLite database, starts Redis and one RQ worker, and prepares a deterministic
synthetic demo. Open <http://127.0.0.1:5173>. Only that frontend port is
published, and it is bound to loopback. The initial administrator password is
randomly generated once; retrieve it with `docker compose logs init` and sign in
as `admin`. Existing deployments do not print or replace the password.

The prepared demo also supports a scriptable validate → snapshot → durable run
loop in one command:

```bash
docker compose exec api python /usr/local/bin/helixweave-quickstart-demo
```

The demo proves the platform path, not scientific correctness. Peri/Agent
routes and UI actions are hidden by default. Lab operators can explicitly mount
those routes with `HELIXWEAVE_ENABLE_PERI=true docker compose up`; the separate
owner/model configuration described in the [Peri integration guide](integrations/peri-bound/README.md)
is still required to make an assistant available. Stop the stack with `Ctrl-C`
or `docker compose down`; named volumes retain the database and workspaces.

### Source-checkout trial

Use the [local trial checklist](docs/local-trial-checklist.md) for the supported
fresh-install path, database upgrade check, runtime doctor, both workflow
availability states, deterministic ENCODE demo, and browser evidence. Detailed
ports, storage, process ownership, and cleanup behavior live in the
[local runtime guide](docs/development/local-platform-runtime.md).

The verified wheel exposes `helixweave --help` and the equivalent
`python -m encode_pipeline --help`. It includes deployment operator resources and, for a UI release, the
verified frontend assets. The sdist includes the exact
release-owned ENCODE workflow/profile/script source closure used by the
offline bundle producer. Scientific environments, reference data, indexes,
Nextflow/JDK, and OCI images remain explicit operator inputs; neither artifact
downloads them or requires a Git checkout.

Use `helixweave bundle --help` to discover the public offline producer for
platform, ENCODE runtime, and Bulk RNA-seq runtime deployment transports. The
[local runtime guide](docs/development/local-platform-runtime.md) documents the
required release artifacts and operator-prepared caches. Deployment bundles
are local operator transports, not additional GitHub Release assets.

After completing the checklist prerequisites, the maintained launcher checks
the product environment and starts the deterministic input-to-results demo:

```bash
helixweave --doctor
helixweave --input-authoring-demo
```

Open <http://127.0.0.1:5173>, choose the ENCODE workflow, and select
**Author inputs**. The launcher prints
`.local/results-visibility-demo/results-visibility-inputs.json`; use its
`resultsConfig` in YAML mode and import the TSV at `samplesPath`. Then:

1. Review and validate the inputs.
2. Create the run from the validated snapshot.
3. Wait for preflight, then select **Start run**.
4. Follow activity and logs until the run succeeds.
5. Inspect the indexed QC metrics and download the source artifact.

Press `Ctrl-C` once to stop services started by the launcher. The demo uses a
controlled synthetic project and proves the platform journey, not scientific
correctness or production-scale performance.

## User journey

```mermaid
flowchart LR
    Choose[Choose workflow] --> Author[Author inputs]
    Author --> Validate[Validate]
    Validate --> Snapshot[Create immutable snapshot]
    Snapshot --> Run[Create and preflight run]
    Run --> Start[Start run]
    Start --> Monitor[Monitor progress and logs]
    Monitor --> Evidence[Inspect QC and artifacts]
```

The browser never turns a draft directly into execution. Only a successful
server validation can create the snapshot consumed by run creation.

## ENCODE scientific adapter

The bundled adapter uses Snakemake and preserves the existing
`encode-style-chipseq-cuttag-atac-mnase` workflow identity.

| Assay | Layout | Implemented core path | Important boundary |
| :--- | :--- | :--- | :--- |
| ChIP-seq | SE / PE | MACS3 narrow or broad peaks, signal tracks, QC, controls, and replicate-aware outputs | Advanced reproducibility follows the maintained policy. |
| CUT&Tag | SE / PE | MACS3 narrow or broad peaks and CUT&Tag fragment-size QC | Optional SEACR sidecar applies only to eligible PE samples. |
| ATAC-seq | SE / PE | Tn5-aware MACS3 narrow peaks, signal tracks, and QC | Broad peaks and footprinting are not implemented. |
| MNase-seq | PE only | Sub/mono/di fragment BAMs, dyad and mono-occupancy tracks, QC, and pooled outputs | No dedicated DANPOS3, iNPS, or SEM caller is implemented. |

For assay-specific truth, use the [configuration reference](docs/configuration.md),
[sample sheet reference](docs/sample-sheet.md),
[QC guide](docs/qc-interpretation.md), and
[reproducibility policy](docs/reproducibility-policy.md). For a new run with
two- and three-replicate experiments, the [mixed-mode example](docs/reproducibility-policy.md#same-run-with-two--and-three-replicate-groups)
shows how to request IDR and consensus in the same run.

Create the locked scientific runner and validate the committed example
metadata:

```bash
micromamba create -n chipseq-runner --file workflow/envs/runner.lock
micromamba activate chipseq-runner
python3 -I -S scripts/checkout_bootstrap.py --repository-root . \
  validate --config config/config.yaml
```

The example FASTQ paths are illustrative. Before a Snakemake dry-run, edit
`config/config.yaml` and `config/samples.tsv` to reference real inputs, then
follow the [ENCODE scientific quick start](docs/quickstart.md). Execution,
controls, reference preparation, containers, and troubleshooting belong there
and in the [environment guide](docs/environments.md).

Bulk RNA-seq authoring and validation do not require local execution assets.
Execution remains unavailable until an operator admits the complete pinned
runtime, reference/index closure, and managed Docker endpoint described in the
[local runtime guide](docs/development/local-platform-runtime.md). The
controlled tiny acceptance fixture proves execution and result contracts, not
biological validity or production-scale performance.

## Extension boundary

| Area | Owns |
| :--- | :--- |
| `src/encode_pipeline/platform/` | Workflow-neutral domain contracts. |
| `src/encode_pipeline/services/` | Validation, planning, submission, execution, cancellation, and result orchestration. |
| `src/encode_pipeline/api/` | Thin HTTP translation over public service contracts. |
| `src/encode_pipeline/persistence/` | SQLite repositories and Alembic migrations. |
| `src/encode_pipeline/workers/` | Redis/RQ execution mechanics and process ownership. |
| `src/encode_pipeline/adapters/` | Workflow-specific schemas, validation, planning, commands, artifacts, and QC extraction. |
| `workflow/` | Snakemake rules, scientific configuration, environments, and outputs. |
| `frontend/` | Workflow, authoring, run, artifact, and QC experience. |

This boundary does not imply arbitrary zero-configuration workflow loading.
The current command/build composition is still tied to the bundled repository
source; see [adapter conformance](docs/development/adapter-conformance.md).

## Documentation

| Topic | Maintained reference |
| :--- | :--- |
| Platform and frontend design | [Architecture overview](docs/architecture/platform-overview.md), [frontend visual direction](docs/development/frontend-visual-direction.md) |
| Local trial | [Local trial checklist](docs/local-trial-checklist.md) |
| Local stack operations | [Local runtime](docs/development/local-platform-runtime.md) |
| Adapter contract | [Adapter conformance](docs/development/adapter-conformance.md) |
| ENCODE scientific setup | [ENCODE quick start](docs/quickstart.md), [environments](docs/environments.md), [local ENCODE runner containers](docs/container-usage.md) |
| Inputs | [Configuration](docs/configuration.md), [sample sheet](docs/sample-sheet.md), [reference resources](docs/reference-resources.md) |
| Evidence | [Output contract](docs/output-contract.md), [artifact inventory](docs/architecture/artifact-inventory.yaml), [QC interpretation](docs/qc-interpretation.md) |
| Quality and testing | [Development harness](docs/development/harness.md), [quality baseline](docs/development/coverage-policy.md) |
| Planning, specs, review, and documentation maintenance | [Development workflow](docs/development/development-workflow.md) |
| Current direction and limits | [Product roadmap](docs/development/workflow-platform-agent-roadmap.md), [known issues](KNOWN_ISSUES.md) |

## Development and testing

Use the smallest gate that matches the change:

```bash
python3 -I -S scripts/checkout_bootstrap.py --repository-root . \
  pytest test/docs/test_internal_links.py -v
python3 -I -S scripts/checkout_bootstrap.py --repository-root . \
  pytest test/workflow/test_smoke_profiles.py -v
npm --prefix frontend test -- --run
```

The [development harness](docs/development/harness.md) defines PR-fast,
full-main, real-execution, frontend, browser, lint, and lock layers. Current
measured test and coverage facts have one authoritative home in the
[quality baseline](docs/development/coverage-policy.md).

## Current limits

- Deployment supports a workstation or one trusted laboratory LAN with shared
  projects and administrator-managed accounts. Multi-tenant isolation, HPC/cloud
  backends, Kubernetes, object storage, and remote workspaces are outside this scope.
- Bulk RNA-seq authoring and validation are available without local execution
  assets. Creating or starting a run requires the admitted, pinned runtime.
- The Agent surface is read-only: it cannot submit, start, cancel, modify, or
  delete runs, and its explanations are not provenance.
- The deterministic platform demo does not replace real scientific validation,
  and no public biological dataset is bundled.
- Automatic QC thresholds/conclusions and worker heartbeat/lease reconciliation
  are not implemented.

See [Known Issues](KNOWN_ISSUES.md) for the maintained scientific and
operational boundaries.

## License

HelixWeave is available under the [MIT License](LICENSE).
