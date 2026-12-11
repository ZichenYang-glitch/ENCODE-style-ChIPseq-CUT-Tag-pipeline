# HelixWeave

HelixWeave is a local-first control plane for reproducible omics workflows. The Go integration branch contains the architecture contracts and build gates for a static binary with an embedded workbench. G1 implements the first vertical slice.

The [G1 verification ledger](docs/development/g1-exit-verification.md) records the Docker run, fault matrix, workbench tests and delivery budgets.

The native ENCODE-style Snakemake workflow, Hi-TrAC preprocessing entry point and pinned nf-core/rnaseq contracts provide the scientific comparison baseline through G2. Start an ENCODE run with the [scientific quick start](docs/quickstart.md). The [documentation index](docs/README.md) covers all three workflows, reference inputs, output semantics and the frozen Python release.

For development, see the [roadmap](docs/development/workflow-platform-agent-roadmap.md), [architecture overview](docs/architecture/platform-overview.md) and [engineering guidance](AGENTS.md).
