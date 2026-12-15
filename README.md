# HelixWeave

HelixWeave runs omics workflows through a local workbench and CLI. Use the **Linux x86-64 preview `3d51e431`** to import two synthetic counts and download their sum. There is no public v1.0 release yet. With only a source checkout, [try the CLI](#check-from-source).

## Try the offline demo

Use a regular account with system Python 3, user namespaces, Landlock and rootless runc or crun. Put the preview archive in an empty, writable directory on local ext4, XFS or Btrfs. On WSL2, use your Linux home directory.

```sh
tar -xzf HelixWeave-preview-3d51e431-linux-amd64.tar.gz &&
cd HelixWeave-preview-3d51e431-linux-amd64 &&
sha256sum --quiet -c SHA256SUMS && ./start-demo
```

1. Set a password (8+ characters). Open the local URL shown in the terminal and sign in as `demo`.
2. Turn on **Ready only**. Choose **Sample fragment count → New Run → Import TSV**. Paste the entire contents of `example.tsv`, including the header. Click **Append records** and wait for **Draft saved**.
3. Choose **Review → Issue Snapshot → Create Run (does not start) → Run Preflight**. Start manually with **Start initial Attempt**.
4. After **Run succeeded**, choose **Results → Download counts.tsv**. Expect the header `fragments` followed by **17** (8 + 9). The run total has no individual sample assignment, so **Handoff not ready** is expected.

Keep the demo local and use synthetic data only. Press Ctrl+C to stop. The packaged `README.md` covers restarts and offline verification.

## Check from source

With the same Linux prerequisites and Go 1.27.5, check the [sample Pack](packs/sample-count/README.md) from the repository root. Expect `"ok":true` and six passing cases.

```sh
CGO_ENABLED=0 go run ./cmd/helixweave pack conformance packs/sample-count --json
```

## Workflow availability

Turn off **Ready only** to browse **Bulk RNA-seq** inputs and parameters (**Read only**). Real Bulk runs and recovery still need validation at an [approved site](packs/bulk-rnaseq/README.md) with verified inputs, references and locked Docker or Apptainer images. The Hi-TrAC and ENCODE Packs are in development and absent from this preview.

[Documentation](docs/README.md) · [Roadmap](docs/development/workflow-platform-agent-roadmap.md) · [Architecture](docs/architecture/platform-overview.md) · [Engineering guidance](AGENTS.md)
