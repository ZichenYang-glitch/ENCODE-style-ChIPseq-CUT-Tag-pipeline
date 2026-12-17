# HelixWeave

HelixWeave runs omics workflows through a local workbench and CLI. The Linux x86-64 package offers separate entry points for a configured site and a synthetic demo. There is no public v1.0 release yet. With only a source checkout, [try the CLI](#check-from-source).

## Start a local site

The v1.0 target is a Linux workstation or internal server managed by one lab. A designated Linux administrator can [review the release and confirm the site settings offline](packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点). Existing independent approval files remain supported. Lab members reuse registered versions through the workbench or CLI with their existing permissions.

Unpack the Linux x86-64 candidate in an empty local directory. Keep previous installations in their original directories.

```sh
tar -xzf HelixWeave-candidate-*-linux-amd64.tar.gz &&
cd HelixWeave-candidate-*-linux-amd64 &&
sha256sum --quiet -c SHA256SUMS && ./helixweave version --json
```

The [Chinese user guide](packaging/linux/GUIDE.md) covers your first demo, lab setup, daily work and troubleshooting. Web admins manage ordinary members in **System**. For [administrator handover](packaging/linux/SITE.md#交接-web-管理员), the designated Linux maintainer appoints a successor, waits for them to sign in, then removes the former admin’s role.

For executable Standard Nextflow Packs on Docker, including the official test execution Pack, [preview first-install settings](packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点) with `./helixweave init DIR --pack PACK --config SITE`. The default preview asks the designated lab account to confirm the generated `--local-admin` command interactively. Only supply `--approval LOCK` to reuse a previously approved external lock. Approval saves a draft. Site readiness and execution still require separate checks.

To start from a blank template, run `./helixweave init ../my-site` to create a private Bulk draft. See `./helixweave init --help` for directory and runtime options. Follow the [packaged setup guide](packaging/linux/SITE.md#首次准备-bulk-站点) to complete the [local workflow settings](docs/development/local-workflow-site.md) and confirm the updated table validator digest with your administrator. With an approved configuration and an existing account, run `./start-site ../my-site/site.json` and open the local URL.

Sign in, choose a ready workflow and open **New Run** or **Resume Draft**. In **Review**, choose **Prepare run** to check and save the inputs, create a record and check site readiness. Wait for **Ready to start**. Only **Start run** submits computation.

For a preview, expand **Check without saving a copy** and choose **Check only**. This creates no run. If the creation reply is lost, use **Retry preparation** on the same page with the draft unchanged. After leaving or reloading, check **Runs** first.

## Try the offline demo

Use a regular account with system Python 3, user namespaces, Landlock and rootless runc or crun. Put the preview archive in an empty, writable directory on local ext4, XFS or Btrfs. On WSL2, use your Linux home directory.

```sh
./start-demo
```

1. Set a password (8+ characters). Open the local URL shown in the terminal and sign in as `demo`.
2. Turn on **Ready only**. Choose **Sample fragment count → New Run → Import TSV**. Paste the entire contents of `example.tsv`, including the header. Click **Append records** and wait for **Draft saved**.
3. Choose **Review → Prepare run**. Wait for **Ready to start**, then select **Start run**.
4. After **Results published**, choose **Results → Download counts.tsv**. Expect the header `fragments` followed by **17** (8 + 9). The run total has no individual sample assignment, so **Handoff not ready** is expected.

After saving, choose **Resume Draft** in the catalog to reopen the inputs. Workspace search and the sidebar tooltip show **Open draft**. Keep the demo local and use synthetic data only. Press Ctrl+C to stop. The packaged `README.md` covers restarts and offline verification. Use a new directory for each version. Check the revision in `version.json` against the archive name.

## Check from source

With the same Linux prerequisites and Go 1.27.5, check the [sample Pack](packs/sample-count/README.md) from the repository root. Expect `"ok":true` and six passing cases.

```sh
CGO_ENABLED=0 go run ./cmd/helixweave pack conformance packs/sample-count --json
```

## Workflow availability

Only **Sample fragment count** runs in the demo. Turn off **Ready only** and choose **Inspect Pack → Parameters and sample columns** on a **Read only** card. Use **Parameter search** to find an upstream option by name or group. For example, search for `--aligner` in Bulk to see that the Pack fixes its value. **Choose another workflow** takes you back to the catalog.

| Pack | What you can check |
| --- | --- |
| [Bulk RNA-seq](packs/bulk-rnaseq/README.md) | Inspect inputs and parameters. The alpha.4 synthetic recording covers 31 files. The offline launcher supports Java 21 cache reads and writes. An approved site needs space for one copy of selected inputs and references per run. |
| [Hi-TrAC preprocessing](packs/hitrac-preprocess/README.md) | Inspect inputs and sample columns. With a matching sealed result, Results → Quality checks shows five summary columns, 15 fields per sample and an original download. Two counts are checked independently. The other 13 fields are workflow-reported. The demo has no such run. |
| [ENCODE-style ChIP-seq / CUT&Tag](packs/encode-chipseq/README.md) | Inspect fields and configuration mapping. Only the per-sample `mito_fraction` table was tested for download on an isolated synthetic site. Other files stay private. The MultiQC overview is a separate source workflow change. |

The read-only entries cannot create drafts, start jobs or publish results. Checks for replaced Snakemake files cover trusted local processes on ext4. Real runs, recovery and transfer to a separate machine still need verification at approved sites with locked inputs and environments.

[Documentation](docs/README.md) · [Roadmap](docs/development/workflow-platform-agent-roadmap.md) · [Architecture](docs/architecture/platform-overview.md) · [Engineering guidance](AGENTS.md)
