# HelixWeave

HelixWeave runs omics workflows through a local workbench and CLI. The Linux x86-64 package offers separate entry points for a configured site and a synthetic demo. There is no public v1.0 release yet. With only a source checkout, [try the CLI](#check-from-source).

**中文使用手册**　[离线试用](packaging/linux/GUIDE.md#1--在自己电脑上得到第一个结果) · [管理员首装](packaging/linux/GUIDE.md#5--管理员首次准备站点) · [导入样本表](packaging/linux/GUIDE.md#沿用实验室台账) · [复用样本](packaging/linux/GUIDE.md#查找并复用已保存的样本) · [配对文件](packaging/linux/GUIDE.md#从已有目录配对文件) · [选择参考](packaging/linux/GUIDE.md#选择参考资源) · [故障恢复](packaging/linux/GUIDE.md#3--看懂记录失败和恢复) · [质控与下载](packaging/linux/GUIDE.md#4--读质控下载文件交接结果)

The lab host was upgraded to `c222dc9f` on December 20. The [Hi-TrAC update](packaging/linux/HITRAC.md) ships separately. This local candidate adds five verified Salmon table types for new Bulk installations, offline [Apptainer setup](packaging/linux/SITE.md#镜像准备) for an initial deployment, and [ChIP-seq IDR delivery](packs/encode-chipseq/site/SITE.md) for the ENCODE site Pack. Existing runs keep their original outputs. A successful download does not guarantee a passing scientific QC result. Check the installed revision before following these steps.

## Use an existing lab site

Sign in at the address provided by your lab. Open **Workflows** to find a workflow or **Runs** to inspect an existing result. Members need a Web account with the appropriate permissions. The site manages its own SQLite database. Keep your lab register where it is and export the required columns as TSV. No external database connection is needed.

1. On a **Ready** workflow, choose **New Run** or **Resume Draft**. In **Inputs → Import TSV**, map unfamiliar headers and select **Ignore column** for unwanted fields. To change batches, select **Replace all**, check the differences and choose **Replace records**. Recheck file pairs after replacement. For paired files, start with **Scan files & confirm pairs** on an authorized site directory. Confirming a scan adds rows, so avoid importing the same samples twice.
2. Check sample and read assignments. For a `reference_id` cell, use **Choose reference** and verify the revision. With **Needs reference** you can save a draft while the administrator binds a compatible revision.
3. In **Review**, choose **Prepare run** to check inputs, save a snapshot, create a record and check site readiness. Wait for **Ready to start**. Only **Start run** submits computation.
4. Open **Runs** to check the attempt and task logs. After **Results published**, open **Results**, check the generation and sample, inspect available **Quality checks** and download the files. Publication alone gives no QC verdict.

In **Proposed changes**, review the paths alongside each change. One confirmation applies to all pages. For [CLI scans](packaging/linux/GUIDE.md#每个样本选择一个文件) on a multi-workflow site, use `helixweave intake scan --root ROOT --workflow PACK` to select the current draft. Administrators can [grant a pending reference](packaging/linux/SITE.md#给已有站点增加一个执行流程) with `pack install`.

Use **Sample summary → Download original** for an available sample report, or **Reports and files** to locate other reports. **Downstream handoff blocked** calls for checking missing outputs or sample membership. A file may still be downloadable.

After importing or pairing, open **Inputs → Sample details** to give records optional display names and labels. Paste a [details table](packaging/linux/GUIDE.md#设置显示名和样本说明) to match unique sample IDs in any order. Names do not change the workflow inputs or rename files. The owner can include these details in a handoff to [HelixFolio](plugins/helixfolio/README.md), an optional local archive and searchable catalog. Exports copy complete result generations, including other samples in the same generation.

To reuse rows, open **Inputs → Reuse samples**. Search by sample or field value, check the time and row, and expand **Run ID** to verify the source. Choose **Review selection → Confirm and append**. Only your current saved draft for this workflow and your undeleted runs with the same workflow, contract and Pack lock are searchable. Overwritten drafts without a run cannot be recovered. Recheck file pairs and references before preparing a new run.

For a paired-file proposal, review **Remove** and **Keep** before **Apply all to draft**. Ask the agent for the new file assignments. The card cannot show the new file list or final row count.

After an interruption, open **Run details**. If **Resume same Run** is available, check the parent attempt and cache before **Confirm controlled resume**. Changed inputs require a new run.

For a preview, expand **Check without saving a copy** and choose **Check only**. This creates no run. If the creation reply is lost, use **Retry preparation** on the same page with the draft unchanged. After leaving or reloading, check **Runs** first.

## Start a local site

The v1.0 target is a Linux workstation or internal server managed by one lab. A designated Linux administrator can [review the release and confirm the site settings offline](packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点). Existing independent approval files remain supported. Lab members reuse registered versions through the workbench or CLI with their existing permissions.

Compare the archive SHA-256 with the trusted delivery record. Unpack the Linux x86-64 candidate in an empty local directory. Keep previous installations in their original directories.

```sh
tar -xzf HelixWeave-candidate-*-linux-amd64.tar.gz &&
cd HelixWeave-candidate-*-linux-amd64 &&
sha256sum --quiet -c SHA256SUMS && ./helixweave version --json
```

The CLI, embedded workbench and Packs need no legacy Python SDK.
The Python adapter SDK, FASTQ plugin example and service-only
[Omics Intake 0.2 preview](docs/architecture/omics-intake-bundle-consumption.md)
have retired. Add workflows
through [Packs and optional Hooks](docs/architecture/workflow-pack-and-hook-v1-spec.md).
Use the kit's `./helixweave`. Installing the Python project no longer creates
this command. If `type -a helixweave` shows an older command, keep that
environment intact and use the explicit path. For the former Compose demo,
start a [fresh offline demo](#try-the-offline-demo) in the unpacked kit.
Keep the old data directory separate. The launchers do not migrate it.

Web admins manage ordinary members in **System** via the settings icon. For [administrator handover](packaging/linux/SITE.md#交接-web-管理员), the designated Linux maintainer appoints a successor, waits for them to sign in, then removes the former admin’s role.

For executable Standard Nextflow Packs on Docker, including the official test execution Pack, [preview first-install settings](packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点) with `./helixweave init DIR --pack PACK --config SITE`. The default preview asks the designated lab account to confirm the generated `--local-admin` command interactively. Only supply `--approval LOCK` to reuse a previously approved external lock. Approval saves a draft. Site readiness and execution still require separate checks.

To start from a blank template, run `./helixweave init ../my-site` to create a private Bulk draft. See `./helixweave init --help` for directory and runtime options. Follow the [packaged setup guide](packaging/linux/SITE.md#首次准备-bulk-站点) to complete the [local workflow settings](docs/development/local-workflow-site.md). Check the validator digest if the workflow uses a table validator. With an approved configuration and an existing account, run `./start-site ../my-site/site.json` and open the local URL.

## Try the offline demo

Use a regular account with system Python 3, user namespaces, Landlock and rootless runc or crun. Put the preview archive in an empty, writable directory on local ext4, XFS or Btrfs. On WSL2, use your Linux home directory.

```sh
./start-demo
```

1. Set a password (8+ characters). Open the local URL shown in the terminal and sign in as `demo`.
2. Open **Workflows** and turn on **Ready only**. Choose **Sample fragment count → New Run → Import TSV**. Paste the entire contents of `example.tsv`, including the header. Click **Append records** and wait for **Draft saved**.
3. Choose **Review → Prepare run**. Wait for **Ready to start**, then select **Start run**.
4. After **Results published**, choose **Results → Download counts.tsv**. Expect the header `fragments` followed by **17** (8 + 9). Reopen it from **Runs**. **Whole-run download only** means this version lists no downstream handoff. The total covers the entire run. **QC details** retains the recorded membership.

After saving, choose **Resume Draft** in the catalog to reopen the inputs. Keep the demo local and use synthetic data only. Press Ctrl+C to stop. The packaged `README.md` covers restarts and offline verification. Use a new directory for each version. Check the revision in `version.json` against the archive name.

## Check from source

With the same Linux prerequisites and Go 1.27.5, check the [sample Pack](packs/sample-count/README.md) from the repository root. Expect `"ok":true` and six passing cases.

```sh
CGO_ENABLED=0 go run ./cmd/helixweave pack conformance packs/sample-count --json
```

For a custom Nextflow Pack, authors can [prepare a local Git checkout](packaging/linux/SITE.md#从本地-git-工作树制备-nextflow-源码) once, including a packed clone. Users of the prepared Pack need no Git conversion. A trusted Snakemake file workflow writes to a fresh results tree. HelixWeave checks the declared files after exit and drain. The workflow owns what it writes before that point.

New [Python and Snakefile scaffolds](packaging/linux/SITE.md#从本地脚本接入) can mark a plain byte output as `artifact_role: primary_result` without a table validator. Recipients need a reader that supports result dictionary 1.11. Existing 1.6 locks retain their original requirements.

## Workflow availability

Only **Sample fragment count** runs in the demo. Turn off **Ready only** and choose **Inspect Pack → Parameters and sample columns** on a **Read only** workflow. Use **Parameter search** to find an upstream option by name or group. For example, search for `--aligner` in Bulk to see that the Pack fixes its value. **Choose another workflow** takes you back to the catalog.

| Pack | What you can check |
| --- | --- |
| [Bulk RNA-seq](packs/bulk-rnaseq/README.md) | The earlier lab run on Docker published 22 files. Separately, an isolated test with the approved `.execution.2.images.1` Pack resumed after an engine interruption. It reused 9 tasks, completed 34 and published a generation. All 16 downloads and same-host offline verification passed. Neither archive was changed. The new .execution.4 Pack verifies five Salmon matrices against their sources and supplies a separate handoff. Scientific equivalence, the newer execution lock and cross-host transfer remain unverified. |
| [Hi-TrAC preprocessing](packs/hitrac-preprocess/README.md) | Alpha.5 uses a corrected cLoops2 entry. For the first of three slices of one public human library, all/noBg totals changed from 507/229 to 506/228. Seven downloads matched after restart. A second audit checked 225,000 pairs across two library subsets and all five downloads. Full libraries remain unverified. Retain earlier results unchanged for audit only. **Do not use either version’s BEDPE, counts or derived metrics for quantitative or downstream analysis.** Forward this warning with files. S3 remains open. |
| [ENCODE-style ChIP-seq / CUT&Tag](packs/encode-chipseq/site/SITE.md) | The demo stays read-only (alpha.2). On isolated sites, the separately approved alpha.4 execution copy served signal, peaks, QC and organelle tables for two human ChIP-seq samples (8 files), plus fragment lengths for CUT&Tag (5 files each for narrow and broad peaks). These tests used no controls. The alpha.5 copy then delivered 13 files for two K562 ChIP-seq subsets and a matched input. Both replicates produced peaks. IDR reproducibility failed for this subsample. Restart and download checks passed. |

Read-only entries cannot create drafts, start jobs or publish results. Checks for replaced Snakemake files cover trusted local processes on ext4. Hi-TrAC and ENCODE require separate site qualification. Neither supports same-run resume. Both demo Packs are read-only. Their offline publication checks replay synthetic outputs only. See the [candidate workflow](docs/development/workflow-platform-agent-roadmap.md#候选版操作路径) and [local candidate checklist](docs/development/workflow-platform-agent-roadmap.md#本地候选交付检查表).

[Documentation](docs/README.md) · [Roadmap](docs/development/workflow-platform-agent-roadmap.md) · [Architecture](docs/architecture/platform-overview.md) · [Engineering guidance](AGENTS.md)
