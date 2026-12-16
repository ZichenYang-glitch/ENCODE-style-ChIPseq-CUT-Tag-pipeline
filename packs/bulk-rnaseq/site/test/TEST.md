# Bulk 官方 test 的草稿与执行声明

只核对输入或源码时继续使用 `--bulk-test`。要编译实际任务与文件归属，请直接使用下文的 **制备测试执行包**。两条路径都不需要运行历史，锁和目标目录各自独立。

## 核对输入草稿

从含此入口的 Linux 包根目录运行。选择包外、父目录已存在且由本站控制的新目录。已有站点和生产用的 `--bulk` 摘要都不用传。

```sh
./start-site --prepare ../test-site --bulk-test
cat ../test-site/test-checks.json
```

输入稿版本为 `1.0.0-alpha.4.test.1.input.1`。与源码、生产核对稿一样，生成时在 `workflow.yaml` 中写入 `review_only: true` 并独立制锁。可只读导入，不能经改名、追加或仅恢复登记取得执行资格。旧稿、旧锁与原始 `inputs.yaml` 请保留。退出 0 只表示编译和写入草稿成功。**此版保持 `ready=false`，禁止建号和启动。** `test-checks.json` 记录制备时尚未绑定或核准的项目。上面的命令只准备输入草稿，未检出上游源码。保留 `site.json` 的审批占位符，勿将候选摘要、演示锁或生产锁填进去。

## 从可信离线 Git 仓库核对源码

先在包根目录执行 `sha256sum --quiet -c SHA256SUMS`。安装本地 Git 后，将下面的 `../rnaseq` 换成含随包 `inputs.yaml` 指定提交的可信离线仓库。请指定工作树根（包括链接工作树）或裸仓库根，勿传工作树内的 `.git` 子目录。工具不会向上查找或补上 `.git` 后缀。目标必须在安装包和原仓库之外，不能沿用已有草稿目录。

```sh
./start-site --prepare ../test-source --bulk-test --test-source ../rnaseq
cat ../test-source/test-checks.json
./helixweave pack compile ../test-source/pack --json
```

- 只取指定提交，原仓库的工作区改动不会带入副本。命令不联网，不接受散文件或手填提交。缺少该提交、入口或配置时请恢复同版完整来源，另选新目录重试。
- 新版本为 `bulk-rnaseq-test 1.0.0-alpha.4.test.1.source.2`。`bulk-test-nextflow.json` 的 `Entry` 指向新副本内的 `pack/upstream/main.nf`。编译器按 Git 提交重建并核对整棵源码树。核对 `test-checks.json` 的 `commit`、`entry_sha256`、`config_sha256` 与随包 `task-candidate.json` 中的提交及 `sources` 摘要。两份配置为 `nextflow.config` 和 `conf/test.config`。此处只比对文件字节。
- 独立留存本次 `candidate_lock_sha256`，不能沿用原输入草稿摘要。重新编译时省略 `--write`，对照 `lock` 与 `pack/pack.lock.json`。如需用该副本核对参考，将下文的 `../test-site` 换成 `../test-source`，使用同一副本的独立记录。

## 制备测试执行包

在含本版入口和 `helixweave` 的 Linux 包根目录执行。沿用上节的可信离线 Git 仓库要求。此处目标本身就是 Pack，使用新目录，不会创建或修改站点。

```sh
./packs/bulk-rnaseq/site/prepare-pack --test-execution ../rnaseq ../test-pack > ../test-summary.json
./helixweave pack compile ../test-pack --json
```

在 `test-summary.json` 中核对 `bulk-rnaseq-test 1.0.0-alpha.4.test.1.execution.1`、提交、入口、候选锁和未决项。编译预览的 `result_contract` 给出完整调用名、模式和文件规则。任务号、工作目录、缓存来源、实测文件摘要在运行后采集。**此版仅能预览和合成回放，仍为 `ready=false`。** 执行声明省略 `review_only`。

### 首次授权与其他 Standard Pack 相同

在安装包根目录按 `SITE.md` 核对可信发布记录中的来源、修订、入口、版本和锁摘要。先用 `./helixweave init DIR --pack ../test-pack --json` 只读查看候选。该步骤提示缺少 `approval`，不写入。准备好 Docker 站点模板后，加 `--config ../local/site.json --nextflow-profile test` 和选中的参考修订即可预览。默认本机确认，无需先提交一份外锁。

- **默认路径**　实验室指定的 Linux 管理账号核对预览后执行带 `--local-admin` 的 `next`，在终端确认本次版本。包外 `site.json` 保存 `PackVersion` 和 `PackLockSHA256`，无需另交核准锁。
- **可选路径**　仅在已有包外核准原锁时，在预览命令后加 `--approval ../approved/test.lock.json`。记录不符时停止，不回退到本机确认。

两路都要保留执行包原有的 `pack.lock.json`。不能复制候选锁自行核准。授权后只生成草稿，`ready=false`、`service_checked=false`，无需先给旧站点加装本包。

### 站点材料齐备后的只读预览

沿用下文八槽参考步骤，将 `../test-site/pack` 换为 `../test-pack`。用独立配置副本 `$site` 提供参考根、参考清单和修订 `$revision`。`$approved` 使用本站对同一执行版已确认的 `PackLockSHA256`，或已有包外核准原锁的 SHA-256。不要从制备输出自动取值。以下为独立的导入、镜像和追加项核对，均省略 `--write`，无需为首装再次办理授权。

```sh
./helixweave pack import ../test-pack --config "$site" --lock-sha256 "$approved" --check-reference "$revision" --json
./packs/bulk-rnaseq/site/prepare-pack --test-execution ../test-pack --lock-sha256 "$approved" --check-images "$profile" "$coordinates"
./helixweave pack add-execution "$entry" --config "$site" --lock-sha256 "$approved" --version 1.0.0-alpha.4.test.1.execution.1 --json
```

- `$profile` 为独立 Nextflow 配置。使用制备报告中的绝对 `Entry`、`IncludeNextflowConfig=true`、`NextflowProfile=test`，另填站点离线程序、环境摘要、`Runtime` 和逐进程 `TaskImages`。按 `task_coordinates` 的键覆盖 **68** 个调用，包括只锁镜像的项。另由站点在 `$coordinates` 按 **27** 个上游坐标提供独立核准的 `{"Image":"…","SHA256":"…"}`。核对命令检查映射一致性，未查镜像实物。
- `$entry` 用 [执行条目模板](../execution-pack.json) 的副本。保留 `PlanFiles` 和 `EngineParams`，将 `PackDir`、`SiteProfile` 换成本次 Pack 和配置的绝对路径，`ReferenceRevisions` 只列本修订，`PackLockSHA256` 用上述 `$approved`。两种 CLI 预览分别返回 `add`、`add_execution` 和 `written=false`。成功也不授予启动资格。

### 归属范围与最小反例

固定提交的 `main.nf`、`workflows/rnaseq/main.nf` 和子流程给出调用和别名。模块的 `tag`、`output` 及 `conf/modules/` 的前缀共同确定任务目录内的文件名。按本版结果契约排除含命令行的 stats、Picard 原始指标和 MultiQC 原始报告等。清单覆盖可能调用的分支，不能据此推算运行次数。

- 12 个产物进程每个样本共 23 条规则。STAR 日志和剪接位点、去重后的 BAM 和 BAI、最终 flagstat 和 idxstats、featureCounts 摘要、三份 RSeQC 文本及合并链向 bigWig 各需一件。早期同名统计任务不能代交。原始和过滤后 FastQC 按单端、双端各端的确切 HTML 和 ZIP 名收取可选文件，不能据此证明双端齐全。成功计划仍要求每个样本的产物任务到齐，过滤后缺任务会被拒绝。
- 38 个辅助调用按样本执行名或固定标签匹配。两处无标签声明的 DESeq2 QC 只匹配 `-`。辅助任务不交文件。文件仅按字节关联，`qc.sources` 和指标为空，`qc_status=unknown`。不推算阈值、QC 或科学等价性。
- 16 项仍为 `image_only`，理由逐项见摘要。10 项准备任务依赖所选文件名或路径，准备阶段的 BBSplit 和两处 TX2GENE 传空元数据，不能假定标签为 `-`。样本过滤阶段 BBSplit 则有样本标签。
- 两处 TXIMPORT 的合并标签是 `all_samples`。通用层现已支持显式 `run_tag` 和 `task_path`。此执行版仍未声明这两项产物，未指定标签的运行级规则只匹配 `-`，辅助标签不能绑定文件。矩阵成员须另用实际列和冻结映射核验。
- 两条路径若只按相同的交付文件名声明会发生冲突。固定源码 `workflows/rnaseq/main.nf` 的 `QUANTIFY_BAM_SALMON` 和 `QUANTIFY_PSEUDO_ALIGNMENT` 在 test 配置下都传入 `salmon`。`subworkflows/nf-core/quant_tximport_summarizedexperiment/nextflow.config` 第 6–8 行给两者相同的前缀。任务目录中的 `salmon.merged.gene_counts.tsv` 各自单独声明能编译，同时声明则报 `overlapping output rules bam_matrix and pseudo_matrix`。后续专用声明需另起修订，分别核对任务内来源和唯一交付路径。上游发布目录不同，不能把发布目录名拼进任务内路径来绕过冲突。
- BAM 路径的 Salmon 发布目录。编译器允许同时声明 `{sample}.Log.final.out` 与 `{sample}/quant.sf`，例如 `s000001.Log.final.out` 不会占用 `s000001` 目录。但指向目录的链接仍不能证明其中每个文件的来源，该调用保留 `image_only`。链向推断和伪比对的同名调用均不能代交。

这些限制影响官方 test 的完整回放。即使站点提供了全部镜像，只要实际记录中出现任一 `image_only` 进程，运行器就会拒收。不要删掉这些任务行或把它们改为辅助任务。

在源码根目录用本地工具链回放上述边界。测试使用临时合成记录和文件，不启用上游引擎。输入行 A、A、B 生成两个样本执行名。逆序回放时 `s000001_filtered_2_fastqc.zip` 仍须来自 A 的 `FASTQC_FILTERED`。将 B 的 STAR 日志链接指向 A 的工作文件即拒绝，测试输出列明调用、标签和文件。通用运行器此处只返回无效记录错误。

```sh
CGO_ENABLED=0 GOPROXY=off go build -trimpath -o ../helixweave ./cmd/helixweave
GOPROXY=off python3 -IB packs/bulk-rnaseq/site/test/check_tasks.py --execution ../helixweave ../rnaseq
```

## 哪些设置进入了参数文件

- `pack/workflow.yaml` 的五项固定值来自 nf-core/rnaseq 3.26.0 独立预览（IRENE-270）。`skip_bbsplit`、`skip_pseudo_alignment`、`with_umi` 均为 `false`，`pseudo_aligner=salmon`，`umitools_bc_pattern=NNNN`。表单、引擎参数和任意命令行都不能覆盖它们。
- 草稿保留随包合成规则。执行包只复用原有输入设置，其中 `min_mapped_reads=5`、`skip_quantification_merge=false` 与固定提交的 `nextflow.config` 第 85、98 行静态默认值一致，尚无独立预览值。六个合成进程未进入执行包。
- `site.json` 中只有 `input` 和 `outdir` 来自 `EngineParams`。前者指向按已确认读段生成的 `plan/samples.csv`。需另行核准每份本地 FASTQ 的字节和样本归属。`gencode` 由已准入 GTF 的 `annotation_style` 派生。

## 单独检查本地参考

用已获准的根目录设置 `root`，按本批次填写名称、修订、组装和注释类型，将等号后的示例文件名换成根内相对路径。以下命令只生成八个普通文件的清单，目录索引须另用完整的 `slots` 和成员清单。

```sh
./helixweave pack reference ../test-site/pack --reference-root "$root" \
  --name "$name" --version "$revision" --assembly "$assembly" \
  --metadata "annotation_style=$style" \
  --file fasta=genome.fa --file gtf=annotation.gtf --file gff=annotation.gff \
  --file additional_fasta=extra.fa --file transcript_fasta=transcripts.fa \
  --file bbsplit_fasta_list=list.csv --file hisat2_index=h.tar.gz \
  --file salmon_index=s.tar.gz --json
```

失败时按报错核对缺件。成功时核对 `rnaseq-test-reference-v1`、各成员和闭包摘要。清单只绑定 `list.csv` 自身，不能证明表内引用已核准且在隔离环境可见。`kraken_db` 是否适用仍须按实际分支确认。

## 逐行核对清单（可选，只读）

在包外的 test 草稿 `site.json` 中填入上一步的完整 `Reference`、只含该修订的 `ReferenceRevisions` 和 `Volumes.reference_root` 的绝对路径。保留审批占位符。另由管理员提供可信的 `evidence.json`，包含以下三项。

- `candidate_lock_sha256` 是独立留存的 test 输入候选锁摘要，仅用于核对版本。
- `reference` 是独立保存的原始 `pack reference` 输出。命令核对整份声明，重读其中的清单，不重验其他七槽。
- `targets` 以短名为键，每项形如 `{"relative_path":"chosen/one.fa","size_bytes":3,"sha256":"<64 位小写摘要>"}`。路径、大小和摘要须来自独立的目标登记，不能从待验 CSV 或待验副本反推。命令不鉴别凭据来源。

清单采用随包 schema 的两列格式，每行一个短名和一个根内完整路径，无表头，UTF-8 明文，最多 2 MiB。短名按 Pack 标识符书写，忽略大小写和 `-_.` 后也须唯一。按本次实际选择逐件传 `--selected`。

可另给独立的离线视图，按原绝对路径在视图根下存放清单和选中件的副本。例如原件 `$root/chosen/one.fa` 对应 `$view$root/chosen/one.fa`。使用普通文件，不用链接或嵌套挂载。换个挂载入口仍指向同一文件时，核对会拒绝该视图。

```sh
./packs/bulk-rnaseq/site/test/check-members ../test-site \
  --reference-root "$root" --evidence ../evidence.json \
  --selected chosen/one.fa --selected chosen/two.fa --view-root "$view"
```

退出 `0` 表示清单、选中件和外部视图匹配。`1` 表示核对失败，按槽位、行号和原因定位，行号 `0` 表示整表或草稿问题。省略视图且其余项通过时退出 `3`，可见性未验。八槽准入和执行预检另计。此模式只读，不增加绑定。

## 把选中件绑定到独立的测试修订

原表的绝对路径会指回制备机。Nextflow 驱动从本次 Run 的 `cache/launch` 启动，只向那里复制已选文件。用同一份八槽草稿和独立证据制备新修订，省略 `--view-root`。

```sh
./packs/bulk-rnaseq/site/test/check-members ../test-site \
  --reference-root "$root" --evidence ../evidence.json \
  --selected chosen/one.fa --selected chosen/two.fa --prepare-revision test2
```

退出 `0` 只表示在草稿内新建了私有目录 `members-test2/`。保留原草稿和参考。在**独立的参考副本**根下放入该目录生成的 `members-test2.csv`，保留其余七槽与选中件的相对位置。在测试配置副本中把 `Volumes.reference_root` 指向这个副本，用生成的 `reference.json` 作为 `Reference`，将 `ReferenceRevisions` 设为 `["test2"]`，样本的 `reference_id` 设为 `test2`。保留审批占位符。不要把文件放进工作缓存。

- 原表每行的短名、根内路径、独立登记和显式选择必须一致。Pack 保留行序，将第二列写成相对启动目录的路径，例如 `blue,chosen/one.fa`。驱动通过参数文件中的 `bbsplit_fasta_list` 读取新表。不要把含宿主绝对路径的原表作为启动输入。
- 新修订显式列出 `slots`。每个 `file` 槽仍只有一个主文件。另在有序 `members` 中为每个选中目标登记同槽的 `companion: true` 普通文件。附属文件不能提供槽值、元数据或目录权限。闭包摘要覆盖按槽名和相对路径排序的新表及目标记录和其余七槽，原表仅用于制备。缺件或等长替换会使旧绑定失效，变更需重新制备。
- 此处只约定驱动启动目录的相对路径。真实上游在不同工作目录解析清单、容器内可见性和站点预检仍需独立验证。制备不改参考根、原锁或站点配置，不授予执行资格。

## 草稿仍需解决的执行条件

正式部署须按上文核准执行版，并另行核实离线 Nextflow 25.10.2、JDK、nf-schema 2.5.1、隔离配置和预期结果。`bulk-test-nextflow.json` 已预填 `IncludeNextflowConfig=true` 和 `NextflowProfile=test`。`Profile` 仍须填写经核准的环境摘要。制备不解析上游配置，也不执行 Nextflow。切换具名配置前须排空在途任务并保留旧配置，以便核查和恢复原会话。

核对安装包中的 [任务候选说明](TASKS.md) 和同目录的 `task-candidate.json`。其中的候选尚不完整，均只锁镜像，未写入输入锁。请勿把这些条目当成可接收的任务。

`TaskImages` 留空。需要独立核定包括 `BBMAP_BBSPLIT` 在内的实际进程选择器、标签、产物和逐进程镜像。Docker 核准固定 digest，Apptainer 核准本地 SIF 路径和文件摘要。生产清单排除了该进程，不能套用。完成上述核对仍需独立站点预检和验收。
