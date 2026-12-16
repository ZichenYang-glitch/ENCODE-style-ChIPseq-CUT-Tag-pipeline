# 核对 Bulk 官方 test 的输入和源码

从含此入口的 Linux 包根目录运行。选择包外、父目录已存在且由本站控制的新目录。已有站点和生产用的 `--bulk` 摘要都不用传。

```sh
./start-site --prepare ../test-site --bulk-test
cat ../test-site/test-checks.json
```

退出 0 只表示编译和写入草稿成功。**此版保持 `ready=false`，禁止建号和启动。** `test-checks.json` 记录制备时尚未绑定或核准的项目。上面的命令只准备输入草稿，未检出上游源码。保留 `site.json` 的审批占位符，勿将候选摘要、演示锁或生产锁填进去。

## 从可信离线 Git 仓库核对源码

先在包根目录执行 `sha256sum --quiet -c SHA256SUMS`。安装本地 Git 后，将下面的 `../rnaseq` 换成含随包 `inputs.yaml` 指定提交的可信离线仓库。请指定工作树根（包括链接工作树）或裸仓库根，勿传工作树内的 `.git` 子目录。工具不会向上查找或补上 `.git` 后缀。目标必须在安装包和原仓库之外，不能沿用已有草稿目录。

```sh
./start-site --prepare ../test-source --bulk-test --test-source ../rnaseq
cat ../test-source/test-checks.json
./helixweave pack compile ../test-source/pack --json
```

- 只取指定提交，原仓库的工作区改动不会带入副本。命令不联网，不接受散文件或手填提交。缺少该提交、入口或配置时请恢复同版完整来源，另选新目录重试。
- 新版本为 `bulk-rnaseq-test 1.0.0-alpha.4.test.1.source.1`。`bulk-test-nextflow.json` 的 `Entry` 指向新副本内的 `pack/upstream/main.nf`。编译器按 Git 提交重建并核对整棵源码树。核对 `test-checks.json` 的 `commit`、`entry_sha256`、`config_sha256` 与随包 `task-candidate.json` 中的提交及 `sources` 摘要。两份配置为 `nextflow.config` 和 `conf/test.config`。此处只比对文件字节。
- 独立留存本次 `candidate_lock_sha256`，不能沿用原输入草稿摘要。重新编译时省略 `--write`，对照 `lock` 与 `pack/pack.lock.json`。如需用该副本核对参考，将下文的 `../test-site` 换成 `../test-source`，使用同一副本的独立记录。

## 哪些设置进入了参数文件

- `pack/workflow.yaml` 的五项固定值来自 nf-core/rnaseq 3.26.0 独立预览（IRENE-270）。`skip_bbsplit`、`skip_pseudo_alignment`、`with_umi` 均为 `false`，`pseudo_aligner=salmon`，`umitools_bc_pattern=NNNN`。表单、引擎参数和任意命令行都不能覆盖它们。
- 编译器要求声明产物。草稿保留随包合成规则及其 `min_mapped_reads=5`、`skip_quantification_merge=false`。这两项也会进入合成计划，尚无官方预览值可对照。六个合成进程不能代表 test 的任务、产物或 QC。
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

## 仍需解决的执行条件

正式部署需独立核准源码和部署锁、离线 Nextflow 25.10.2、JDK、nf-schema 2.5.1、隔离配置和预期结果。`bulk-test-nextflow.json` 已预填 `IncludeNextflowConfig=true` 和 `NextflowProfile=test`。`Profile` 仍须填写经核准的环境摘要。制备不解析上游配置，也不执行 Nextflow。切换具名配置前须排空在途任务并保留旧配置，以便核查和恢复原会话。

核对安装包中的 [任务候选说明](TASKS.md) 和同目录的 `task-candidate.json`。其中的候选尚不完整，均只锁镜像，未写入输入锁。请勿把这些条目当成可接收的任务。

`TaskImages` 留空。需要独立核定包括 `BBMAP_BBSPLIT` 在内的实际进程选择器、标签、产物和逐进程镜像。Docker 核准固定 digest，Apptainer 核准本地 SIF 路径和文件摘要。生产清单排除了该进程，不能套用。完成上述核对仍需独立站点预检和验收。
