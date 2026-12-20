# Bulk RNA-seq 输入确认与离线结果核验

此 Pack 用 [通用 Pack 契约](../../docs/architecture/workflow-pack-and-hook-v1-spec.md) 编译 nf-core/rnaseq 3.26.0 的输入子集。Tier 1、`standard`、零 Hook。随包合成目录仅含身份标记，没有部署锁、上游引擎入口文件或真实数据，保持 `ready=false`。

普通 Bulk 执行版使用下文的默认 `prepare-pack` 入口，复用双槽参考 `rnaseq-reference-v1`（FASTA、GTF、`annotation_style`）和常规输入目录。官方 `test` 输入、源码和执行版见 [test 说明](site/test/TEST.md)。两者的锁、参考契约和镜像清单不可混用。

## 站点复用已安装的 nf-core/rnaseq 3.26.0

管理员在 Linux 安装包根目录用普通用户操作。需要系统 Python 3 和 Git。把第一个路径换成可信的本地上游 Git 仓库（工作树根或裸仓库根），第二个换成安装包与原仓库之外的**新目录**，父目录须已存在且由本站控制。

```sh
./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack > ../bulk-summary.json
./helixweave pack compile ../bulk-pack --json
```

[prepare-pack](site/prepare-pack) 从随包 [workflow.yaml](workflow.yaml) 读取版本、提交、固定参数和双槽参考声明，按 [execution.py](site/execution.py) 生成普通 Bulk 执行版 `bulk-rnaseq 1.0.0-alpha.4.execution.4.images.1`（结果词典 `1.0.0-alpha.4.execution.4`）。运行 `--help` 可查看所需提交。若本地缺少该提交，请向管理员索取包含固定提交和完整文件的离线 Git 仓库后重试。目标已存在时另选目录，保留旧副本和锁供恢复。

工具只从本机取指定提交到副本的 `upstream/`，忽略原工作区改动。随包编译器按 [S2e](../../docs/architecture/workflow-pack-and-hook-v1-spec.md#s2e-本地提交与入口摘要) 核对 Git 树、生成独立安装锁和表单，结果契约采用 [S2i](../../docs/architecture/workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)（`schema_version: 1.10`、`internal_images`、无 `review_only`）。标准输出保留版本、提交、入口、候选锁摘要和 `task_coordinates`。不会修改原安装、预览 Pack 或站点配置，不运行 Nextflow，保持 `ready=false`。

一次制备后即可直接走标准首装预览或增装预览，无需另借官方 `test` 配置：

```sh
./helixweave init ../bulk-site --pack ../bulk-pack --json
./helixweave init ../bulk-site --pack ../bulk-pack --config ../local/site.json \
  --reference "$revision" --include-nextflow-config --json
```

也可在已有 Docker 站点执行 `./helixweave pack install ../bulk-pack --config ../my-site/site.json --reference "$revision" --include-nextflow-config`。若已用 `helixweave init ../local --bulk ../bulk-summary.json ../reference.json` 填好旧草稿，可直接作为 `--config` 复用其中的 `rnaseq-reference-v1`、输入根目录与环境字段，按 `missing` 补齐离线启动器和 `TaskImages` 后由指定 Linux 管理员按 `next` 确认。详见 [SITE.md](../../packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点)。

### 核对普通 Bulk 镜像与交付范围

普通 Bulk `1.0.0-alpha.4.execution.4.images.1` 按普通 Bulk 固定参数（`aligner=star_salmon`、`skip_bbsplit=true`、`skip_pseudo_alignment=true`、`skip_stringtie=true`、`trimmer=trimgalore`、`rseqc_modules=…,tin`、`pipelines_testdata_base_path=.`）和双槽参考（`fasta`、`gtf`）声明 **55 个进程键**、**24 个上游镜像坐标**：其中 54 项来自随包[清单](site/container-inventory-3.26.0.json)，另补 1 项在无 `transcript_fasta` 时必经的 `NFCORE_RNASEQ:PREPARE_GENOME:MAKE_TRANSCRIPTS_FASTA`（模块 `RSEM_PREPAREREFERENCE`，已载入[同版审计](../../src/encode_pipeline/contracts/nfcore_rnaseq/container-process-audit-3.26.0.json)），以及自动推断链向时可达的 `SALMON_INDEX`。不含 `BBMAP_BBSPLIT`、`FASTQC_FILTERED`、伪比对或 `STRINGTIE_STRINGTIE`。

1. 用独立发布记录核对版本、[提交与入口](../../src/encode_pipeline/contracts/nfcore_rnaseq/source-manifest-3.26.0.json)及 `candidate_lock_sha256`。将本站已确认的锁摘要设为下例的 `lock`（候选摘要不能自行授予执行权限）。
2. **按坐标复用已有镜像绑定（可选）。** 若本站已有经核对的逐坐标镜像表（如旧版 `.production.3` 的 34 坐标 `coordinates.json`）或旧站点配置及对应坐标对照表（`production-images.json` 或制备摘要），可在制备普通 Bulk 时直接生成可供 `init --pack` 首装或 Docker 站点 `pack install` 增装使用的候选 `--profile` 文件（含 `IncludeNextflowConfig=true` 与命中的 `TaskImages`），无需手填全部 55 个完整进程键：

   ```sh
   # 制备时从已有逐坐标表生成候选 --profile（可重复 --coordinates 叠加新坐标）
   ./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack \
     --coordinates ../previous-coordinates.json \
     --candidate-profile ../bulk-images.json > ../bulk-summary.json

   # 或从旧站点配置与对应坐标表提取（也支持对已制备 Pack 配 --lock-sha256 单独生成）
   ./packs/bulk-rnaseq/site/prepare-pack ../bulk-pack --lock-sha256 "$lock" \
     --reuse-profile ../old-site/bulk-nextflow.json ../old-pack/production-images.json \
     --candidate-profile ../bulk-images.json
   ```

   工具仅按上游 `image_coordinate` 精确匹配，**禁止按短进程名猜配**；旧版 `.production.3` 的 34 个坐标可覆盖新版 24 个坐标中的 23 个（55 个键中的 54 个），输出会点明剩余缺失坐标与键（如新增的 `MAKE_TRANSCRIPTS_FASTA`），可用第二份 `--coordinates` 补齐缺失项。Docker 也可用 `--image` 覆盖。Apptainer 请用完整映射和已有 Apptainer 模板[离线首装](../../packaging/linux/SITE.md#镜像准备)。共享镜像不一致、坐标或摘要冲突、容器类型混用或 Apptainer 不同坐标共用 `.sif` 路径时拒绝生成。候选文件不覆盖已有文件、不自动核准、不修改站点配置。

   普通执行版新增表格校验。管理员须按可信发布记录核对本次 helixweave 可执行文件，在站点配置或候选 `--profile` 中提供 `"TableValidator":{"ID":"helixweave-tables","Version":"1","SHA256":"<获准的程序摘要>"}`。镜像映射不会补填这项。程序摘要缺失或不符时无法确认。

3. 按制备输出的 `task_coordinates`（55 个键、24 个坐标）确认私有配置中的 `Runtime`、`IncludeNextflowConfig=true`（不填 `NextflowProfile`）和完整的 `TaskImages`。另备独立的 24 坐标 `coordinates.json`，列出独立核准的 `{"Image":"…","SHA256":"…"}`。Docker 填 `@sha256:…` 固定引用及同一摘要，Apptainer 填本地绝对 `.sif` 路径及文件摘要，24 个坐标须对应 24 条不同路径。
4. 在安装包根目录只读核对：

```sh
./packs/bulk-rnaseq/site/prepare-pack ../bulk-pack --lock-sha256 "$lock" \
  --check-images ../my-site/bulk-nextflow.json ../my-site/coordinates.json
```

成功只返回映射相符和 `ready=false`，不连接 Docker 守护进程、不查 SIF 实物、不签发审批。

#### 实际交付范围与上游不匹配说明

按固定提交 `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4` 的真实流程和模块配置，本版只把可逐件见证且归属明确的任务内文件纳入交付，共 **15 个交付进程，逐样本 19 条规则，整批 6 条规则**；其余步骤依 S2i 记为内部步骤，可增减、改名或共用标签，但不能认领样本文件或填补 QC：

| 类别 | 本版处理 | 上游事实与边界 |
| --- | --- | --- |
| 必交逐样本产物（11 个进程、12 件/样本） | 11 件按字节交付，TIN 按 TSV 原件交付 | `STAR_ALIGN`（`{sample}.Log.final.out`、`{sample}.SJ.out.tab`）、`PICARD_MARKDUPLICATES`（`{sample}.markdup.sorted.bam`）、对应的 `SAMTOOLS_INDEX` / `SAMTOOLS_FLAGSTAT` / `SAMTOOLS_IDXSTATS`、`SUBREAD_FEATURECOUNTS`（`{sample}.featureCounts.tsv.summary`）、`RSEQC_BAMSTAT` / `RSEQC_INFEREXPERIMENT` / `RSEQC_READDISTRIBUTION` / `RSEQC_TIN`（`{sample}.summary.txt`）、合并链向 `UCSC_BEDGRAPHTOBIGWIG`（`{sample}.bigWig`）。早期同名统计不能代交，成功计划要求每样本到齐。 |
| 原始 FastQC（1 个进程、6 项可选/样本） | 纳入交付（`optional`） | `FASTQ_FASTQC_UMITOOLS_TRIMGALORE:FASTQC` 按单端/双端收取 `{sample}_raw{,_1,_2}_fastqc.{html,zip}`。因 `skip_bbsplit=true` 且 `remove_ribo_rna=false`，上游不执行 `FASTQC_FILTERED`。 |
| `mapping_counts.tsv`、`star_mapping.tsv` | 不纳入 | 仅存在于随包合成夹具，真实上游 `STAR_ALIGN` 与 `MULTIQC` 不产出这两张投影表。 |
| BAM 路线的 `SALMON_QUANT` | 每样本必交 `{sample}/quant.sf` | 核对发布目录链接的目标，再独立读取该任务中的定量原件。其他目录内容、链向推断用的定量和 MULTIQC 目录不交付。 |
| `CUSTOM_TX2GENE` | 必交 `salmon.merged.tx2gene.tsv` | 原表按 `transcript_id, gene_id, gene_name` 核验。不得去版本号、截列或用相同基因名合并不同 ID。 |
| `TXIMETA_TXIMPORT` | 必交五张原表 | 转录本 counts、TPM、有效长度分别核对 NumReads、TPM、EffectiveLength。基因 counts 和 TPM 按同一样本的转录本和映射精确求和核验。 |
| 样本 QC | `rseqc.tin.median_score` | 取本样本 `RSEQC_TIN` 原件中的 `TIN(median)`，单位为 `score`。制备时仍为 `qc_status=unknown`。 |

#### 核对样本 TIN 和原件

普通执行版 `.execution.4.images.1` 报告每个样本的转录本完整性指数中位数。结果中的来源 ID 指向可下载的 `{sample}.summary.txt`。样本名按确认时的执行编号反查。以 `s000001` 为例，原表的 `Bam_file` 只能是该样本同批交付的 `s000001.markdup.sorted.bam`。[该版 Picard 配置](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/conf/modules/markduplicates.config#L1-L4) 指定 `REMOVE_DUPLICATES false`，BAM 保留已标记的重复读段。缺任一必交文件、换成另一份 BAM 名、表头不符、缺值、多行或分数越界均阻止交付。

[nf-core 的 TIN 模块](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/rseqc/tin/main.nf) 改名保留原表。[RSeQC 5.0.4](https://pypi.org/project/RSeQC/5.0.4/) 的 `scripts/tin.py` 摘要见[固定结果契约](../../src/encode_pipeline/contracts/nfcore_rnaseq/results-contract-3.26.0.json)。逐列核对均值和中位数在 0–100、总体标准差在 0–50，依据见 [UC-12](../../docs/development/upstream-coupling-ledger.md#uc-12--rseqc-native-文本tin-分数和文件名)。只展示中位数这一项，`74.500` 显示为 `74.5`，超过 12 位小数按最接近值舍入，正中取偶。下载保留原字节。实测为 `measured / unclassified`，不换算成百分比，不判合格，也不据此声称科学等价。

在工作台打开 **Results → Quality checks**，按 **Scope** 确认样本。点同一行的 **Metric source** 定位原件，再点 **Download** 下载。旧版没有封存矩阵，仍按原清单读取。

[同版 tximport 模板](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/templates/tximport.r) 的基因计数表以 `gene_id, gene_name` 开头，转录本计数表以 `tx, gene_id` 开头，后接样本执行编号。两种未缩放计数的单位都是 `estimated_count`，允许小数。有效长度的单位为 `bp`。五张表均为 `scaling=none`。每张表按自己的列序核对样本、ID、注释和数值。缺列无排除证据、重名、错列、未知成员或无法精确验证均阻断发布。

用独立保存的清单摘要执行 `helixweave bundle inspect "$GEN" --manifest-sha256 "$PIN"`。在 `bundle.handoffs` 选择 `salmon-matrices-v1`，仅在该项为 `ready` 时按 `member_artifact_ids` 查找全部样本的 quant.sf、三列映射和五张矩阵。用 `artifacts.matrix_membership` 和各表 `details.sample_columns` 逐列对照。下载保留原字节。

`rna-complete-v1` 仍为 `blocked`。样本协议未知，不能从双端或单端推断。基因有效长度不能用 `quant.genes.sf` 的值替代，scaledTPM 和 lengthScaledTPM 缺少独立见证，且部分数值超过 12 位小数。三张表均不交付。基因 TPM 也不能直接与 `quant.genes.sf` 比较。

### 历史生产核对稿（只读，保留原锁）

原有 `.production.3`（`review_only: true`、56 个进程、6 `output` + 50 `image_only`、生成 `production-images.json`）仍通过显式选项 `--production-review` 保留，供历史核对与对照，不可用于建号或启动：

```sh
./packs/bulk-rnaseq/site/prepare-pack --production-review ../rnaseq ../bulk-review
./packs/bulk-rnaseq/site/prepare-pack --production-review ../bulk-review --lock-sha256 "$review_lock" \
  --check-images ../my-site/bulk-nextflow.json ../my-site/coordinates-34.json
```

原 `.production.3`、`.production.2`、`.production.1`、`.site.1` 和随包合成演示锁均保留原用途，不能与 `.execution.4.images.1` 混用。保留已制备的普通 `.execution.1`、`.execution.2`、`.execution.2.images.1`、`.execution.3.images.1` 和原锁；`.execution.1` 的 TIN 仍只交付字节。新包使用结果词典 `.execution.4` 和独立锁，须另行制备和确认。

在安装包根执行 `python3 packs/bulk-rnaseq/testdata/check_prepare_pack.py ./helixweave` 可用临时 Git 夹具复验普通 Bulk 执行版与历史 `--production-review` 核对稿。源码树内可追加 `--runner` 核对同版审计、S2i 归属回放、TIN 交付与离线验读、矩阵反例和双后端检查。默认只用合成材料，Docker 在调用客户端前取消，SIF 替身只含坐标文本。

如需复核另存的单样本表，先按独立回执、trace 和任务工作目录确认同代来源。在私有临时目录的 `cold/` 和 `resume/` 下分别放置原样副本，每份包含 `s000001/quant.sf` 和 `salmon.merged.{tx2gene,transcript_counts,transcript_tpm,transcript_lengths,gene_counts,gene_tpm}.tsv`。将 `BULK_SALMON_TABLES` 设为该临时目录的绝对路径运行上述 `--runner` 检查。仅校验这七个原表以及它们在新词典中的对应关系，TIN 和其他输入仍用合成件。历史交接不会改变。

### 对接已有站点

- [执行包示例](site/execution-pack.json) 对应 `site.json` 的一个 `ExecutionPacks` 条目，默认包则放在顶层。替换路径、独立批准的站点副本锁摘要和参考修订。`ref2` 仅用于[七行样例](fixtures/conformance.json)。`EngineParams.input` 与 `PlanFiles.samplesheet` 在本例中同为 `plan/samples.csv`。
- [Nextflow 设置片段](site/nextflow.json) 合入该条目指向的私有 `SiteProfile`。`Program` 和 `Version` 指本站离线 Nextflow 启动器及其版本。`Entry` 必须是 `PackDir/upstream/main.nf` 的规范绝对路径。填入新环境的 `Profile` 和实际 HelixWeave 二进制摘要。端点、隔离、容器后端和 `TaskImages` 由站点提供。先做[断网预览](#断网预览)。
- 示例的 `IncludeNextflowConfig` 显式启用同一检出中的 `upstream/nextflow.config`。驱动用独占的 `-C` 配置先引入上游默认值，再写入站点规则。省略开关时只使用站点规则。无需复制上游参数表，不加载用户目录或启动目录的配置，也不启用 `test` profile。
- 站点要审核该版配置及其引用，离线提供 `nf-schema@2.5.1`，并逐进程核准镜像、隔离与发布规则。普通 Bulk 执行版 `1.0.0-alpha.4.execution.4.images.1` 需要 `TableValidator`，按 15 个交付进程的 25 条规则核对矩阵和单样本 TIN；随包合成目录与历史 `.production.3` 中的 6 个进程仅描述合成夹具。正式配置、输入和资源未获准前保持只读。获准后按[站点指南](../../docs/development/local-workflow-site.md#switch-the-active-version)或 `pack install` 切换并重启，保留旧锁和原 `SiteProfile` 供 `RecoveryOnly` 使用。

### 断网预览

**准备启动器。** 驱动清空环境，每个 Run 有独立的 `NXF_HOME`。个人终端能运行的 Nextflow 脚本在这里可能找不到 Java，或尝试下载 JAR。已有能在该环境工作的离线 `Program` 可继续使用。否则把 [nextflow-offline](site/nextflow-offline) 安装到站点只读目录并赋予执行权限，`Program` 指向其绝对路径。由站点独立核准并固定同目录内的三项依赖。

| 相对启动器的路径 | 站点应提供 |
| --- | --- |
| `jdk/bin/java` | 可执行的完整 JDK 安装，本例用 Java 21 |
| `nextflow-25.10.2-one.jar` | Nextflow 25.10.2 本地发行文件 |
| `plugins/nf-schema-2.5.1/` | 只放这一版解压插件，保留 `classes/META-INF/MANIFEST.MF`、类和 `lib/` |

启动器一次列出不可用的 Java、JAR 和插件清单，直接转交驱动参数，不写共享缓存。依赖的完整性由站点在安装时核验。更换任一项要换目录和 `Profile`，保留原环境供恢复。

**验证缓存。** 在 Java 21 上，Nextflow 25.10.2 的任务缓存写入和读取分别需要反射访问 `java.util` 和 `java.lang`。参数校验时还需访问 `sun.net.www.protocol` 下的 `ftp`、`http`、`https` 和 `file` 处理器。启动器仅对本次 JVM 开放这六个包，保留离线设置，不修改系统 Java 选项。只加载已核准的 JAR、插件和流程。更新启动器也应使用新目录和新 `Profile`，旧运行缺失的缓存无法补写。

从仓库根目录将 `program` 设为新启动器的绝对路径，在断网测试环境执行 `python3 packs/bulk-rnaseq/testdata/check_resume.py "$program"`。它在空目录跑一个写入数字的本地任务，再用同一会话恢复。第二次必须报告相同任务哈希和 `CACHED`。两次退出码均为零也可能是重新执行。此检查不运行上游流程或容器。

**选一种配置。** 在 Linux 上设好以下变量，路径用绝对路径。只对受信源码、配置和已获准的私有副本执行。预览会执行上游初始化代码，要求网络隔离。把 `TMPDIR` 设在站点私有卷，日志和参数文件只留在本站。

- `mode=pack` 使用上述 `pack`。设 `site` 为本站 `site.json` 副本，`approved` 为独立批准的站点 Pack 锁摘要，`ref` 为选定的参考修订，`program` 取该版 `SiteProfile.Program`。导入只预览一次，检查 `checked_reference` 和 `written=false`。有同锁同站点的计划时，设 `copy` 为**一次性隔离的 cache 副本**，保留其 `config/nextflow.config` 和 `launch/` 布局。不要指向运行目录。没有计划时清空 `copy`，只核对插件和入口帮助页。
- `mode=test` 另设 `program` 和 `test_source`，后者为同一提交的独立上游检出。只展开官方测试配置并预览，忽略生产计划、参考和锁。不可将 `-profile test` 加到生产参数上。

```sh
(
  set -eu
  umask 077
  d=$(mktemp -d)
  mkdir "$d/home" "$d/nxf" "$d/tmp" "$d/launch" "$d/work"
  launch=$d/launch
  case "$mode" in
    pack)
      helixweave pack import "$pack" --config "$site" --lock-sha256 "$approved" \
        --check-reference "$ref" --json
      src=$pack/upstream
      cfg=$src/nextflow.config
      set -- --help --outdir results
      next='只打开了入口帮助。请在同锁计划副本中核对输入。'
      if [ -n "${copy:-}" ]; then
        cfg=$copy/config/nextflow.config
        launch=$copy/launch
        set -- -params-file plan/params.json
        next='请另核实际任务、镜像和结果归属。'
      fi
      ;;
    test)
      src=$test_source
      cfg=$src/nextflow.config
      set -- -profile test --outdir results
      next='请单独核准测试配置及其离线资源。'
      ;;
    *) echo 'mode 只能是 pack 或 test' >&2; exit 2 ;;
  esac
  echo "本站预览日志 $d/engine.log"
  unshare --user --map-current-user --net /usr/bin/env -i -C "$launch" \
    PATH=/usr/local/bin:/usr/bin:/bin HOME="$d/home" TMPDIR="$d/tmp" LANG=C TZ=UTC \
    NXF_HOME="$d/nxf" NXF_TEMP="$d/tmp" NXF_CACHE_DIR="$d/meta" NXF_OFFLINE=true \
    HW_OUTPUTS="$d/outputs" HW_SCOPE=preview NXF_APPTAINER_CACHEDIR="$d/nxf" \
    "$program" -C "$cfg" -log "$d/engine.log" run "$src/main.nf" \
    -offline -preview -ansi-log false -work-dir "$d/work" "$@"
  echo "$mode 仅预览，未放行执行。$next"
)
```

**如何判断。** 任何一步失败都应停止。导入失败按 `code`、`missing` 和 `hint` 修复。导入只检查站点登记的指定参考，仍需确认该执行包允许这项修订。进入 `nf-schema` 后，在标准错误里查看本次报出的全部缺件。即使预览返回 0 也没有提交任务，不能据此启用执行。

- 正式参数路径的七行合成例中，除 `plan/samples.csv` 和 `plan/params.json` 外，还应能按原相对路径读取 11 个读段和 `fasta`、`gtf`。若只有计划文件，请先核对宿主是否按确认快照只读提供了选中的文件，并在恢复时保持其身份。不要修改封存计划或链接任意扫描根。
- 官方 `test` 在断网下报告 9 项，含 `input`、`fasta`、`gtf`、`gff`、`additional_fasta`、`transcript_fasta`、`bbsplit_fasta_list`、`hisat2_index` 和 `salmon_index`。另一个远程参数 `kraken_db` 的 schema 没有要求检查存在性。须按实际分支冻结离线资源、读段、进程和镜像，单独审批和留存回执。此处 `skip_bbsplit=false`，生产 Pack 固定为 `true`。

### 核对交给驱动的值

站点维护者可在预检通过后查看控制卷的 `locks/<run_id>/`。这些文件仅供本站核对。

| 查看位置 | 核对内容 |
| --- | --- |
| `trace-plan.json` | `Source.Commit` 和 `Source.EntrySHA256` 与编译结果一致。 |
| `plan.json` | `Argv` 含相对入口 `upstream/main.nf`。`Inputs["params.json"]` 经 Base64 解码后是本次参数。 |
| `cache.json` | 准备好工作目录后，查看 `Program`、登记的 `EngineVersion` 和绝对 `Entry`。驱动按 `run <Entry> -offline` 选用本地入口，`-params-file` 指向工作卷的 `runs/<run_id>/cache/launch/plan/params.json`。 |

要单独核对配置，在上面的 `pack` 预览中选用计划副本，保留隔离环境，把从 `"$program"` 到最后的 `echo` 三行替换为下行。

```sh
"$program" -C "$cfg" config -o flat "$src"
```

应看到 `manifest.version = '3.26.0'`、`params.featurecounts_group_type = 'gene_biotype'`、`process.executor = 'local'` 和 `trace.raw = true`。此命令只展开配置，运行时的参数覆盖以计划文件为准。

七行样例应传入 25 个参数，包括 `min_trimmed_reads=1`、`min_mapped_reads=7.5`、`aligner=star_salmon`、`skip_bbsplit=true`、`gencode=true`、`pipelines_testdata_base_path=.` 和 `outdir=results`。同目录的 `samples.csv` 应与[预期 CSV](fixtures/samples.csv) 一致。仓内合成回执只适用于原锁。普通执行版在 `schema.locked_params` 固定 `pipelines_testdata_base_path=.`，使 nf-schema 的目录格式校验只访问受控启动目录，不解析上游 `nextflow.config` 的默认 HTTPS 测试数据地址；上游 `validate_params` 保持开启，其他参数不变。

## 逐样本交付契约

以下逐样本定量和汇总矩阵仅适用于随包合成示例 `1.0.0-alpha.4`。普通执行版的交付范围见[核对样本 TIN 和原件](#核对样本-tin-和原件)。

合成示例包含两种必交的逐样本定量文件。每个样本的 `SALMON_QUANT` 任务产生 `star_salmon/{sample}/quant.sf` 和 `star_salmon/{sample}/quant.genes.sf`。七行输入只对应五个样本，多个 lane 共用一个执行名。转录本表和基因表分别匹配共享 `tx2gene` 的两列，`NumReads` 保留小数。缺一张表、绑定到另一任务或引用未知 ID 均无法通过完整复验。旧记录仍应搭配原来的 Pack 锁使用。

## 查看汇总矩阵的样本归属

本节八张矩阵和过滤证据仅用于合成示例。普通执行版见[实际交付范围](#实际交付范围与上游不匹配说明)。

随包合成示例在 `skip_quantification_merge=false` 时要求五张基因矩阵和三张转录本矩阵。文件后缀和注释列来自[3.26.0 写表脚本](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/templates/tximport.r)。基因矩阵以 `gene_id`、`gene_name` 开头，转录本矩阵以 `tx`、`gene_id` 开头。两类表都保留原始 ID，从第三列起按本表的执行名确定样本。按 `samples.json` 的 `owners` 回查，多个 lane 只对应一个样本。

| `star_salmon/salmon.merged.*.tsv` 的后缀 | 单位与缩放 | 本例的逐列核对 |
| --- | --- | --- |
| `gene_counts` | estimated_count，none | 按基因 ID 核对 `quant.genes.sf` 的 `NumReads` |
| `gene_tpm` | tpm，none | 核对 `TPM` |
| `gene_lengths` | bp，none | 核对 `EffectiveLength` |
| `gene_counts_scaled` | estimated_count，scaledTPM | 核对列归属、特征 ID 唯一性、数值域与缩放声明 |
| `gene_counts_length_scaled` | estimated_count，lengthScaledTPM | 同上 |
| `transcript_counts` | estimated_count，none | 按转录本 ID 核对 `quant.sf` 的 `NumReads` |
| `transcript_tpm` | tpm，none | 核对 `quant.sf` 的 `TPM` |
| `transcript_lengths` | bp，none | 核对 `quant.sf` 的 `EffectiveLength` |

交付时，按 `artifacts.json` 中的 `role` 和 `artifact_id` 关联表的 `details.sample_columns` 与 `matrix_membership`。前者按原列序给出执行名与样本 ID，后者按本表实际列序给出 `published`，逐人列出未纳入的依据。不得从文件名、输入行序或另一张矩阵推断归属。

**转录本示例**　[三张合成表](fixtures/transcripts/README.md#逐表预期)故意改变列序和成员。计数表依次交付 C、A、E、D，有据排除 B。TPM 表交付 D、B、C、E、A，无排除。长度表交付 E、C、B、D，有据排除 A。只从计数表删去 C 列时，本表的 `unknown` 会列出 C，即使另两表仍有 C 也不能发布。

**基因示例**　[合成 gene_counts](fixtures/golden/salmon_gene_counts.tsv) 的四列依次对应 E、D、C、A。查看[比对汇总](fixtures/golden/star_mapping.tsv)和[样本 B 的独立计数](fixtures/golden/star_counts.s000002.tsv)，B 的 2/40 为 5%，低于本次 `min_mapped_reads=7.5` 且表中无列，记入 `excluded_mapping`，证据为 `star_mapping` 和 `star_counts.s000002`。A 为 2.5%，仍有列，保留在 `published`。C 为 7.5%，正好等于阈值，同样保留。

**最小反例**　只从该表删除 `s000003` 和对应的 `4.75`。下表宽度一致，B 的证据仍成立。C 没有低于阈值，预发布检查返回 `"unknown":["C"]` 并阻止发布。该诊断仅在封存前可见。未知执行名、重复列、只交换未缩放计数表的列名而保持数值原位、汇总与分子分母矛盾也会被拒绝。

```tsv
gene_id	gene_name	s000005	s000004	s000001
G1	Marker	7.75	6.75	5.75
```

第一项测试核对八张表的成员，并打印基因计数表正常、调序、缺列三种情况下的实际成员。交付反例在临时副本中同步改写原件、预期字节、长度和摘要，要求 CLI 返回 1 且 `publication=unverified`。

```sh
CGO_ENABLED=0 go test -count=1 -v -run '^TestBulkRNASeqMatrixMembership$' ./cmd/helixweave
CGO_ENABLED=0 go test -count=1 -v -run '^TestNextflowConformance$/(foreign-column|duplicate-column|swapped-columns|missing-at-threshold|contradictory-mapping)$' ./cmd/helixweave
```

## 本地复验

在 Linux 上从仓库根目录运行。完整检查应退出 0，六项均为 `pass`，含 `publication`。只读本地合成记录，无需站点、网络、Nextflow 或 Docker。已有 CLI 时只需最后一条命令，换成本机的可执行文件名即可。

```sh
work=$(mktemp -d)
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
"$work/helixweave" pack conformance packs/bulk-rnaseq --json
```

以下测试覆盖编译、通过已鉴权 HTTP 路由确认、关闭服务和 SQLite 后再由 CLI 重读和确认、从两份快照回放并逐字节核对 CSV。测试在回环地址启动临时 API，使用真实存储和扫描器。第二项在临时副本中分别移除或篡改结果、任务、样本和预期。

```sh
CGO_ENABLED=0 go test -count=1 -v -run '^TestBulkRNASeq' ./cmd/helixweave
CGO_ENABLED=0 go test -count=1 -v -run '^TestNextflowConformance$' ./cmd/helixweave
```

要单独检查编译产物和不依赖 Go 测试的输入用例，可在副本上运行以下命令。

```sh
work=$(mktemp -d)
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
cp -R packs/bulk-rnaseq "$work/pack"
"$work/helixweave" pack compile "$work/pack" --json
"$work/helixweave" pack compile "$work/pack" --write --json
"$work/helixweave" pack conformance "$work/pack" --inputs-only --json
cat "$work/pack/fixtures/samples.csv"
```

预览保持目录不变。`--write` 生成 `pack.lock.json` 和 `workbench.schema.json`，重复写入字节相同。测试分别在无产物和已有产物时破坏固定参数类型、上游枚举、路径格式或词典量名，预览与写入均须失败并保留原目录。

输入报告应有 5 项通过，含编译核锁、七行样本表、默认参数的一对文件及两个预期拒绝用例。对照 [conformance.json](fixtures/conformance.json) 中的 `one-pair`，仅将第二个文件改成第一个或指向缺失文件，分别得到 `mate-reused` 和 `mate-missing`。还可以在上述副本中移走真实存在的文件，复跑应退出 1，两个正例均失败。

```sh
mv "$work/pack/fixtures/reads/L01/A_R2.fq.gz" "$work/removed.fq.gz"
"$work/helixweave" pack conformance "$work/pack" --inputs-only --json
```

## 结果证据从哪里来

[七行用例](fixtures/conformance.json) 通过 `publication` 引用[独立预期](fixtures/publication.json)。采集时先冻结 11 个压缩标记、两个参考文件、Pack 锁和 CSV 的摘要。在空工作目录用 Nextflow 25.10.2 冷跑[合成工作流](fixtures/transcripts/capture.nf)。它复用[共享夹具](../../cmd/helixweave/testdata/bulk-capture.nf)中的五个进程，用逐样本定量和注释标记生成八张矩阵，不读取预期或旧回执。六种进程共运行 18 个任务。容器只检查标记、计数和拼表，均使用本地固定摘要镜像并关闭网络。没有运行 nf-core、STAR、Salmon、tximport、RSeQC 或 MultiQC。

- [采集回执](fixtures/recording/hwtest-e642685ac26e4ccf/receipt.json) 的 SHA-256 为 `3d70b2bc0506adf048ae1185ca40d61a5b4acd6033733967a481d5ba3eab21e8`。采集器核对同名 history 的会话、[索引](fixtures/recording/hwtest-e642685ac26e4ccf/index.bin)、任务退出文件、逐容器终态和发布链接目标，独立复制 31 件原件。按完整 128 位任务键关联原件和[脱敏 trace](fixtures/recording/hwtest-e642685ac26e4ccf/trace.tsv)。工作目录前缀替换为尝试名和会话摘要，进程号去标识，时间以首项提交为起点。
- 复验会重算输入摘要，覆盖完整行和读端内容、参考清单、锁、用例 ID、计划文件及附加成员。原件按实测字节与 `golden/` 对照。预期可从输入独立算出。令 n 为执行名的序号，TIN 的三个合成数依次为 10n 加 lane 数、10n 加 0.5、标记文件数。例如 A 为 12、10.5、4。TIN 汇总表倒序写入，按 token 回查每个样本的独立表。5 个样本的 15 项 TIN 指标引用 `multiqc_tin`。另有 5 项比对比例引用 `star_mapping`，合成分子为 n，分母为 40，汇总表用百分数，QC 值用小数。单基因夹具的两种缩放估计与原始总数相同，不验证缩放算法。
- 5 个样本分别有 4、2、1、2、2 个标记文件。设文件数为 m，转录本 T1 和 T2 的合成估计数分别为 n + 0.25 和 m + 0.5，基因 G1 的估计数为 n + m + 0.75。样本 A 的三项为 1.25、4.5 和 5.75。此算式仅用于独立编写测试预期，不参与生产数据校验。
- 在完整副本上移走 `fixtures/publication.json`，再运行完整检查，应退出 1 并报告 `publication=unverified`。仅改预期 QC 值也会退出 1 并指出比对失败。`--inputs-only` 只检查原有 5 项，不读取结果。

## 选择参考与复验

从仓库根目录运行 `CGO_ENABLED=0 go test -count=1 -v -run '^TestBulkRNASeqReferenceSwitch$' ./cmd/helixweave`。同一份草稿先选 `ref3`，再选 `ref2`。每次确认后关闭并重开存储，CLI 重签应与 HTTP 快照摘要相同，CSV 不变。两个计划中的 `gencode` 应分别为 JSON 布尔值 `false`、`true`。第一次的快照仍能还原原值，第二次确认拒用旧计划。

| 合成参考修订 | GTF 成员的 `metadata.annotation_style` | `gencode` | 成员清单 SHA-256 |
| --- | --- | --- | --- |
| `ref2`，七行 | `gencode` | `true` | `12eaeba1a39b30ebfd657ef0292799139d0e79d18b6a6cb6382798d271a73608` |
| `ref3`，单对 | `ensembl` | `false` | `07f54f820a0331f8af042f596f53fd9f52d2022d6c6ea17e85dff724931aa495` |

两版使用同名、相同字节的文件。操作者负责声明注释类型，将元数据连同有序成员规范化后计算闭包摘要，变更时登记新修订。工作台只选择版本。缺失、未知、写错成员、混用两个版本或手填派生值均拒绝。私有快照的参考项保存来源及 `derived_params.gencode`。旧的 `ref1` 无此元数据，需保留原 Pack 和原登记读取历史记录，切换到新 Pack 时重新确认。

`1.0.0-alpha.4` 的采集输入摘要为 `5154ff3d5d4d45fb5e43291864eebe1e55ee932f19e9c35960039c3860de880a`。[28 件回执](fixtures/recording/hwtest-ed74d07e933f7a28/receipt.json)和[更早的回执](fixtures/recording/hwtest-6564f4a1666abf99/receipt.json)仅供搭配各自旧版追溯。把旧回执与新输入配对会得到 `recorded Nextflow inputs differ`。

## 输入与导出

- 本地扫描按 `reads/L01` 到 `reads/L07` 分开，避免多 lane 的同名文件被猜配。一次应用七条配对提议，再补齐元数据和参数。草稿修订 2 中的 11 个文件各有独立绑定，逐行检查所属样本、文库、lane、布局、参考、方向、读段列、路径、字节数及 SHA-256。
- [预期 CSV](fixtures/samples.csv) 的列顺序为 `sample,fastq_1,fastq_2,strandedness`。A、A、B、C、D、D、E 按顺序映射到执行名 `s000001` 至 `s000005`，同一样本共享执行名。前 3 行和末行是 PE，中间 3 行是 SE，SE 的第二个文件列留空。A 取 `auto`，其余取 `reverse`。内部列 `library_id`、`lane_id`、`layout`、`reference_id` 不写入 CSV。
- 同一已保存修订经 HTTP 和 CLI 独立签发，快照 ID 不同，规范载荷摘要相同。新建草稿会有新身份。测试用 S1 的 `Admit` 和 `RenderPlan` 重建导出字节，对照确认响应和预期 CSV，SHA-256 为 `33f5aacf16e0aa5b1f9eca20f9b00afb4d97bb88d5500785fb945001eabc1d4c`。CLI 确认响应只提供摘要。
- 改样本名、交换跨样本文件、同样本跨 lane 文件或读段列须重新确认配对。同一样本方向冲突、未知参考、参数越界或越权、移走文件或以等长不同内容替换均须拒绝。失败不增签快照，不改变草稿。全程不创建 Run 或 Attempt。

## 冻结契约与字段取舍

[来源与许可记录](../../src/encode_pipeline/contracts/nfcore_rnaseq/provenance.json) 固定上游提交 `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`。以下文件与仓库冻结副本逐字节相同，编译只读取本地 schema。

| 文件 | 字节 | SHA-256 |
| --- | ---: | --- |
| [参数](upstream/nextflow_schema.json) | 60620 | `8f2f84a25c0aec65a18234cf01acdd74f2385e8dfac8417e4bad23a70bfb4388` |
| [样本](upstream/assets/schema_input.json) | 3218 | `013b669b1a3d38709f548a2548350ecdabb3f2ba578f2b7de843105e2ce87a7d` |
| [MIT](upstream/LICENSE) | 1075 | `49147db9f580fc819494d436920fd8db97589e67989d8a82d5d18a4deb8d49f9` |

[声明](workflow.yaml) 从 11 组共 133 个上游参数中选取以下 24 个。其余 109 个不传递，`options` 关闭。样本 schema 的 9 列中保留上述 4 列，未开放 `seq_platform`、`seq_center`、`genome_bam`、`transcriptome_bam` 和 `percent_mapped`。

| 控制方 | 字段与取值 |
| --- | --- |
| 表单 | `min_trimmed_reads` 为正整数，默认 10000。 `min_mapped_reads` 为 0 至 100 的数，默认 5。七行用例分别填 1 和 7.5。 |
| Pack 固定为 true | `igenomes_ignore`、`skip_bbsplit`、`skip_pseudo_alignment`、`skip_stringtie` |
| Pack 固定为 false | `skip_alignment`、`skip_quantification_merge`、`skip_trimming`、`with_umi`、`remove_ribo_rna`、`bam_csi_index`、`save_reference`、`skip_qc`、`skip_multiqc`、`skip_rseqc` |
| Pack 固定字符串 | `aligner=star_salmon`、`trimmer=trimgalore`、`rseqc_modules` 为声明中的固定列表，显式加入 `tin` |
| 参考 | `reference_id` 选择 `rnaseq-reference-v1` 的合成参考，按成员清单绑定 `fasta`、`gtf`，按 `bind_flags` 派生 `gencode` |
| 引擎 | 夹具指定 `input=plan/samples.csv`、`outdir=results` |

[词典](dictionary.json) 与声明要求 run 级 tx2gene 锚点、逐样本的两张定量表、五张基因矩阵、三张转录本矩阵、TIN 和比对计数的逐样本证据、两张汇总表及四项指标。

## 资格边界

- [官方 test 配置](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/conf/test.config) 启用 BBSplit（`skip_bbsplit=false`），另含 `pseudo_aligner`、UMI 模式、附加参考及索引等设置。[固定样本表](https://github.com/nf-core/test-datasets/blob/626c8fab639062eade4b10747e919341cbf9b41a/samplesheet/v3.10/samplesheet_test.csv) 的 7 行、5 个样本只用作结构对照。表内文件引用仍指向可变分支。正式验证须使用获准的测试执行版及其安装锁，冻结每个 FASTQ 实字节、实际 selector、镜像、参考和有效配置，两臂一致。
- [冻结生产适配器](../../src/encode_pipeline/adapters/bulk_rnaseq/validation.py) 固定 `skip_bbsplit=True`。[进程审计](../../src/encode_pipeline/contracts/nfcore_rnaseq/container-process-audit-3.26.0.json) 排除 `BBMAP_BBSPLIT`。沿用 [56 个进程、34 个镜像](../../src/encode_pipeline/contracts/nfcore_rnaseq/container-inventory-3.26.0.json) 的生产锁处理官方数据只能记作“官方数据上的生产配置”。GSE52778 仍走生产资格。原生 schema 允许未压缩的读段路径，冻结生产入口的 gzip 限制未在这里证明。
- 合成夹具验证注释类型的传递和五个样本均已定量时的矩阵归属。`mapping_counts.tsv` 与 `star_mapping.tsv` 是测试用公开投影。真实站点仍需确认同定义的证据来源、任务选择器、原生注释列和数值精度，特别是 tximport 汇总值与逐样本值的可比性。两张缩放表没有独立的逐值对照，单凭标签无法发现有效样本之间的数值互换。
- 本版未接入剪切淘汰、缺少逐样本定量文件或全员淘汰的路线。上游进程标签和映射表列数与合成样例有差异，仍待 IRENE-206 在获授权的站点核验，见[转录本来源与边界](fixtures/transcripts/README.md#站点还需核对的来源)。
- `publication=pass` 只表示合成结果通过当前声明的离线检查。复验前应从受信交接独立核对回执摘要。未验证生产默认配置、完整结果清单、站点部署、真实执行、恢复、生产发布、科学对照或双后端等价。
