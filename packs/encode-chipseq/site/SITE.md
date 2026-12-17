# ENCODE 站点接入

此入口只交付每个活动样本的 `mito_fraction` v2 原表和 `pre_duplicate_mapped_reads`。演示目录继续只读。站点副本使用独立的入口和锁，需管理员另行核准。没有原生流程时不能执行。

**当前限制**　本版驱动的文件型任务在明确启动后才为本次尝试只读暂存所选输入和参考成员。每次尝试须预留这些文件的副本空间。该能力仅通过本机合成替身核验。站点验收前请仅准备和复核副本，不提交真实计算。遇到缺件请核对本次计划和已核准的文件，勿挂整个输入根或手动拷入同名文件。

## 准备一个副本

在 Linux 安装包根目录，用有 PyYAML 的 Python 3.10+ 运行。将下方变量设为获准的 0.4.1 原生检出根目录、原生配置 YAML、参考修订 ID 和一个尚不存在的站点 Pack 目录。目标放在安装包和各数据卷之外。

### 基础预览（无复用环境）

```sh
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" --reference "$revision" "$destination"
```

- 准备工具要求 `workflow/Snakefile` 和 `scripts/make_manifest.py` 两个本地入口。它会生成独立的执行副本和 `pack.lock.json`，比对表单及公开结果契约，再打印待审的部署片段。它不会安装软件、启动任务、修改站点或覆盖目标目录。
- 未提供可复用 Snakemake 环境时，标准错误提示 `Missing: SiteProfile`，标准输出保持原五字段 JSON 模板，可用 `> "$entry_json"` 单独保存。含占位值的模板不能直接送审。手填时，请先为此副本准备获准的 Snakemake 配置，确保 `Entry` 指向该副本的 `workflow/Snakefile`，再把模板中的 `<approved-snakemake-profile>` 替换为该配置文件的绝对路径。仍须独立核准版本及锁摘要。
- 参考沿用 `encode-preview-v1` 的 `index` 前缀槽和同一套六个成员。修订 ID 必须与样本的 `reference_id`、原生 `genome_resources` 中的键一致。资源相对路径以检出根为基准。`analysis` 和 `copies` 仍要求对应黑名单，缺失时不自动切换分支。
- 工具只提取所选修订。按原生 0.4.1 配置，`effective_genome_size` 必填，取正整数、`hs` 或 `mm`。可选字段包括四个路径字符串 `blacklist`、`chrom_sizes`、`gtf`、`reference_fasta` 和不含空名或重复名的 `organelle_chroms` 字符串列表。若 YAML 有重复键、所选修订夹带其他字段（例如旧样本或运行记录）或字段类型不符，制备会停止。
- 对照独立审批记录复核输出的锁摘要和副本中的 `workflow/native.json`。锁通过入口绑定这份文件，运行时核对交付规则与两个原生入口的 SHA-256。依赖的规则、Python 模块、分析工具和站点资源仍须由站点核准并保持只读。换版或迁移时重建副本并重新审核。

### 复用已确认的 Snakemake 环境

站点管理员已有获准的 Snakemake 运行配置（`Engine=snakemake`，已补齐 `Version`、`Runtime`、`Program`、`Endpoint`、`Profile`、`Config` 及对应容器字段）时，可通过 `--site` 和/或 `--profile` 复用本地环境，直接生成绑定到新副本 `workflow/Snakefile` 的独立 `SiteProfile` 文件，并输出可直接交给现有 `pack add-execution` 或 `pack switch-execution` 入口审核的 `ExecutionPacks` 片段（省去手抄 `SiteProfile` 路径、手工复制并改写 `Entry`、手核 `ReferenceRevisions` 与拼装片段）：

```sh
# 已有站点配置且站点内存在唯一活动 Snakemake 环境与唯一 encode-preview-v1 参考修订时
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" \
  --site "$site_json" --entry-out "$entry_json" "$destination"

# 站点尚无 Snakemake 环境（例如仅运行 Bulk Nextflow）或存在多个冲突 Snakemake 环境时，显式指定获准 profile
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" --reference "$revision" \
  --site "$site_json" --profile "$approved_snakemake_profile" \
  --profile-out "$new_profile" --entry-out "$entry_json" "$destination"
```

- **自动选择环境**　仅从活动项复用。工具核对其 `PackDir` 下的 `pack.lock.json` 与登记的 `PackLockSHA256`。Snakemake 来源缺少登记或摘要不符时停止。若有多个活动 Snakemake 项（包括已有的 ENCODE），去掉旧入口和无关字段后环境必须一致。存在冲突时用 `--profile` 明确提供已确认兼容的配置。
- **复用与绑定边界**　工具将新 `SiteProfile` 默认写入 `<destination>.profile.json`，可用 `--profile-out` 改名。`Entry` 指向新副本的 `<destination>/workflow/Snakefile`。只保留获准的 Snakemake 字段，剔除 `TableValidator`，拒绝含 Nextflow 专有字段、占位值 `<...>`、缺项或错引擎的配置。原 `site.json` 与原 `SiteProfile` 仅读取。副本、环境文件和片段均应保存在安装包、原检出、已登记 Pack、站点卷与扫描根之外。若站点登记了相对路径，请在启动站点时所用的工作目录运行制备工具，确保指向同一目录。
- **参考与换副本校验**：提供 `--site` 时，按 `encode-preview-v1` 与 `index` 前缀槽核对站点 `Reference`/`References`；省略 `--reference` 仅在站点恰有唯一兼容修订时自动选用，0 个或多个兼容修订均拒绝猜测；显式 `--reference` 与站点或 `genome_resources` 冲突时失败退出，不指到错误修订。站点若已登记活动或仅恢复用 `encode-chipseq`，换副本切换时须用 `--version` 指定与现有登记不同的合法 SemVer 版本（不可使用预览版 `1.0.0-alpha.2`），以免触发 `VERSION_CONFLICT`。
- **不继承与缺项规则**　绝不继承其他工作流的 Nextflow/custom 配置、`RecoveryOnly` 历史项、`ReadOnlyPacks`、旧样本、`ScanRoots`、站点卷路径或运行记录。仅传 `--site` 而站点内无活动 Snakemake 环境时，仍校验参考并按基础预览输出模板和缺项提示。此时指定 `--profile-out` 或 `--entry-out` 会报错。发生环境冲突、字段缺项、错配或输出路径冲突时均失败退出且不残留半成品目录或文件。
- **使用现有入口审核（不自动启用）**：复核锁摘要与 `workflow/native.json` 后，按独立审批记录运行现有离线审核入口，不直接改写现役 `site.json`：

```sh
# 首次增装执行版（若站点 ReadOnlyPacks 中已有 encode-chipseq 1.0.0-alpha.2，需先用 pack disable 移除只读登记）
./helixweave pack add-execution "$entry_json" --config "$site_json" \
  --version 1.0.0-alpha.3 --lock-sha256 "$approved_lock" --json

# 已有活动 encode-chipseq 时切换新副本（以独立审批的新版本和锁摘要为准）
./helixweave pack switch-execution "$entry_json" --workflow encode-chipseq \
  --config "$site_json" --version "$new_version" --lock-sha256 "$approved_lock" --json
```

- **当前通用接口边界**：现行 `helixweave init DIR --pack` 与 `helixweave pack install` 仅接受无 Hook 的 Standard Nextflow 执行包，不接管 Snakemake；`pack add-execution` 也不直接从 `ReadOnlyPacks` 晋升且仅做静态离线核对，不探测本机 `-m snakemake`、原生依赖或容器镜像实物。运行环境仍须能执行 `-m snakemake` 并找到原生依赖，使用默认计划文件名，同一流程只保留一个活动版本。真实站点启动与预检留待现场验收。

## 运行边界

站点入口消费本次尝试中的 `plan/params.json`、`plan/samples.tsv` 和按计划相对路径暂存的只读输入。仅允许一个参考修订。保持确认行序、执行标识和对照引用，把审核过的索引前缀补入每行，只从站点配置取对应的 `genome_resources`。不读取其他批次或扫描原目录。缺少输入、入口变更或工作目录已用过时停止。

在本次尝试下为原生 Snakemake 新建独立目录。只请求本批原表，再调用同一检出的原生清单工具。常规清单规则依赖其他分析分支，因此这里的私有清单只用于核对本项。未请求的结果不能据此解释为运行失败或零值。通过原有清单、表格和宿主完成记录检查后才可下载。不支持恢复，SEACR 仍关闭。

在 **Results** 选择本次结果代，按样本核对下载的 `mito_fraction`。质控值取自去重复前 MAPQ 阶段的 `total_mapped_reads`，计量单位是比对记录。比例可能为 `NA`。这里只检查局部交付，不判定分析质量。合成验证未覆盖真实数据、容器或跨机接收。
