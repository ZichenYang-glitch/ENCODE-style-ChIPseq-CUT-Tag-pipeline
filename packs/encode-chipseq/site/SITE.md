# ENCODE 站点接入

执行副本默认版本为 `1.0.0-alpha.4`。在 **Results** 选本次结果代，按样本下载。管理员制备副本时已登记下表，成员无需填写输出路径或配置下载规则。演示目录继续只读。已有的 `alpha.3` 副本仍只交付细胞器表及计数，换版须另行核准。

| 样本 | 结果角色 | 下载内容 |
| --- | --- | --- |
| 处理和活动对照 | `cpm_bigwig` | 原生 `.CPM.bw` 信号轨道，可下载到本地查看。 |
| 处理和活动对照 | `mito_fraction` | 去重复前 MAPQ 阶段的 v2 原表。 |
| 仅处理 | `filtered_narrow` 或 `filtered_broad` | 默认 `analysis` 分支的最终黑名单过滤峰，按峰型交付一份 narrowPeak 或 broadPeak。 |
| 仅处理 | `macs3_narrow` 或 `macs3_broad` | `off` 和 `copies` 的主分析峰。即使有过滤副本也只交主分析文件。 |
| 仅处理 | `analysis_qc` | 从原生逐样本 v2 汇总表选列的 TSV。保留阶段、处理策略、峰数和 FRiP，不含本机路径。 |
| 仅 CUT&Tag 处理 | `cuttag_fragment_size` | 分析 BAM 的 v2 片段长度原表。双端按有效模板计片段，单端 `layout_not_supported` 时长度未测。 |

以 `scope.id` 对照样本名。原表中的 `sample` 和文件名使用本次执行标识。质控表中 `raw_peak_count` 为本分析分支过滤峰之前的数量，`delivered_peak_count` 对应这次下载的峰文件。零峰可下载空文件，缺件、错分支、样本错配或交付峰数不符时整批不发布。FRiP 沿用分析 BAM 的比对记录口径，分子、分母分别为 `reads_in_peaks`、`total_reads`。0/2 为零，0/0 保留 `NA`。以 `control_type` 看该处理样本的对照绑定，启用对照而未绑定时为 `none`。这些结果只说明逐样本分析，不判定质量、重复性或 IDR 通过。

**实测范围**　在 Linux 隔离站点用 Snakemake 8.30.0、GRCh38 和双端小样核对了启动、授权下载及重启后复读。人源 ChIP-seq 两份处理样本交付 8 件。公开人源 CUT&Tag 的窄峰与宽峰两次各交付 5 件，分别有非空峰和空峰。均无对照，使用默认分析过滤。对照、`off` 和 `copies` 只有合成核验。正式站点、容器和完整科学等价仍待验收。

每次明确启动后，驱动才为本次尝试只读暂存所选输入和参考成员。每次须预留这些文件的副本空间。遇到缺件请核对本次计划和已核准的文件，勿挂整个输入根或手动拷入同名文件。

## 首次登记索引

已有匹配的 `encode-preview-v1` 修订时跳过此步。通用 `pack reference` 仅处理单文件槽。管理员可在安装包根目录用 Python 3.10+ 和 PyYAML 为现有 Bowtie2 前缀生成待审核的 `Reference`。将 `reference_root` 设为站点参考根，`prefix` 填根内相对前缀，例如 `index/GRCh38`，不附加 `.1.bt2`。修订 ID 须对应所用组装和原生配置。

```sh
python3 -B packs/encode-chipseq/site/reference.py --reference-root "$reference_root" \
  --prefix "$prefix" --name "$name" --version "$revision" --assembly "$assembly"
```

工具只读六个同前缀、同为 `.bt2` 或同为 `.bt2l` 的文件，缺件、混用或链接会停止。只在退出 0 时取完整 JSON。对照可信记录核对六个文件的大小、SHA-256、组装与来源。摘要能标识这组文件，不能判断索引是否适用于样本。审核后在独立配置中使用该 `Reference`，多修订时加入 `References` 数组。保持其他流程的授权范围。工具不会修改站点或授予访问权限，服务启动时仍逐件核验。

## 准备一个副本

在 Linux 安装包根目录，用有 PyYAML 的 Python 3.10+ 运行。将下方变量设为获准的 0.4.1 原生检出根目录、原生配置 YAML、参考修订 ID 和一个尚不存在的站点 Pack 目录。目标放在安装包和各数据卷之外。

### 基础预览（无复用环境）

```sh
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" --reference "$revision" "$destination"
```

- 准备工具要求原生检出含 `workflow/Snakefile`、`scripts/make_manifest.py` 和 `scripts/qc_common.py`。它会生成独立的执行副本和 `pack.lock.json`，对照演示包检查输入契约，按 [results.yaml](results.yaml) 单独核对执行版结果契约，再打印待审的部署片段。它不会安装软件、启动任务、修改站点或覆盖目标目录。
- 未提供可复用 Snakemake 环境时，标准错误提示 `Missing: SiteProfile`，标准输出保持原五字段 JSON 模板，可用 `> "$entry_json"` 单独保存。含占位值的模板不能直接送审。手填时，请先为此副本准备获准的 Snakemake 配置，确保 `Entry` 指向该副本的 `workflow/Snakefile`，再把模板中的 `<approved-snakemake-profile>` 替换为该配置文件的绝对路径。仍须独立核准版本及锁摘要。
- 参考沿用 `encode-preview-v1` 的 `index` 前缀槽和同一套六个成员。修订 ID 必须与样本的 `reference_id`、原生 `genome_resources` 中的键一致。资源相对路径以检出根为基准。`analysis` 和 `copies` 仍要求对应黑名单，缺失时不自动切换分支。
- 工具只提取所选修订。按原生 0.4.1 配置，`effective_genome_size` 必填，取正整数、`hs` 或 `mm`。可选字段包括四个路径字符串 `blacklist`、`chrom_sizes`、`gtf`、`reference_fasta` 和不含空名或重复名的 `organelle_chroms` 字符串列表。若 YAML 有重复键、所选修订夹带其他字段（例如旧样本或运行记录）或字段类型不符，制备会停止。
- 对照独立审批记录复核输出的锁摘要和副本中的 `workflow/native.json`。锁通过入口绑定这份文件，运行时核对交付规则与上述三个原生文件的 SHA-256。依赖的规则、Python 模块、分析工具和站点资源仍须由站点核准并保持只读。换版或迁移时重建副本并重新审核。

### 复用已确认的 Snakemake 环境

已有获准的运行配置时，可通过 `--site` 或 `--profile` 生成与副本入口绑定的 `SiteProfile` 和待审核的 `ExecutionPacks` 条目。本机环境使用 `Engine=snakemake`、`Runtime=local`。填写实际的 `Version`、`Program`（Snakemake 可执行文件绝对路径）、`Endpoint`、`Profile`（已核准的 64 位小写十六进制摘要）和进程隔离设置 `Config`。

**工具在独立环境中时**，将 `tools_bin` 设为已核准环境的 `bin`，`conda_bin` 设为含 `conda` 的 `condabin`。按需重复传入 `--tool-dir`。服务不会继承终端激活的环境，也不从旧副本推断这些目录。所有目录必须是管理员控制的绝对目录，避开数据卷、扫描根和 Pack。只在系统路径已经具备依赖时省略这两个参数。

```sh
# 站点内有唯一活动 Snakemake 环境和兼容参考修订，依赖均在系统路径中
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" \
  --site "$site_json" --entry-out "$entry_json" "$destination"

# 显式指定本地环境。准备独立首个副本时可省略 --site "$site_json"
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" --reference "$revision" \
  --tool-dir "$tools_bin" --tool-dir "$conda_bin" \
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
  --version 1.0.0-alpha.4 --lock-sha256 "$approved_lock" --json

# 已有活动 encode-chipseq 时切换新副本（以独立审批的新版本和锁摘要为准）
./helixweave pack switch-execution "$entry_json" --workflow encode-chipseq \
  --config "$site_json" --version "$new_version" --lock-sha256 "$approved_lock" --json
```

- **当前通用接口边界**：现行 `helixweave init DIR --pack` 与 `helixweave pack install` 仅接受无 Hook 的 Standard Nextflow 执行包，不接管 Snakemake；`pack add-execution` 也不直接从 `ReadOnlyPacks` 晋升且仅做静态离线核对，不探测本机 `-m snakemake`、原生依赖或容器镜像实物。运行环境仍须能执行 `-m snakemake` 并找到原生依赖，使用默认计划文件名，同一流程只保留一个活动版本。真实站点启动与预检留待现场验收。

## 运行边界

审核 `workflow/native.json` 中的 `tool_dirs` 及顺序。副本锁绑定目录清单，目录内的工具版本仍由站点核准和维护。仅原生子进程在系统路径前依次搜索这些目录。确认可运行 `python3`、`bowtie2`、`samtools` 和启用剪切时的 `trim_galore`。从单项诊断版升级，还需要原生环境中的 `picard`（含 Java）、`bedtools`、`macs3` 和 `bamCoverage`。工具分散时按原命令再传 `--tool-dir`，例如 `--tool-dir "$picard_bin"`。本机 Snakemake 8.30.0 还会调用 `conda info`。若出现 `missing ENCODE program`、工具目录被重定向或找不到 `conda`，请核对上述设置，按新版本重建、审核副本后另开运行。不会自动激活、安装或更新环境。

站点入口消费本次尝试中的 `plan/params.json`、`plan/samples.tsv` 和按计划相对路径暂存的只读输入。仅允许一个参考修订。保持确认行序、执行标识和对照引用，把审核过的索引前缀补入每行，只从站点配置取对应的 `genome_resources`。不读取其他批次或扫描原目录。缺少输入、入口变更或工作目录已用过时停止。

在本次尝试下为原生 Snakemake 新建独立目录。请求本批细胞器表、CPM 轨道和处理样本的原生质控汇总。汇总会生成配套的峰、FRiP 和适用的片段表。用同一检出的原生清单、表格和宿主逐件完成记录核对后才可下载。原生清单和带本机路径的汇总表仅供内部核对。

此入口只请求表中所列的逐样本结果及其依赖。即使打开相应设置，也不交付 MultiQC HTML、片段 CPM、组间汇总、共识或 IDR。SEACR 仍关闭。未请求的结果属于未测。BigWig 和峰按文件下载，站点不提供在线浏览或自动下游交接。

## 确认输入与下载

在已授权的执行副本上扫描本批读段目录，确认每行的样本名、单双端、读端配对、实验类型、靶标和峰型。选择已核准的同一参考修订。本机验证使用独立的双端处理样本，无对照，设 `replicate_analysis=false` 和 `multiqc=false`，保留默认剪切、MAPQ 30 和 `blacklist_mode=analysis`。确认快照并通过预检后，明确启动才会执行。多流程站点直接调用扫描 API 时，应随 `root_id` 提交当前 ENCODE 草稿的 `draft_id`、`base_revision` 和 `contract_sha256`，只发根标识会收到 422。工作台已携带这些字段。

在 **Results** 选本次结果代，按上表中的角色下载。**Quality checks** 中的 `pre_duplicate_mapped_reads` 仅来自 `mito_fraction` 的 `total_mapped_reads`，计量单位是比对记录。FRiP 和交付峰数请查看下载的 `analysis_qc`。服务重启后仍可读同一结果代。计算失败须另开运行，不支持同次续跑。
