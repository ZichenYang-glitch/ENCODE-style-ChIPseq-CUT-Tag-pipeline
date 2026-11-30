# 同事试用：从已核验样本找到 PET 和 QC

请一位未参与 adapter 开发、试用单撰写或当批计算核验的同事，从获准入口定位一个
样本的 PET，解释对应 QC 行，并在 WashU 只打开该样本的轨道。原试用单记录了真实批次的
本机资格结果。该批次的正式发布和同事授权仍待数据主人确认，下面的回执留给实际试用者。
[2026-11-19 试用单](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/ffca9c5811a01089709c9b28f0898788b5c22b09/docs/development/hitrac-colleague-pet-qc-trial.md)

## 人和数据前置

先请数据主人提供同源 HelixWeave 地址、课题、获准样本、核验记录和下面任一种入口。
授权须明确覆盖 PET、summary，以及是否允许下载和在 WashU 打开。只有汇总 QC 权限时，
回执写「未获试用授权」并停在这里。数据已核验但缺可读发布版本、缺 PET 或 summary 的
任一登记修订时，写「未发布可试用版本」。两项都缺时分别记下，交回数据主人处理。

| 入口 | 数据主人需要交给同事什么 |
| --- | --- |
| 平台 run | 从项目实验到该 run 的入口、同一发布代的 PET 和 `hitrac_summary`，以及样本核验记录。实验追溯的 `trace_status` 须为 `experiment_snapshot`，workflow ID 为 `hitrac-preprocess`。 |
| 外部登记 | 项目 ID、PET 和 summary 各自的 `rreg_` 与精确 `rrev_`、核验结论及 PET 对应的 summary 行。由获授权的管理员登记并发布匹配的修订给同事。 [登记实现与权限](../architecture/registered-result-implementation-v1.md) |

核验记录须指向这次读取的版本，并注明原生通过或锁定校验器重放通过。处于
`pair_support_missing` 的版本停止试用。收到重新发布后的版本时重新核对结论与身份。
[Hi-TrAC 操作说明](hitrac-preprocess-operations.md) · [科学工作流证据台账](scientific-workflow-evidence-ledger.md)

## 试用动作

### 1. 记下版本，打开获准入口

记下部署版本与试用单的提交。平台 run 记下 run ID、result generation、PET 和
summary 的 artifact ID 及参考修订和身份 SHA-256。实验追溯为 `unresolved` 时，
请数据主人补齐实验关联后再开始。

外部登记请在同一个浏览器先登录给定部署。在该部署同源打开以下 GET 路径，
将花括号替换为获准的 ID。没有登记页面的部署可直接使用这些 URL。
[公开读取与鉴权](../architecture/registered-result-read-contract.md#5-字节读取与权限)

| 操作 | 路径 |
| --- | --- |
| 查看项目登记结果的当前头（可辅助确认 `rreg_`） | `/api/v1/catalog/projects/{project_id}/registered-results` |
| 查看某一结果的历史修订（可辅助定位给定 `rrev_`） | `/api/v1/catalog/projects/{project_id}/registered-results/{result_id}/revisions` |
| 查看 PET 和 summary 各自的精确详情 | `/api/v1/catalog/projects/{project_id}/registered-result-revisions/{result_revision_id}` |
| 下载已获准的精确修订 | `/api/v1/catalog/projects/{project_id}/registered-result-revisions/{result_revision_id}/content` |

在两份详情的 `revision` 中核对 `project_id`、`result_id`、`result_revision_id`、
`origin.kind` 为 `external`，并记下各自的 `bytes.size_bytes`、
`bytes.content_sha256`、方法和参考状态。方法核验沿用操作说明中的 tracPre2 固定版本。
下载后用本机 `sha256sum` 核对每份文件的摘要。按数据主人交付的修订读取，旧修订即使显示
`superseded` 也保留原身份，不切换到当前头。保存到数据主人指定的私有位置。
[tracPre2 固定身份](hitrac-preprocess-operations.md#1-固定身份)

若返回 401，先核对账号和登录状态，撤权或停用时停止。404 `catalog_not_found` 时请
数据主人核对课题和所给修订。409 `registered_result_bytes_unavailable` 时停止并交回
数据主人核对字节。回执记下停止步骤与原因。技术上的读取权限仍须符合数据主人给出的试用范围。

### 2. 只对齐获准样本的 PET 与 QC

一个平台 run 的发布代可能有多份同类型 PET 和一份全批次 summary。按下面三处匹配，
再从 QC 的 **View source** 确认来源。类型选 `hitrac_bedpe_all` 或
`hitrac_bedpe_no_bg`。

1. 数据主人授权的样本。
2. 产物表 **Sample** 列所示的 PET `metadata.sample_id`。
3. `/runs/{run_id}?view=qc` 中该行的 `sample_id`，以及指向同代
   `hitrac_summary` 的 `source_artifact_id`。summary 的 `metadata.scope` 为 `run`。

例如，同代的合成样本 `syn-a` 与 `syn-b` 都有 `hitrac_bedpe_no_bg`，
并共用一个 summary。获准 `syn-a` 时，只勾选它的 PET，只解释它的 QC 行。
若样本或来源对不上，停在第 2 步。行序、文件名和 Yield 均不足以建立对应关系。

对于外部登记，用数据主人提供的核验记录，将 PET 的精确 `rrev_` 对到
summary 的精确 `rrev_` 和其中的一行。同一修订里的其他行仍排除。缺少对应证据时停在第 2 步。
外部登记用 `rrev_` 记录身份，平台 run 用发布代和 artifact ID 记录身份。

### 3. 说明 QC 分母

只解释已对齐的那一行。平台 QC 的 `metric_key` 与原列对应如下。
[预处理契约第 3 节](hitrac-preprocess-contract.md#3-pet输出和-qc-单位)

| 原列 | `metric_key` | 计数或分母 |
| --- | --- | --- |
| `total raw sequences` | `raw_pairs` | 原始配对数 R |
| `after linker removing sequences` | `trimmed_pairs` | 裁剪后仍成对的配对数 L |
| `mapping ratio` | `mapping_ratio` | Bowtie2 overall alignment rate 百分数除以 100 |
| `total mapped PETs (mapq>=N)` | `all_pets` | all PET 行数 T；列标题的 N 是当次 MAPQ |
| `total mapped PETs redundancy` | `all_redundancy` | 1−U/T，U 是 all 按 QC 键的独特 PET 数 |
| `total mapped PETs intra-chromosomal ratio` | `all_cis_ratio` | C/U，C 是 all 的独特 cis PET 数 |
| `total mapped PETs close / middle / distal ratio` | `all_close_ratio`、`all_middle_ratio`、`all_distal_ratio` | K/C、M/C、D/C |
| `unique noBg PETs` | `no_bg_pets` | noBg PET 行数 N |
| `Yield` | `yield` | N/R，分母用原始配对数 |
| `unique noBg … intra-chromosomal ratio` | `no_bg_cis_ratio` | Cn/V，分母是去背景集合按 QC 键的独特 PET 数 V |
| `unique noBg … close / middle / distal ratio` | `no_bg_close_ratio`、`no_bg_middle_ratio`、`no_bg_distal_ratio` | Kn/Cn、Mn/Cn、Dn/Cn，分母是该集合的 cis PET 数 |

例如，合成基线中 8 对原始 reads 产生 5 条 noBg PET，Yield 为 5/8。QC 的
close 使用整数中点距离 ≤1000，分母是对应集合的 cis 数。去背景会丢弃两端均无 linker
且浮点中点距离 <1000 的 cis 行，以及两端均无 linker 的 trans 行。
核对 summary 标题里的 MAPQ 与当次运行或登记方法
匹配。MAPQ 10 和 threads 2 是软件默认。遇到空 PET 或缺必要 cis 分母的版本，
按政策 A 记下并停在本步。 [预处理契约](hitrac-preprocess-contract.md#3-pet输出和-qc-单位)

### 4. 在 WashU 中只打开所选轨道

- **平台 run。** 从 **Artifacts → View tracks in genome browser** 打开。
  初始为空选，只勾选第 2 步对齐的 PET。若提示尚无索引，只对这一份点 **Prepare**。
  遇到 `generation_changed`，刷新并重新核对发布代和样本后重选。平台转换每份
  最多接受 2,000,000 条源记录，遇到 `source_too_large` 记下原因。资格批次的
  完整 PET 在原审计中超出该转换上限。
- **外部登记。** `/content` 提供整文件下载。WashU 的平台轨道会话使用 run 与
  artifact 身份。如果数据主人还授权了一份可追溯到该 PET `rrev_` 的预索引
  `.longrange.gz` 与配套 `.tbi`，先核对两份文件的身份、摘要和参考组装，再从
  首页 **打开本地轨道 → 添加本地轨道** 只选择这一对文件。原始 BEDPE 只用于定位
  与核验，需交付已索引的长程互作轨道才能走本地入口。缺文件、索引或可证实的组装时停在本步。

在数据主人给定的获准窗口确认确有互作锚点绘制，再移除轨道并确认回到空选。
记录实际查看器构建与轨道类型。PET 显示为 `longrange`，两端锚点是同一对 PET，
分数 1 是显示标志。画面有区域绘制上限，完整 PET 计数以产物与 QC 为准。
若失败或只有空画面，记「已定位 PET，轨道未打开，试用未完成」及具体原因。
[WashU 选轨与本地轨道契约](washu-browser-read-contract.md)

### 5. 留下脱敏记录

详细身份留在数据主人指定的受权位置。工单只写匹配结果、状态和失败原因。
样本显示名、研究坐标、读名、文件内容、本机路径和凭据均留在获准的操作环境。

| 项目 | 同事填写 |
| --- | --- |
| 试用人、日期、部署及试用单版本 |  |
| 发布版本和试用授权是否齐全 |  |
| PET 与 summary 来源及样本是否一致，核验是原生还是重放 |  |
| QC 列名、分子、分母和单位核对结果 |  |
| WashU 构建、是否仅打开所选轨道、观察到的结果 |  |
| 完成或停在哪一步及原因 |  |
