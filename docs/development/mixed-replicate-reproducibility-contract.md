# 同项目混合生物重复数（2 vs 3 生物重复）可重复性路由设计规格

- **文档地位**：开发手册设计规格（记录项目组已拍板的运行政策、按固定提交可复现的严格基线与混合模式实现观察，以及早期草案历史记录）
- **关联工单**：IRENE-51（初始设计草案与项目组裁决）、IRENE-89（PR `#273` 严格准入与按组一致性收口）、IRENE-92 / IRENE-96 / IRENE-97 / IRENE-98（PR `#276` 混合模式实现与复审）、IRENE-103（本规格收口对齐）
- **固定提交观察与交付追踪（实时合入状态以对应 PR 页面为准；合入主干本身不验证生产部署）**：

| 基线 / 交付物 | 固定提交 SHA / 编号 | 提交观察 / 交付追踪 | 范围摘要 |
| --- | --- | --- | --- |
| **严格模式基线提交** | `0cd66375d7525abdfaca0a977c80462c59bbc04e` | **可复现的严格基线提交（含 `#273`、`#258`）** | 在该提交上，工作流执行严格模式（`SCIENTIFIC_POLICY_REVISION = 7`，`ANALYSIS_MARKER_SCHEMA_VERSION = 3`），`defaults.REPRODUCIBILITY_TOP_KEYS` 为 `{"enabled", "consensus", "idr"}`，不包含 `reproducibility.mixed_replicate_policy`；主干包含该提交仅描述仓库代码状态，不单独验证生产部署。 |
| **PR `#273`（IRENE-89）** | [#273](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/273) · merge `929b5b963fa845af2c687e475c7feb16a63afa24`（reviewed head `85d92583a664a3e8a7a69d01b386070fc47223ce`） | **已合入 `main`（包含于 `0cd66375`）** | 统一 CLI、Snakemake、Platform Adapter 与 Manifest 四条入口的 5 开关 IDR 严格校验；修复 `workflow/rules/targets.smk:925` 与 `src/encode_pipeline/manifest/make.py:1564-1625` 按实验组排除 MACS3 IDR 的 consensus final 过滤（保留 PE CUT&Tag 独立 SEACR 最终 BED）；落地 `test/workflow/test_mixed_replicate_fixtures.py`（严格模式回归与测试进程内合成按组回退夹具）。 |
| **PR `#258`（IRENE-22）** | [#258](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/258) · merge `2e70a89dbb6aee73c79f9d76ab38870782700f53` | **已合入 `main`（包含于 `0cd66375`）** | 修正 `src/encode_pipeline/config/reproducibility.py:249-251` 宽峰实验性 IDR 告警措辞，明确合格宽峰实验组由 IDR 提供 `final/` 主结果。 |
| **项目组政策决策（IRENE-51）** | IRENE-51 评论 `01a21701-e1b3-7eeb-9447-8d592bbab880`（2026-11-26）及 PR `#273` / `#276` 正文 | **政策已拍板（取代外部 PI 签核）** | 维护者明确本科学策略由 HelixWeave 项目组决策，确立旧 rev-7 `strict` 身份兼容 + 显式新目录 `per_group_fallback`（限定合格 MACS3 窄峰 2/3 重复 + `min_replicates` 2 或 3 + 独立 SEACR 准入校验）。 |
| **混合模式实现（PR `#276` / IRENE-92）** | [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276) · `6fd7336127b35c78a72b3896a73fb8fd1f0f28de`（分支 `agent/tibo/f921d7ba194d`；前期科学复审基线 `79b9f2fe7035c6b9bad80a9a3708fc50653e9718`） | **可复现的混合模式实现观察（实时合入状态见 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）** | 在 `0cd66375` 之上实现项目组已拍板的 `per_group_fallback`、窄峰 3 重复 consensus 提升、具名 IDR/consensus 目标守卫、`resolved_reproducibility_by_experiment`、WashU 分值语义区分及 authoring schema 暴露；实时合入状态以 PR 页面为准，合入主干本身不验证生产部署。 |
| **历史设计草案（PR `#262` 初版）** | [6c246463](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6c24646325c7bd67b4c6dd2f45b11bcc321cfd17/docs/development/mixed-replicate-reproducibility-contract.md)（基线 `52973b6020e1bd6c9b44e08fdf1ae8b526a43666`） | **仅作历史记录** | 保留早期“待外部 PI 拍板”选项矩阵（`PI-1`–`PI-9`）、未采纳的 `revision-8` 失效方案（`PI-9B` / `I-04`）及跨版本双阶段原型脚本。 |

- **既有用户文档边界**：在严格基线提交 `0cd66375` 上，`docs/reproducibility-policy.md`、`docs/idr-contract.md`、`docs/output-contract.md`、`docs/configuration.md` 与 `KNOWN_ISSUES.md` 仅描述严格政策；面向用户的混合模式示例与产物清单更新落在实现提交 `6fd73361`（实时合入状态见 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）。本文件遵循 [开发 SOP](development-workflow.md) 作为开发手册专题规格维护。

---

## 1. 背景、问题与严格基线提交（`0cd66375`）观察

### 1.1 问题定义

真实表观基因组项目（尤其是多条件、多时间点或多基因型对照的 ChIP-seq、ATAC-seq、CUT&Tag 项目）常在同一份 `samples.tsv` 中出现**不同实验组生物重复数不一致**的情况：例如同一 `(assay, peak_mode)` 下，实验组 `GRP2` 有 2 个独立生物重复（`biological_replicate = 1, 2`），而实验组 `GRP3` 有 3 个独立生物重复（`biological_replicate = 1, 2, 3`）。技术重复先在各自生物重复内合并；对照样本不计入生物重复支持票数。

### 1.2 严格基线提交 `0cd66375` 的已核对行为（含已合入 PR `#273`）

在严格基线提交 `0cd66375d7525abdfaca0a977c80462c59bbc04e` 上，代码执行**严格模式（strict）**，且 PR `#273`（merge `929b5b963fa845af2c687e475c7feb16a63afa24`）已把四条公开入口的严格校验与按组最终峰过滤完全对齐：

1. **四条公开入口共享同一套 5 开关 IDR 配置与准入规则**：
   - 共享辅助位于 `src/encode_pipeline/config/reproducibility.py:17-82`（`idr_sample_flags_from_validated`、`resolve_idr_sample_flags`、`validate_idr_config`），统一由配置校验（`src/encode_pipeline/config/validator.py:381`）、公开 CLI（`src/encode_pipeline/cli/_validator.py:39-51`）、Snakemake DAG 入口（`workflow/Snakefile:92-153`）、平台适配器（`src/encode_pipeline/adapters/encode.py:1238-1257`）与清单生成器（`src/encode_pipeline/manifest/make.py:1759,1781-1789`）调用。
   - 对全部 5 个 MACS3 IDR 开关（`chipseq_idr` / 别名 `reproducibility.idr.chipseq_narrow`、`reproducibility.idr.atac_narrow`、`reproducibility.idr.cuttag_narrow`、`reproducibility.idr.chipseq_broad_experimental`、`reproducibility.idr.cuttag_broad_experimental`），`src/encode_pipeline/samples/replicates.py:89-272` 强制要求每个匹配 `(assay, peak_mode)` 的 treatment 实验组**恰好有 2 个独立生物重复**；同模式混合 2/3 重复在 CLI、Snakemake、Adapter 与 `build_manifest_rows()` 全部拒绝并指明 3 重复实验组（内联表单 `sanitize_errors=True` 仍按脱敏边界返回 `"Sample sheet is invalid."`，见 `src/encode_pipeline/adapters/encode.py:212,1354`）。
   - `reproducibility.mixed_replicate_policy` 在 `0cd66375` 上尚非合法键（`src/encode_pipeline/config/defaults.py:82` 为 `{"enabled", "consensus", "idr"}`；`reproducibility.enabled: true` 时传入该键报未知键错误，`enabled: false` 时 `reproducibility.py:139-140` 早退返回 `{"enabled": False}`）。
2. **严格基线 `0cd66375` 已允许的场景（不依赖混合模式）**：
   - 纯 2 重复开启对应 IDR 开关；
   - 混合 2/3 重复关闭对应 IDR 开关且开启 consensus（所有组均走 consensus；`chipseq/narrow` 与 `atac/narrow` 仅产出 `06_reproducibility/consensus/`，无 `final/`）；
   - **跨 `(assay, peak_mode)` 混合 2/3**（例如 2 重复 `chipseq/narrow` + 3 重复 `chipseq/broad`，仅开 `chipseq_idr`）：在 `0cd66375` 上四条入口与 DAG 均通过。
3. **PR `#273` 已在 `0cd66375` 中修复的历史缺陷**：
   - **已修 — `workflow/rules/targets.smk:925`**：`_consensus_targets()` 已改用 `experiment=final_exps`，按实验组排除 MACS3 IDR 组，避免同组 MACS3 同时展开冲突的 IDR 与 consensus `final/`；
   - **已修 — `src/encode_pipeline/manifest/make.py:1564-1625`**：`_build_reproducibility_rows()` 已改为按 `chipseq_broad_idr_set` / `cuttag_narrow_idr_set` / `cuttag_broad_idr_set` 逐实验组差集过滤 MACS3 `*_consensus_final_peak`，同时保留 PE CUT&Tag 独立的 `cuttag_seacr_consensus_final_peak`；
   - **已修 — `src/encode_pipeline/manifest/make.py:1759,1781-1789`**：`build_manifest_rows()` 不再遗漏 4 个 `reproducibility_idr_*` 开关，也对原始配置/运行记录执行与公开验证器一致的别名、前置开关、显式 null 与未知键校验；
   - **已修（PR `#258` @ `2e70a89d`） — `src/encode_pipeline/config/reproducibility.py:249-251`**：宽峰实验性 IDR 告警已与 DAG 实际主结果对齐。
4. **严格基线 `0cd66375` 不包含、由混合模式实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）补齐的能力边界**：
   - `reproducibility.mixed_replicate_policy` 配置面与显式 `per_group_fallback` 路由；
   - 混合模式下 3 重复 `chipseq/narrow`、`atac/narrow` 的 `06_reproducibility/final/` 提升（`chipseq_macs3_narrow_consensus_final_peak`、`atac_macs3_narrow_consensus_final_peak`）；
   - `per_group_fallback` 下 `min_replicates`（2 或 3）与各必需 consensus 分支（含 PE CUT&Tag 独立 SEACR）的准入前交叉校验（在严格基线 `0cd66375` 上，`reproducibility.py:157-174` 仍仅校验 `min_replicates >= 2`，2 重复配 `min_replicates: 3` 会在运行期 `scripts/compute_consensus.py` 失败）；
   - 混合模式下的具名 IDR / consensus 目标守卫、`effective_config.json` 中的 `resolved_reproducibility_by_experiment`、WashU 按方法区分分值语义及 authoring schema 暴露。

---

## 2. 端到端源码边界与按 Caller 契约

```mermaid
flowchart LR
    A["1. 准入校验<br/>config/reproducibility.py + config/validator.py<br/>samples/loader.py + samples/replicates.py<br/>samples/admission.py + adapters/encode.py"] --> B["2. 元数据分组与 DAG 目标<br/>workflow/Snakefile + rules/metadata.smk<br/>rules/targets.smk + rules/idr.smk<br/>rules/idr_reproducibility.smk + rules/consensus.smk"]
    B --> C["3. 清单生成与产物契约<br/>rules/report.smk -> scripts/make_manifest.py<br/>manifest/make.py<br/>artifacts/artifact-inventory.yaml<br/>docs/output-contract.md"]
    C --> D["4. 结果消费者<br/>adapters/encode.py extract_artifacts<br/>services/artifact_extraction.py -> SQLite<br/>adapters/encode_qc.py QC 索引<br/>adapters/encode_tracks.py 轨道描述"]
```

### 2.1 分层代码清单（核对严格基线 `0cd66375`）

| 层次 | 关键源码位置（基线 `0cd66375`） | 现行职责与混合模式衔接点 |
| --- | --- | --- |
| **1a. 配置与 IDR 开关归一化** | `src/encode_pipeline/config/defaults.py:80-94`、`src/encode_pipeline/config/reproducibility.py:17-270`、`src/encode_pipeline/config/validator.py:254-385` | `validate_idr_config()` 统一校验 `chipseq_idr` 与 `reproducibility.idr.chipseq_narrow` 别名及全部 5 个 IDR 开关的 `replicate_analysis=true` 前置条件；`reproducibility.enabled: false` 在 `reproducibility.py:139-140` 早退返回 `{"enabled": False}`。混合模式实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）在早退前先校验 `mixed_replicate_policy`，并仅在 `per_group_fallback` 时写入归一化字典。 |
| **1b. 样本、重复与对照校验** | `src/encode_pipeline/samples/loader.py:18-127`、`src/encode_pipeline/samples/replicates.py:89-272`、`src/encode_pipeline/samples/admission.py:490-557` | `replicates.py` 校验同组字段一致、`(biological_replicate, technical_replicate)` 唯一、组内对照“全有或全无”及同实验对照归属（注意 `replicates.py:115` 在 `len(rows) < 2` 时跳过组内与跨实验检查，而平台 `reference_mode=strict` 在 `admission.py:318-557` 对单行与多行均校验）；`use_control=true` 时拒绝外部 `control_bam`（`admission.py:490-497`）。 |
| **1c. 平台适配器与 Authoring** | `src/encode_pipeline/adapters/encode.py:206-236,681-755,1185-1360`、`src/encode_pipeline/adapters/encode_authoring.py:20,228-243` | 共享 `idr_sample_flags_from_validated()`；文件模式透出原始错误，内联模式（`sanitize_errors=True`）脱敏为 `"Sample sheet is invalid."`。在基线 `0cd66375` 上 `encode_authoring.py`（`SCHEMA_VERSION` 见第 20 行）仅暴露 `replicate_analysis` 与 `chipseq_idr`；混合模式实现提交 `6fd73361` 扩展暴露 `reproducibility` 子块并保留历史字符串整数阈值兼容。 |
| **2. 元数据分组与 DAG 规则** | `workflow/Snakefile:92-153,229-456,505`、`workflow/rules/metadata.smk:83-443`、`workflow/rules/replicates.smk:29-87`、`workflow/rules/targets.smk:870-956`、`workflow/rules/idr.smk`、`workflow/rules/idr_reproducibility.smk`、`workflow/rules/idr_paths.smk:50-155`、`workflow/rules/consensus.smk:25-164,369-635` | `replicates.smk` 先合并技术重复生成 `biorep<N>.final.bam` 与 `biorep<N>.control.final.bam`；`metadata.smk:150-172` 按 `len(bioreps) == 2` 构建 IDR 实验组，`CONSENSUS_EXPERIMENTS`（`metadata.smk:403-418`）收录 `>= 2` 重复的 MACS3 组，`SEACR_CONSENSUS_EXPERIMENTS`（`metadata.smk:430-442`）独立收录 PE CUT&Tag `>= 2` 重复组。`targets.smk:925` 已按 `final_exps` 过滤。 |
| **3. 清单与产物目录** | `workflow/rules/report.smk:231-248`、`scripts/make_manifest.py`、`src/encode_pipeline/manifest/make.py:1139-1650,1741-1830`、`src/encode_pipeline/artifacts/artifact-inventory.yaml`、`docs/architecture/artifact-inventory.yaml`、`docs/output-contract.md` | `result_manifest.tsv` 固定 10 列（`sample_id, experiment_id, assay, target, genome, output_type, method, path, status, qc_flag`）；`make.py:1759` 复用 `resolve_idr_sample_flags()`，`make.py:1564-1625` 按实验组差集过滤 MACS3 consensus final 并保留 SEACR final。`test/docs/test_output_contract.py` 与 `test/workflow/test_artifact_catalog_compatibility.py` 强制三份契约 1:1 同步。 |
| **4. 产物提取、QC、WashU 与运行身份** | `src/encode_pipeline/services/artifact_extraction.py`、`src/encode_pipeline/adapters/encode_qc.py:36-41`、`src/encode_pipeline/adapters/encode_tracks.py`、`workflow/rules/analysis.smk:42-60`、`src/encode_pipeline/config/scientific_policy.py:25-32` | `extract_artifacts()` 查 `artifact-inventory.yaml` 落库 SQLite；IDR/consensus 汇总不进入 `RunQcMetric` 或 MultiQC；`workflow/Snakefile:505` 解析期执行 `_check_analysis_outdir_identity()` 校验 `.helixweave/analysis_identity.json`（rev 7, schema 3）与 `.helixweave/effective_config.json`，`rule analysis_identity_marker` 把两份载荷作为 `params` 纳入 Snakemake 变更判定。 |

### 2.2 Assay / 峰模式 / Caller / 重复与对照契约核对

| Assay | `peak_mode` | Caller | Layout | IDR 开关与现行地位 | 混合模式 `per_group_fallback` 适用性（已定政策，见 `6fd73361` / [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)） | 最终峰命名空间与按 Caller 边界 |
| --- | --- | --- | --- | --- | --- | --- |
| `chipseq` | `narrow` | MACS3 | PE / SE | `chipseq_idr`（或别名 `reproducibility.idr.chipseq_narrow`）；生产支持 | **适用（2 重复→IDR，3 重复→consensus）** | 2 重复独占 `06_idr/final/{conservative,optimal}.narrowPeak` + 8 列 `reproducibility_summary.tsv`；混合模式 3 重复提升至 `06_reproducibility/final/<exp>.chipseq.macs3.narrow.replicate_validated.consensus.narrowPeak`（严格纯 consensus 仍仅留 `consensus/`）。 |
| `atac` | `narrow` | MACS3 | PE / SE | `reproducibility.idr.atac_narrow`；生产支持 opt-in | **适用（2 重复→IDR，3 重复→consensus）** | 2 重复走 `06_reproducibility/final/<exp>.atac.macs3.narrow.replicate_validated.idr.narrowPeak`（仅 `true_peaks`）+ 15 列汇总；混合模式 3 重复提升至 `06_reproducibility/final/<exp>.atac.macs3.narrow.replicate_validated.consensus.narrowPeak`（严格纯 consensus 仍仅留 `consensus/`）。 |
| `cuttag` | `narrow` | MACS3 | PE / SE | `reproducibility.idr.cuttag_narrow`；受支持 opt-in | **适用（2 重复→IDR，3 重复→consensus）** | MACS3 内按组互斥：2 重复走 `final/...macs3.narrow.replicate_validated.idr.narrowPeak`，3 重复走 `final/...macs3.narrow.replicate_validated.consensus.narrowPeak`；不影响同组独立 SEACR 最终 BED。 |
| `chipseq` | `broad` | MACS3 | PE / SE | `reproducibility.idr.chipseq_broad_experimental`；实验性 opt-in | **不纳入首版混合路由（维持严格 `n == 2` 规则）** | 开启实验性宽峰 IDR 时维持严格 2 重复；关闭时走 consensus 并提升 `final/...broadPeak`。 |
| `cuttag` | `broad` | MACS3 | PE / SE | `reproducibility.idr.cuttag_broad_experimental`；实验性 opt-in | **不纳入首版混合路由（维持严格 `n == 2` 规则）** | 同上；不影响同组独立 SEACR 最终 BED。 |
| `cuttag` | `narrow` / `broad` | SEACR | 仅 PE | **不支持 IDR** | **独立 caller 分支（consensus-only，必须满足 `min_replicates`）** | 启用重复分析、consensus 和 `cuttag.seacr.enabled` 时，合格实验组另行发布 `06_reproducibility/final/<exp>.cuttag.seacr.<mode>.replicate_validated.consensus.bed`。文件名中的 `<mode>` 来自 `cuttag.seacr.mode`（`stringent` 或 `relaxed`）。 |
| `atac` / `mnase` | `broad` / `nucleosome` | — | — | 不适用（`atac/broad` 样本校验拒绝；`mnase` 无峰调用/IDR/consensus） | 不适用 | — |

重复与对照不变量（已核对源码，混合模式保持不变）：
- **技术重复与编号**：`replicates.smk:29-57` 先按 `(experiment, role, biological_replicate)` 合并技术重复，再按去重后的 `biological_replicate` 集合计数；允许非连续正整数编号（如 `[1, 3]`），拒绝重复 `(bio, tech)` 组合。
- **对照契约**：`use_control` 默认 `false`（IDR 不强制要求对照）；`control_mode` 固定 `"matched"`；`use_control=true` 时仅接受 FASTQ `control_sample` 并拒绝外部 `control_bam`；同实验组内须全有或全无对照，允许同组多个生物重复共享同一 `control_sample`。per-biorep IDR MACS3、self-pseudorep MACS3 与 per-biorep consensus MACS3 实际传入 `biorep<N>.control.final.bam`，pooled-pseudorep MACS3 传入 `<exp>.pooled.control.final.bam`（`idr_paths.smk:54` 与 `consensus.smk:87` 中仍残留“pooled control”旧注释）。
- **Blacklist 计数口径**：`blacklist_mode: analysis` 下最终 IDR 与 consensus 峰均执行峰级 blacklist 过滤；IDR 汇总表中 `Nt/Np/N1/N2` 计于 blacklist 过滤之前的既有口径不变。

---

## 3. 项目组已定运行政策（规范目标与实现提交 `6fd73361` 观察）

> **版本与观察边界**：本节记录 **HelixWeave 项目组已拍板的运行政策**（依据 IRENE-51 2026-11-26 决策评论 `01a21701`、PR `#273` 正文与 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276) 固定提交 `6fd7336127b35c78a72b3896a73fb8fd1f0f28de`）。严格基线提交 `0cd66375` 执行 §1.2 的严格模式；混合模式实现提交 `6fd73361` 实现本节契约，实时合入状态见 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)。合入 `main` 仅记录源码归属，不构成生产部署验证。

### 3.1 显式新目录 `per_group_fallback` 与配置示例

要启用混合 2/3 重复路由，必须在一个**全新的输出目录（`outdir`）**中显式配置 `reproducibility.mixed_replicate_policy: per_group_fallback`：

```yaml
outdir: results_mixed
replicate_analysis: true
chipseq_idr: true # ATAC 或 CUT&Tag 改用 reproducibility.idr.atac_narrow / cuttag_narrow
reproducibility:
  enabled: true
  mixed_replicate_policy: per_group_fallback
  consensus:
    enabled: true
    min_replicates: 2 # 首版允许 2（默认，至少 2/3）或 3（严格 3/3）
```

### 3.2 已定契约条款（逐项规范）

1. **配置前置条件**：
   - `reproducibility.mixed_replicate_policy` 仅接受 `"strict"`（默认）或 `"per_group_fallback"`；非法值直接拒绝（`rc=1`）。
   - 禁用 reproducibility 时，验证器先检查策略值，并在早退之前拒绝显式的 `per_group_fallback`。启用混合模式时，有效配置须满足以下条件。
     - `replicate_analysis: true`；
     - `reproducibility.enabled: true`；
     - `reproducibility.consensus.enabled: true`；
     - 至少启用一个受支持的 **MACS3 窄峰 IDR 开关**（`chipseq_idr` / `reproducibility.idr.chipseq_narrow`、`reproducibility.idr.atac_narrow` 或 `reproducibility.idr.cuttag_narrow`）；
     - `reproducibility.consensus.min_replicates` 归一化后为整数 **`2`** 或 **`3`**（也接受整数字符串，如 `"2"`）。
   - 省略该键或显式设为 `strict` 时，维持既有严格模式行为（包括 `reproducibility.enabled: false` 忽略休眠子键、纯 2 重复 `chipseq_idr: true` 配 `consensus.enabled: false` 返回 `rc=0`）。

2. **实验组资格与按组 MACS3 路由（限定合格 MACS3 窄峰 2 与 3 生物重复）**：
   - 每个匹配已开启窄峰 MACS3 IDR 开关的 treatment 实验组，在合并技术重复后必须恰好有 **2 或 3** 个独立生物重复（`n == 1` 或 `n >= 4` 均在准入阶段拒绝，`rc=1`）。
   - 项目中**至少必须有 1 个**此类合格实验组恰好有 **2 个生物重复**（纯 3 重复开启 IDR 即使在 `per_group_fallback` 下仍拒绝，防止静默退化）。
   - 实验性宽峰 IDR（`reproducibility.idr.chipseq_broad_experimental`、`reproducibility.idr.cuttag_broad_experimental`）**不适用** `per_group_fallback`，继续执行严格 `n == 2` 规则。
   - 路由结果按组与按 caller 确定：

| 实验组生物重复数 | MACS3 最终峰归属 | 可选辅助 MACS3 consensus 行为 |
| --- | --- | --- |
| **2 个独立生物重复**（合格窄峰 IDR） | 沿用既有 IDR 最终峰：`chipseq/narrow` 保留该组 `06_idr/final/{conservative,optimal}.narrowPeak` 与 `06_idr/final/reproducibility_summary.tsv`；`atac/narrow` 与 `cuttag/narrow` 保留该组 `06_reproducibility/final/<exp>.<assay>.macs3.narrow.replicate_validated.idr.narrowPeak` 与 15 列汇总。不生成该组 MACS3 `consensus_final_peak`。 | `min_replicates: 2` 时产出辅助 `06_reproducibility/consensus/*`；`min_replicates: 3` 时**跳过**该组可选 MACS3 辅助 consensus，并在 `effective_config.json` 对应条目写入 `auxiliary_consensus_skipped: "insufficient_biological_replicates"`。 |
| **3 个独立生物重复**（合格窄峰回退） | 全部 3 份生物重复参与 MACS3 consensus，互惠重叠连通分量按独立生物重复计数（对照与技术重复不计票）：默认 `min_replicates: 2` 保留至少 2/3 支持（`score` 为 `667` 或 `1000`），显式 `min_replicates: 3` 仅保留 3/3 支持（`score` 为 `1000`）。最终峰提升发布至该组 `06_reproducibility/final/<exp>.<assay>.macs3.narrow.replicate_validated.consensus.narrowPeak`（`chipseq_macs3_narrow_consensus_final_peak`、`atac_macs3_narrow_consensus_final_peak`、`cuttag_macs3_narrow_consensus_final_peak`）。 | `consensus.summary.tsv` 记录 `final_method="consensus"` 与最终路径；历史严格/缺键纯 consensus 的 `chipseq/narrow`、`atac/narrow` 仍不提升至 `final/`。 |

3. **独立 SEACR 与必需 consensus 分支的准入校验（已采纳原草案 5B）**：
   - 双端 CUT&Tag 开启 `cuttag.seacr.enabled: true` 时，SEACR 为独立 caller 分支，2 重复组与 3 重复组均独立产出 `06_reproducibility/final/<exp>.cuttag.seacr.<mode>.replicate_validated.consensus.bed`（`cuttag_seacr_consensus_final_peak`），与同组 MACS3 最终峰（IDR 或 consensus）合法并存。
   - **所有主/必需 consensus 分支必须满足 `n_bioreps >= min_replicates`，否则准入即拒绝（`rc=1`）**：若在 `per_group_fallback` + `min_replicates: 3` 下存在 2 重复 PE CUT&Tag 组且启用了 SEACR（或其他须执行 MACS3 consensus 的二重复组达不到门槛），准入立即拒绝并指出实验组与 caller，严禁静默跳过或降级用户要求的最终峰。

4. **具名目标（Named Target）构图守卫（自 PR `#276` 提交 `79b9f2fe` 引入并保留于 `6fd73361`）**：
   - 混合模式下直接按文件名请求窄峰 IDR 目标（含中间文件，如 `idr_true_replicates`、`idr_self_pseudoreps`、`idr_pooled_pseudoreps` 及对应 ATAC/CUT&Tag 窄峰规则）时，若实验组不符合对应 assay 的 2 重复 IDR 资格（例如对 3 重复组或错配 assay 请求 IDR），在 Snakemake 构图期即失败且零文件写出。
   - 直接请求 `06_reproducibility/final/` 下的 MACS3 consensus 最终峰或被跳过的辅助 MACS3 consensus 目标时，同样遵循与 `rule all` 一致的发布与资格守卫。

5. **清单、有效配置记录、告警与 WashU 展示**：
   - `result_manifest.tsv` 维持 10 列契约不变，按 `experiment_id`、`output_type`、`path` 区分每组、caller 与最终方法；`artifact-inventory.yaml` 与 `docs/output-contract.md` 在混合模式实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）中增量注册 `chipseq_macs3_narrow_consensus_final_peak` 与 `atac_macs3_narrow_consensus_final_peak`。
   - `effective_config.json` **仅在显式 `per_group_fallback` 运行中**写入 `resolved_reproducibility_by_experiment`（每组记录 `caller: "macs3"`、`route`、`n_bioreps`，及跳过辅助 consensus 时的 `auxiliary_consensus_skipped`），并在续跑时校验记录与当前实验组路由一致。
   - CLI 输出 `WARNING:`（`mixed_replicate_notice`），Platform Adapter 发出 `ENCODE_MIXED_REPLICATE_METHODS` warning issue（内联 `sanitize_errors=True` 时脱敏，不泄露宿主机路径）。
   - WashU 目录 `describe_browser_artifact()`（实现提交 `6fd73361` 更新[基线轨道目录](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6fd7336127b35c78a72b3896a73fb8fd1f0f28de/src/encode_pipeline/adapters/browser/catalog.py)）显式区分 `"IDR peaks"`（`score_meaning="idr_scaled_score"`）与 `"Consensus peaks"`（`score_meaning="consensus_biorep_support"`）。组间差异结合分析必须另行定义共同基因组区间并在每个生物重复上计数后比较，不可把 IDR 排序分值与 consensus 重复支持分值当作同口径横比。

### 3.3 旧 `strict` 身份与 rev-7 零重写兼容契约（已采纳原草案 9A）

下表比较样本与其他有效配置相同的运行。项目组采纳原草案 9A，保持 `SCIENTIFIC_POLICY_REVISION = 7`（`ANALYSIS_MARKER_SCHEMA_VERSION = 3`），并执行**哈希一致 + 记录零重写双重不变式**（因为 `workflow/rules/analysis.smk:42-60` 把 `params.marker_json` 与 `params.config_json` 纳入 Snakemake 参数比对，仅保持哈希一致而改写 `effective_config.json` 载荷仍会触发 `params changed / update pending`）：

| 配置写法 | 归一化 `VALIDATED_CONFIG["reproducibility"]` 与 `effective_config.json` 载荷 | 对历史 rev-7 严格目录（如基线 `52973b60`）行为 | 对新建 `per_group_fallback` 目录行为 |
| --- | --- | --- | --- |
| **缺键**（未写 `mixed_replicate_policy`） | 不含 `mixed_replicate_policy` 键；不写入 `resolved_reproducibility_by_experiment` → 身份哈希 = `H_strict`，两份记录载荷与历史 rev-7 字节一致 | **无重写复用（`rc=0`）**：`-n --summary` 对 `analysis_identity.json` 与 `effective_config.json` 均报 `status=ok` / `plan=no update`，运行 metadata 目标前后逐字节相等 | **拒绝复用（`rc=1`）**：报 `different analysis identity`，不触碰既有字节 |
| **显式 `mixed_replicate_policy: strict`** | 归一化时省略默认 `"strict"`（与缺键等价）；不写入 `resolved_reproducibility_by_experiment` → 哈希与载荷均等于缺键 | **双向无重写复用（`rc=0`）**：显式 `strict` 读历史 rev-7 目录、缺键读显式 `strict` 目录均满足 `ok / no update` 且逐字节不变 | **拒绝复用（`rc=1`）**：同上 |
| **显式 `mixed_replicate_policy: per_group_fallback`** | 保留 `"mixed_replicate_policy": "per_group_fallback"` → 身份哈希 = `H_mixed != H_strict`；在 `effective_config.json` 写入 `resolved_reproducibility_by_experiment` | **拒绝复用（`rc=1`）**：要求使用新 `outdir`，报 `different analysis identity`，不触碰旧目录字节 | **同配置与同路由续跑（`rc=0`）**；若 `resolved_reproducibility_by_experiment` 变化或篡改则拒绝复用（`rc=1`） |

---

## 4. 行为矩阵对照（严格基线提交 `0cd66375` vs 混合模式实现提交 `6fd73361`）

| 场景类别 | 输入条件 | 严格基线提交 `0cd66375`（含 `#273`） | 混合模式实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)） | 产物、来源与兼容性说明 |
| --- | --- | --- | --- | --- |
| **纯 2 重复（IDR 开，consensus 关）** | `chipseq/narrow` 2 重复 + `chipseq_idr: true` + `reproducibility.enabled: false` 或 `consensus.enabled: false` | 缺键 `rc=0`；显式 `strict` 在 `enabled: true` 时因未知键 `rc=1`，在 `enabled: false` 时被早退忽略 `rc=0` | **缺键与显式 `strict` 均 `rc=0`**（复算为历史 rev-7 `H_strict`，零重写复用）；**显式 `per_group_fallback` 统一 `rc=1`**（前置条件不满足，含 `enabled: false`） | 100% 保持历史严格目录兼容；杜绝 `enabled: false` 静默忽略 `per_group_fallback`。 |
| **纯 2 重复（IDR + consensus 均开）** | `chipseq/narrow`、`atac/narrow` 或 `cuttag/narrow` 2 重复（PE CUT&Tag 可同开 SEACR） | 缺键 `rc=0`；PE CUT&Tag 同时产出 MACS3 IDR 最终峰与 SEACR consensus 最终 BED（`D-00` / `M-00` 已由 `#273` 锁定） | 缺键/`strict` `rc=0`（复用 `H_strict`）；`per_group_fallback` + `min_replicates=2` `rc=0`（新目录 `H_mixed`）；`per_group_fallback` + `min_replicates=3` 无 SEACR 时 `rc=0`（跳过辅助 MACS3 consensus），开 SEACR 时 **`rc=1`** | 保留按 caller 区分的 PE CUT&Tag SEACR 最终 BED；无 SEACR 冲突时允许纯 2 重复在 `per_group_fallback` 下仅发 IDR。 |
| **纯 2 / 纯 3 重复（IDR 关 + consensus 开）** | 无 IDR 开关，仅开 `reproducibility.enabled: true` + `consensus.enabled: true` | 缺键 `rc=0`；broad、`cuttag/narrow`、SEACR 提升至 `final/`，`chipseq/narrow` 与 `atac/narrow` 仅在 `consensus/` | 缺键/`strict` **完全不变**（`chipseq/narrow` 与 `atac/narrow` 仍不提升 `final/`，零破坏 rev-7）；显式 `per_group_fallback` 因缺少已开启的窄峰 IDR 开关返回 **`rc=1`** | 保护既有纯 consensus 窄峰运行的目录与清单不变。 |
| **纯 3 重复（IDR 开）** | 仅 3 重复组（0 个 2 重复组）且开启窄峰 IDR | 四条公开入口均 `rc=1` | 缺键/`strict` 与 `per_group_fallback` **均 `rc=1`**（`per_group_fallback` 要求至少 1 个 2 重复合格窄峰 IDR 组） | 防止用户开启 IDR 却全部静默退化为 consensus。 |
| **混合 2/3（同模式窄峰 MACS3）** | `GRP2`（2 重复）+ `GRP3`（3 重复），同为 `chipseq/narrow`、`atac/narrow` 或 `cuttag/narrow`，开对应窄峰 IDR + consensus（PE CUT&Tag 可选 SEACR） | 四条公开入口均 **`rc=1`**（拒绝 `GRP3`） | - 缺键/`strict`：**`rc=1`**；<br>- `per_group_fallback`（`min_replicates=2`）：**`rc=0`**，`GRP2` 发 IDR 最终峰 + 辅助 MACS3 consensus，`GRP3` 发 3 重复 MACS3 consensus（≥2/3）并提升至 `06_reproducibility/final/`；PE CUT&Tag 开 SEACR 时两组均保留独立 SEACR 最终 BED；<br>- `per_group_fallback`（`min_replicates=3`）：无 SEACR 时 **`rc=0`**（`GRP2` 发 IDR 并跳过辅助 MACS3 consensus，`GRP3` 严格 3/3）；开 SEACR 时 **`rc=1`**（`GRP2` SEACR 不足 3）。 | 10 列 manifest 保持不变；`effective_config.json` 记录 `resolved_reproducibility_by_experiment`；WashU 区分 IDR 与 consensus 分值语义。 |
| **混合 2/3（跨模式）** | 如 2 重复 `chipseq/narrow` + 3 重复 `chipseq/broad`，开 `chipseq_idr` + consensus | **`rc=0`**（已通过并有回归测试） | 缺键/`strict` 保持 **`rc=0`**（若在 `per_group_fallback` + `min_replicates=3` 下另有非 IDR 的 2 重复 consensus 组则拒绝 `rc=1`） | 100% 向后兼容。 |
| **实验性宽峰混合 2/3 或 `n == 1` / `n >= 4`** | 2+3 `chipseq/broad` 或 `cuttag/broad`（开对应 `*_broad_experimental`），或合格窄峰组中出现 1 重复 / 4+ 重复 | 四条公开入口均 **`rc=1`** | 缺键/`strict` 与 `per_group_fallback` **均 `rc=1`**（首版混合路由不扩展至实验性宽峰或 ≥4 重复，且拒绝单重复） | 宽峰混合与 ≥4 重复留待独立裁决。 |
| **混合 2/3 + 对照 / 非法配置** | 合法 FASTQ 匹配对照；反向：启用 `use_control` 时的部分对照、跨实验对照或外部 `control_bam`、`replicate_analysis: false` + IDR、`atac/broad`、重复 `(bio, tech)` | 非法项均 `rc=1`；合法对照在同模式混合 2/3 开 IDR 时因严格规则 `rc=1` | 合法 FASTQ 对照在 `per_group_fallback` 下 `rc=0`（per-biorep `biorep<N>.control.final.bam`，pooled-pr `<exp>.pooled.control.final.bam`）；所有非法组合维持 fail-closed `rc=1` | 对照不计入 consensus 重复支持数；保持 FASTQ-only 对照契约。 |

---

## 5. 保持独立的科学决策与非目标边界

以下科学问题**明确不属于本规格裁决范围**，保持独立追踪与单独决策：

1. **ChIP-seq IDR `optimal` 峰的定义**：当前 `06_idr/final/optimal.narrowPeak` 由 pooled pseudoreplicates 阈值化输出复制（`docs/idr-contract.md`）；是否变更 `optimal` 定义属独立决策。
2. **单端（SE）fragment CPM 的 200 bp 回退长度**：单端比对延伸回退 200 bp（`docs/assay-policy.md`）属独立信号标准化决策。
3. **全局 strict-reference 政策（`reference_mode=strict`）**：是否将严格参考绑定推广为全局强制准入属独立参考政策决策。
4. **向 ≥4 个生物重复推广混合路由，以及实验性宽峰 IDR（`chipseq_broad_experimental`、`cuttag_broad_experimental`）的混合路由**：首版混合政策明确限定于合格 MACS3 窄峰的 2 与 3 生物重复，这两项扩展均留待单独裁决。
5. **非目标与证据口径**：
   - 不实现 3+ 重复两两 IDR（pairwise IDR）或自动挑选重复子集；
   - 不内置 DiffBind / DESeq2 组间差异峰规则或跨组峰合并；
   - 不做 SQLite schema 迁移、不改动 OpenAPI 破坏性契约、不改 `result_manifest.tsv` 10 列格式；
   - 不改变既有科学默认值（`use_control=false`、`duplicate_analysis=auto`、`tool_parameters.bowtie2.max_insert=auto`、`blacklist_mode=analysis`、`idr.threshold=0.05`、`idr.rank=p.value`、`reproducibility.consensus.min_replicates=2`、`reproducibility.consensus.reciprocal_overlap=0.5`，以及混合模式实现提交 `6fd73361` 中的默认 `reproducibility.mixed_replicate_policy=strict`）；
   - 按 `docs/development/scientific-workflow-evidence-ledger.md` 的三条口径，PR `#273` 与 PR `#276` 中的合成输入验证证明的是**软件契约行为**，不构成真实实验室样本的灵敏度/假阳性率或生物学结论。

---

## 6. 早期草案历史记录（未采纳 / 已取代选项，仅作历史溯源）

初始设计草案冻结于提交 [6c24646325c7bd67b4c6dd2f45b11bcc321cfd17](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6c24646325c7bd67b4c6dd2f45b11bcc321cfd17/docs/development/mixed-replicate-reproducibility-contract.md)（基线 `52973b6020e1bd6c9b44e08fdf1ae8b526a43666`）。以下条目的结论已明确区分，**未采纳分支仅保留作历史记录，不得再作为现行实现或验收依据**：

| 原草案编号（`6c246463`） | 已采纳决定（现行规范） | 仅作历史记录的未采纳 / 已取代方案 |
| --- | --- | --- |
| **治理流程（待外部 PI 签核）** | 维护者授权由 **HelixWeave 项目组**决策（IRENE-51 评论 `01a21701`，2026-11-26）。 | 原“待外部 PI 签核单”状态表述（已取代）。 |
| **PI-1（opt-in vs 改默认）** | **1A**：新增显式 opt-in `mixed_replicate_policy`（默认 `strict`），`per_group_fallback` 前置校验不依赖样本重复数。 | **1B**（直接修改默认行为让 3 重复自动回退 consensus）— 未采纳。 |
| **PI-2（窄峰 consensus `final/` 提升）** | **2A1**：仅提升 `per_group_fallback` 下路由至 consensus 的 3 重复 `chipseq/narrow` 与 `atac/narrow` 组；严格纯 consensus 不变。 | **2A2**（全局提升所有 narrow consensus 并联动升 rev 8）、**2B**（混合模式也不提升 `final/`）— 均未采纳。 |
| **PI-3（`06_idr/final/` 命名空间）** | **3A**：2 重复 `chipseq/narrow` 保持 `06_idr/final/` 不变；实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）同步清理 `docs/reproducibility-policy.md` 中未实现的 `../06_idr/final/conservative.narrowPeak` 表述。 | **3B**（迁移 `chipseq/narrow` 脱离 `06_idr/final/`）— 未采纳。 |
| **PI-4（覆盖开关范围）** | **仅覆盖 3 个 MACS3 窄峰 IDR 开关**（`chipseq_idr`/`idr.chipseq_narrow`、`idr.atac_narrow`、`idr.cuttag_narrow`）；PR `#273` 已在全模式下修好按组过滤。 | **4B**（首版即把 `chipseq_broad_experimental`、`cuttag_broad_experimental` 纳入 `per_group_fallback`）— 未采纳，留待独立裁决。 |
| **PI-5（`min_replicates=3` 与 SEACR）** | **5B（混合模式 `min_replicates` 限定 `2 \| 3`）**：`3` 时跳过 2 重复组辅助 MACS3 consensus 并记入 `effective_config.json`，但独立 SEACR 与任何必需 consensus 门槛不足仍 fail-closed `rc=1`。 | **5A**（无 SEACR 冲突时也一刀切拒绝 `min_replicates=3`）、**5C**（静默截断 `min(min_replicates, n_bioreps)`）— 均未采纳。 |
| **PI-6（对照策略）** | **6A**：维持既有 FASTQ-only、`use_control` 默认 `false` 契约。 | **6B**（强制所有 ChIP-seq IDR / 混合运行开启 `use_control: true`）— 未采纳。 |
| **PI-7（可比性与元数据记录）** | 三项全采并受 9A 作用域约束：`resolved_reproducibility_by_experiment` 仅写入 `per_group_fallback` 运行；CLI/Adapter 告警；WashU 区分分值语义。 | 全量无条件写入严格模式 `effective_config.json`（会迫使升 rev 8）— 未采纳。 |
| **PI-8（`n == 1` 与 `n >= 4`）** | 首版合格窄峰组**严格限定 `n in {2, 3}`**（`n == 1` 与 `n >= 4` 均拒绝 `rc=1`）。 | 跳过 `n == 1`，以及原草案在首版直接放行 `n >= 4` 走 consensus — 均未采纳（`n >= 4` 留待独立裁决）。 |
| **PI-9（运行身份 rev 7 vs rev 8）** | **9A**：保持 `SCIENTIFIC_POLICY_REVISION = 7`，执行 §3.3 双重不变式（缺键与显式 `strict` 零重写复用历史 rev-7 目录，`per_group_fallback` 独立身份双向拒绝复用）。 | **9B**（递增 `SCIENTIFIC_POLICY_REVISION` 至 `8` 使全部 rev-7 旧目录失效）及原 `I-04` / `post-impl-pi9b` 验收路径 — **未采纳，仅作历史记录**。 |
| **原 §6.4 455 行内联双阶段脚本** | 已收敛为仓库正式自动化测试套件（见 §7）。 | 原嵌入文档的 `verify_mixed_replicates.py`（硬编码 `52973b60` `git diff` 断言并包含已弃用的 `post-impl-pi9b`）保留在提交 `6c246463` 历史中，不再作为现行手册执行命令。 |

---

## 7. 可执行验证入口与交付追踪

文档验收与代码回归统一通过仓库规范引导入口 `scripts/checkout_bootstrap.py` 执行（见 `AGENTS.md` 与 [测试分层](harness.md)）。

### 7.1 严格基线提交 `0cd66375` 可复现套件（含已合入 PR `#273`）

```bash
python3 -I -S scripts/checkout_bootstrap.py --repository-root . pytest -q \
  test/docs/ \
  test/workflow/test_artifact_catalog_compatibility.py \
  test/workflow/test_mixed_replicate_fixtures.py \
  test/config/test_reproducibility.py \
  test/manifest/test_make_manifest.py \
  test/test_targets.py
```

在严格基线提交 `0cd66375` 上，`test/workflow/test_mixed_replicate_fixtures.py` 已覆盖：
- `test_strict_policy_pure_two_chipseq_idr_and_non_rewrite_identity`（纯 2 重复 ChIP-seq IDR 与 rev-7 `ok / no update` 零重写复用）；
- `test_strict_policy_mixed_2_3_with_idr_off_routes_both_to_consensus`（关 IDR 混合 2/3）；
- `test_strict_policy_cross_mode_mixed_2_3_passes_end_to_end`（跨模式 2/3）；
- `test_strict_policy_same_mode_mixed_2_3_rejected_consistently`（5 开关同模式混合 2/3 四入口一致拒绝）；
- `test_cuttag_independent_seacr_coexists_with_macs3_idr_d00_m00`（PE CUT&Tag MACS3 IDR 与独立 SEACR 共存）；
- `test_candidate_per_group_routing_dag_manifest_and_readonly_consumers`（测试进程内替身验证按组 DAG、manifest 与只读消费方）。

### 7.2 混合模式实现提交 `6fd73361`（[#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）中的扩展实现与验收套件

在 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276) 的固定提交 `6fd7336127b35c78a72b3896a73fb8fd1f0f28de`（基于 `0cd66375` 同步并沿用 `79b9f2fe7035c6b9bad80a9a3708fc50653e9718` 的科学路由实现；实时合入状态见 [#276](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)）上，已定运行政策的完整软件实现与端到端合成验收分布如下：

- **核心实现模块（固定 SHA `6fd7336127b35c78a72b3896a73fb8fd1f0f28de`）**：
  - 路由与前置校验：[src/encode_pipeline/samples/mixed_replicates.py](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6fd7336127b35c78a72b3896a73fb8fd1f0f28de/src/encode_pipeline/samples/mixed_replicates.py)、`src/encode_pipeline/config/reproducibility.py`、`src/encode_pipeline/config/defaults.py`、`src/encode_pipeline/samples/replicates.py`、`src/encode_pipeline/cli/_validator.py`、`src/encode_pipeline/adapters/encode.py`；
  - DAG、身份与具名目标守卫：`workflow/Snakefile`、`workflow/rules/targets.smk`、`workflow/rules/consensus.smk`、`workflow/rules/idr.smk`、`workflow/rules/idr_reproducibility.smk`、`workflow/schemas/config.schema.yaml`、`workflow/schemas/config.schema.json`；
  - 清单、目录、WashU、Authoring 与用户文档：`src/encode_pipeline/manifest/make.py`、`src/encode_pipeline/artifacts/artifact-inventory.yaml`、`docs/architecture/artifact-inventory.yaml`、`src/encode_pipeline/adapters/encode_tracks.py`、`src/encode_pipeline/adapters/encode_authoring.py`、`docs/reproducibility-policy.md`、`docs/output-contract.md`、`docs/configuration.md`、`docs/development/scientific-workflow-evidence-ledger.md`。
- **扩展验收覆盖（固定 SHA `6fd7336127b35c78a72b3896a73fb8fd1f0f28de`）**：
  - [test/workflow/test_mixed_replicate_fixtures.py](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6fd7336127b35c78a72b3896a73fb8fd1f0f28de/test/workflow/test_mixed_replicate_fixtures.py)：按组发布归属、具名窄峰 IDR 与具名 consensus final 守卫、`min_replicates=3` 下 PE CUT&Tag SEACR 拒绝、同模式续跑与跨 `strict`/`per_group_fallback` 双向身份隔离、纯 3 重复拒绝、拒绝扩展至 `4+` 或实验性宽峰、配置误配拒绝、以及从三份合成窄峰执行 consensus。ChIP 用例在同一次调用中从预置的已过阈值 IDR 峰执行 `chipseq_idr_summary`，逐字节核对两个最终峰文件；
  - [test/manifest/test_mixed_narrow_manifest.py](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6fd7336127b35c78a72b3896a73fb8fd1f0f28de/test/manifest/test_mixed_narrow_manifest.py) 与 [test/adapters/test_browser_peak_scores.py](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/6fd7336127b35c78a72b3896a73fb8fd1f0f28de/test/adapters/test_browser_peak_scores.py)：严格/缺键字节一致清单、按组按 caller 最终峰清单、WashU IDR/consensus 分值语义区分；
  - `test/config/test_reproducibility.py` 与 `frontend/e2e/input-workbench.spec.ts`：显式 `strict` 历史归一化一致、`per_group_fallback` 早退前校验，以及 Workbench 表单对字符串/整数阈值的浏览器验收。
- **IDR 可执行程序的独立验证**。#276 在 `e21194fc0cf8f11a3dfcbf826988cd19ff487cce` 的回放使用锁定的 IDR 2.0.4.2，从合成排序峰实际产生 336 个 conservative 峰和 342 个 optimal 峰，同次运行还生成了三重复 consensus。[回放记录](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/276)
- **跨版本历史基线验证**：PR `#273` 与 PR `#276` 均已在独立检出 `52973b6020e1bd6c9b44e08fdf1ae8b526a43666` 生成的冻结 rev-7 目录上实测 `ok / no update` 逐字节无重写复用，并在 PR `#276` 中实测跨 `strict` 与 `per_group_fallback` 双向拒绝复用及篡改 `resolved_reproducibility_by_experiment` 拒绝复用。
