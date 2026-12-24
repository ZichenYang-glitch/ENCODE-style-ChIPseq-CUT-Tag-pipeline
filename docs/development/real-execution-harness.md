# Scientific qualification

Run native and candidate workflows on the same inputs, reference identities, container locks and declared parameters. Record each command, tool version, normalized output digest and measured tolerance. The G2 comparison uses the [Pack contract](../architecture/workflow-pack-and-hook-v1-spec.md).

## Comparison checkout

All three paths in the table below and the Python setup immediately after it
are relative to a separate checkout of the combined HelixWeave repository at
`e55b46a1e9ca00ff3d11acee748e642f2829b5e7`. Keep that checkout and its
environment separate from the current platform. The frozen scientific
baseline remains `560565346103b3e5702e54c7b612080955e08a85`.

The standalone `encode-style-workflows` repository owns the current native
ENCODE tests and its own development instructions. For new cross-repository
checks, record both commits and explicitly select the native checkout as
described in the [ENCODE Pack guide](../../packs/encode-chipseq/README.md).
The Bulk RNA-seq and Hi-TrAC Packs belong to HelixWeave.

| Workflow | Native evidence and acceptance |
| --- | --- |
| ENCODE | Run the real-tool tests in `test/real_execution` using the locked runner and rule environments. Check DAG routing, per-sample QC and IDR outputs. |
| Hi-TrAC | Use the [PET and QC contract](hitrac-preprocess-contract.md), isolated qualification entry point and tiny inputs in `test/hitrac_qualification`. Check pair counts, deduplication, physical columns and zero-PET policy. |
| Bulk RNA-seq | Prepare the tiny fixture and pinned offline nf-core/rnaseq 3.26.0 runtime. Exercise STAR+Salmon and rapid quant separately with `test/bulk_rnaseq_real_execution`. Compare gene IDs, sample columns, quantitative values and MultiQC sources. |

The Python checkout launcher uses a checkout-specific environment built from `workflow/envs/ci-fast.lock`. Install the checkout editable into that environment with `python -m pip install --no-deps --no-build-isolation -e .`. The default pytest markers select deterministic tests. Request `-m real_execution`, `-m platform_real_execution` or `-m bulk_rnaseq_real_execution` explicitly for the corresponding prepared runtime.

## Pre-registered native parity criteria

### 设计与边界（执行前预注册契约）

所有输入文件、参考注释、参数、对比指标算法与通过阈值必须在运行前通过版本化 parity manifest 固定，**严禁根据运行结果事后放宽容差**。双路径（HelixWeave CLI 臂 vs. 原生上游 CLI 臂）必须使用**完全一致**的输入 FASTQ、参考基因组/GTF/Blacklist、样本表、科学参数、容器/Conda lock 身份与 CPU/内存资源上限。

1. **ChIP-seq（Snakemake 路径）**：
   - **固定数据集与对齐输入**：ENCODE `ENCSR000DRZ`（GM12878 CTCF 双生物学重复）+ 对照 `ENCSR000DRV`（运行前在 parity manifest 中锁定具体 FASTQ accession/校验和、GRCh38 主基因组与 ENCODE blacklist、开启 `replicate_analysis=true`、`chipseq_idr=true` 及 `macs3` 窄峰参数）。
   - **对照对象**：HelixWeave CLI（`validate` + `run --wait`）vs. 原生 `snakemake` 直接执行相同 `workflow/Snakefile` 与配置。
   - **比对目标、算法与预注册阈值**：
     - **比对阶段**：逐样本峰（`macs3_peak`）、pooled 峰与 IDR 终峰（`idr_conservative` / `idr_optimal`）；
     - **Jaccard 与双向 overlap 算法**：对主染色体规范排序合并重叠区间（`bedtools merge`）后计算 exact-bp **merged-bp Jaccard** 与双向覆盖率 `overlap(A->B)`、`overlap(B->A)`；
     - **空峰集合处理**：parity manifest 预期非空的样本/阶段若任意一臂峰数为 `0`，直接判定失败（禁止 `0/0` 静默通过；单臂空峰 Jaccard 记为 `0.0` 并失败）；
     - **硬阈值**：merged-bp Jaccard `>= 0.999` 且双向 bp overlap `>= 0.999`；FRiP 分子（`reads_in_peaks`）与分母（`total_reads`，**严格保持 `scripts/calc_frip.py` L24–108 基于 `samtools view -c` 与 `bedtools intersect -u -abam ... | samtools view -c` 的 read-record 口径**）相对误差 `<= 1e-6`（确定性比对预期为 `0`）；mapped reads 整数差异 `= 0`；MultiQC 核心指标相对误差 `<= 1e-4`。
2. **Bulk RNA-seq（Nextflow 路径）**：
   - **固定数据集与对齐输入**：（a）`nf-core/rnaseq 3.26.0`（commit `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`）官方 `test` profile；（b）公开 `GSE52778` 轻量 2 样本子集 **`SRR1039508` 与 `SRR1039509`**（两臂共用锁定 GRCh38 FASTA/GTF 注释、默认 `star_salmon` 路由参数及完全相同的容器/资源配置）。
   - **资源限额可配置化**：将 `src/encode_pipeline/adapters/bulk_rnaseq/execution.py`（L78–80）当前写死的 `LOCAL_RESOURCE_LIMIT_CPUS = 4`、`LOCAL_RESOURCE_LIMIT_MEMORY = "24.GB"`、`LOCAL_RESOURCE_LIMIT_TIME = "2.h"` 改为可通过部署配置覆写（保持合理默认值），并要求两臂在同次对照中采用完全一致的 CPU/内存/时限配置。
   - **比对目标、矩阵匹配与预注册阈值**：
     - **目标矩阵与匹配规则**：比对默认 STAR+Salmon 产出的基因级定量矩阵（如 `salmon.merged.gene_counts.tsv`），按完整 `gene_id`（保留原始 ID/版本号并按字典序排序）与样本列（`SRR1039508`、`SRR1039509` 等）严格对齐；
     - **缺失行与异常值规则**：两臂基因集合对称差必须为 `0`（零缺失行、零多出样本列），任何 `NaN`/`Inf` 直接判定失败；
     - **硬阈值**：逐基因定量计数相对误差 `<= 1e-4`（接近零的低计数浮点值允许绝对误差 `<= 1e-2`；整数计数矩阵差异 `= 0`）；MultiQC 核心指标（比对率、重复率、链特异性比例）相对误差 `<= 1e-4`。
   - **硬性禁令**：**禁止用 `rapid_quant` 模式验收外推默认 STAR+Salmon 路径**；默认 STAR+Salmon 路径与可选轻量定量路径必须独立跑通并各自报告证据。
3. **跨机器等价摘要口径**：
   - 核对 `src/encode_pipeline/platform/result_generations.py`（L21、L64–84、L99–120）：当前系统仅对 `<= 16 MiB` 的有界 QC 源文本使用 `bounded-content-sha256-v1`，而大型产物路径可能使用基于底层文件描述符元数据的 `build_artifact_path_identity`（`descriptor-relative-path-sha256-v1`）。
   - 因此，**跨机器等价验证禁止直接比对 `result_generations` 的 `artifact_revision` 字符串**，必须由等价对比脚本对科学输出文件额外计算规范化内容摘要（去除时间戳、运行路径等非确定性头注释后计算 SHA-256 或按上述预注册数值容差比对）。

### 验收

- 两条路径均产出机器可读 JSON/Markdown 等价对照报告，显式记录两臂参数、软件/容器版本、规范化内容摘要、所有科学指标实测值与预注册阈值、以及平台封装运行开销；
- **失败退出契约**：任意一臂运行失败、预期产物缺失、空峰异常、基因行集合不匹配或任意指标超出预注册阈值时，等价对比脚本必须**断言失败并以非零退出码退出**（不得仅输出报告却返回退出码 `0`）。


Historical SCI-7 accessions, input records, reference digests, measured results and outstanding confirmations are pinned in the [batch summary](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/sci7-public-data/sci7-batch-summary.md) and [evidence ledger](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/scientific-workflow-evidence-ledger.md).
