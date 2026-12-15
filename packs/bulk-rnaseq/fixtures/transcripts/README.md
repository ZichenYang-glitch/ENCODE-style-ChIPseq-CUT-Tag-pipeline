# 转录本矩阵合成用例

Bulk `1.0.0-alpha.4` 在五张基因矩阵之外，逐表核对同一批样本的转录本计数、TPM 和有效长度。三表均通过本地合成回执复验。真实站点保持只读，`ready=false`。

## 读表依据

nf-core/rnaseq 3.26.0 的 [合并前缀](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/subworkflows/nf-core/quant_tximport_summarizedexperiment/nextflow.config#L6-L8)和 [发布目录](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/conf/modules/quantify_bam_salmon.config#L15-L25)确定 `star_salmon/salmon.merged.`。本包固定 `aligner=star_salmon`、`skip_quantification_merge=false`。[写表脚本](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/templates/tximport.r#L39-L60)取[转录本注释的前两列](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/templates/tximport.r#L108-L113) `tx`、`gene_id`。样本从第三列开始，按本表的执行名查回已确认样本，保留原始转录本 ID。

[输出规则](../../workflow.yaml)复用 `TXIMETA_TXIMPORT`、逐样本 `salmon_quant_transcript` 和已有比对证据。[表格式](../../dictionary.json)按[上游的三种输出](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/templates/tximport.r#L215-L224)分别声明单位，均为 `scaling=none`。按 `tx` 对各样本 `quant.sf` 的 `Name` 核对数值。第二列为注释，未逐行验证其基因对应关系。源码只能说明文件从何而来，实际任务归属还需同次执行的证据。

## 逐表预期

以下合成表刻意使用不同的列序和样本集合，以便查出套用其他表成员的错误。上游脚本从同一对象写出三表，这些差异只用于测试。

| 合成表 | 逐样本字段和单位 | 有列的样本，按表头顺序 | 有比对证据的缺列 | 待核实 |
| --- | --- | --- | --- | --- |
| [transcript_counts](../golden/salmon_transcript_counts.tsv) | `NumReads`，estimated_count | C、A、E、D | B | 无 |
| [transcript_tpm](../golden/salmon_transcript_tpm.tsv) | `TPM`，tpm | D、B、C、E、A | 无 | 无 |
| [transcript_lengths](../golden/salmon_transcript_lengths.tsv) | `EffectiveLength`，bp | E、C、B、D | A | 无 |
| [仅重排计数列](cases/reordered-counts.tsv) | `NumReads`，estimated_count | D、E、C、A | B | 无 |
| [只删计数表的 C 列](cases/missing-at-threshold.tsv) | `NumReads`，estimated_count | A、E、D | B | C，阻止发布 |

- 比对率低于 7.5% 的样本，有列就计入 `published`。缺列时以 [star_mapping](../golden/star_mapping.tsv) 和逐样本计数共同判定。计数表缺 B，[star_counts.s000002](../golden/star_counts.s000002.tsv) 为 2/40。长度表缺 A，[star_counts.s000001](../golden/star_counts.s000001.tsv) 为 1/40。两表的 `excluded_mapping` 各自只列缺失的样本。
- 两份变体各自替换计数表，其他表不变。[C 的 3/40](../golden/star_counts.s000003.tsv) 恰好等于阈值，缺列时必须在封存前得到 `unknown=["C"]`。不能用另一张表里 C 的列补齐。
- [A 的合成定量表](../golden/salmon_quant_transcript.s000001.tsv) 中 T1 的估计计数为 1.25，有效长度为 90 bp，物理长度为 100 bp。这个用例的 TPM 和有效长度在各样本之间相同，可检出数值改动，无法凭相同数值识别互换。仅交换表头的反例使用计数表。基因层的两张缩放表仍未独立核算缩放值。

## 离线复验

从仓库根目录执行[完整检查](../../README.md#本地复验)，应得到六项通过。其发布用例按[清单](../publication.json)核对同次合成执行的 31 件原件。三张矩阵均来自同一 `TXIMETA_TXIMPORT` 任务。[采集夹具](capture.nf)只拼接合成标记，复验时无需重跑。

再运行以下测试，检查八张表的样本归属、执行名和单位。测试分别将两个计数表变体送入封存前的读表步骤，还会逐表尝试改写首列、转录本 ID 和样本名。声明为 `tx` 时，改成 `tx_id` 必须拒绝。

```sh
CGO_ENABLED=0 go test -count=1 -v -run '^TestBulkRNASeqMatrixMembership$' ./cmd/helixweave
```

## 站点还需核对的来源

- 合并时[上游传入 `all_samples`](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/subworkflows/nf-core/quant_tximport_summarizedexperiment/main.nf#L47-L55)，[进程标签取自 `meta.id`](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/tximeta/tximport/main.nf#L1-L2)。当前合成计划的 run 级标签为 `-`。需按真实 trace 核准进程全名和标签。
- [上游映射脚本](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/modules/nf-core/custom/tx2gene/templates/tx2gene.py#L165-L175)会追加额外注释，[默认值](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/nextflow.config#L18-L19)为 `gene_name`。包内的 [tx2gene 合成锚点](../golden/tx2gene.tsv)只有两列，读表器也严格按两列校验。此差异独立于矩阵首列，仍需按站点实物核验。
