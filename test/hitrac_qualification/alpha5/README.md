# Hi-TrAC alpha.5 两个公开文库切片的独立复算

**新旧版 BEDPE、计数与衍生值均不得用于定量或下游分析。** IRENE-538 只核对指定输入和方法的实现及本机交付。保留[原版使用限制和追溯办法](../../../packs/hitrac-preprocess/site/SITE.md#定量未通过)。未验完整文库、跨机复现、绝对准确性或新旧版科学等价。

## 样本、锁与结果

[原样例 K562](https://www.ncbi.nlm.nih.gov/sra/SRX11457793) 为 GSM5454703，CTCF shRNA1 KD rep1。[另一文库 GM12878](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRR15150413&result=read_run&fields=experiment_accession,run_accession,experiment_title,read_count) 为 GSM5454687，linker50bp。二者均来自 PRJNA746963，都是 2 × 50 bp。取 ENA 文件顺序的前缀，有位置偏倚，不能当作随机抽样或重复。

| 样本 ID（含引号内空格） | token | Run | 实测对数 / 全库 | 去接头后 | BAM 单端组 | all / QC 独特 | noBg / QC 独特 | Yield |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `"A B"` | s000001 | SRR15150429 | 100,000 / 144,967,652 | 91,394 | 23,751 | 49,938 / 44,828 | 22,878 / 22,878 | 0.22878 |
| `"A B "` | s000002 | SRR15150413 | 125,000 / 49,372,381 | 113,655 | 29,912 | 69,162 / 63,911 | 19,957 / 19,957 | 0.159656 |

- 在执行前固定[判据](criteria.txt)、[输入](inputs.txt)和[参考](reference.tsv)。每端摘要取解压后原始 FASTQ 文本，K562 前 3,000 对另与 IRENE-514 双端摘要核对。未取全库，不能声称已验证 ENA 全文件 MD5。
- 使用 IRENE-533 换版套件、c222dc9f Linux 宿主与 IRENE-534 长期环境。核对 124 个包、30 件源码、10 个入口和 GRCh38 七件摘要。未重建索引。两次执行共用修正脚本和相同输入，另用 Python 标准库与 samtools 复算。复算未重作独立比对。
- 对 291,863 条过滤后 BAM 记录逐端核对序列、质量、方向、读端角色、CIGAR 参考跨度。119,100 组同名完整配对与 all 逐条双向相符，53,663 个单端组均未进入 all。按 [§7](../../../docs/architecture/workflow-pack-and-hook-v1-spec.md) 核对 noBg 原六坐标首行，分别排除 1,502 和 1,373 条已入选的重复记录。另按包含链方向的规范化端点复算 QC，距离先取整数中点。两集合的去重定义不可互换。
- 逐项核对[原始 15 列](../../../docs/development/hitrac-preprocess-contract.md)及空索引表头。比对率从 Bowtie2 日志百分数读出，用未比对端数和两倍裁剪后对数复查舍入。Yield 分母是原始对数。两臂按 token 对齐后原表值和四件 BEDPE 解压摘要完全相同。独立复算整数须相等，浮点绝对误差至多 `1e-15`。
- 共享 `hitrac_summary` 保留全部 30 个值，宿主只投影每样本 `all_pets` 和 `no_bg_pets` 两项。重启前后原代五件下载均和各自原件相同。缺少 `cloops2_ixy`、`called_loop_anchors` 和 `balanced_contact_matrix`，loop 交接仍为 `blocked`。不得用 BEDPE 代替这些产物。

## 实测风险

固定脚本的 9 bp 搜索跳过末尾恰剩 9 bp 的位置。两库分别有 1,682 和 1,713 个端仅在这里匹配种子。两端均按现行规则记作无 linker、且进入 all 后因短距 cis 或 trans 被排除的记录中，分别有 59 条（27 / 32）和 341 条（20 / 321）涉及该边界。仅凭短种子无法确认真实 linker。改变截断可能改变比对及去重，**不能将这 400 条直接补回**。保留既定方法，若另议调整应在新运行前确定独立依据与判据。

GM12878 的 noBg 中 trans 占 13,960 / 19,957，K562 为 4,646 / 22,878。输入设计与采样前缀不同，不能据此判断细胞系差异或设质控阈值。K562 有 3 条恰为 1,000 bp 的 cis，其中 1 条无 linker。999.5 bp 只由合成边界用例覆盖。

## 隔离复验

1. 核实 [ENA 记录](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA746963&result=read_run&fields=run_accession,scientific_name,experiment_title,read_count,base_count,fastq_bytes,fastq_ftp,fastq_md5)。只在授权工作目录取上述两个 Run 的 `_1` 和 `_2` gzip 前缀。每端从首字节解压，分别按表中对数读取完整四行记录，检查逐对 ID、读端、SEQ/QUAL 长度并核对 `inputs.txt` 第五列。完整记录另压为有效 gzip，勿把截断的下载直接交给工具。两套输入复制相同字节，原生臂用 token，站点用带空格的 ID，后缀均为 `_R1.fastq.gz` 和 `_R2.fastq.gz`。
2. 按 [SITE.md](../../../packs/hitrac-preprocess/site/SITE.md) 用独立站和只读参考。核对实际环境清单 SHA-256 为 `29de125445e2c33eef951c3ca97ef6940304b58263b38b372c7cedd77a8000fd`，使用套件的修正脚本。原生臂仅在尚无结果的独立目录执行下方首行命令，`index` 为 GRCh38 的六件短索引前缀。站点臂扫描、确认、预览并在相同参数下新跑，分开执行。本次使用委派 cgroup v2、四核上限、12 GiB 上限。核对重启前后同代下载、QC 与离线校验。
3. `direct` 和 `attempt` 分别指向两臂包含 `reads/`、`output/` 的目录，`generation` 为这次的封存代。已有两臂结果时跳过首行。先用运行时交接提供的可信摘要验代，随后从仓库根运行下列核对。将核准环境的 bin 置于 PATH 首位，使用 Python 3.11，禁用优化。专测仅用于这两份固定切片，按样本建立内存索引，不宜直接用于整库。

```sh
(cd "$direct" && python -I -B "$entry" -fqd reads -o output -ref "$index" -n 1 -p 2 -mapq 10)
"$helixweave" bundle verify "$generation" --manifest-sha256 "$manifest" --json
checks=test/hitrac_qualification/alpha5
python -B "$checks/audit.py" "$direct" "$attempt" "$generation"
python -B "$checks/replay.py" "$attempt" "$entry"
```

`audit.py` 还逐字节比对站点原件和封存代，核对样本、来源及 loop 缺件。`replay.py` 仅操作临时副本。汇总整行换序通过，单换 token、缺行、重复行、借用 Yield、缺 noBg、借用 noBg、等行数跨样本借一行和重复一行均由专测拒绝。该测试不代表生产宿主能识别所有此类错误。另调用指定入口的 noBg 函数核实 999.5 / 1,000 bp、短距和 trans 的 linker 条件及首行规则，不改变生产入口。
