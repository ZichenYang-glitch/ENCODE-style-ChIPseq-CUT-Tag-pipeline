# Hi-TrAC 预处理 · 本地只读预览

用 `hitrac-preprocess` 查看一对 FASTQ 对应哪些结果，以及如何在同一张汇总表中找到自己的样本。此版可导入目录、检查输入和查阅合成样例。**不能创建运行、恢复任务或发布结果。** 样例里的读段、参考、索引标记和结果仅用于对照文件身份与归属。

## 查看样例

在 Linux 上从仓库根目录运行。使用本机 HelixWeave CLI 和 Python 3 标准库，无需启动服务。输入检查会核对本地夹具解释器 `/usr/bin/python3`。只有源码时，先执行 `CGO_ENABLED=0 go build -trimpath -o ./helixweave ./cmd/helixweave`，把下面的 `helixweave` 换成 `./helixweave`。

```sh
pack=packs/hitrac-preprocess
helixweave pack conformance "$pack" --inputs-only --json &&
helixweave pack compile "$pack" --json | python3 "$pack/fixtures/check_results.py"
```

第一步应看到 `locked-compile` 和 `paired-samples` 通过。第二步按原样本名列出 R1、R2、两份 BEDPE 和 15 项汇总值。`summary_sha256` 标识所读原表，`checked_cells=30` 是夹具核对数。`declared_host_metric_keys=[]` 表示本只读 Pack 未声明自动质控项。交换首列的两个标识后，行数仍然齐全，但与各自 BEDPE 的 PET 数不符，返回 `swapped_tokens=rejected`。真实样本可能具有相同的计数，仍需独立核验 PET 来源。

| 输入样本名（引号内） | 执行标识 | all 文件与 PET 行数 | noBg 文件与 PET 行数 | 在汇总中的数据行 |
| --- | --- | --- | --- | --- |
| `"A B"` | `s000001` | [all · 2](fixtures/golden/s000001/s000001_all.bedpe.gz) | [unique · 1](fixtures/golden/s000001/s000001_unique.bedpe.gz) | 第 2 行 |
| `"A B "` | `s000002` | [all · 4](fixtures/golden/s000002/s000002_all.bedpe.gz) | [unique · 2](fixtures/golden/s000002/s000002_unique.bedpe.gz) | 第 1 行 |

第二个名字末尾有一个空格。对照[输入](fixtures/conformance.json)和[引擎样本表](fixtures/samples.tsv)，按执行标识查[共享汇总](fixtures/golden/tracPre_summary.txt)首列。首列表头为空，后面才是 15 项指标。汇总按倒序放置，两行都引用唯一的运行级来源 `hitrac_summary`。

- `hitrac_bedpe_all` 和 `hitrac_bedpe_no_bg` 每个样本各一份，文件名分别以 `_all.bedpe.gz` 和 `_unique.bedpe.gz` 结尾。每行一个 PET。展示时每个 PET 有两个锚点。展示分数不能用作 MAPQ。
- [逐列对照](fixtures/expected.tsv)给出原表头、单位和样例预期。原始量与去接头后数量按 read pair 计。`mapping_ratio` 来自比对率，`yield` 是 noBg PET 行数除以原始 read pair 数。all 的 QC 去重数与 noBg 文件行数含义不同。距离比例使用各集合的 QC 去重 cis PET 作分母。[计量说明](../../docs/development/hitrac-preprocess-contract.md)

## 从本地目录选择

管理员将本站独立核准的 `pack.lock.json` SHA-256 赋给 `approved` 后预览导入。保留整个目录，站点会原地读取。下例只预览，不写入站点。

```sh
helixweave pack import packs/hitrac-preprocess --config site.json --lock-sha256 "$approved" --json
```

首次添加应返回 `action=add`、`apply=reload`。按[本地站点指南](../../docs/development/local-workflow-site.md)生成和审核候选配置，作为 `ReadOnlyPacks` 加载。关闭 **Ready only**，选 **Hi-TrAC preprocessing → Inspect Pack**。已鉴权的 CLI 可用 `helixweave pack list --json` 核对 `ready=false`、`PACK_READ_ONLY`，用 `helixweave pack schema hitrac-preprocess --json` 看输入与配置。

| 项目 | 约束 |
| --- | --- |
| 每样本一行 | `sample_id` 唯一，保留空格。限 1–255 个 ASCII 字母、数字、点、连字符、下划线或空格，拒绝纯空格、`.`、`..`。多 lane 须预先合并。`fastq_1`、`fastq_2` 分别绑定 R1、R2，两端必填且不可复用。仅接受 `.fastq.gz` 或 `.fq.gz`。夹具使用相对路径。 |
| 显式配置 | `config.mapq` 是单条比对记录的最低 MAPQ，取 0–255 的整数，默认 10。`config.p` 是每样本线程数，取 2–8 的整数，Pack 默认 2，原脚本默认 5。样例分别为 17 和 3，汇总列名含 `mapq>=17`。固定 `n=1`，`options` 为空对象。 |
| 同批参考 | `hitrac-reference-v1` 绑定一个修订。站点提供 `fasta` 文件及 `bowtie2_index` 前缀，含六件同源 `.bt2` 索引。通用前缀检查也接受 `.bt2l`，本入口未批准此格式。 |

## 只读的原因

- [声明](workflow.yaml)锁定 cLoops2 v0.0.5 的 `scripts/tracPre2.py` 文件摘要。此包没有引擎或站点运行环境。通用 custom 驱动按固定程序和入口启动，原脚本需要受控读段目录、输出目录、索引前缀和参数。仅放入脚本无法传递这份计划。仍需获准的入口和依赖、真实参考、逐对读段及 PET 来源核验。`resume_capability: none`。
- [词典](dictionary.json)按原始字节声明 N 个样本的 2N+1 件文件。原表首列没有列名，宿主 TSV 读表器要求非空列名。即使另给索引命名，共享表的样本指标仍需同格式逐样本 TSV 作独立证据，BEDPE 不符合此条件。完整 `pack conformance` 会非零退出并报告 `publication: unverified`。
- 两种 BEDPE 均声明展示轨道。预处理缺少 `cloops2_ixy`、`called_loop_anchors` 和 `balanced_contact_matrix`，`hitrac-cloops2-loop-v1` 保持 `blocked`。没有 loop 或 domain 调用结果。

## 复验宿主能读取的范围

在仓库根目录运行[合成对照](fixtures/probe_qc.py)。它在临时目录生成单独的 `hitrac-qc-fixture`，调用宿主的 `pack compile` 和 `pack conformance`。临时入口只回放合成文件。命令不启动站点，不改原 Pack 或样例。

```sh
python3 -B packs/hitrac-preprocess/fixtures/probe_qc.py helixweave
```

正例保留五件原件，另加一份仅在表头最前面补入 `sample` 的副本和两份逐样本 TSV。逐样本表的 `all_pets` 和 `no_bg_pets` 来自两类 BEDPE 行数，其余 13 列来自[合成预期](fixtures/expected.tsv)。宿主从副本按执行标识取值并逐行核对。

在隔离测试站点，工作台的 `GET /api/v1/runs/{run_id}/qc-metrics?generation_id=…` 读回合成对照的 30 项值，来源均为 `hitrac_summary_view`。`"A B"` 的两项计数为 2、1，`"A B "` 为 4、2。原 Pack 的 `hitrac_summary` 仍只登记原件。

| 对照 | 宿主结果 |
| --- | --- |
| `named`、`reverse` | 整行换序后，两样本的 15 项值各自不变。实测的零保留为 `0`。 |
| `blank`、`tokens`、`borrow` | 首列表头留空、仅交换标识、仅互换 `all_cis_ratio`，分别拒绝。 |
| `missing` | 汇总和独立表同时缺同一必填值，报 `required measurement missing`，整批无结果。 |
| `detached` | 只互换原表的 `all_cis_ratio`，保留旧副本和独立表。宿主仍接受旧值。 |

最后一项说明宿主没有核对副本与原表的对应关系。要以原表为唯一来源，需在读取同一份原始字节时识别空索引表头，按已确认的执行标识核对逐样本独立证据，并在离线验读时执行相同检查。合成预期不能证明真实 PET 来源或科学等价。
