# Hi-TrAC 预处理 · 本地只读预览

**定量未通过。** 本版仅供核对执行、文件归属、下载和展示。原流程可能把同一个 R2 的两个副本计为一个 PET，连带影响两份 BEDPE、计数和衍生指标。请勿用这些结果做定量比较或下游分析。详见[实测与使用限制](site/SITE.md#定量未通过)。

用 `hitrac-preprocess` 查看一对 FASTQ 对应哪些结果，以及如何在同一张汇总表中找到自己的样本。此版可导入目录、检查输入和查阅合成样例。**随包只读目录不能创建运行、恢复任务或发布结果。** 已有修正入口、运行环境和参考的管理员可按[本机站点指南](site/SITE.md)另建可执行副本。 样例里的读段、参考、索引标记和结果仅用于对照文件身份与归属。

## 查看样例

在 Linux 上从仓库根目录运行。使用本机 HelixWeave CLI 和 Python 3 标准库，无需启动服务。只有源码时，先执行 `CGO_ENABLED=0 go build -trimpath -o ./helixweave ./cmd/helixweave`，把下面的 `helixweave` 换成 `./helixweave`。

```sh
pack=packs/hitrac-preprocess
helixweave pack conformance "$pack" --inputs-only --json &&
helixweave pack compile "$pack" --json | python3 "$pack/fixtures/check_results.py"
```

第一步应看到 `locked-compile` 和 `paired-samples` 通过。第二步按原样本名列出 R1、R2、两份 BEDPE 和 15 项汇总值。`summary_sha256` 标识所读原表，`checked_cells=30` 是夹具核对数。宿主只声明 `declared_host_metric_keys` 中的 `all_pets` 和 `no_bg_pets`。只交换首列标识会导致样例计数与各自的 BEDPE 不符，返回 `swapped_tokens=rejected`。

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

首次添加应返回 `action=add`、`apply=reload`。按[本地站点指南](../../docs/development/local-workflow-site.md)生成和审核候选配置，作为 `ReadOnlyPacks` 加载。关闭 **Ready only**，找到 **Hi-TrAC · Pairing corrected · Not for quantitative use**。已鉴权的 CLI 可用 `helixweave pack list --json` 核对 `ready=false`、`PACK_READ_ONLY`，用 `helixweave pack schema hitrac-preprocess --json` 看输入与配置。

| 项目 | 约束 |
| --- | --- |
| 每样本一行 | `sample_id` 唯一，保留空格。限 1–255 个 ASCII 字母、数字、点、连字符、下划线或空格，拒绝纯空格、`.`、`..`。多 lane 须预先合并。`fastq_1`、`fastq_2` 分别绑定 R1、R2，两端必填且不可复用。仅接受 `.fastq.gz` 或 `.fq.gz`。夹具使用相对路径。 |
| 显式配置 | `config.mapq` 是单条比对记录的最低 MAPQ，取 0–255 的整数，默认 10。`config.p` 是每样本线程数，取 2–8 的整数，Pack 默认 2，原脚本默认 5。样例分别为 17 和 3，汇总列名含 `mapq>=17`。固定 `n=1`，`options` 为空对象。 |
| 同批参考 | `hitrac-reference-v1` 绑定一个修订。站点提供 `fasta` 文件及 `bowtie2_index` 前缀，含六件同源 `.bt2` 索引。通用前缀检查也接受 `.bt2l`，本入口未批准此格式。 |

## 只读预览与独立站点

已有获准入口和配套环境的管理员可按[本机站点指南](site/SITE.md)用已有 FASTA 和 Bowtie2 索引前缀或现成参考声明准备独立执行副本，预览计划并启动。以下限制针对随包只读目录。

- [声明](workflow.yaml)锁定 cLoops2 v0.0.5 加 IRENE-529 的 `scripts/tracPre2.py` 文件摘要。此包没有引擎或站点运行环境。通用 custom 驱动按固定程序和入口启动，独立站点用启动器把计划交给修正脚本。仍需获准的入口和依赖、真实参考、逐对读段及 PET 来源核验。`resume_capability: none`。
- 去掉 `--inputs-only` 可做三项完整检查。合成输出由 [独立示例](fixtures/emit_example.py) 生成，记录在 `fixtures/recording/synthetic-pets-17/`。两份样本的四个 BEDPE 和一份汇总通过计划、逐件摘要、原件及两种传输的提取与 QC 校验。回放不执行上游脚本，不代表实测真实生物学结果。预处理缺少 `cloops2_ixy`、`called_loop_anchors` 和 `balanced_contact_matrix`，`hitrac-cloops2-loop-v1` 保持 `blocked`。

## 复验宿主能读取的范围

[词典](dictionary.json)声明 N 个样本的 2N+1 件原件。宿主读取 `tracPre_summary.txt` 的 16 个字段，只允许首列表头为空。第一列以执行标识匹配已确认样本。其余列名、顺序以及表头中的有效 `mapq` 值须精确匹配。宿主从汇总取两项计数，分别核对同次尝试、同一样本的 all 和 noBg 文件中通过十列校验的记录数，重复行计入。离线核验从同代原件复算。

其余 13 列均未接入独立核验，不发布。原始配对数、产出率、冗余率及 cis 和距离比例有可供复核的输入或 BEDPE 原件。`trimmed_pairs` 和 `mapping_ratio` 所需的裁剪结果与比对日志尚未登记。不能用 PET 计数推算比对率。

在仓库根目录运行[合成对照](fixtures/probe_qc.py)。临时入口 `hitrac-qc-fixture` 只回放合成文件。脚本检查其编译出的结果契约与原包相同，再调用宿主 `pack conformance`，不启动站点或改原件。

```sh
python3 -B packs/hitrac-preprocess/fixtures/probe_qc.py helixweave
```

隔离站点的 `GET /api/v1/runs/{run_id}/qc-metrics?generation_id=…` 从合成对照读回 4 项值，唯一来源为 `hitrac_summary`。`"A B"` 的两项计数为 2、1，`"A B "` 为 4、2。

| 对照 | 宿主结果 |
| --- | --- |
| `native`、`reverse`、`default` | 原行序、整行换序、默认阈值 10 与表头相符，均读回同样 4 项。 |
| `unpublished` | 仅互换未声明的 cis 比例，仍只发布 4 项计数，不宣称已核过比例。 |
| `no-engine` | 临时副本只保留输入检查时，完整检查退出 1 并报告 `publication: unverified`，不把输入通过当作已发布。 |
| `tokens`、`borrow`、`missing` | 只交换标识、互换 noBg 计数或缺必填值，均拒绝整批。 |
| `bedpe-only`、`stale-mapq` | 只删去一个 all 记录，或计划为 10 而表头仍为 17，均拒绝。 |
| `named`、`detached` | 补上 `sample` 的旧副本替换原表时表头不符。交换原表两项 cis 比例并另留旧副本时，文件清单不符。 |
| `no-summary`、`no-bedpe` | 省略必需的运行级汇总或样本级 noBg 文件时，文件清单不符。 |
| `qc-expect`、`extract-expect`、`golden-bytes` | 改错预期 QC、抽取产物或独立原字节时，分别拒绝发布。 |

脚本还会复验随包记录以及只读包内联夹具的两种拒绝。锁定的上游入口缺失、合成入口摘要不符，都会被拒收。可运行 `python3 -B packs/hitrac-preprocess/fixtures/emit_example.py NEW_DIR` 在新目录重建合成原件。

同样的计数不能证明等长文件内的 PET 确实来自对应读段。独立站点用修正脚本复验了原版多计的一条无双端支持记录，并核对了保留行与顺序，详见[站点指南](site/SITE.md)。
