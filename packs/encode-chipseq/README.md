# ENCODE-style ChIP-seq / CUT&Tag 配置预览

`encode-chipseq` 只供查看输入和试配参数。**没有可执行站点、真实结果或下载。** 在新集成预览的工作流目录关闭 **Ready only**，找到标有 **Read only** 的 **ENCODE** 卡片，打开 **Inspect Pack → Parameters and sample columns**。此处没有新建运行或草稿入口。`PACK_READ_ONLY` 是 API 返回的原因码。输入映射检查不覆盖所有原生参数组合约束。

## 先看两个合成例子

| 选择 | 核对输入与配置 | 核对样本归属 |
| --- | --- | --- |
| [ChIP-seq 窄峰](fixtures/chip-idr.json) | 单端，`mapq=0`、`trim=false`、`multiqc=false`，保留显式 IDR 设置 | [样本表](fixtures/chip-idr.tsv)中 S 与 S2 是生物重复 1 的两份技术重复，S1 是生物重复 2。三者都指向 E1 的 Input。Input 不计入处理组重复数。 |
| [CUT&Tag 宽峰](fixtures/cuttag.json) | 双端，关闭黑名单过滤和重复分析，显式选择 MACS3 参数和片段 CPM | [样本表](fixtures/cuttag.tsv)中 `2` 是样本名。虽有 `use_control=true`，整组没有绑定对照，按无对照解释。 |

从源码根目录用仓库指定的 Go 预览。以下命令在第二组标记文件上替换整份 `config`，打印参数 JSON 和样本 TSV。省略 `-args` 及其后内容可看原例，改用 `chip-idr` 可选第一组。只检查输入投影，不启动站点或 Snakemake。

```sh
CGO_ENABLED=0 go test -count=1 -v -overlay=packs/encode-chipseq/testdata/overlay.json \
  -run '^TestEncodePreview$/^cuttag$' ./cmd/helixweave \
  -args -encode-config='{"blacklist_mode":"copies","mapq":0,"trim":false,"fragment_cpm":"off"}'
```

未填的选项沿用[声明](workflow.yaml)中的默认值。可在[生成的表单](workbench.schema.json)查看配置类型和取值，或用下方编译命令读 `parameter_catalog`。高级设置限 `idr` 的阈值、排序、种子和 `tool_parameters.macs3` 的两个概率。拒绝额外命令行参数。SEACR 1.3 的两种模式、分重复峰和衍生共识均暂缓，开关锁定为关闭。

### 怎样读表

- 每个样本一行。填写 `sample_id`、`fastq_1`、`layout`、`assay`、`target`、`peak_mode`、`reference_id`。PE 另填 `fastq_2`，SE 留空。仅预览 `chipseq` 和 `cuttag` 的 `narrow` 或 `broad`。样本名、实验名及参考版本以字母或数字开头，可含点、短横线和下划线。
- `sample_id`、`experiment_id`、`control_sample_id` 对应 TSV 的 `sample`、`experiment`、`control_sample`。独立样本可省略分组。绑定对照时双方显式填 `role`（`treatment`、`control`）和同一实验，参考及单双端须匹配。平台会核对填写的绑定，关闭对照时请清空无效引用。是否实际使用对照还要看各次调用记录。禁止外部 `control_bam`。
- 此例用单一参考版本 `toy1` 作 `genome` 键，`index` 槽从六个同前缀的标记文件核定 `bowtie2_index`。读端与索引只含标识文本。[输入用例](fixtures/conformance.json)的相对路径仅供本地测试，不能代替站点凭证。

### 哪些结果可以判断

| 选择或状态 | 原生流程中的含义 |
| --- | --- |
| `blacklist_mode=analysis` | `final_bam` 仍在原始目录。分析 BAM、FRiP、分析策略、最终峰及清单在 `analysis_filtered/` 下。选 `off` 或 `copies` 时主分析留在原目录。 |
| `chipseq_idr=true` | 需开启重复分析，每个适用的 ChIP-seq 窄峰组恰有两个独立生物重复。过滤前质控与过滤后交付分开看。合成例的 conservative、optimal 各为 1 峰和 0 峰。 |
| 空集、缺件、未测 | 已有空峰文件为 `present` 且计 0。应有而缺为 `missing`，数量未知。关闭 IDR 时无该项，未测。FRiP 的 0/2 为 0，0/0 为 NA，缺必需行另报错。 |
| `fragment_cpm`、`multiqc` | CUT&Tag 示例开启前者时有片段轨道角色，关闭时没有。关闭后者时 HTML 不适用。开启也不能据此推断已有报告。 |

详见[结果解释](../../docs/qc-interpretation.md)和 [IDR 规则](../../docs/idr-contract.md)。表中是合成预期。Pack 只登记私有 FRiP 和清单路径，没有公开产物、指标或交接声明。

## 复验和本地导入

在 Linux 上从源码根目录执行。Python 3.10+ 和 PyYAML 仅供最后的原生用例使用。

```sh
p=packs/encode-chipseq
work=$(mktemp -d)
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
"$work/helixweave" pack compile "$p" --json > "$work/compiled.json"
"$work/helixweave" pack conformance "$p" --inputs-only --json
CGO_ENABLED=0 go test -count=1 -v -overlay="$p/testdata/overlay.json" \
  -run '^TestEncode(Preview|ReadOnly|NamedOutputGap)$' ./cmd/helixweave
python3 -B "$p/testdata/test_native.py" -v
```

- 输入检查应有三项通过，含核锁和两个样本表摘要。Go 测试通过只添加测试文件的 overlay 复用现有 CLI 夹具，在临时回环站点验证只读导入和接口，另核对两次计划渲染、配置和表格。省略 `--inputs-only` 时应退出 1 并报告 `publication=unverified`。
- [原生用例](testdata/test_native.py)仅在临时目录把这两份预览的索引前缀补入行，补上 `samples` 和合成 `genome_resources`，再调用仓库的配置检查、样本检查和清单生成函数。普通输入检查不做这些补充，也不保证任意自选配置符合分组、IDR 或参考资源要求。预览文件不可直接交给 [Snakefile](../../workflow/Snakefile)。
- **具名输出缺口**可用上面的 `TestEncodeNamedOutputGap` 单独复现。仅在副本的 `engine.driver: snakemake` 旁添加同级 `output_mode: files`，编译器即报 `invalid named output driver or resume capability`。仍需驱动支持、原生参数组装和按本次任务回执逐文件核对原始与过滤后产物。
- 源码标识取 [Python 项目](../../pyproject.toml) 0.4.1 和提交 `3d51e431`。[参数](upstream/params.json)与[行定义](upstream/sample.json)为[原生配置](../../workflow/schemas/config.schema.json)和[样本约定](../../workflow/schemas/samples.schema.yaml)的封闭子集。只接受明确类型的选项，参考检查固定为 `strict`。Pack 不包含引擎或站点运行锁。

管理员可用独立复核的锁摘要预览导入。下例不改现有配置。按[本地目录指南](../../docs/development/local-workflow-site.md)在获准的试用站点应用 `ReadOnlyPacks`，再用 `helixweave pack list --json` 和 `helixweave pack schema encode-chipseq --json` 查看。正式验收仍依次为 S2、S3、S4。

```sh
"$work/helixweave" pack import "$p" --config site.json --lock-sha256 "$approved" --json
```
