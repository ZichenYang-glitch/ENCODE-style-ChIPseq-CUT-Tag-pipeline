# ENCODE-style ChIP-seq / CUT&Tag 配置预览与站点交付

`encode-chipseq` 在演示站点仍为只读，**不能发起运行或下载真实结果**。在工作流目录关闭 **Ready only**，找到标有 **Read only** 的 **ENCODE** 卡片，打开 **Inspect Pack → Parameters and sample columns**。此处没有新建运行或草稿入口。`PACK_READ_ONLY` 是 API 返回的原因码。输入映射检查不覆盖所有原生参数组合约束。

管理员可按[站点接入说明](site/SITE.md)核对六件索引、配置工具目录，从已核准的原生检出制备独立的 `1.0.0-alpha.5` 副本，换版时指定新的 SemVer。审核后可在授权的本机站点使用。成员在 **Results** 按样本下载信号轨道、峰和质控表。ChIP-seq 窄峰另可显式启用 IDR，按实验领取两份峰及重复性质控表。详见[站点下载](#隔离站点的逐样本下载)。

## 先看两个合成例子

| 选择 | 核对输入与配置 | 核对样本归属 |
| --- | --- | --- |
| [ChIP-seq 窄峰](fixtures/chip-idr.json) | 单端，`mapq=0`、`trim=false`、`multiqc=false`，保留显式 IDR 设置 | [样本表](fixtures/chip-idr.tsv)第 1、3 行对应 S、S2，是生物重复 1 的两份技术重复。第 2 行 S1 是生物重复 2。三者都指向 E1 的 Input（第 4 行），对照不计入处理组重复数。 |
| [CUT&Tag 宽峰](fixtures/cuttag.json) | 双端，关闭黑名单过滤和重复分析，显式选择 MACS3 参数和片段 CPM | [样本表](fixtures/cuttag.tsv)中的 `s000001` 对应样本名 `2`。虽有 `use_control=true`，整组没有绑定对照，按无对照解释。 |

从源码根目录用仓库指定的 Go 预览。以下命令在第二组标记文件上替换整份 `config`，打印参数 JSON 和样本 TSV。省略 `-args` 及其后内容可看原例，改用 `chip-idr` 可选第一组。只检查输入投影，不启动站点或 Snakemake。

```sh
CGO_ENABLED=0 go test -count=1 -v -overlay=packs/encode-chipseq/testdata/overlay.json \
  -run '^TestEncodePreview$/^cuttag$' ./cmd/helixweave \
  -args -encode-config='{"blacklist_mode":"copies","mapq":0,"trim":false,"fragment_cpm":"off"}'
```

未填的选项沿用[声明](workflow.yaml)中的默认值。可在[生成的表单](workbench.schema.json)查看配置类型和取值，或用下方编译命令读 `parameter_catalog`。高级设置限 `idr` 的阈值、排序、种子和 `tool_parameters.macs3` 的两个概率。拒绝额外命令行参数。SEACR 1.3 的两种模式、分重复峰和衍生共识均暂缓，开关锁定为关闭。

### 怎样读表

- 每个样本一行。填写 `sample_id`、`fastq_1`、`layout`、`assay`、`target`、`peak_mode`、`reference_id`。PE 另填 `fastq_2`，SE 留空。仅预览 `chipseq` 和 `cuttag` 的 `narrow` 或 `broad`。实验名及参考版本以字母或数字开头，可含点、短横线和下划线。
- 具名模式下，表单对样本和对照名使用平台的显示名规则。引擎按确认顺序收到执行标识，对照引用同步替换。上表的静态示例先列 S，隔离站点扫描后先列 Input，两次的 `s000001` 分属不同样本。请用该次结果的 `scope.id` 核对原名，勿跨运行按文件名配对。
- `sample_id`、`experiment_id`、`control_sample_id` 对应 TSV 的 `sample`、`experiment`、`control_sample`。独立样本可省略分组。绑定对照时双方显式填 `role`（`treatment`、`control`）和同一实验，参考及单双端须匹配。平台会核对填写的绑定，关闭对照时请清空无效引用。是否实际使用对照还要看各次调用记录。禁止外部 `control_bam`。
- 此例用单一参考版本 `toy1` 作 `genome` 键，`index` 槽从六个同前缀的标记文件核定 `bowtie2_index`。读端与索引只含标识文本。[输入用例](fixtures/conformance.json)的相对路径仅供本地测试，不能代替站点凭证。

### 哪些结果可以判断

| 选择或状态 | 原生流程中的含义 |
| --- | --- |
| `blacklist_mode=analysis` | `final_bam` 仍在原始目录。分析 BAM、FRiP、分析策略、最终峰及清单在 `analysis_filtered/` 下。选 `off` 或 `copies` 时主分析留在原目录。 |
| `chipseq_idr=true` | 需开启重复分析，每个适用的 ChIP-seq 窄峰组恰有两个独立生物重复。过滤前质控与过滤后交付分开看。合成例的 conservative、optimal 各为 1 峰和 0 峰。 |
| 空集、缺件、未测 | 已有空峰文件为 `present` 且计 0。应有而缺为 `missing`，数量未知。关闭 IDR 时无该项，未测。FRiP 的 0/2 为 0，0/0 为 NA，缺必需行另报错。 |
| `fragment_cpm`、`multiqc` | CUT&Tag 示例开启前者时有片段轨道角色，关闭时没有。关闭后者时 HTML 不适用。开启也不能据此推断已有报告。 |

详见[结果解释](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/f82ac4944ce2fe6ea9b106b9161d943cafe51f2d/docs/qc-interpretation.md)和 [IDR 规则](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/f82ac4944ce2fe6ea9b106b9161d943cafe51f2d/docs/idr-contract.md)。表中是合成预期。独立 FRiP 原表和原生清单只供内部核对。

## 隔离站点的逐样本下载

样本结果和实验结果的公开文件名均由 [结果声明](site/results.yaml) 按角色和归属生成。原生清单负责定位源文件。原生目录或文件名变化时，下载名及内容仍与相应的声明和源文件一致。

执行副本在原演示包上增加[结果声明](site/results.yaml)。[站点入口](site/Snakefile)按[原生目标](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/workflow/rules/targets.smk)请求必要的文件，保留已确认的参数。对照[输出契约](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/f82ac4944ce2fe6ea9b106b9161d943cafe51f2d/docs/output-contract.md)核对当次清单和逐件完成记录。工作目录、日志、原始路径及带路径的汇总不发布。表中的文件数按每个样本计算。

| 所属样本 | 可下载文件 |
| --- | --- |
| ChIP-seq 处理样本 | 4 件。原生 CPM BigWig、主分析峰文件、`analysis_qc` 选列表、原生 `mito_fraction` v2 表。 |
| CUT&Tag 处理样本 | 5 件。在上述四件之外增加 `cuttag_fragment_size` v2 原表。 |
| 已启用的对照 | 2 件。CPM BigWig 和 `mito_fraction`。按原生目标核对，不补造处理样本清单行。输入含未启用的对照时拒绝运行。 |

- 开启 ChIP-seq 窄峰 IDR 后，每个适用实验另有 3 件。按实验名领取 conservative、optimal 和重复性质控表。真实重复阈值文件单独核验，仅用于内部取证。
- 处理样本须有唯一的、类型与路径吻合的 `present` 清单行。原生 `macs3_peak` 只标记目录，另按峰型核对汇总指定的文件、分析 BAM 和实交行数。`analysis` 交付黑名单过滤后的峰，`off` 和 `copies` 交付主分析原峰。空文件仍可下载。清单错配、缺件、串样或缺本次完成记录均拒收。
- `analysis_qc` 从原生 v2 单行汇总按白名单取列。查看 `delivered_peak_count` 和 FRiP 的分子、分母与比例。沿用原生组装器对 FRiP 来源和数值的核对，保留零和 `NA`。结果页的 `pre_duplicate_mapped_reads` 取自细胞器表的 `total_mapped_reads`，仅指去重复前 MAPQ 阶段，勿用作 FRiP 分母。
- 此入口无同次续跑、在线轨道或下游交接声明。MultiQC、片段 CPM、共识、SEACR 和混池汇总均不在本次交付内。演示包、历史副本及既有结果代保持原契约。

## 复验和本地导入

原生仓的配置、规则与输出说明以所选版本为准。此处指向旧仓的原生文件链接用于查阅拆分前的固定版本。

在 Linux 上从源码根目录执行。原生用例需要 Python 3.10+ 和 PyYAML。

平台独立检出中，联测前将 `ENCODE_PIPELINE_REPO_ROOT` 设为本机 ENCODE 源码根目录的绝对路径并导出，沿用原生 `encode-dag` 的设置。预览对照、合成交付和站点测试从该目录读取原生模块、脚本和规则。缺少源码或脚本时，联测会报错。其他版本的安装或 `PYTHONPATH` 不能替代缺件。Pack、历史回放和测试样例仍取自 HelixWeave。只在旧的同仓检出中可省略此变量。站点制备继续使用 `--native`，普通用户无需设置环境变量。

```sh
p=packs/encode-chipseq
work=$(mktemp -d)
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
"$work/helixweave" pack compile "$p" --json > "$work/compiled.json"
"$work/helixweave" pack conformance "$p" --inputs-only --json
CGO_ENABLED=0 go test -count=1 -v -overlay="$p/testdata/overlay.json" \
  -run '^TestEncode(Preview|ReadOnly|NamedOutputGap|Publication)$' ./cmd/helixweave
python3 -B "$p/testdata/test_native.py" -v
```

用安装了 PyYAML 的 Python 和本地 Snakemake 单独复验站点入口。此项不使用 Go overlay。在隔离目录用最小替身生成标记文件，调用原生清单工具，核对含对照的计划、主峰与过滤峰、空集、缺件、错来源、片段归属和旧件拒收。IDR 测试还覆盖实验归属、真实重复阈值缺失和用最终峰数替代阈值峰数。再把同一配置交给未修改的原生入口干跑。缺少或改变入口、缺少输入也应停止。同一套件也用隔离合成站点对照手填与复用的 Snakemake `SiteProfile`、换副本重绑定与 `pack add-execution` / `pack switch-execution` 离线审核、缺项预览以及各类错配/冲突拒收（不含真实原生环境或真实样本执行）。

```sh
HELIXWEAVE_BIN="$work/helixweave" HELIXWEAVE_TEST_SNAKEMAKE="$(command -v snakemake)" \
  python3 -B "$p/testdata/test_site.py" -v
```

维护者改动预览调用时，在已安装旧版原生包的隔离 Snakemake 环境中再跑 `Site.test_delivery`。同仓和分仓应都能完成最后一步预览。仅跑路径选择单测无法发现调用时漏传路径的问题。旧版包只用于复测，安装和运行本站点无需它。

- 输入检查共三项，含核锁和两个样本表摘要。去掉 `--inputs-only` 做完整检查，预期四项通过。第四项验证合成 `chip-idr` 交付。测试在私有锁下通过 `TestEncodeDelivery/chip-idr/fresh` 运行 Snakemake 9.17.1，额外规则只生成合成原表。回放保存四份原件、完成事件序号和原生元数据摘要，使用演示锁核对计划。没有真实数据或引擎执行权限。
- [原生用例](testdata/test_native.py)仅在临时目录把这两份预览的索引前缀补入行，补上 `samples` 和合成 `genome_resources`，再调用仓库的配置检查、样本检查和清单生成函数。普通输入检查不做这些补充，也不保证任意自选配置符合分组、IDR 或参考资源要求。预览文件不可直接交给 [Snakefile](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/workflow/Snakefile)。
- `TestEncodeNamedOutputGap` 单独替换格式，复现 `invalid public output pattern`。具名模式要求每条产物声明引用公开格式，原有四条可选规则引用的 FRiP 和清单都是私有格式。它们保留在字典中，移出交付列表。Snakemake 暂不支持 `inventory_id` 和 `manifest_output_type` 声明，细胞器表由[交付规则](workflow/Snakefile)核对，新增角色由[站点入口](site/Snakefile)核对。
- 执行 `python3 -B "$p/testdata/probe_publication.py" "$work/helixweave"`，复算四份预期文件，核对完整回放和输入子集。无完成证据的旧外部声明与内联结果仍拒收。`TestEncodePublication` 另测缺表、未声明文件、串样、空指标、原字节和预期篡改。
- 原生项目 `encode-style-workflows` 的版本为 0.4.1，见原生仓 `pyproject.toml`。包内 `upstream.revision` 锁定交付入口的 SHA-256。[参数](upstream/params.json)与[行定义](upstream/sample.json)为[原生配置](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/workflow/schemas/config.schema.json)和[样本约定](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/workflow/schemas/samples.schema.yaml)的封闭子集。参考检查固定为 `strict`。Pack 不包含分析生产规则、引擎或站点运行锁。

如需验证交付与拒收，另用普通用户和已安装的 Snakemake（含 PyYAML）做隔离交付检查。需要允许本机回环连接。下方测试专用的临时生产规则不参与站点副本生成和运行。

```sh
HELIXWEAVE_TEST_SNAKEMAKE="$(command -v snakemake)" CGO_ENABLED=0 \
  go test -count=1 -v -overlay="$p/testdata/overlay.json" \
  -run '^TestEncodeDelivery$' ./cmd/helixweave
```

[站点测试](testdata/delivery_test.go)从扫描配对、草稿、确认快照和预检进入真实 Snakemake 驱动。只给临时副本追加[合成生产规则](testdata/native.smk)，重锁入口并核对公开结果契约摘要不变。夹具把原生输出根改为私有的 `native/`，用标记文件和合成参考补全配置，用预置计数替代 `idxstats`，调用仓库的 TSV 和清单写入函数。未做比对、峰调用、真实流程等价性验收或正式站点试跑。

检查三个黑名单模式下结果列表、QC、下载原文与摘要及 `bundle verify`。错行、错清单、错分支、错阶段、夹带私有清单、只有旧文件和完成后原地覆盖均应零登记。新运行使用独立的工作目录，先检查结果目录为空，进程成功退出并排空后核对文件清单与身份。测试分别核对读取旧文件失败、受保护输出拒绝覆盖、意外文件进入清单但不能发布。历史回放仍按原生事件验读。故障检查只覆盖可信本机进程与 ext4 上的合成文件，共享卷待验。

### 用获准的小样复验站点

[本机实跑测试](testdata/live_test.go)将启动独立回环服务，使用制备好的执行副本。只在获得执行授权后运行。从本版源码制备副本，固定受审原生检出和已核准的宿主版本。准备私有目录 `case_dir`，与正式站点分开。使用本地受支持的文件系统，给临时目录预留输入和索引的副本空间。

- `reference/` 放匹配的索引，`reference.json` 保存[站点指南](site/SITE.md)中只读工具输出并经核对的完整参考对象。
- `entry.json` 使用同一修订的 `prepare.py --profile … --entry-out …` 输出，先复核锁和本地环境。工具目录由副本指定。复验终端也需要能运行同一环境中的 `samtools`。
- `intake/reads/` 仅放本次已核准的小样副本。按 `样本名_R1.fastq.gz`、`样本名_R2.fastq.gz` 配对。`inputs.json` 是与[输入示例](fixtures/conformance.json)中单个 `inputs` 对象同形的 JSON。填入实际 `config`、`options` 和 `samples`，路径相对 `intake/`，例如 `reads/A_R1.fastq.gz`。样本名和参考修订必须与文件和登记一致。勿使用合成示例的读段、索引或预期计数。

公开人源 ChIP-seq 单端小样可选 [ENCSR000EGM](https://www.encodeproject.org/experiments/ENCSR000EGM/) 的 K562 CTCF 两个重复和 [ENCSR000EHI](https://www.encodeproject.org/experiments/ENCSR000EHI/) 的共用 Input。每份取前 1,048,576 条完整记录，命名为对应文件号加 `_R1.fastq.gz`。三行共用实验名 `ENCSR000EGM`、`layout=SE`、`assay=chipseq`、`peak_mode=narrow`、`technical_replicate=1` 和经核准的 `hg38`。将 `use_control`、`replicate_analysis`、`chipseq_idr` 设为 true，`multiqc` 设为 false，CPM 轨道用 `binsize=50`，其余沿用默认设置。用原生配置中的 hg38 黑名单。运行前核对读段、索引和 IDR 程序。

| sample_id | role | target | biological_replicate | control_sample_id |
| --- | --- | --- | --- | --- |
| ENCFF000YLW | treatment | CTCF | 1 | ENCFF000YRB |
| ENCFF000YLY | treatment | CTCF | 2 | ENCFF000YRB |
| ENCFF000YRB | control | Input | 1 | 留空 |

单端小样过少时，MACS3 可能无法建模。先核实实际错误和输入深度。两份处理样本各有峰时，拆分后的伪重复仍可能失败，不能据此报告 IDR。

公开人源 CUT&Tag 小样可选 [GSM4308172](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4308172) 的 [SRR11074255](https://www.ebi.ac.uk/ena/browser/view/SRR11074255)。本机取前 131,072 对完整记录，核对两端标识后以 K562 为名分别压缩，用已登记的 GRCh38 参考和以下 `inputs.json`，取得非空窄峰。另用 [GSM8507138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8507138) 的 [SRR30621862](https://www.ebi.ac.uk/ena/browser/view/SRR30621862) 前 16,384 对单独复验，将峰型和靶标改为 `broad` 和 `H3K27me3`，取得空宽峰。两次均为小样交付测试，不复现原研究的分析方案或结论。

```json
{
  "config": {"replicate_analysis": false, "multiqc": false},
  "options": {},
  "samples": [{
    "sample_id": "K562", "assay": "cuttag", "layout": "PE", "role": "treatment",
    "target": "H3K4me3", "peak_mode": "narrow", "reference_id": "hg38",
    "fastq_1": "reads/K562_R1.fastq.gz", "fastq_2": "reads/K562_R2.fastq.gz"
  }]
}
```

```sh
HELIXWEAVE_BIN="$work/helixweave" HELIXWEAVE_ENCODE_CASE="$case_dir" CGO_ENABLED=0 \
  go test -timeout=25m -count=1 -v -overlay="$p/testdata/live.json" \
  -run '^TestEncodeSiteDelivery$' ./cmd/helixweave
```

两个环境变量都用绝对路径。此测试为单核小样预留 20 分钟执行时间，另计服务启动及复读。先在临时站点上通过 `pack add-execution` 增装副本，不向副本追加规则。用 ENCODE 草稿标识、修订和契约摘要发起扫描。确认快照、预检和启动后，检查退出、排空和本次回执中的文件清单。按确认顺序核对授权下载、原生文件字节、BigWig 文件头、峰行数和选列内容。从 MAPQ BAM 独立计数，用分析 BAM 的 `samtools view -c` 及非空峰的 `-L` 核对 FRiP 分母和分子。启用 IDR 时还逐实验核对三件的文件记录、归属和原生字节。用 `bundle verify` 核验结果完整性，服务重启后再读同一结果代。此测试不提供同一运行续跑能力。合成回放另行核对。

### 只读导入

管理员可用独立复核的锁摘要预览导入。下例不改现有配置。按[本地目录指南](../../docs/development/local-workflow-site.md)在获准的试用站点应用 `ReadOnlyPacks`，再用 `helixweave pack list --json` 和 `helixweave pack schema encode-chipseq --json` 查看。正式验收仍依次为 S2、S3、S4。

```sh
"$work/helixweave" pack import "$p" --config site.json --lock-sha256 "$approved" --json
```
