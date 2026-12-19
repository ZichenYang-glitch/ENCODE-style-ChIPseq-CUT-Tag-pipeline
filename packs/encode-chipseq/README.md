# ENCODE-style ChIP-seq / CUT&Tag 配置预览与单项交付

`encode-chipseq` 在演示站点仍为只读，**不能发起运行或下载真实结果**。在工作流目录关闭 **Ready only**，找到标有 **Read only** 的 **ENCODE** 卡片，打开 **Inspect Pack → Parameters and sample columns**。此处没有新建运行或草稿入口。`PACK_READ_ONLY` 是 API 返回的原因码。输入映射检查不覆盖所有原生参数组合约束。

管理员可按[站点接入说明](site/SITE.md)核对六件索引、配置工具目录，从已核准的原生检出制备独立的 `1.0.0-alpha.3` 副本，换版时指定新的 SemVer。审核后可在授权的本机站点使用。隔离站点已用真实人源 ChIP-seq 小样核对原生 Snakemake、逐样本诊断表和计数下载。范围限下述单项交付，未验正式站点、完整分析等价或 CUT&Tag 真实运行。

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

详见[结果解释](../../docs/qc-interpretation.md)和 [IDR 规则](../../docs/idr-contract.md)。表中是合成预期。FRiP 和原生清单只供内部核对。

## 隔离站点的单项下载

[输出契约](../../docs/output-contract.md)和[原生目标](../../workflow/rules/targets.smk)定义了逐样本细胞器诊断表。只将这一种 TSV 原件映射到 `mito_fraction` 角色，按样本取 `results/qc/<执行标识>.mito_fraction.tsv`。原生工作目录 `native/`、清单、日志和其他中间文件不进入交付目录。

- 处理样本必须有唯一的 `present` 清单行，且样本、类型及路径完全匹配。默认 `analysis` 取 `analysis_filtered/` 下的 `analysis_filtered_mito_fraction`，`off` 和 `copies` 取原目录的 `mito_fraction`。启用的对照按原生目标核对同一分支的固定文件，不补造处理样本清单行。当前每个输入样本都需一件，含未启用对照的表不支持交付。
- 两个分支的输入均为去重复、细胞器和黑名单过滤前的 MAPQ BAM。结果页只提取 `total_mapped_reads` 为 `pre_duplicate_mapped_reads`（比对记录数）。表中 `fraction` 保留原文，未解析到细胞器序列或无已比对记录时为 `NA`。不据此判断最终保留量或是否合格。
- 只收原生 v2 单行表，`input_stage` 为 `pre_duplicate_mapq_bam`。表内 `sample` 必须与路径的执行标识相同。清单错配、缺本次完成记录、表行串样或夹带未声明件时拒收该批。保持 `resume_capability: none`，没有轨道或下游交接声明。

## 复验和本地导入

在 Linux 上从源码根目录执行。原生用例需要 Python 3.10+ 和 PyYAML。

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

用安装了 PyYAML 的 Python 和本地 Snakemake 单独复验站点入口。此项不使用 Go overlay。在隔离目录用最小替身生成四份标记原表，调用原生清单工具，核对含对照的计划、分支、原始字节和旧件拒收。再把同一配置交给未修改的原生入口干跑。缺少或改变入口、缺少输入也应停止。同一套件也用隔离合成站点对照手填与复用的 Snakemake `SiteProfile`、换副本重绑定与 `pack add-execution` / `pack switch-execution` 离线审核、缺项预览以及各类错配/冲突拒收（不含真实原生环境或真实样本执行）。

```sh
HELIXWEAVE_BIN="$work/helixweave" HELIXWEAVE_TEST_SNAKEMAKE="$(command -v snakemake)" \
  python3 -B "$p/testdata/test_site.py" -v
```

- 输入检查应有三项通过，含核锁和两个样本表摘要。Go 测试通过只添加测试文件的 overlay 复用现有 CLI 夹具，在临时回环站点验证只读导入和接口，另核对两次计划渲染、配置和表格。完整 `pack conformance` 尚无 Snakemake 结果回放，省略 `--inputs-only` 时应退出 1 并报告 `publication=unverified`。
- [原生用例](testdata/test_native.py)仅在临时目录把这两份预览的索引前缀补入行，补上 `samples` 和合成 `genome_resources`，再调用仓库的配置检查、样本检查和清单生成函数。普通输入检查不做这些补充，也不保证任意自选配置符合分组、IDR 或参考资源要求。预览文件不可直接交给 [Snakefile](../../workflow/Snakefile)。
- `TestEncodeNamedOutputGap` 单独替换格式，复现 `invalid public output pattern`。具名模式要求每条产物声明引用公开格式，原有四条可选规则引用的 FRiP 和清单都是私有格式。它们保留在字典中，移出交付列表。Snakemake 暂不支持 `inventory_id` 和 `manifest_output_type` 声明，清单对应关系由[交付规则](workflow/Snakefile)核对。
- `testdata/probe_publication.py` 复用 `test_native.py` 的合成生产者和现有 `{engine, results}` 声明，核对 `fixtures/golden/qc/`、`fixtures/publication.json` 与结果契约及合成原字节一致；同时复现完整检查仍为 3/4 且 `publication=unverified`，给临时副本加内联引擎报 `unsupported fixture driver`，外部 `publication` 引用报 `invalid publication fixture reference`。运行 `python3 -B "$p/testdata/probe_publication.py" "$work/helixweave"`。同一 overlay 的 `TestEncodePublication` 用宿主严格读取器、计划、来源清单和 `lifecycle.Observe` 复验这些材料，并覆盖缺表、未声明文件、串样、空指标、原字节和预期篡改。
- [Python 项目](../../pyproject.toml)版本为 0.4.1。包内 `upstream.revision` 锁定交付入口的 SHA-256。[参数](upstream/params.json)与[行定义](upstream/sample.json)为[原生配置](../../workflow/schemas/config.schema.json)和[样本约定](../../workflow/schemas/samples.schema.yaml)的封闭子集。参考检查固定为 `strict`。Pack 不包含分析生产规则、引擎或站点运行锁。

如需复现早期宿主故障用例，另用普通用户和已安装的 Snakemake（含 PyYAML）做隔离交付检查。需要允许本机回环连接。下方测试专用的临时生产规则不参与站点副本生成和运行。

```sh
HELIXWEAVE_TEST_SNAKEMAKE="$(command -v snakemake)" CGO_ENABLED=0 \
  go test -count=1 -v -overlay="$p/testdata/overlay.json" \
  -run '^TestEncodeDelivery$' ./cmd/helixweave
```

[站点测试](testdata/delivery_test.go)从扫描配对、草稿、确认快照和预检进入真实 Snakemake 驱动。只给临时副本追加[合成生产规则](testdata/native.smk)，重锁入口并核对公开结果契约摘要不变。夹具把原生输出根改为私有的 `native/`，用标记文件和合成参考补全配置，用预置计数替代 `idxstats`，调用仓库的 TSV 和清单写入函数。未做比对、峰调用、真实流程等价性验收或正式站点试跑。

检查三个黑名单模式下结果列表、QC、下载原文与摘要及 `bundle verify`。错行、错清单、错分支、错阶段、夹带私有清单、只有旧文件和完成后原地覆盖均应零登记。宿主还核对本次尝试中每个具名文件的写入与完成记录。即便时间戳相同，完成后改写、替换或缺少证据也应整批拒收。故障检查只覆盖可信本机进程与 ext4 上的合成文件，共享卷待验。

### 用获准的小样复验站点

[本机实跑测试](testdata/live_test.go)将启动独立回环服务，使用制备好的执行副本。只在获得执行授权后运行。源码、站点程序和原生检出须同版。准备私有目录 `case_dir`，与正式站点分开。使用本地受支持的文件系统，给临时目录预留输入和索引的副本空间。

- `reference/` 放匹配的索引，`reference.json` 保存[站点指南](site/SITE.md)中只读工具输出并经核对的完整参考对象。
- `entry.json` 使用同一修订的 `prepare.py --profile … --entry-out …` 输出，先复核锁和本地环境。工具目录由副本指定。复验终端也需要能运行同一环境中的 `samtools`。
- `intake/reads/` 仅放本次已核准的小样副本。按 `样本名_R1.fastq.gz`、`样本名_R2.fastq.gz` 配对。`inputs.json` 是与[输入示例](fixtures/conformance.json)中单个 `inputs` 对象同形的 JSON。填入实际 `config`、`options` 和 `samples`，路径相对 `intake/`，例如 `reads/A_R1.fastq.gz`。样本名和参考修订必须与文件和登记一致。勿使用合成示例的读段、索引或预期计数。

```sh
HELIXWEAVE_BIN="$work/helixweave" HELIXWEAVE_ENCODE_CASE="$case_dir" CGO_ENABLED=0 \
  go test -count=1 -v -overlay="$p/testdata/live.json" \
  -run '^TestEncodeSiteDelivery$' ./cmd/helixweave
```

两个环境变量都用绝对路径。此测试复用现有服务夹具的短超时，适用于单核可快速完成的小样。先在临时站点上通过 `pack add-execution` 增装副本，不向副本追加规则。用 ENCODE 草稿标识、修订和契约摘要发起扫描。确认快照、预检和启动后，检查退出、排空和每件完成回执。按确认顺序将授权下载与原生表逐字节比较，独立用 `samtools view -c -F 4` 从同一阶段 BAM 计数并核对 QC。用 `bundle verify` 核验结果完整性，服务重启后再读同一结果代。这不提供同一运行续跑能力，也不改变合成回放的 `publication=unverified`。

### 只读导入

管理员可用独立复核的锁摘要预览导入。下例不改现有配置。按[本地目录指南](../../docs/development/local-workflow-site.md)在获准的试用站点应用 `ReadOnlyPacks`，再用 `helixweave pack list --json` 和 `helixweave pack schema encode-chipseq --json` 查看。正式验收仍依次为 S2、S3、S4。

```sh
"$work/helixweave" pack import "$p" --config site.json --lock-sha256 "$approved" --json
```
