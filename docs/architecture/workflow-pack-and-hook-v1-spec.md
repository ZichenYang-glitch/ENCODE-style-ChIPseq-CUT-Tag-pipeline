# Workflow Pack、科学交接与 Hook v1

**G0-S3 已接受（Accepted）** · IRENE-132 · 目标分支 `refactor/go-core`。本文规定 G1/G2 的目标行为和验收输入。基线为 `560565346103b3e5702e54c7b612080955e08a85`，决策记录为 IRENE-128 的 R5 台账（评论 `01a2603d-53af-7351-8f6c-b0abb18b0c88`）及战线 B、D 取证。独立主审 Peri，生信与 HPC 复核 kk。[开发 SOP](../development/development-workflow.md) 维护者于 2026-12-11 批准方案 A：只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。

研究者从受控草稿提交一次 Run。runner 执行锁定的工作流，发布者把本次 Attempt 可追溯的产物封成一个 Generation。下游只需固定这一代，就能逐列确认样本、计量单位、缺测原因和来源。G0-S2 定义 Run/Attempt/Generation 身份、卷根、租约、发布锁、恢复与 GC。本文定义 Pack 读取什么、Hook 可以返回什么，以及发布锁前必须成立的科学断言。[G0-S2 存储与生命周期规范](go-core-storage-lifecycle-v1-spec.md)

v1 的接口都以本地、禁网、已准入的资源为前提。

**G2-S0 修订待复核。** 本文采用 IRENE-148 的裁决 `01a263fb-b596-7ac5-8481-3e204579fe56` 和复核修订 `01a26404-4f42-708c-9866-080cfc2cdca6`。第 7 节区分 `refactor/go-core@14669dad` 的实测行为与 S1 起的验收条件。三条生产路线仍待独立验证。

**Hi-TrAC 配对更正（IRENE-533，待独立复核）。** `hitrac-preprocess 1.0.0-alpha.5` 沿用 cLoops2 0.0.5 依赖，单独锁定 IRENE-529 修正的入口 SHA-256 `1757c6f6c8e7ea405378d51fdef4ec90f8b07cea62eff2886d259d00ab82781d`。仅上游转换临时流选取同名、恰好两条且分别标为 R1 和 R2 的配对记录。孤立记录不转换，多条候选或角色冲突即失败。过滤、排序后的 BAM、阈值、去重及 QC 算法不变。宿主只验身份和交付，不补行或修数。只读包与入口分发分开，执行副本须另行制备，拒绝混用旧锁或旧入口。目录与管理员预览均标明配对更正及定量限制。

独立站点沿用原制备方式。增装时用 `--site-roots` 仅接收本站四卷和单输入根，生成时把同一组位置、专用参考、计划布局和版本绑定到 Profile。只输出独立绑定及待审核的执行和参考条目，不修改站点或继承默认流程授权。用合成双流程站点复验原授权不变、工作卷执行及控制卷预览。

复验沿用 SRR15150429 和 GRCh38，MAPQ 10。前三个切片按前 1,000、随后 2,000、连续前 3,000 对分别核 all/noBg 为 506/228、968/449、1474/675。首组仅去掉原两文件中同一条无双端支持的末行，Yield 从 0.229 变为 0.228，汇总第 4–15 项变化。逐行核来源、保留内容与顺序，独立复算汇总并核下载、重启和 QC。按更正验收，不认定全库、S3、定量或下游等价。

[原版限制](../../packs/hitrac-preprocess/site/SITE.md#定量未通过)继续适用。保留旧锁、原件和证据字节，仅供追溯或对照。转交须注明 BEDPE、计数和衍生指标禁止用于定量及下游分析。经授权后从原始输入新建运行，另记版本与结果代对应，禁止混用、覆盖或自动重跑。

[ENCODE 执行副本](../../packs/encode-chipseq/site/SITE.md) `1.0.0-alpha.4` 按样本提供信号、峰、分析 QC 选列和细胞器表，CUT&Tag 另有片段长度表。IRENE-523 验证无对照小样的下载与同代复读，不覆盖 S4 全部路线。演示包的只读契约不变。

`1.0.0-alpha.5` 站点副本还可按实验交付原生 ChIP-seq IDR。原有执行副本在复制前等待引擎登记输出。本版重新制备的入口直接交付，按 E1 验收，不改既有执行副本和原锁。

<a id="encode-checkouts"></a>

## ENCODE 分仓的开发与交付验证

**分阶段实施。** 站点继续沿用 `--native` 选择原生检出。开发联测复用原生 `encode-dag` 已有的 `ENCODE_PIPELINE_REPO_ROOT`，指向单独的本地原生源码根目录。独立平台检出的联测须设置该变量。同仓基线可以省略。显式指定的检出缺失时应指出问题，不得改用同仓或环境里安装的另一版。平台安装、运行、恢复和下载不读取此变量。

1. **平台独立。** 从不含 `src/`、原生工作流和环境的检出构建 Linux 包。Bulk 构建输入由平台固定。校验安装包，核对四份 Pack 锁、Bulk 生成件与基线逐字节相同。
2. **原生独立。** 在没有平台服务、Go 和 Pack 源码的原生目录核对原生命令和清单。平台集成测试仅从指定检出取得原生脚本、模块与模式，交付声明和模拟数据留在 Pack。同仓与分仓都要在干净环境和已装旧包的环境通过。仅最后的原生预览使用所选检出的 `src/`，不继承外部 `PYTHONPATH`。错误目录或缺件必须明确失败。
3. **交付一致。** 复用已有合成输入和发布回放，核对样本与实验归属、空文件与缺失文件、错误归属拒收。调度前需要的输出目标由原生规则提供，运行后依清单与质控摘要核对实际交付，分别验收。历史代与已有站点绑定不得原地改写。合成回归只证明接口行为，第 7 节的正式验收仍按实际覆盖记录。

**首批路径。** 轨道、峰目录、质控汇总、片段表及三份实验级 IDR 结果使用原生目录中的基础模板，按本次分析根目录展开。仅选定的模板进入新副本，禁止跳出结果根或混用样本与实验。公开名称按 Pack 的 `site/results.yaml` 中对应角色和归属生成。合成生产者与原生清单同步改名后，仍须核对公开名、逐文件字节、归属和未声明文件拒收。对照旧版的目录末尾斜杠、过滤分支和 TSV 行序。上游未声明的目录内子文件、阈值文件及 Pack 自产的摘要保持原规则。旧副本继续使用自己的绑定。

## 普通工作流的交付边界

**IRENE-552 · 已接受的目标，逐项交付。** 对新执行采用下列约定。已封存的旧代、旧回执和录制夹具仍按原格式验读，旧资料不补证、不改写。条款冲突时，以本节对已迁移路径的约定为准。对应 [ADR-13](platform-overview.md#adr-13-按工作流声明交付)。

- **E1　具名文件**。受信的 Snakemake 文件模式使用每次全新的独占启动目录，启动前核对空的结果树。退出为零且进程已排空才由监督者记录实际文件集合和身份。交付时对照本次回执、冻结计划、样本与必需件，复制时核对源未变和内容摘要。无需观察原生作业事件、时间戳先后或私有元数据。用无原生标记、嵌套文件、空目录、残留同名文件、链接、排空后替换、未排空和失败退出对照。具名输出仍无同 Run 续跑。
- **E2　Nextflow**。用本次排空回执绑定原始 trace。按列名取得任务、状态、退出、镜像和工作目录，验证完整任务键、实际运行和交付来源。统计、时间、展示名可缺失或改变格式，不能据此拒发。缺关键字段、重名关键列、错样本、来源混淆、回执后改写、未经证实的缓存命中均不可接受。新运行不把引擎私有二进制索引格式作为发布条件。仅供后续恢复的库状态单独判定。
- **R　结果**。按角色声明收取逐样本固定文件，包括 `published_directory: "{sample}"` 下声明的普通文件。平台核对具体相对路径、成员唯一性、真实发布指向、完整性与 QC 来源；不能从目录名推断专有格式。A/B 对换、越界、缺失或用其他任务的文件冒充都拒发。逐步将专用解释交给选定版本的 Pack。已有表格、Hi-TrAC 计数、Bulk 矩阵以及缺测和零的区分仍须能离线复核，未经等价验证不得取消旧检查。普通字节交付不要求站点登记表格校验器。仅增加用途分类的适用条件与旧锁兼容规则见 S1g。
- **I　通用输入**。用 `sample` 和 `input_file` 两列的单文件工作流，声明 `path_columns: [input_file]`。编译、受控扫描、预览确认、草稿、快照及原生样本表保留列名。三端共用已授权操作与文件引用，不传裸宿主路径。已明确的 FASTQ 列保留原 SE / PE 行为；普通文件不得套用读端识别。具名文件模式的自建脚本沿用现有受控输入副本，执行前按样本表里的相对路径只读挂载。只有已选文件进入工作目录。覆盖同名冲突、过期引用、未确认、变更与越界。验收到实际执行、结果下载和交接。
- **G　源码**。导入同一提交的松散对象与打包对象克隆，检查源码内容和入口，得到同一锁身份。复用 Git 读取对象，不自行解码 packfile。保留离线运行，不能把 Git 子进程引到查询或任务循环。拒绝错误提交、变更的工作树和未声明文件。旧锁仍能核对。
- **P　读量**。合并同一受控交接中重复的全量读取。重启必须重新验证，任何未受保护的可写输入仍需内容核对。对比同一合成大文件的读取与复制，检查等长篡改、取消、崩溃恢复及 CURRENT 可见性。不得将普通只读位或 mtime 当作内容证明。

## 1. Workflow Pack 与静态编译

**接入原则（IRENE-248 修订已通过复核）。** 优先复用选定版本的原生配置、已有驱动和 `standard` 零 Hook 声明。逐项落实 `validate / plan / extract / qc`。只有现有声明无法核对跨样本对照关系等具体约束时，才用 `qualified` 补相应 Hook。Hi-TrAC 和 ENCODE 原拟的 Python 四动词可作设计参考，无须每包自写四个函数。

| Pack | 驱动与接入目标 | 发布判据 |
| --- | --- | --- |
| `bulk-rnaseq` | Nextflow，nf-core/rnaseq 3.26.0，Tier 1 `standard`，零 Hook | 通用核按本次 trace 绑定 quant、tx2gene、矩阵和 QC。每个启用矩阵的四分区闭合，`unknown` 为空。 |
| `hitrac-preprocess` | custom，`resume_capability: none`。核输入配对，冻结样本与执行 token 的映射 | N 个样本各两件原始 BEDPE，加一份原始 summary，共 2N+1 件。按样本核 PET 来源与汇总表的 15 项指标。两类 PET 均声明展示轨道。loop/domain 交接固定为 `blocked` 并记录缺件原因。 |
| `encode-chipseq` | Snakemake。核对照、assay 与重复拓扑，组装原生配置和样本表 | 按路线、命名空间和原生清单核齐条件产物，解释专有 QC 表。每条启用的样本或实验路线均须满足第 2、7 节。 |

**当前实现。** 编译器只登记 `standard` 和 `qualified` 两档资格，按动词锁定零个、部分或全部 Hook。`standard` 只允许零 Hook，`when_config` 仅限 `standard`。custom、Nextflow 和 Snakemake 可用 `output_mode: files`。Snakemake 在此模式下要求 `resume_capability: none` 和已准入的参数文件。允许按 S1g 为普通字节文件标注 `artifact_role`，不支持结构化表、上游清单映射、交接规则或轨道。Hook 不能代替驱动。

ENCODE Pack 独占 `genome_resources` 组装及 IDR、consensus、SEACR、raw/filtered 路由，Go 核不按 Pack 名或 assay 分支。保留两次计划重放和[第 4 节](#两个入口共用的动词分派)的权限、来源及限额检查。已声明的 Hook 必须执行，失败不得回退。执行、重型文件的流式核验、取消、续跑、发布与 CURRENT 切换均由 Go 控制面掌握。

### workflow.yaml 字段

v1 接受单个 UTF-8 YAML 文档，只用 JSON 数据模型。重复键、别名/合并键、自定义 tag、未声明字段均为编译错误。路径为包根相对 POSIX 路径，工程入口相对锁定的上游树，产物相对本次 Attempt 的结果根。禁止绝对路径、空段、点段、符号链接和远程 include。宿主安装路径只出现在部署端。顶层可省略 `review_only`、`hooks`、`handoffs`、`tracks`。后三项分别默认为 `{}`、`[]`、`[]`。下表含 G2 目标字段。

| 字段 | 类型与验收 |
| --- | --- |
| `api_version, id, version, name, qualification_tier` | 协议常量 `helixweave.io/v1`；小写短名 `^[a-z][a-z0-9-]{0,63}$`；SemVer；显示名；`standard\|qualified`。同一 id/version 只能对应一个锁。 |
| `review_only` | 仅核对的副本在生成时写布尔值 `true`，另起修订，由声明文件摘要绑定。执行版省略此字段，仍需站点授权。 |
| `upstream` | 对象 `{name, release, revision, license}`，分别为来源、版本、固定提交和 SPDX 标识。Nextflow 可用 `git_root` 指定包内只读源码目录，见下文 S2e。 |
| `engine` | `{driver, entrypoint, runtime_profile, resume_capability, output_mode?, samplesheet}`。driver 为 `nextflow\|snakemake\|custom`，profile 为部署别名，resume 为 `nextflow\|snakemake\|none` 且须与驱动相容。custom 只用准入的固定程序和参数形状。Nextflow 强制第 5 节的 trace，可用 `processes` 声明完整进程清单，见 S2f。 |
| `engine.samplesheet` | `{format: csv\|tsv, upstream_schema, expose_columns, path_columns, column_map?, internal_columns?}`。输出按暴露的原生列序。`column_map` 将规范键一对一映射到原生列名，缺省同名。`internal_columns` 仅用于归属、绑定和校验，映射为 null，不写入原生表。拒绝重名、未知列、内外列重叠和未绑定的路径列。 |
| `schema` | `{upstream_params, sections, locked_params}`。每节 `{id, title, expose, defaults?, overrides?}`，expose 为原生参数名数组，defaults 只给暴露键，overrides 只缩窄枚举/范围。locked_params 是固定、型别正确的机器值。 |
| `reference` | `{contract, bind_params, bind_flags?}` 或 `null`。注册契约定义槽类型 `file\|directory\|prefix`，`bind_params` 从槽映射到原生参数名。行级 `reference_id` 只选择已准入版本。 |
| `outputs` | `{required_anchors, artifacts}`。无条件必需的相对路径可列为空数组。每条规则含 `{role, glob, scope, cardinality, format_profile, artifact_role?, inventory_id?, manifest_output_type?, when_config?}`。具体 role 唯一，scope 为 run/sample/experiment。具备显式进程清单的 Nextflow 运行级产物可另设 `run_tag` 和 `task_path`，见 S1e。每个适用 owner 的 `one\|optional\|many` 分别为 1、0..1、0..n。format_profile 引用锁定的词典。 |
| `qc` | `{dictionary, sources}`。dictionary 是包内版本化 JSON 词典的相对路径，sources 为 `{role, reader, selector}` 数组。reader 限 `tsv`（严格 TSV）或 `multiqc`（白名单表）；selector 为字面表/列名。词典声明样本键、列型、单位、量纲、分母、范围、缺测策略及所引用 format_profile。 |
| `hooks` | 以第 4 节动词为键，每项 `{interpreter, entry, timeout_s?}`。入口相对 Pack，别名由部署授权。standard 要求空集。 |
| `handoffs` | 每项 `{profile, required, include_roles}` 或 `{profile, required, include_artifact_roles}`。profile 唯一，选择器择一，后者编译成公开的具体角色集。第 3 节规定成员和缺件行为。 |
| `tracks` | 每项 `{source_role, content_format, converter_id}`。须引用可封存的具体角色，格式、索引配对和转换器须获准。仅有分类不生成轨道。 |

以下 G2 声明示例只展示一类观测文件及输入映射。G1 编译器尚不支持新增字段。生产 bulk 配置须补齐第 2、3 节的矩阵、量化、证据与词典条目。安装包携带示例引用的 schema 和词典，镜像与参考由部署者绑定。

```yaml
api_version: helixweave.io/v1
id: bulk-rnaseq
version: "1.0.0"
name: Bulk RNA-seq
qualification_tier: standard
upstream:
  name: nf-core/rnaseq
  release: "3.26.0"
  revision: e7ca46272c8f9d5ceee3f71759f4ba551d3217a4
  license: MIT
engine:
  driver: nextflow
  entrypoint: main.nf
  runtime_profile: offline-rnaseq
  resume_capability: nextflow
  samplesheet:
    format: csv
    upstream_schema: upstream/schema_input.json
    expose_columns: [sample, fastq_1, fastq_2, strandedness]
    path_columns: [fastq_1, fastq_2]
    column_map: {sample_id: sample}
    internal_columns: [library_id, lane_id, layout, reference_id]
schema:
  upstream_params: upstream/nextflow_schema.json
  sections:
    - id: trimming
      title: Trimming
      expose: [min_trimmed_reads]
  locked_params: {aligner: star_salmon}
reference:
  contract: rnaseq-reference-v1
  bind_params: {fasta: fasta, gtf: gtf}
  bind_flags:
    annotation_style: {slot: gtf, param: gencode, true_value: gencode, false_value: ensembl}
outputs:
  required_anchors: []
  artifacts:
    - role: salmon_quant
      artifact_role: primary_result
      glob: "star_salmon/{sample}/quant.sf"
      scope: sample
      cardinality: optional
      format_profile: salmon-quant-v1
qc: {dictionary: contracts/results.json, sources: []}
hooks: {}
```

词典是数据文件，固定外形为 `{version,formats,metrics}`。formats 按 format_profile 映射到 `{media_type,encoding,entity_level,unit,scaling,reader,columns,visibility}`；columns 为有序 `{name,type,unit}` 数组，type 取 string/integer/decimal，visibility 取 public/private。静态 reader 名称从编译器已实现的格式注册表解析；增加科学算法须另审，未知 reader 编译失败。metrics 按 metric_key 映射到 `{source_role,selector,owner_column,value_column,quantity,unit,scope,denominator,missing_policy}`。selector 为 TSV 的表名或 MultiQC 白名单内的表名，owner_column 在 run scope 时为 null；列以精确标签选择，denominator 用约定的量名或 null，missing_policy 取 missing/not_applicable/required。遇到 required 来源缺失或发现同一语义坐标两次即失败。选择的 metric 必须有同 role/selector 的 qc.sources，源 role 对应 outputs 的 public 或 private 文件；private 的公开证据需在核中按列脱敏、重新封存并赋独立 ID。

格式 reader 与 QC 读表器分开。G2 按需登记 `json/text/bed/narrow_peak/broad_peak/bedpe/bam/bigwig/salmon_quant/matrix/nextflow_trace` 等固定读法，只有无需列的格式可用 `columns: []`。PDF、HTML、ZIP 和日志最多做有界类型与大小检查。重型核验见第 4 节。QC 仍按 `tsv/multiqc`、selector 和词典列取值，不执行表达式。

### S1b 的可执行子集

- 默认 custom 保留单份 stdout 和 1.1 词典。显式声明 `engine.output_mode: files` 的 custom 使用 1.2 词典，按已确认顺序给去重样本分配 `s000001` 起的 token，写入引擎样本列。工作台和 QC 保留原 ID。仅在该模式下允许第 2 节约定的含空格 ID。实验使用确认的 `experiment_id`。控制端按词典展开唯一静态路线的 `one` 成员，样本和实验占位符分别取 token 和实验 ID。每个 Run 最多 4096 件，路径最多 32 段。没有锚点也须核齐成员。动态 glob 和条件路线另行准入。
- 仅命名输出模式从本次 custom 独占创建的 `cache/launch/<attempt>/results/` 逐件收取，不扫描其他目录。该驱动禁止 resume。运行级 ID 为 role，样本或实验级为 `role.token` 或 `role.experiment_id`，非法或冲突即拒绝。完整 conformance 的 `engine.outputs` 为同序的 `{output,role,artifact_id,golden}` 数组，隔离夹具只导出 16 MiB 内且最多 256 件的小型结果集合。大文件压力测试经真实 runner 入口执行。
- `reader: bytes` 仅限 `application/octet-stream`、identity、空列。只证明字节完整性，不提供格式或科学资格，禁止用作 QC 表。宿主内置校验器 `helixweave-sha256` v1 随流计算，身份为运行中二进制的 SHA-256。控制面在首次 Hook 前独占记录本 Attempt 的整组证明摘要，重验必须一致。1.2 的 `lock.json` 保存本次排空回执摘要、校验器摘要、冻结计划摘要和逐件脱敏证明。离线核对证明与原件、词典、计划及代身份的一致性。证明不代替外部可信根。
- 共享 TSV 的 run 角色用 `owner_evidence_role` 指定同格式、同列顺序的逐 owner 独立 TSV 角色。独立表的路径在启动前冻结，每件恰有一行。汇总表的所有度量须共用一个 selector、scope 和字符串 owner 列。每行按 token 或实验 ID 找到唯一 owner，再与其独立表逐列核对。此对照只验证归属，度量仍只从汇总表取值，保留该表唯一的来源 ID。禁止合并多来源度量。
- `samples.json` 在 1.2 保存有序样本与去重的 owners。按该文件和锁定词典重建 Hook 的 `plan`，交叉核对路径、角色、范围、owner 及 ID。只有声明的 TSV 可进入 Hook 临时只读视图。证明经请求传输，受同一请求上限和合计预算限制。大原件始终只传描述符及证明。

**参数所有权。** 编译器检查 `expose`、`locked_params`、`reference.bind_params` 和 `reference.bind_flags` 的目标互斥、目标键确实存在。表单、CLI、导入、确认运行和 Hook 返回的计划均走同一检查。用户只可提交投影内的有型字段；runner 独占样本表、输出/缓存目录、profile、配置、resume、执行器、插件和容器。全局封锁 `input`、`outdir`、`-profile`、`-c/-C`、`workDir`、`resume`、`custom_config_base`、`publish_dir_mode`、`extra_*_args`、`executor`、`plugins` 及驱动等价拼写（包括前导横杠、大小写和连字符/下划线别名）。保留键连 locked_params 也不可占用。未知嵌套键、重复/别名歧义、用户路径占参考槽、参数串透传均拒绝；返回 `UPSTREAM_PARAMETER_CONFLICT` 和字段路径。填入平台接管值、从受控绑定解析路径后，再按原生方言验证完整引擎输入。调用一律为固定 argv 和数据文件。

检查递归覆盖对象、数组元素和引用展开后的属性。ENCODE 使用封闭的原生投影，连同 `tool_parameters` 下的 `extra_args`、`extra_*_args` 一并封锁任意参数串。拒绝外部 `control_bam`。`bowtie2_index` 只从样本获准的参考槽派生。后两者均不得出现在 `expose_columns`。例如 `column_map` 可把 `experiment_id`、`control_sample_id` 分别映到 `experiment`、`control_sample`，不改变其确认身份。

**编译。** `helixweave pack compile <pack-dir>` 读取声明、登记在包内的原生参数/样本 Schema 和词典。按 `$schema` 选择 Draft 7 或 2020-12，按本地资源的 `$id`/指针解析引用，全程离线。每个原生 schema 先按自己的 metaschema 验证。从 definitions/$defs 与 allOf 的分组取白名单字段，保留 required、型别、枚举、数值界限及原生组合约束；上游私有 UI 注解只可按已知语义投影。对投影字段无法等价表达的断言、引用缺失、循环展开、重名或不相容 allOf，报字段和源指针后失败。原生校验始终保留。不把 Draft 7 文件仅改名为 2020-12。[JSON Schema 2020-12 方言差异](https://json-schema.org/draft/2020-12)

对 nf-core 的 `fa_icon, help_text, hidden, errorMessage, meta` 和分组 `default` 逐项允许已知的注解语义，投影或去掉展示信息。`format, exists, mimetype` 若约束输入，须由原生验证或受控文件准入等价执行。未知断言、开放嵌套透传或无法等价投影的组合仍阻断编译。

输出供签入的 `workbench.schema.json` 是单个 Draft 2020-12 schema，顶层必有 `config, samples, options` 三属性，config/options 和样本行封闭。样本列支持 string、integer、number，枚举/界限随列保留；SE 的 `fastq_2: ""` 在工作台往返保留，CSV 渲染为空单元，原生 schema 对未提供的可选 R2 按缺省列校验。配置分组/显示条件为 UI 注解，加载已有草稿不得删除隐藏值。固定生成器版本、按 RFC 8785 的对象键序、缩进（2 空格）、UTF-8/LF 和一个末尾 LF，数组保序。`contract_sha256` 是输出文件原字节 SHA-256（小写 hex，独立写入 Pack 锁，避免自引用）；锁另绑定 Pack 声明、词典、hook、两份原生 schema 及其引用的身份。编译器以临时文件完成整组输出后再安装；语法或契约失败须非零退出，旧锁与 schema 仍可用。两次编译须字节相等，上游升级重编后通过 `git diff` 审查，启动时核锁，漂移拒载。

**作者写出。** 默认编译只向标准输出打印 JSON。作者在本地可写的工作副本上执行 `helixweave pack compile <pack-dir> --write`，得到相同的 JSON，并将编译器生成的原始字节写入包根。可与 `--json` 同用。两个目标不得是链接、目录、编译输入或引擎入口。编译和两份临时文件的准备都成功后，依次替换 `workbench.schema.json` 和 `pack.lock.json`，锁最后生效。重复编译相同输入得到相同字节。

两次文件替换各自原子完成。进程中断留下的缺件或混合版本须由 `pack conformance` 和部署加载时的原字节比对拒绝。确认源文件后重跑 `--write` 即可恢复。写出不改变站点批准的锁摘要，也不直接更新运行中的服务。

**S1c 输入确认。** `expose_columns` 和 `path_columns` 写原生名，表单、扫描、CLI 和快照使用规范名。未映射的列同名。映射后的值须同时满足 Intake 规范身份约束和原生列约束。两类重复号必须为 0 至 9007199254740991 的整数，assay 必须是合法标识符。更名仅从规范身份列或读端列映射到原生列，普通扩展列同名。每份表的读端来自同一受控根，避免不同根下同名相对路径产生歧义。内部列可省略映射或显式映射到 null，限 Intake 身份字段及 `reference_id`，不得同时映射为原生列。读端列绑定到 `fastq_1`、`fastq_2`，不依赖声明次序。R1 必填。原生 schema 要求 R2 时，即使没有文件名正则也要提交非空且可打开的第二端。仅可选 R2 允许 SE 空值。填写元数据保留配对，禁止把已确认的文件凭证移给另一行或读端。可选字符串列的空串在编辑中保留。准入、签发比对、Hook、原生行校验和样本归属均按未提供处理，仍写空单元。未填写的可选实验归属为 null。对照双方须填同一非空实验，跨 lane 归属须一致，声明了逐行参考的表仍须逐行绑定。新登记的受控输入在具名输出模式下按显示名投影，替换样本和对照 token 后核原生约束。未登记受控输入的旧 Pack 保留原有输入投影，切换输出模式不会改变输入契约摘要。

`file-path`、`directory-path`、`path` 和 `exists` 只可用于受控位置。参考的 `text/plain` 检测前 512 字节的 MIME（gzip 先解压取样），平台的 `text/csv` 要求实际生成并验证 CSV。原生 `input` 的 `schema` 指声明绑定的本地样本契约，禁止外部读取。站点提供引擎参数时，确认、重放和 conformance 按同一组获准值核对原生 schema，受控快照的确认摘要绑定这组值。未提供引擎参数时，输入校验可用平台相对路径预览必填 `input`、`outdir`。占位值不能填入执行计划。绑定参考槽的计划必须通过站点批准的参数文件交付全部参考参数。计划成员遵循执行器的单段文件名规则，不得覆盖 `envelope` 或 `nextflow.config`。有参考槽、站点引擎参数或生效的可配置参数（含默认值）时，若只有样本表通道，完整 conformance 拒绝，预检返回 409，计划文件和 Attempt 均不创建。仅使用 Pack 锁定常量的旧入口可以只交样本表。预约前再次检查布局和参数文件。不能表示的多参考计划也在预检拒绝。

**Nextflow 启动目录（IRENE-495）。** 驱动在每次启动和恢复前准备好受控的启动目录。Nextflow Pack 可在 `schema.locked_params` 中用字面量 `"."` 指向该目录，仅适用于原生格式为 `directory-path` 的参数。编译时按原值匹配，保留原生校验和参数所有权规则。不得将 `"./"`、其他相对路径、绝对路径或 URL 作为目录常量。该规则不适用于 `file-path`、`path`、表单默认值或 `EngineParams`，不扩展参考槽、挂载或运行时参数接口。

部署用单个 `Reference` 或逐行选择的 `References` 数组，二者互斥。版本 ID 在登记集合内唯一。复合登记增加 `slots` 对象，以槽名为键，值为 `{kind,relative_path}`。成员按槽名和相对路径升序排列，目录精确覆盖所有普通文件，前缀取同一前缀下 1–4、rev.1–2 六件同族 bt2 或 bt2l。旧登记无 `slots` 时每槽只允许一个文件。快照按样本首次使用顺序收录所选版本和完整成员，行内 ID 仍保留。实验和对照不得错绑参考。

**文件槽的附属成员（S2h）。** 显式声明 `slots` 时，每个 `file` 槽须有且仅有一个与槽路径相同的主文件。管理员可在有序的 `members` 中为同槽逐件登记 `companion: true` 的普通文件。只有主文件提供原生参数路径、接受槽的格式检查并可携带 `metadata`。附属文件同样核对路径、大小、SHA-256 和文件身份，随所选修订进入参考闭包和确认快照。驱动建立只读启动视图时将其作为选中输入交付。缺少主文件、出现多个主文件或附属文件带有元数据时拒绝登记。无 `slots` 的旧登记、目录槽和前缀槽不接受附属文件。省略该标记时原有成员的编码和摘要不变。

**参考元数据与布尔参数（S2c）。** `reference.bind_flags` 以元数据字段名为键。每项指明原生格式为 `file-path` 的已绑定文件槽 `slot`、原生布尔参数 `param` 和两个不同的字符串 `true_value`、`false_value`。编译时两个结果都必须符合原生约束。声明的字段来自操作者登记的该槽唯一主文件的 `metadata` 对象，按原拼写精确匹配。缺少、未知、多余、位置错误或相互矛盾的声明均拒绝。目录和前缀不能提供该值。字段名与路径槽名分开，最多 32 项。操作者的部署清单与夹具共用严格 JSON 解码，拒绝未知结构字段和同一字段的重复赋值，保留原有纳秒时长格式。参考闭包仍对整个有序成员数组做 JCS 和 SHA-256，包含这些元数据。变更应登记新修订。未使用时省略 `metadata`，既有成员清单和锁的字节保持不变。

声明布尔参数时每次确认只可选择一个参考版本。草稿、输入参数、样本列和引擎选项都无权填写该字段或结果。确认从当前准入清单取值，将来源成员和 `derived_params` 中的实际布尔值一并存入私有快照的参考项。重放从登记版本重新派生，与整份快照参考项及确认摘要比对，再核对参数文件。换用另一版本须重新确认。旧快照不可自动补值或借用新版本的证据。Bulk 只接受 `gtf` 成员 `annotation_style` 的 `gencode` 和 `ensembl`，依次产生 `gencode=true` 和 `gencode=false`，没有缺省值。用相同文件、不同注释类型验证两种结果和旧记录隔离。

工作台和 `validate --issue-snapshot` 共用确认。受控输入的私有快照 v2 另存读端凭证及绑定、确认摘要，摘要覆盖 Pack 锁、原生表字节摘要和参考成员文件身份，快照摘要覆盖整份记录。草稿保存与重读保留纳秒时间和 inode 精度。预检及预约前从快照重新打开文件，核对成员清单、文件身份和渲染结果。读端重算 SHA-256。只读参考在每次登记时全量核摘要，之后重开文件比对设备、inode、大小、mtime、ctime 和已登记摘要。读取私有计划时先还原参考清单的 JSON 字符串转义，再按快照规范字节核对，保留成员顺序和数字精度。旧版快照缺少受控绑定时须重新确认，公开结果词典版本不变。离线 `pack conformance --inputs-only` 以夹具目录为授权根，正例可用 `samplesheet_sha256` 核对两次渲染。

**S1d 原生计划。** 站点的 `PlanFiles` 决定两个单段文件名。`EngineParams`（夹具中为 `engine_params`）仅能提供原生 schema 中的 `input` 和 `outdir`。前者须等于获准的样本表路径，具名 custom 的后者固定为 `results`。custom 在标准输入接收同一份样本表，在启动目录的 `plan/` 读取获准文件，固定 argv 不接受 Hook 追加参数。内置预检渲染一次。完整 conformance 的引擎用例和显式 plan Hook 各自独立生成两份计划，比对写入字节，外部 Hook 还须比对规范响应。预检中断后，恢复程序在把 validating 改为 planned 前按原任务所有者的冻结快照核对计划。快照归属异常或计划内容不符转 failed。若数据库外键已损坏，完全缺失快照的任务保持 validating 并留待修复，不影响其余任务恢复。恢复不重跑 Hook，正常预检不增加重放。启动预约前仍按快照核验，避免恢复之后的文件变化被遗漏。旧的未封存计划须重新预检。

custom 引擎只读访问启动目录的 `plan/` 与 `cache/config/`。本地执行在独立用户和挂载命名空间内建立只读绑定，启动引擎前撤销挂载能力。要求站点允许非特权用户命名空间和 `mount_setattr`，建立失败则拒绝执行。Docker 和 Apptainer 分别使用只读挂载。启动前应用控制卷的缓存封存记录，逐一比对副本与缓存文件名和 SHA-256，副本排除私有 `envelope`。按 Attempt 另存启动目录和各文件的身份摘要。排空后、原件冻结前重开两处目录，核文件集合、设备、inode、mtime、ctime 和内容。任何漂移均停止发布，重启和显式重验也不能重建摘要。

参考槽按 `bind_params` 目标的原生类型交付。字符串表示全表单个绑定，字符串数组按确认行序逐行提供路径，重复 lane 也占一行。数组要求行级 `reference_id` 和具名输出。Hook 的 `reference` 以槽名为键，提供相同的标量或数组。声明 `bind_flags` 时还按字段名提供已选元数据字符串。注册根和未选择的版本不会进入请求。宿主按确认行重建每项，核原生 schema、已暴露值、默认值、锁定值、路径及逐字节样本表。使用单一版本的参考标记（`bind_flags`）或执行配置把参考绑定到单个参数时，若多行选用不同修订，`validate` 在 `shadow` 和 `issue_snapshot` 阶段均返回 `valid=false`，提示 `SINGLE_REFERENCE_REQUIRED`，保留草稿且不发快照。旧版仅确认输入、没有参数计划的站点保留其快照语义。预检仍须拒绝多版本标量槽。

**声明的上限。** 禁止通用条件或循环 DSL、表达式求值、模板、任意命令和递归脚本。新增科学语义须先修订并复审词典。仅标准路线可使用 `when_config: {with_umi: false}` 这类非空平铺映射。每项只能将已暴露或锁定的标量键与同类型常量比较，全部相等才适用。以确认后的有效配置判定，缺值或类型不明拒绝。禁止 `when`、`all/any/not`、派生组学谓词、`inject_genome_resources` 和 `{analysis_root}`。同一路径的规则须在编译时能证明互斥，例如某一共同键取不同常量，否则合并角色或收窄路径。ENCODE 仅声明互不重叠的静态 glob 和 `optional/many`，由 `extract` 根据已冻结的路线与原生清单检查条件必需件。

glob 只允许字面段、段内 `*` 和 `{sample}`、`{experiment}`。占位符从对应 scope 的冻结映射展开，结果根前缀不写入 glob。运行时只匹配本 Attempt 认证的成员，限制深度、文件数和字节数。按精确后缀、有效 layout 和任务 owner 排除前缀误认，例如 `S` 不得认领 `S1_raw_fastqc.zip`。仍有歧义或重复认领则拒绝。`required_anchors: []` 只表示没有无条件锚点，不能跳过结果核验。

`pack compile` 逐段比较具名输出路径。确认最多接收 2,000 行，按首次出现顺序为不同样本分配 `s000001` 至 `s002000`，重复 lane 复用执行名。固定文件 `salmon.merged.tx2gene.tsv` 可与 `{sample}/quant.sf` 并存。同一位置的 `s000001` 会占用样本目录，`s000001/quant.sf` 会重名，两者均拒绝。条件和路径都无法排除冲突时，编译失败，`--write` 也不创建或替换锁与表单。

**同一位置的动态路径段（IRENE-446）。** 每个 `{sample}` 展开为 7 字节。若两个段展开后的字节数都固定且不同，就能证明互斥。例如 `{sample}.Log.final.out` 与 `{sample}/quant.sf` 的第一段必定不同，两种声明顺序均可编译。含 `*` 或 `{experiment}` 的段不按宽度排除冲突。仅目录层数不同也不足以证明互斥。`{sample}` 与 `{sample}/quant.sf` 仍冲突。此判断只用于编译，运行时仍按 S1e 逐件核对来源。

## 2. 五类通用科学不变量与外部 Intake 边界

`internal/pack` 在准入时校验跨行与词典约束，`internal/bundle` 在封存前对实际文件重复验证结果约束。第 1–5 项是 Go 核拥有的通用科学不变量；第 6 项只定义外部 Intake 插件边界，不计入核心不变量，也不在核心硬编码任何上游历史版本。以下拒绝都带稳定的 code、作用域与脱敏的证据 ID。引擎退出 0 仍须通过封存检查。

1. **样本与读端。** 每个 read binding 全局唯一占用，检测同一路径、同一实际文件的别名及 R1/R2 互用。重复 sample_id 只允许为同一生物样本合并技术 lane；(library_id,lane_id) 在所属样本唯一，assay、实验、生物重复、角色/对照、layout、strandedness 与参考一致。PE 两端成对，SE 保留空 R2，UMI 丢端后另记有效 layout。冲突定位到两行。两 lane 同 owner 合法，两行复用同一 FASTQ 拒绝。
2. **矩阵成员。** 对每个预期矩阵及路线单独取输入样本集合 S。先读真实 TSV 表头，严格核注释列、顺序、重复列和列宽，用锁定映射一对一解析样本列。其成员即 `published`。对 S 的剩余样本，只有该阶段的同定义观测与阈值能证明排除时，才记 `excluded_trim` 或 `excluded_mapping`；剪切先于比对。缺来源、阶段冲突或无法解释者记 `unknown`。四组互斥且并为 S，`unknown > 0`、表头出现外来成员或证据矛盾均阻断发布。剪切告警表以 `<=` 收录，实际淘汰用 `<`。比对告警表与该阶段的过滤均用 `<`；等于阈值者不得列入 fail_mapped_samples。两条路线中，有真实矩阵列的等号样本均为 published，低比对告警也可能保留 STAR/Salmon 列。全员剪切淘汰可合法无矩阵，必须逐人有证且发布空成员声明；有应存活样本却缺整张矩阵须拒绝。矩阵间成员可不同。[阈值证据](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/bulk_rnaseq/status_evidence.py)
3. **MultiQC 身份与缺测。** 锁定 MultiQC 1.33、nf-core 配置和 159 个 literal 的顺序，依次运行 nf-core extra_fn_clean_exts（相应截断/移除动作）、默认 fn_clean_exts、fn_clean_trim、全局精确名替换。对 canonical、PE 的 `_1/_2`、UMI 后读端、FASTQ simpleName 建全 Run 的 (sample_id,mate) owner 表；规范名被改写、替换失效或撞 owner 均拒绝。分组表 `S Read 1/2` 单独按读端核验。只读有界、已登记列的 TSV/MultiQC 表，缺键/缺工具为 missing 或 not_applicable，实测 0 才写零。原始 MultiQC HTML、JSON、日志及来源路径默认私有；公共交接只含经白名单投影、可复核的证据。Tier 1 放弃 FastQC ZIP/STAR 日志的二次重算；无法得到同定义过滤证据时保留未知并按第 2 项阻断。[身份顺序与基线](bulk-rnaseq-adapter-decision.md) · [结果词典](../../contracts/nfcore_rnaseq/results-contract-3.26.0.json)
4. **参考注册表。** 操作者在只读 `reference_root` 登记 `name,version,assembly,contract,closure_sha256` 和有序成员 `{slot,relative_path,size_bytes,sha256,metadata?,companion?}`。`closure_sha256` 是整个有序成员清单按 JCS 编码后的 SHA-256。绑定只能选择登记版本。系统从卷根打开成员，核对文件身份、成员值、索引家族与所选路线。FASTA 内容摘要、索引闭包和 assembly 各有其含义。替换同名同长度成员、混用版本、缺少消费者实际打开的 sidecar 均拒绝。重试绑定同一参考闭包。每个文件槽核对唯一主文件。显式声明 `slots` 时，还须核对该槽中标记为 `companion: true` 的每个附属文件。只有主文件提供槽值和元数据。目录按有序递归成员清单核对，前缀按同族完整文件集核对。注册和 `doctor` 执行第 7 节的参考字节与派生关系核验，运行时复核 `closure_sha256` 和实际打开的文件身份。样本的 `reference_id` 在同一样本所有 lane 上一致。
5. **产物与度量。** 每个 role 的词典锁定 scope、entity_level、unit、scaling、基数与源格式，按真实文件核类型、列、数值域及来源链。Salmon NumReads 是估计 counts（PE 按 fragments），gene TPM、scaledTPM/lengthScaledTPM、raw counts、长度表各有独立语义；featureCounts 的 biotype QC 不能充当 gene integer count 矩阵。STAR 百分数须核分母，转换为 Decimal fraction；有符号 RSC 和 ratio 保留各自值域。协议未知时保留 null，禁止从 SE/PE 推出 full_length 或 three_prime。
6. **外部 Intake 插件契约（非 Go 核心通用不变量）。** `omics-intake` 的历史 0.2/0.3 格式、摘要和字段分派全部由仓外修订后的 Intake 插件识别并转换为标准 `IntakeDraftV1`；Go 核只验证统一草稿的封闭结构、opaque `file_ref`、样本身份和人工确认 revision，不内置历史版本哈希或条件分支。插件对未知输入版本 fail-closed，保留 `role: null` 证据缺口，禁止默补 treatment；需要角色的路线由用户补证后再确认。插件可交付只含来源 ID 的未绑定草稿。已选择的本地文件必须通过本站签发的 opaque `file_ref` 对账，必需读端完成受控绑定后方可确认。导出 ready、严格校验 runnable、本地文件准入仍是三项独立事实。这与 `rnaseq-downstream` 在仓外反向适配标准 Bundle 的解绑方式一致。[导入边界与旧格式退役记录](omics-intake-bundle-consumption.md)

### 计划、归属与必需件

- 按确认的样本建立有序 `sample_id ↔ execution_token` 双射，多 lane 归并到同一 owner。计划在启动前冻结此表、实验及成员、有效读端、参考身份、路线和预期成员，连同输入、Pack 锁及计划文件摘要绑定到 Run。恢复、重验和续跑重用原计划，禁止根据实际产物倒推预期集合。
- Hi-TrAC 允许 1–255 个 ASCII 字母、数字、点、连字符、下划线或 U+0020，拒绝纯空格、`.`、`..` 及其他字符。`A B` 和 `A B ` 是不同的 ID。Intake、Hook 响应、QC 和 Bundle 逐字节保留，磁盘路径只用 `s000001` 等安全 token。不得放宽 ArtifactID、实验 ID 或路径准入。[样本契约](../development/hitrac-preprocess-contract.md)
- 以 `(role, scope, owner, relative_path)` 核对每一件。owner 分别为本 Run、确认的样本或实验 ID。路径相对结果根，按第 4 节消除视图前缀。先展开适用的 `one`、锚点和各路线必需件，再对照候选及抽取结果。依赖执行结果的集合只许由约定的阶段证据或已验证的原生清单细化。缺必需件、错 owner、重复路径或 ID、多个认领者、越界认领均停止发布。`optional/many` 不能豁免已确定的必需件。仅比较件数无法发现等量错配。
- 单 owner 来源严格核其 scope。共享的 run 级 summary 或 MultiQC 表可支持多个样本，须按 `selector + owner_column` 逐行回查冻结映射、任务或独立来源证据，必要时再核 mate。按词典 `value_column` 读值，校验量纲、分母和数值域。按逻辑行键与预期成员对齐，禁止依赖行序。缺必需行、重复行、陌生或对调 token、跨样本借值均拒绝。各样本保留**同一份**来源 ID。Hi-TrAC 的 16 个物理字段为样本索引和 15 项指标，索引必须与该样本两件 PET 的独立核验值相符。

### 原表计数与逐样本记录核对（结果词典 1.9）

在 1.6 的具名交付与执行锁 4 上，新增以下显式声明。旧版读法和锁不变。Pack 改声明须换版，结果词典与锁一起核准。

- 固定 run 级 TSV 的 `blank_sample_index: true` 仅允许第一物理列的表头为空，且必须为空。该列仍有非空逻辑名、类型 `string`、单位 `id`，所有指标的 `owner_column` 都指向它。其余列仍按原顺序逐字节匹配。列可声明 `header_integer: {prefix, param, suffix}`，物理列名为两段字面量之间插入生效整数的规范十进制文本。仅允许已暴露或锁定的整数，按原计划将所用键存入 `samples.json` 的 `selection.config`。不执行表达式。
- 每项必填样本计数用 `record_count_role` 指定独立的 `sample` 级固定单件，不能混用 `owner_evidence_role`。按本次计划中的 token、路径、角色和原件摘要核归属，逐样本核对记录数。仅汇总表是 QC 来源。缺测、错配、重复或陌生 token 均拒绝整批。验证器与执行回执、原始表头、记录数和原件摘要一并绑定，离线从同代原件重算。
- `reader: bedpe` 读取 gzip 原件，逐行校验十列、两个非空半开区间、名称、0–255 整数分数和两个方向，按 `score_min_param` 核对分数下限。每行一条，允许重复，拒绝空文件、损坏流与超过 64 KiB 的行。两端展示锚点不参加计数。已核过的 BEDPE 展示轨道按需准备，避免为展示再次扫描原件。
- Hi-TrAC 仅声明 `all_pets` 和 `no_bg_pets`。整行换序保持各样本数值，单换标识、借值、表头阈值与计划不符，或用旧副本替换原表均须拒绝。其余 13 列不发布。文件归属和计数一致性不能证明等长文件的上游内容来源，逐 PET 溯源与真实运行另验。

## 3. BundleHandoff v1 与 IntakeDraft

### JSON 记录与引用

一个交接固定 `(run_id, attempt_id, generation_id)`。代根下有 `bundle.json`、`artifacts.json`、`samples.json`、`qc.json`、公开验证词典 `result-contract.json`、执行快照 `lock.json` 及最后写入的 `manifest.json`。草稿在控制面，有自己的 revision。JSON 用 UTF-8，拒绝重复键、非有限数及未知版本。正式文档采用 RFC 8785 canonical JSON；读者核对存储的原字节，不得重排后计算摘要。下面为封闭记录类型；全字段必填，`T?` 表示值可为 null，`[T]` 为有序数组，`Map(K,T)` 为以唯一 K 为键的对象。ID 为非空稳定字符串，H 为 64 个小写十六进制字符，N 为非负安全整数，数值文本 Decimal 见第 4 节。Bundle 内的路径为同代相对文件名。Scope 为 `{"kind":"run"}` 或 `{"kind":"sample|experiment","id":ID}`（竖线表示二选一）。[RFC 8785](https://www.rfc-editor.org/rfc/rfc8785)

```text
bundle.json  = {kind:"BundleHandoff", schema_version:"1.0", run_id:ID, attempt_id:ID,
                generation_id:ID, engine_exit_code:0, pack:Pack, reference:Ref?,
                documents:Documents, handoffs:[Handoff]}
Pack         = {id:ID, version:string, qualification_tier:"standard"|"qualified",
                contract_sha256:H, lock_sha256:H}
Ref          = {name:ID, version:string, assembly:string, closure_sha256:H, source_artifact_id:ArtifactID?}
Documents    = {"artifacts.json":File, "samples.json":File, "qc.json":File, "result-contract.json":File}
File         = {size_bytes:N, sha256:H}
Handoff      = {profile:ID, status:"ready", member_artifact_ids:[ArtifactID]}
             | {profile:ID, status:"blocked", reason_codes:[ID]}

artifacts.json = {kind:"Artifacts", schema_version:"1.0", artifacts:[Artifact],
                  matrix_membership:[Membership]}
Artifact     = {id:ArtifactID, role:ID, scope:Scope, path:string, media_type:string,
                encoding:"identity"|"gzip"|"bgzf", size_bytes:N, sha256:H,
                producer:{name:string,version:string}, format_profile:ID,
                source_ids:[ArtifactID], entity_level:ID, unit:ID, scaling:ID, details:object}
Membership   = {role:ID, artifact_id:ArtifactID?, published:[ID], excluded_trim:[Exclusion],
                excluded_mapping:[Exclusion], unknown:[ID]}
Exclusion    = {sample_id:ID, evidence_ids:[ArtifactID]}

samples.json = {kind:"Samples", schema_version:"1.0", samples:[Sample]}
Sample       = {sample_id:ID, assay:ID, experiment_id:ID?, role:"treatment"|"control"|null,
                control_sample_id:ID?, biological_replicate:N?, technical_replicate:N?,
                layout:"SE"|"PE", lanes:[Lane], metadata:Map(ID,string),
                assay_protocol:"full_length"|"three_prime"|null,
                analysis_status:ID, status_source_ids:[ArtifactID]}
Lane         = {library_id:ID, lane_id:ID, input_binding_ids:[ID]}

qc.json      = {kind:"QC", schema_version:"1.0", metrics:[Metric]}
Metric       = {metric_key:ID, scope:Scope, quantity:ID, unit:ID, source_artifact_ids:[ArtifactID],
                status:"measured", value_decimal:Decimal, qc_flag:"pass"|"warning"|"fail"|"unclassified"}
             | {metric_key:ID, scope:Scope, quantity:ID, unit:ID, source_artifact_ids:[ArtifactID],
                status:"missing"|"not_applicable", reason_code:ID}
```

`pack.lock_sha256` 指 Pack 准入锁，和代内记录运行事实的 `lock.json` 分开。交接字段 generation_id 指向 S2 执行锁的同一 generation。manifest 绑定 bundle、Documents 的每一项、执行快照、科学文件及 tracks 成员的相对路径、原字节数与 SHA-256；manifest 自身的摘要进入发布意图。bundle 仅向下引用 Documents，无循环摘要。公共快照只给逻辑身份/摘要，节点私有绝对路径由操作者持有。直接读盘的交接持 S2 generation pin 或复制该代到独立目录。

**静态规则与本次证据分开。** 代内 `lock.json` 的执行快照保留计划摘要、公开的 owner/token 和样本到参考版本及闭包摘要的映射、路线与预期公开成员、认证来源到产物 ID 的对应关系。多参考时 `bundle.reference` 为 null，按样本查该映射，禁止挑首个参考代表整代。投影只含离线复核所需的逻辑身份、数值及摘要，排除环境、原始 trace、私有路径、凭据和原始输入。工作台 schema 摘要相同也须独立核 Pack 锁和词典摘要。

**公开验证词典。** 编译器把本包公开结果规则生成到 `result-contract.json`，对 RFC 8785 原字节计算 SHA-256 并写入 Pack 准入锁。封存者按准入锁核对该文件后原样复制到代根，把字节数和摘要同时写入 `bundle.documents["result-contract.json"]` 与 manifest 的同路径成员。该摘要与工作台 schema 的 `contract_sha256` 各自绑定一个文件。

1.1 公开词典区分扩展记录，1.2 在其上增加必填的 `required_anchors`、各角色的 `glob` 及共享表使用的 `owner_evidence_role`，`bundle.json` 仍为 BundleHandoff 1.0。核实 manifest 和词典摘要后按词典版本选用一组读法。1.0 和 1.1 均禁止在词典中出现 `required_anchors`、在角色中出现 `glob` 或 `owner_evidence_role`、在 `samples.json` 中出现 `owners`。显式 `null`、空字符串或空数组仍视为字段存在。原词典 1.0 仍为封闭的 `{schema_version,roles,formats,metrics}`，每个 role 只含 `format_profile,scope,cardinality`。新词典的 `roles[role]` 为 `{format_profile,scope,cardinality,artifact_role}`，未分类时 `artifact_role` 为 null，`formats` 和 `metrics` 沿用第 1 节的公开定义，另投影 `handoffs` 的具体角色要求和 `tracks` 的来源、格式、转换器。保留所有公开可选项。私有源先转为独立的公开脱敏证据，公开指标只引用该证据的角色、表和列。编译时核引用闭包，词典中不含 Hook 或私有路径。

**1.3 具名输出选择。** 具名 custom 使用条件、可选、多件、段内通配符或参考时生成 1.3 词典。原有静态 1.2 及更早代按原版本读取。1.3 在角色中保留可选的 `when_config`，在 `samples.json` 增加 `selection`，只含参与比较的有效标量、已选参考版本到闭包摘要的映射及 plan 补充成员。1.3 在 `lock.json` 的 `frozen_plan.sample_rows` 绑定去重前的完整样本 ID 序列，保留每个 lane 的位置和重复次数。多个 lane 仍共用同一个 owner 和 token。离线验读拒绝增行、删行和行序变化，不写入私有路径。旧版拒绝选择字段，即使为空，原有冻结证据结构保持不变。离线从词典、样本与 selection 重建计划，和 `lock.json` 中的计划、来源、各件身份及摘要逐项比对。

每个未分支的固定角色使用 `default` 路线。条件、可选和多件角色以具体 role 作路线 ID，run 的 owner 用空串。固定 one 和锚点自动必需，plan 的 `members` 只能追加已授权的具体成员。按角色、执行 token 或实验 ID、相对路径升序对账。冻结计划、核对实际产物和离线验读时，按每条适用规则、scope 和 owner 独立统计匹配路径，通配符 one 也须恰好匹配一件。实验级角色与实验名均合法且拼成的 `role.experiment` 超出 128 字节时，内部 ID 使用 `experiment.` 加 `role`、一个零字节和原实验名拼接后的 SHA-256 小写十六进制。实验归属、原始路径与原有合法 ID 不变。many 的 ID 再附路径摘要前缀。最终产物 ID 全局唯一，冲突即拒绝。产物 ID 与其他角色同名时，该角色仍须独立满足基数要求。具名 QC 和独立归属证据仍须有唯一固定来源。先冻结必需集合，再从本次已排空的私有结果目录核对全部普通文件。可选和多件允许零件，已冻结成员不可缺少。禁止一件命中多个角色或 owner、文件与父目录同名、逃逸和未登记件。每次最多 4096 件，深度最多 32 段。S1d 只用合成 custom 入口验证，其他引擎的任务证据另行验收。

### S1f · 1.5 表格验证

具名输出使用以下任一新 reader 时生成 1.5 词典。`validation` 固定 `driver`、`validator_id: helixweave-tables` 和 `validator_version: "1"`。仅接纳站点 `TableValidator` 登记的同 ID、同版本和运行程序 SHA-256。夹具由本机 conformance 程序担当校验器。Pack 不能提交程序、路径、验证结果或可执行表达式。1.5 使用执行锁 3，Nextflow 继续要求完整的 1.4 任务、镜像和恢复证据，custom 按排空回执核验。1.0–1.4 不接收新证明、词典字段或矩阵成员记录，包括显式 null。

校验器对冻结的 UTF-8 TSV 一次读一行，同时核长度和 SHA-256。拒绝 CR、NUL、无表头、重复列、列宽不符、非法数值和超限。大表只向 Hook 提供描述符与受限的格式证明。每件新表证明绑定 Attempt、validator、回执、来源 ID、角色、scope、路径、字节数与 SHA-256。其 `format_result` 含 reader、profile、表头摘要、行数及该来源的度量。`tables_sha256` 同时绑定结果词典摘要、冻结计划摘要、全部证明、逐表归属、列说明和原始度量。验证结果在第一次结果 Hook 前固定。`bytes` 始终只有字节证明。离线重新读取原件并复算，核对全部成员、证明、度量与缺测。收件人仍须另行确认可信 manifest 摘要。

- `tx2gene` 为 run 级映射，默认严格两列，首列为 `transcript_id` 或 `tx_id`，第二列为 `gene_id`。仅下述 1.10 带注释声明可按原表增加第三列。`salmon_quant` 为 sample 级定量表，`tx2gene_role` 指定同代映射，`quant.genes.sf` 和 `quant.sf` 分别按 gene 和 transcript 原样核 ID。只接受依次为 `Name`、`Length`、`EffectiveLength`、`TPM`、`NumReads` 的五列，物理长度为非负整数，其余数值为非负十进制数。
- `matrix` 为 run 级单表。`columns` 只声明有序注释列，第一列是原样保留的特征 ID。基因矩阵首列须声明为 `gene_id`，转录本矩阵须声明为 `transcript_id`、`tx_id` 或 `tx` 之一。投递与离线验读均按声明逐字匹配表头，三种写法不可互换。其余实际列为执行 token，逐列反查确认样本。角色的 `matrix` 对象可指定 `quant_role` 核对每列特征和值，`trim` 和 `mapping` 分别指定 `metric`、`threshold`（有效配置键）及可选 `notice_role`。剪切用 reads，比对阈值用百分数。各表的排除独立计算，告警须逐人符合比较符，未知成员阻断发布。可选矩阵全员剪切淘汰时以 null 文件 ID 交付空成员声明。
- `multiqc` 限登记的公开表投影，第一列 `Sample`，按身份关联，按列白名单读取。`owner_evidence_role` 指向独立样本 TSV 或实际定量表。不同键的度量可共用一份表。单个度量只认一个源，独立复核文件不另作度量来源。空值和 NA 依据 missing_policy 区分缺测与不适用，实测零保留。SQLite v1 仅索引实测值，缺测与原因从同代 qc.json 恢复。HTTP 在保留汇总的同时返回逐矩阵成员及证据。

结果词典 1.5 支持在同一张样本汇总表内声明分组读端。下例为 standard Pack 的一个 `outputs.artifacts` 条目，`general` 是 `entity_level: sample` 的 `multiqc` 投影。表本身固定必交，条件仅决定应有的行。

```yaml
- role: summary
  glob: general_stats.tsv
  scope: run
  cardinality: one
  format_profile: general
  owner_evidence_role: stats
  read_groups:
    when_config: {include_reads: true}
    read1_role: stats
    read2_role: stats
```

- `read_groups.when_config` 沿用输出条件的有类型标量合取规则。有效配置键随 `samples.json` 的 `selection.config` 冻结，条件和两端证据角色进入结果词典。缺键、空条件或类型不符均拒绝。条件不成立时每个样本恰有一行。条件成立时每个样本仍须有一行，每个冻结为双端的 owner 另须各有一行 `<token> Read 1` 和 `<token> Read 2`。不依赖行序，拒绝别名、缺行、重复、陌生或串样的读端，以及单端样本的额外读端。
- 两端逐列对账。上例的读端重复样本统计量，显式复用同一 owner 的独立证据。若读端有自己的值，相应角色须指向独立的单样本单行 TSV，层级分别为 `read1`、`read2`，使用相同的列定义及单位核对规则。只从样本行计算度量和矩阵成员，所有样本共用该汇总表的来源 ID。保留整表原件，证明计入全部行。发布、重建和离线验读均按冻结条件和布局检查。
- 单端样本或未启用分组的路线没有对应的读端行。其专用 TSV 内被引用的原始字段须逐个留空，包括直接取值列、分子和分母。填入零也算有观测，`0/0` 不能代替两个空字段。实际存在的读端允许用 `0/0` 表示零分母。显式复用的样本证据仍按样本行核对。

约束和边界如下。

1. 每行小于 1 MiB，最多 4096 列，每个表格 profile 最多 256 个静态列。特征 ID 长度 1–256 字节，每表至多 2²⁰ 个，不得重复。按表释放 ID 集，按样本保留定长摘要与合计。每次最多 65,536 个度量和 65,536 对矩阵与样本。证明集上限 16 MiB。原件只读，Hook 不获得新表的原件副本。
2. 仅 `scaling=none` 的 estimated_count、tpm、bp 矩阵可关联定量表，分别与 NumReads、TPM、EffectiveLength 核对。按样本比较唯一特征数与各项 SHA-256 的模 2²⁵⁶ 和，项为原样 ID、NUL、规范数值。允许行乱序。未关联的矩阵只核对声明、身份、值域和成员，缩放算法及科学等价性另验。
3. `Sample` 与矩阵列都按冻结 token 查找。提交前按 MultiQC 1.33 的 159 条清洗字面量和 26 条边缘规则检查样本、双端别名和每条 lane 的 simpleName 与全局替换。没有 `read_groups` 的声明保持单层语义。`sample` 只接受样本行，`read1` 或 `read2` 只接收双端样本对应一端的 `_1` 或 ` Read 1` 等形式，不允许单端样本混入读端观测。
4. 共享表的 `quantity` 和单位须与列对应。样本行和读端行均逐列检查值域。直接记录、按计数计算或由百分数换算的 fraction 都须在 [0, 1] 内，即使表值与独立证据相同也须检查。ratio 可以大于 1。分子和分母来自独立原件，先核对非负性和单位的值域，再按精确有理数计算。分母为零时只接受 0/0 的空值，原因码 `ZERO_DENOMINATOR`。显示和表间对账舍入至小数点后 12 位，拒绝非零值下溢为零。独立定量表只允许与 NumReads 合计核对。
5. 阈值取冻结配置中的原始数值，比对阈值按百分数精确除以 100。与独立分子、分母的精确商比较，禁止用显示值判定成员。剪切告警用 ≤，排除用 <，比对告警和排除均用 <。例如 821/16384 恰等于 5.010986328125%，显示为 0.050109863281 时仍按等号处理。低比对且仍在表中的列归入 published。每份必交告警都须按登记的来源、阈值、实测值和完整样本集合核对，即使引用它的矩阵全部停用。停用的矩阵不生成成员记录。排除证据列出共享表、独立原件和已配置的告警表。
6. 结果 Hook 之前的证明保留实测项的 `unclassified`。标准包和未声明 QC Hook 的 1.5 包只能保留该评级。声明 QC Hook 的 qualified 包由编译器把脚本摘要写入 `validation.qc_hook_sha256`。核对 Hook 返回的全部实测项后，执行锁另存 `qc_hook_result_sha256`，其值为依次包含执行回执摘要、`tables_sha256`、脚本摘要及最终 `qc.json` 文件摘要的紧凑 JSON 数组的 SHA-256。此字段不参与 Hook 输入。离线先验证上述绑定，再允许实测项的 `pass`、`warning` 或 `fail`，其他字段仍从原件复算。未声明 Hook 时禁止写入该字段。离线验证只核对封存的 Hook 结果，不执行脚本。
7. 合成示例见 `cmd/helixweave/testdata/tables/`。站点 `TableValidator` 字段为 `ID`、`Version`、`SHA256`，分别填 `helixweave-tables`、`1` 字符串和该站点实际单二进制的十六进制摘要。离线验读不要求接收者持有原站点的可执行文件。

### S1g · 交接与留存

**1.11 普通文件用途。** custom 与 Snakemake 的 `output_mode: files` 在所有输出均为公开 `reader: bytes`，至少一个输出声明 `artifact_role`，且没有 `inventory_id`、`manifest_output_type`、交接、轨道或 QC Hook 时，生成结果词典 1.11。无分类的普通文件继续使用原词典。Nextflow、含读表或计数的声明仍按原规则编译。

- 沿用 1.3 选择快照和执行锁 1，保留每行样本、owner、参考闭包、计划、回执和 `helixweave-sha256` 逐件证明。沿用下表的参考标签、逐件用途和留存规则。用途不改变具体 role、路径、归属或删除权限。未分类件也必须写入 `artifact_role: null`。
- 词典的 `metrics` 为空对象，`handoffs` 和 `tracks` 为空数组。交接头与代清单也不含交接项或轨道。无 `validation`、表格证明、矩阵成员或执行锁 4 字段。站点无需登记表格校验器。离线重建计划，逐件比对用途和归属，拒绝缺失、替换和串样。
- 已编译的 custom 包若完整匹配按旧规则重建的 1.6 原锁，重编和加载均保留原词典、摘要、站点校验器与执行锁 4。迁移须换版重编并重新核准。禁止从 1.6 删除 `validation` 来切换语义。

**1.6 交接映射。** 在 `output_mode: files` 中，除上述 1.11 外，非空交接、轨道或任一角色映射启用结果词典 1.6、执行锁 4。沿用 1.5 的站点校验器、选择快照和证明，即使只有字节原件也要固定程序摘要。旧声明和旧意图沿用原版本。控制面恢复和重建旧代时复用其原始验收条件，兼容 G1 只带内部文档清单的待发布意图。独立副本验读仍要求完整的交接头。1.0–1.5 不接收新映射或新执行锁字段。1.6 只读内联轨道清单，执行锁的 `delivery_sha256` 绑定本次回执、最终 bundle 文件摘要和有序轨道记录。收件人仍需另核可信 manifest 摘要。

以下为 1.6 对本节封闭记录的补充，按结果词典版本读取。

| 代内位置 | 1.6 封存约束 |
| --- | --- |
| `samples.json` 的 `selection.reference_labels` | 必填 `Map(ID,{name:ID,assembly:string})`，按参考版本索引，assembly 非空。键集与 `selection.references` 的版本到闭包 SHA-256 映射完全相同。选用参考时每个 owner 的 `reference_id` 指向其中一个版本，每个版本均须有 owner。无参考时两张映射均为 `{}`。 |
| `bundle.json` 的 `reference` | 仅选一个版本时，按该版本同时核对 name、assembly、version 和 closure_sha256。`source_artifact_id` 必填且固定为 `null`，即使来源 ID 指向同代实际成员也拒绝。无参考或多参考时整个 `reference` 为 `null`。多参考须逐 owner 核对版本及执行锁中的闭包。 |
| `artifacts.json` 的 `artifacts[]` | 每件按具体 role 与结果词典逐字段相等，包括字段是否出现。`artifact_role` 必填，为公开策略分类或 `null`。`inventory_id` 可省略，出现时为 ID。`manifest_output_type` 可省略，出现时为 ID 且须同时有 `inventory_id`。这两个可省略字段均不接受 `null`。 |

```yaml
outputs:
  required_anchors: []
  artifacts:
    - {role: aligned, inventory_id: alignment_record, manifest_output_type: sorted_reads, artifact_role: intermediate_alignment, glob: '{sample}/reads.bam', scope: sample, cardinality: one, format_profile: binary}
    - {role: aligned_index, artifact_role: evidence, glob: '{sample}/reads.bam.bai', scope: sample, cardinality: one, format_profile: binary}
handoffs:
  - {profile: reads-v1, required: true, include_roles: [aligned, aligned_index]}
  - {profile: reports-v1, required: false, include_artifact_roles: [evidence]}
  - {profile: downstream-v1, required: false, include_roles: [downstream_calls]}
tracks:
  - {source_role: aligned, content_format: bam, converter_id: native-bai}
```

- `inventory_id` 是上游词典条目的可选标识。对应独立的原生清单项时另记 `manifest_output_type`。同一清单类型可对应多个条目。两者是映射信息，不能当作产物 ID、具体角色、策略或选择器。既有 Hook 字段 `output_type` 继续标识 Pack 的具体 role。词典按 role 固定映射，逐件目录与之核对。
- 按分类选择在编译时展开为排序后的具体角色。未声明的外部前置角色只能用于可阻塞的交接。只在上游词典或原生清单中出现的名字不能冒充外部角色。按冻结条件跳过不适用的规则。若没有任何适用成员，交接缺件码为 `NO_APPLICABLE_MEMBERS`。按声明顺序输出 profile，按 ID 排成员。逐个核对适用 owner，多件角色须有至少一件且交齐实际集合。关联矩阵的定量角色保留实际定量成员，逐表核对发布与排除。缺角色或缺 owner 的原因形如 `MISSING_ROLE.aligned`、`MISSING_OWNER.aligned.s000002`，以执行 token 对回样本。原因码超出 128 字节时，以完整后缀的 JSON 字符串的 SHA-256 替代后缀。单参考逐项比对，多个参考用各 owner 的版本和闭包，不生成虚构的代表参考。无参考契约时允许不带参考。
- `ready_handoff` 要求至少一个可用的 ready profile，且每张已启用矩阵都没有未知或漏记的成员。一个样本在不同矩阵有不同的已知结果时，逐度量旧汇总仍显示 `unknown`。该汇总不决定交接资格。HTTP 原样提供 `bundle_json` 和摘要，另给当前 `handoffs`。凡引用被裁剪成员的 ready profile 均降为 blocked，列出 `ARTIFACT_PRUNED`。同代 `pruned_artifact_ids` 按 ID 排序。不得改写封存交接。离线 `bundle inspect` 在验读成功后给出原交接、成员、逐表分区、样本与轨道。
- 1.6 的 `intermediate_alignment` 只准用于公开的 bytes 原件。共享表、度量、逐 owner 和逐读端证据、矩阵、告警及重放展示转换的源文件均需保留。旧代保留原有具体角色策略，同时保护共享来源及重算必需的证据。在线核对控制库与逐件墓碑，文件副本没有该授权。
- BAM 的 `native-bai` 只接受唯一同 scope、同 owner、同名的 `.bam.bai` 或 `.bai` 原件。自索引 `bigwig/bigbed/hic` 用 `native`。展示声明用 `bedpe-longrange-v1` 或 `bed-bgzip-tabix-v1`（BED、annotation）。源版本为原件 SHA-256。原生字节轨道校验登记类型、配对、身份及摘要，深层格式和科学合法性由获准的上游校验另证。站点未分配预计算预算时展示轨道为 deferred，可按第 6 节显式准备。依赖已瘦身原件或索引的轨道从可用列表移至 `unavailable`，不得通过缓存绕过。

**角色、交接与回收。**

| 位置 | 决定什么 | 拒绝条件 |
| --- | --- | --- |
| `outputs.artifacts[].role` → `artifacts.json` 的 `role` | 具体身份，如 `star_bam_markdup` 或 `final_bam`。关联词典、QC、交接、轨道和 SQL 投影。 | 分类名不得代替具体角色。同一角色不得有矛盾的格式、分类或 scope。 |
| `artifact_role` | 策略分类为 `primary_result / qc_report / track / intermediate_alignment / evidence / private_intermediate`。新生产规则显式声明。缺省时无可瘦身资格。私有中间产物不进入公开目录。 | 分类不授予读、删或执行权限。禁止用文件扩展名或大小推断分类。 |
| 站点 `heavyRoles` 与人工选择 | 从目标代锁定的 `intermediate_alignment` 展开具体 role，与站点允许清单取交集。`--role` 和 API 的 `artifact_roles` 只收这些具体名。按 `artifact_ids` 选时也须逐件回查。 | 禁止直接传 `intermediate_alignment`、跨代、未分类或受保护项。禁止自动按角色瘦身。 |

交接与 QC 当前视图在同一读取 pin 下，按目标代发布凭据固定 manifest，核对 bundle、产物目录、样本与参考映射、QC、结果词典、执行锁及原件的长度与摘要。元数据缺失或摘要不符时两个入口均拒绝返回就绪结果。只有具备控制记录和匹配墓碑的原件缺失才按瘦身处理。浏览会话复核配对字节和展示来源。1.6 的 bundle、产物目录、样本和 QC 元数据各限 16 MiB，轨道清单限 2 MiB。

同代 BAM 的两个合法索引路径在同一 scope 和 owner 下只能实际出现一个，且须匹配声明的索引角色。核对完整目录，计入其他通配角色产生的成员。只声明通配规则而未产出第二件不构成歧义。轨道源中只有显式 BAM 可按中间比对策略领取瘦身，配套 BAI 也须单独满足准入条件。自索引原件（包括 BigWig）和展示转换源始终保留，即使分类冲突且站点允许该具体角色。按 ID 或角色展开后整批核对，混入保护项则整批拒绝。

针对已经封存的 1.6 代，浏览会话及直接读取 data 或 index 的 GET、HEAD（含 Range）均须在同代读取 pin 下，按 manifest 核对结果词典与产物目录，再按发布规则复核配对唯一性及所选成员身份。即使从未请求过浏览会话，歧义配对也不得标为 ready、返回配对字节或发出成功 ETag。读取时无需重建索引或扫描无关原件。早期版本沿用各自的清单读法。

在线交接与 QC 同样按代内声明和实际成员复核配对、有界源记录和瘦身资格，无需生成展示。源记录校验凭据另绑定声明格式。仅有 Range 读取的字节摘要不能替代源记录检查。

下载、轨道成员及来源、交接保留件共用服务进程内的校验记录。每次请求重核权限、代、可信清单、成员与瘦身记录。读取句柄保留同一代锁，校验和发送使用同一文件描述符。只有运行、代、文件身份和状态、预期长度与摘要均匹配，且能排除写者和变更时才复用成功记录。仅靠文件时间无法识别同刻度等长改写。本地文件从全验前开始监视，变更、监视丢失或队列异常时丢弃记录。未能监视、无法排除写者或不支持的卷均全验。封存代在传输期间仍须只读。派生缓存命中仍核验原件。离线验读、重建和发布恢复独立全验。

直接读取时，读者先固定代。投影为已瘦身时，允许在该 pin 下核对证据。下载仅核对所选原件，轨道按封存目录解析数据、配套索引及来源的实际 ID。逐件核对投影、同代同清单的已完成瘦身审计、逐件墓碑与文件实际状态。配对各端都核对完成后，合法缺件才返回 `410 ARTIFACT_PRUNED`。证据冲突、已移除路径重现旧副本或另一端无故缺失时拒读，不返回合法瘦身结论、成功 ETag 或范围头。没有关联的原件无需随 Range 一同验读。

人工瘦身沿用[存储规范的保留、权限和 pin 仲裁](go-core-storage-lifecycle-v1-spec.md#三级可控删除与保留策略)，绑定代、manifest 摘要和准确 ID 清单。恢复沿用已领取的清单。旧代按原先已准入的具体角色策略处理，不追套当前 Pack。仅登记 `pruned` 及墓碑，原 manifest 不变。原件和依赖缺件的轨道读返回 `410 ARTIFACT_PRUNED`。脱离控制记录的残缺副本不能通过完整 verify。

交接只能选择同代公开成员。`ready` 要求 profile 的必需角色及每个适用 owner 均齐备、来源有效、成员 ID 非空且唯一。缺口列为 `blocked`，列出非空的具体原因码。可选交接允许 blocked 随完整代封存。`required: true` 的交接无法满足，或缺失计划本身要求的任何文件或证据，均不得发布。仅在下游 profile 中列出的外部前置角色不获得输出 glob、词典角色或轨道入口。

复制出的完整代只需 v1 verifier 的内置格式读法。verify 先核 manifest 及 Documents 的固定路径、原字节数与摘要，再用代内词典逐件核 role→profile、scope/基数、单位、列和 QC 证据。缺文件、摘要不符、未知 reader 或语义不符均返回 `ok:false` 和非零退出；验证全程离线，无需 Pack 缓存或执行 Hook。若要验证副本来源，消费端另以交接时取得的可信 manifest 摘要核对代根。

新发布按目标词典严格校验，封存前与离线验读使用同一组公开规则。将 `lock.json`、`bundle.json`、样本、来源、QC、交接及轨道逐项对账，重新读取实际文件。不能借私有缓存、数据库、Hook 或线上服务补证。离线只能验证已封存的证明与来源绑定，无法重跑依赖私有输入的深层科学核验。

**ArtifactID。** 宿主分配的产物 ID 必须整串匹配 ASCII `^[A-Za-z][A-Za-z0-9_.-]{0,127}$`，区分大小写。生成候选清单及接收外部记录时即校验，非法值拒绝，禁止清洗或加前缀改名。第 3 节所有指向产物的字段、第 4 节的 Hook 输入/响应和第 6 节轨道目录组件共用此类型。样本 ID 和产物 role 仍遵循各自契约。

- **成员闭包。** Artifact ID 和路径分别唯一；source_ids 引用同代、无环，证据的叶可为 trace 已认证的引擎输出或其经准入的脱敏证据文件。每个来源经安全打开、摘要及字节数复核。所有 artifact 外键均须存在，样本/实验 scope、control_sample_id、样本列和状态引用都须解析。Lane 的 binding ID 指已确认输入快照的只读身份；无需向读者公开 FASTQ 路径。metrics 以 `(scope,metric_key)` 唯一，measured 至少一份来源；missing 可无来源，但须有具体原因。QC 不能引用 raw 私有日志冒充代内证据。
- **矩阵。** 对每个已启用矩阵角色有唯一 Membership；v1 每个角色最多一张 run-scope 矩阵。artifact_id 为空只在应发布成员为零且全员有淘汰证据时合法。真实文件的 details 必含 `{id_column,annotation_columns:[string],feature_id_policy,sample_columns:[{column,sample_id}]}`；按原表头次序记录注释及数据列，ID 保留策略为 `preserve` 或显式 `strip_terminal_numeric_version`（碰撞拒绝）。校验 header 精确分解为有序注释列（含 id_column）加 sample_columns，逐行列宽一致、ID 唯一、类型符合 unit。published 顺序须等于 sample_columns 中的 ID，其他分区各有且仅有一项每位剩余样本；每次排除必须指向同代证据。ready handoff 的 member_artifact_ids 须非空并覆盖该 profile 的所需成员，blocked 的 reason_codes 须非空。样本级 analysis_status 以 Pack 登记的阶段和 status_source_ids 表达，例如 completed、trim_filtered、mapping_filtered，不覆盖每件矩阵的成员。
- **RNA 交接。** 支持的 Salmon 路线交付每个实际定量样本的 `quant.sf`（`Name,Length,EffectiveLength,TPM,NumReads` 有序，非负有限数）、`tx2gene.tsv`（转录本唯一映射到基因且覆盖交付的 quant ID）和各个 merged matrix。样本 protocol、参考与 ID 策略须显式。以 `(role,entity_level,unit,scaling)` 区分 gene/transcript、estimated_count/integer_count/tpm/bp 及 none/scaledTPM/lengthScaledTPM；effective_length 的物理单位是 bp。quant 多列以 details.columns 声明每列物理量和单位。关键信息不明令该 profile blocked；矩阵成员 unknown 则整代不得发布。通用 RNA profile 的 ready 条件只取上述上游闭包。`rnaseq-downstream` 将从此接口适配；`cmd_info.json`、`index_seq_hash` 不参与上游 schema、验收或预算。 `quant.sf` 的 Name 对 `tx2gene` 的 transcript 列，`quant.genes.sf` 的 Name 对 gene 列，禁止混用。
- **Hi-TrAC 交接。** `hitrac_bedpe_all` 和 `hitrac_bedpe_no_bg` 是两个 sample-scope role，每行 1 PET，十列为两组三列染色体/起/止，再接 readID、整数 MAPQ、两个 strand。严格验证 contig、0 基半开 bp 区间、分数 0..255、strand；details 记录 collection、coordinates、min_mapq、row_unit。交 cLoops2 的输入仍保留上述 role，并声明 collection、样本、MAPQ、cis/trans、距离过滤；其 pre 产生的中点去重对属于独立 `cloops2_ixy` role（单位 midpoint_pair）。外部 unionloops 输入为 `called_loop_anchors`（六列，每行一对已调用 anchors）和 `balanced_contact_matrix`（核样本、assembly、bin 顺序/分辨率和 weight）。无这些产物时相应交接 blocked。禁止把任一 PET gzip 改标签当作 loop 调用，也禁止从相同坐标数推断三种分母相等。在 `hitrac-preprocess` 中，这三种下游产物只列作 `hitrac-cloops2-loop-v1` 的缺件条件。该 profile 固定 `required: false`、`status: "blocked"`。
- **消费入口。** `helixweave bundle inspect <generation-dir> --json` 返回上述 bundle 及同代索引，保留原顺序并给出 ready/blocked 及原因。`helixweave bundle verify <generation-dir> --json` 核 manifest、文件、引用图、词典与实测表头，返回 `{ok,generation_id,issues}`，完整时 exit 0，损坏/缺失/未知版本时非零。blocked handoff 与档案损坏有独立状态。下游从 ready 成员按 role 打开文件，产出写到代外。禁止在分析途中重新解析 CURRENT 或悄然读取 work 目录。
- **核对指定的交接。** 通过已授权的交接页或 API 独立保留该代的 `manifest_sha256`。在另一台离线机器上执行 `helixweave bundle verify <generation-dir> --manifest-sha256 <digest> --json`。可选值是原始 `manifest.json` 字节的 64 位小写十六进制 SHA-256。校验器用已读取的清单先比对摘要，再按原流程核对成员及归属。传入空值、缺件或换成另一份自身有效的交付都会失败。省略参数沿用原行为，只能确认内部一致性。不要从待验副本自行提取预期摘要。按样本下载的 ZIP 只包含用户选择的文件，无法代替完整一代。
- **离线回执（IRENE-206）。** `bundle verify` 和 `bundle inspect` 共用可选的 `--manifest-sha256 <digest>`。不传时沿用各自原有的输出。显式传入且整代校验通过后，两个命令的 JSON 顶层都给出 `run_id`、`attempt_id`、`generation_id` 和 `manifest_sha256`，便于与独立留存的交接逐项对照。标识来自同次验证过的 bundle，摘要只取已匹配的期望值。不重复遍历目录。失败时非零退出，不给出成功回执或 inspect 文档。回执证明副本与给定清单相符，不代表 QC、下游可用性、真实运行或科学等价已经通过。

**成员判例。** 输入 A、B、C；实际 gene_counts 表头为 `gene_id<TAB>B<TAB>A`。A 等于剪切阈值，C 的剪切淘汰有一份已认证摘要。即使剪切告警表同时列 A、C，下例的 details 取自该 Artifact，membership 取自同一份 artifacts.json 的 matrix_membership 数组。如果把 A 从表头删掉又无法给出排除证据，预发布结果须有 `unknown:["A"]` 并保留旧 CURRENT。

```json
{
  "details": {
    "id_column":"gene_id","annotation_columns":["gene_id"],"feature_id_policy":"preserve",
    "sample_columns":[{"column":"B","sample_id":"B"},{"column":"A","sample_id":"A"}]
  },
  "membership": {
    "role":"gene_counts","artifact_id":"counts","published":["B","A"],
    "excluded_trim":[{"sample_id":"C","evidence_ids":["trim_C"]}],"excluded_mapping":[],"unknown":[]
  }
}
```

**IntakeDraft v1。** 以下是可修订的输入契约，所有可空列均保留。导入完成只产生草稿，用户按 revision 确认时再进入校验。并发覆盖返回 409 和当前 revision。确认后 run 锁定快照，后续草稿修订生成新 revision。

```text
IntakeDraft = {kind:"IntakeDraft",schema_version:"1.0",draft_id:ID,revision:N,pack_id:ID,
               source:Source,bindings:[Binding],rows:[Row],issues:[DraftIssue]}
Source      = {type:"csv"|"manual"|"scan", snapshot_sha256:H}
            | {type:"external-plugin",plugin_id:ID,plugin_version:string,
               source_schema_version:string,source_snapshot_sha256:H,source_contract_sha256:H,
               canonical_sha256:H,source_basis_fingerprint:ID,export_status:"draft"|"ready",
               execution_status:"not_ready"|"runnable",validator_status:Check,strict_validator_status:Check,
               unresolved_requirements:[ID]}
Check       = "not_run"|"passed"|"failed"|"stale"|"not_applicable"
Binding     = {id:ID,source_file_id:ID?,kind:"planned"|"local"|"unbound",scope:"project"|"external",
               root_id:ID?,relative_path:string?,source_read_number:1|2|null,size_bytes:N?,
               checksum:Checksum,admitted_sha256:H?}
Checksum    = {status:"unavailable"} | {status:"declared"|"verified",algorithm:"md5"|"sha256",digest:string}
Row         = {row_id:ID,sample_id:ID?,library_id:ID?,lane_id:ID?,layout:"SE"|"PE"|null,
               r1_binding_id:ID?,r2_binding_id:ID?,assay:ID?,role:"control"|"treatment"|null,
               control_sample_id:ID?,experiment_id:ID?,biological_replicate:N?,technical_replicate:N?,
               pack_fields:object}
DraftIssue  = {code:ID,path:string,severity:"info"|"warning"|"error"|"needs_review"}
```

`external-plugin` 的 `plugin_id/plugin_version/source_schema_version` 仅作来源证据，Go 核不按其值分派科学逻辑；原历史格式的转换和版本拒绝均由插件完成。核心验证这些字段非空、摘要绑定和统一草稿不变量。

Binding.id、row_id 唯一，源 file_id 可在 planned/local 各出现一次。外部声明进入 unbound，不接受源绝对路径；本地重绑时，服务端按当前主体与草稿解析扫描所得 `file_ref`，重验文件身份并填写 Binding 的 `root_id` 和根内相对路径。行通过 `r1_binding_id/r2_binding_id` 引用这条 Binding。checksum 保留来源算法、状态和原摘要；admitted_sha256 仅在确已核本地字节时填入。确认检查读端一对一、SE/PE、控制引用、绑定和当前来源身份。全局不要求无条件在每次 resume 重哈希 FASTQ。保留 Pack schema 的 numeric 列和 SE 空串，未知 role 等 needs_review 有明确人工决议前不得用于要求该证据的运行。

## 4. helixweave-hook-v1 线协议

### 两个入口共用的动词分派

`pack conformance` 和正常提交共用编译后的能力查询、声明式抽取、QC 读表和结果校验。每个动词分别查 `AST.Hook(verb)`，禁止按资格标签、站点提供的解释器或工作流名称推断。已声明则必须调用并验证响应。超时、拒绝、不可用或响应无效均不得改走缺省路径。未声明时执行下表规定的工作，禁止直接跳过。

| 动词 | 未声明时的行为 | 两条路径共同的验收 |
| --- | --- | --- |
| `validate` | 按 schema、参数所有权、受控绑定与跨行不变量准入 | 对规范化结果重验，禁止更换已确认身份或科学值。 |
| `plan` | 由 `RenderPlan` 渲染参数和原生样本表，锁定锚点和适用成员 | 重算授权路径、列值、文件集合和摘要，冻结第 2 节映射。 |
| `extract` | 从本次认证清单按已编译规则匹配，按第 2 节生成唯一的产物记录 | 核必需集合、基数、owner、路径、MIME、格式、字节与来源。禁止信任回传 metadata 指定归属。 |
| `qc` | 从已接收的角色按词典 reader、selector、owner 列、值列逐行生成度量 | 实读证据核来源、作用域、数值、单位、分母和缺测策略。只按声明记 `missing/not_applicable` 及原因。必需度量无来源、缺列、空值或重复均失败。 |

夹具的 golden 只作比较，不能充当观测值或预期清单的输入。无声明度量时可生成空列表，有必需度量时空结果必须失败。共用核验通过后，正式入口还须核活动 Attempt、epoch、revision、排空及发布仲裁。提取或 QC 失败保留阶段，禁止进入 `BeginPublish`。有完整冻结证据才允许从 `verification_failed` 原 Attempt 重验，不重启引擎。证据漂移或永久拒绝按[生命周期规范](go-core-storage-lifecycle-v1-spec.md)停止签发。

### 有界请求和响应

每个动词启动一次新进程，结束即回收。v1 没有 FD-3、长会话或旧 22 方法协商。宿主依部署别名以固定 argv 启动解释器，然后传相对入口解析到的受控脚本；协议正常输入为 stdin 中恰好一个 UTF-8 JSON 对象（≤2 MiB）。大请求改用 `--request <path> --sha256 <hex>`，stdin 为空，按原字节验证大小和 digest 后才解析。正常输出为 stdout 中一个对象（≤1 MiB）。宿主预期大响应时给 `--response <path>`，Hook 写同目录临时文件并原子改名，stdout 必须为空。两个文件模式可组合；文件仅在本次私有传输目录，v1 每个上限 16 MiB。响应文件是唯一通用写权限例外，宿主以不跟随链接的 FD 读回。部分响应、同时写两通道、尾随另一对象、错 verb、重复键和非 UTF-8 均视作协议失败。stderr 上限 64 KiB/200 行，截断脱敏，只公开稳定错误码。

```json
{
  "schema_version": "helixweave-hook-v1",
  "verb": "validate",
  "pack": {"id":"example","version":"1.0.0","digest":"sha256:aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"},
  "limits": {"max_source_bytes":16777216,"max_total_bytes":268435456},
  "payload": {"inputs":{"config":{},"options":{},"samples":[]}}
}
```

```json
{
  "schema_version": "helixweave-hook-v1",
  "verb": "validate",
  "ok": false,
  "issues": [{"code":"SAMPLES_REQUIRED","severity":"error","path":"samples","message":"At least one sample is required"}],
  "result": null
}
```

宿主构造并校验完整请求，pack.digest 为 `sha256:` 加 Pack 锁原字节的 64 位小写 hex。文件模式的 --sha256 只校验传输完整性，准入身份来自部署登记的锁。limits 两值为宿主给定的字节上限，可收紧。响应五键必填，ok 为布尔值，issues 是包含 `code,severity,path,message` 的数组。成功时 result 为该动词对象、无 error；科学拒绝时 result 为 null 且至少一条 error。message 仅为有界脱敏说明，severity 为 error 或 warning。宿主比较规范化的响应和计划文件摘要，Hook 无需自己排序 JSON 键。

| verb / 默认超时上限 | payload → 成功 result | 可观察权限 |
| --- | --- | --- |
| validate / 10 s | `{inputs:{config,samples,options}}` → `{}` 或 `{normalized_inputs:{config,samples,options}}`。核按同一 schema、所有权与输入绑定重验后锁定；规范化不得更改样本归属、角色、参考或读端绑定。 | 仅读内存输入（解释器、库与脚本只读）。不读取 FASTQ、不写业务文件、零子进程、零网络。 |
| plan / 30 s | `{inputs,workspace:{root:".",plan_dir:"plan"},engine,reference,engine_params,plan_files}` → `{command:{argv:[string],cwd:"work",env:{}},writes:[{path,sha256}],expected_outputs:[path],members?}`。reference 仅含准入槽映射，engine_params 仅含非敏感受控参数，plan_files 指定参数和样本表文件名。 | 仅读请求，不读业务数据，只写私有 plan/，零子进程、零网络。 |
| extract / 120 s | `{results_root:"results",artifacts:[SourceFile],plan,proofs}` → `{artifacts:[{output_type,relative_path,mime_type,metadata?}]}`。artifacts 是候选描述符，output_type 对应具体 role。 | 仅读受限视图、冻结计划投影与证明，不可遍历真实结果根。 |
| qc / 300 s | `{sources:[SourceFile],limits,plan,proofs}` → `{metrics:[{name,display_name,value,unit,scope,source_artifact_id,sample_id?,experiment_id?,flag?}]}`。limits 与信封一致。 | 仅读有界来源和证明，value 为 Decimal。宿主核对请求内的来源 ID，再投影到 qc.json。 |

**计划重放。** 未声明 `plan` 时，内置渲染在每次计划调用中校验输入并生成一份参数和样本表，保留文件布局、可配置参数、上限及原生表约束。带引擎的 `pack conformance` 夹具另行生成第二份并逐字节比较。核验外部文件或恢复冻结计划时仍要求参数等价、样本表完全相同。`qualified` 的 plan 可提议原生形状，必须在隔离目录用同一输入独立跑两次，规范响应和每件计划文件摘要相同。Go 按授权 argv、空环境、路径和文件清单逐项核验，反向对照原生字段与已暴露及锁定值、行身份、读端和参考。路径只来自已准入的 binding、参考槽或站点指定的计划文件。保留键仅由 runner 注入。`expected_outputs` 按相对路径覆盖完整锚点集合。`members` 只能补充可逐项核对的路线及必需成员，不能删减锚点或改写输入。通过后将 `{owners,routes,expected_members}` 的有界只读投影作为 extract/qc 的 `plan`。

三个数组按确认计划稳定排序。`owners` 每个样本一项 `{sample_id,execution_token,experiment_id,reference_id}`，无实验或参考时相应值为 null。`routes` 每项 `{scope,owner,route_id}`。`expected_members` 每项 `{route_id,role,scope,owner,relative_path}`，引用同一 scope、owner 的路线。`plan` 返回的 `members` 沿用此项结构。宿主逐项核授权、唯一性与覆盖，动态成员只按第 2 节证据细化。

**原件与证明。** `SourceFile = {artifact_id,output_type,relative_path,size,sha256}`。`size` 为字节数 N，`sha256` 为 H。宿主在发出请求前逐件核第 3 节 ArtifactID、身份、长度和摘要。`candidates` 是原件描述符集，在协议中复用 extract 的 `artifacts` 键，避免重复清单。`results/` 和 `sources/` 只是各自视图的逻辑前缀。先校验预期前缀且只去除一次，再与计划相对路径精确匹配。宿主按候选 ID 关联已核准的任务和 owner，包含可选成员。候选描述符不授予文件读权。

- 只向 Hook 提供必要小表的只读副本或有界 `proofs`。硬上限为每件 16 MiB、合计 256 MiB，传输文件仍各 ≤16 MiB。任何一项超限均拒绝，禁止截断。大 BAM、BigWig、PET 不进 Hook 挂载或请求体。runner 对原件逐件流式核验和冻结，读完即关闭 FD，重试同样有界，禁止为所有候选同时持有打开文件。
- runner 启动站点准入的科学校验程序。每份 proof 至少绑定 `run_id, attempt_id, source_artifact_id, size_bytes, sha256`、来源任务或回执、owner、校验程序逻辑 ID、版本及摘要，含受限的核验结果。宿主对照本次受控回执与实测字节，Hook 无权自证。返回后和重验时复核原件与证明的身份、长度和摘要，拒绝旧 Attempt、换源、换程序或同名漂移。脱敏证明随第 3 节执行快照封存。
- extract/qc 无网络、无结果写权限，helper 按下文登记。**执行引擎、提交作业、取消、发布和切换 CURRENT 的权限全部属于 Go 控制面。**

**退出语义。** exit 0 才读并验证响应；ok:false 是领域拒绝。2 表示用法、JSON、版本、动词或请求校验和错误；3 为内部异常/I/O；4 为资源上限（`HOOK_RESOURCE_LIMIT`）；64–127 为 Pack 自定义基础设施错误。其他非零、信号和超时均令本次结果失效。超时 TERM、1 秒后 KILL 并按 S2 能力收割整棵进程树；只有已仲裁的取消且确认排空才能报 cancelled，未排空进入 reconciling。禁止将退出码、截断输出或孤儿临时文件解释成部分成功。

**Decimal 与 Issue.path。** Decimal 只接受 JSON 字符串，先用 ASCII 正则 `^-?(?:0|[1-9]\d{0,25})(?:\.\d{1,12})?$`，筛选词法，最多 40 字节。通过正则后再查规范形式，小数末位不能是 0，整串不能是 `-0`。两步均通过才接受。`"0.000000000001"` 合法，`"1e-12"`、`"1.0"`、`"01"` 及 JSON number 均拒绝。Go 用 RawMessage 后取字符串、定点或 big.Rat 核算，禁止科学值经过 float64。响应 source_artifact_id 须为 ArtifactID，且与请求中的一个来源 ID 逐字节相等。metric.unit 为 count/fraction/ratio/score，count 为整数、fraction 在 [0,1]，flag 可为 pass/warning/fail，scope 为 run/sample/experiment 并只携带对应的作用域 ID。

Issue.code 为 `^[A-Z][A-Z0-9_]{2,63}$`；path 最多 256 个 ASCII 字节。根后可跟零或多个 `.ident`，ident 为 `[A-Za-z_][A-Za-z0-9_]{0,63}`。数组下标只可紧跟 samples/artifacts/sources 根一次，格式为 `[0]` 或无前导零的 1–6 位十进制下标；有下标时须落在请求数组内。validate/plan 根只允许 config/options/samples，extract 只允许 artifacts，qc 只允许 sources。拒绝空段、斜杠、反斜杠、NUL 和 `__proto__`、`prototype`、`constructor`、`__errors`。例如 `samples[0].fastq_1` 合法，`config[0]` 无效。

### 解释器准入

`interpreters.yaml` 由部署者维护，示例中的摘要须替换为实装文件摘要。helpers 是 `{id,path,version,sha256,verbs}` 数组，采用与解释器相同的路径/版本/摘要准入，Pack 无权添加。示例为单别名部署。

```yaml
schema_version: helixweave-interpreters-v1
aliases:
  r:
    path: /opt/helixweave/r/bin/Rscript
    sha256: "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"
    version: "4.4.1"
    argv_prefix: ["--vanilla"]
    env: {R_LIBS: /opt/helixweave/r/library}
    verbs: [validate, plan, extract, qc]
    helpers: []
```

别名解析到无符号链接组件的绝对常规文件；doctor 核哈希、超时探测版本和依赖（R 的 jsonlite 与 openssl 等），私有部署锁固定这些身份，公开执行锁投影逻辑名/版本/摘要。脚本在只读包根，入口哈希纳入 Pack 锁。R/Python 可用全四动词，Shell 只准 extract/qc，`jq` 等 helper 必须经部署准入并限动词。禁止任意解释器、`sh -c`、带 shell 展开的 argv 和环境继承。宿主提供私有 cwd、临时目录、受控 locale/TZ、HOME 与最小 PATH。按读写挂载、进程/网络隔离、rlimit、时间/输出预算实施权限；能力不满足则拒绝启用该别名。只检查 argv 或在退出时比较目录快照不足以证明隔离。

### R 四动词骨架

以下为一个小型协议夹具。plan 提议 Pack 已锁的 Snakemake 入口，runner 补齐自己的选项。extract 选择已登记的一列表，qc 从其只读副本读取一行 Decimal。两种 transport 都可用；宿主负责信封、文件清单、指标词典和路径的完整校验。

```r
args <- commandArgs(trailingOnly = TRUE)
stop_hook <- function(n) quit(save = "no", status = n, runLast = FALSE)
opt <- function(key) args[match(key, args) + 1L]
present <- function(x) length(x) == 1L && !is.na(x)
obj <- function() structure(list(), names = character())
main <- function() {
  file_in <- opt("--request")
  file_out <- opt("--response")
  sig <- opt("--sha256")
  keys <- args[seq_along(args) %% 2L == 1L]
  if (length(args) %% 2L || anyDuplicated(keys) ||
      any(!keys %in% c("--request", "--response", "--sha256")) ||
      present(file_in) != present(sig)) stop_hook(2L)
  cap <- if (present(file_in)) 16L * 1024L^2L else 2L * 1024L^2L
  con <- file(if (present(file_in)) file_in else "stdin", "rb")
  raw <- readBin(con, "raw", n = cap + 1L)
  close(con)
  if (length(raw) > cap) stop_hook(4L)
  if (present(sig) && as.character(openssl::sha256(raw)) != sig) stop_hook(2L)
  req <- tryCatch(jsonlite::fromJSON(rawToChar(raw), simplifyVector = FALSE),
                  error = function(e) stop_hook(2L))
  verbs <- c("validate", "plan", "extract", "qc")
  if (!identical(req$schema_version, "helixweave-hook-v1") ||
      !is.character(req$verb) || length(req$verb) != 1L || !req$verb %in% verbs) stop_hook(2L)
  issues <- list()
  p <- req$payload
  result <- switch(req$verb,
    validate = {
      if (!length(p$inputs$samples)) issues <- list(list(code = "SAMPLES_REQUIRED",
        path = "samples", severity = "error", message = "At least one sample is required"))
      obj()
    },
    plan = list(command = list(argv = list("snakemake", "Snakefile"), cwd = "work", env = obj()),
                writes = list(), expected_outputs = list("value.tsv")),
    extract = list(artifacts = lapply(Filter(function(x) x$output_type == "value", p$artifacts),
      function(x) list(output_type = "value", relative_path = x$relative_path,
                       mime_type = "text/tab-separated-values"))),
    qc = {
      s <- p$sources[[1L]]
      lines <- readLines(s$relative_path, n = 2L, warn = FALSE)
      if (length(lines) != 1L) stop_hook(3L)
      list(metrics = list(list(name = "value", display_name = "Value", value = lines[[1L]],
        unit = "score", scope = "run", source_artifact_id = s$artifact_id)))
    })
  ok <- length(issues) == 0L
  msg <- jsonlite::toJSON(list(schema_version = req$schema_version, verb = req$verb,
    ok = ok, issues = issues, result = if (ok) result else NULL), auto_unbox = TRUE, null = "null")
  if (nchar(msg, type = "bytes") > (if (present(file_out)) 16L else 1L) * 1024L^2L) stop_hook(4L)
  if (present(file_out)) {
    tmp <- tempfile(tmpdir = dirname(file_out))
    writeBin(charToRaw(as.character(msg)), tmp)
    if (!file.rename(tmp, file_out)) stop_hook(3L)
  } else cat(msg)
}
tryCatch(main(), error = function(e) stop_hook(3L))
```
## 5. Docker 与离线 Apptainer 双容器后端

容器后端是站点部署锁，不是用户运行参数。管理员按节点选择且只启用一种后端，普通用户、Pack 与 Agent 不得切换；两种后端都固定镜像 digest、禁网执行、使用同一 runner/Attempt/清场契约，运行中不得自动拉取镜像。

### 本次 Attempt 的来源证据

- runner 只接受同一 `(run_id, attempt_id, owner_epoch)` 的成功退出及排空回执。将任务、输入及计划身份、owner、实际普通文件、字节数和 SHA-256 逐件绑定。不从旧输出目录、mtime、静态部署清单或用户传来的候选自行推断成功。路径不安全、缺任务、匹配不唯一或来源漂移即拒绝。
- Nextflow 的 `attempts/<attempt_id>/trace.tsv` 由 runner 独占，禁止 `engine.trace.path`。私有 trace 保留 `task_id,hash,native_id,process,tag,name,status,exit,submit,start,complete,duration,realtime,%cpu,peak_rss,peak_vmem,rchar,wchar,read_bytes,write_bytes,container,attempt,workdir`。逐项核本次 session、process/tag、hash、完整受控 workdir、成员和准入的镜像映射。只接受本次 trace 中 exit 为 0 的 `COMPLETED` 或合法 `CACHED`。原 trace 的 SHA-256 入锁，公开任务投影仅留逻辑任务、样本、镜像身份和摘要，排除 workdir 及绝对路径。
- 续跑仅限未发布的同 Run、已排空的 `retryable` 父 Attempt 和匹配的有效缓存。新 Attempt 沿用原 session，先前可复用成功任务在**新 trace** 中须为 `CACHED` 并对应原 process/tag/hash，余项须完成。禁止用父 trace 或残留 publishDir 补件。
- Snakemake 具名输出按 [E1](#普通工作流的交付边界) 核对。先独占创建 Attempt 外层目录，再在其下的 `work/` 暂存选中的输入和[只读计划](go-core-storage-lifecycle-v1-spec.md)。引擎相对路径的直接上级不再是共享启动根。可预建计划中的空输出父目录。排空时记录普通单链接文件的相对名与身份，交付时只接受该集合并流式计算原件摘要。引擎自己完成的合法重命名和复制以最终输出为准。旧回执继续核原生事件。来源与科学含义限于可信流程及其声明，无法从最终文件证明上游内部算法正确，也不将工作目录隔离宣称为不可信代码沙箱。
- custom 保留声明的单 stdout 用例，多输出从本次独占结果目录按受控清单收集。Hi-TrAC 的输入输出目录、六件索引前缀、并发和 MAPQ 来自站点锁与已准入参数，每样本一对已合并 lane 的输入。禁止 Pack 传任意 argv。
- Bulk 生产配置与官方 `test` 分开锁定。前者沿用 56 process / 34 image 闭包，后者启用 BBSplit，须单独锁齐实际 selector、镜像与参考。关闭 BBSplit 的官方数据运行只作生产配置证据。同一版本的冷跑与恢复核验固定相同的 FASTQ 实字节与有效配置，`gencode` 取自准入的注释类型。

### S1e 逐任务执行与复用

Nextflow Pack 使用 `output_mode: files`，每条公开产物规则必须给出精确的 `process`（可含冒号分隔的命名空间）。编译得到词典 1.4，沿用 1.3 的原生计划、条件、owner 和逐规则基数。先展开适用规则，再按 (process, tag) 合并为预期任务。样本 tag 为执行 token，实验用实验 ID，run 默认用无标签值 `-`。启动前从确认快照和词典重新展开，逐项核对任务归属和规则。即使本地摘要已更新，任务计划不一致也必须在登记 Attempt 前拒绝。同一任务允许多个角色。只接纳本次 Nextflow 实际输出的普通文件。引擎按进程与标签在 Attempt 私有目录以 publishDir 符号链接记录输出，缓存命中也重新记录。核验只比对链接文本与该行完整 workdir 加相对路径，数据经受控根独立打开。暂存输入、未声明的工作文件和任意以点开头的路径分量都不能作为结果，相同字节的独立产物可分别归属。选中分支的每个任务须恰有一条成功行。仅声明可选文件也表示任务必须出现。尚不接纳无声明的辅助进程、同一键的多次执行或重试行。

**运行级普通文件（IRENE-438）。** 对 Nextflow `output_mode: files` 且有显式 `engine.processes` 的包，只有 `output` 进程的 `scope: run` 规则可选用以下两个字段，允许单独省略。

```yaml
- {role: a, process: 'A:STEP', scope: run, run_tag: shared, task_path: counts.tsv, glob: A/counts.tsv, cardinality: one, format_profile: counts-v1}
- {role: b, process: 'B:STEP', scope: run, run_tag: shared, task_path: counts.tsv, glob: B/counts.tsv, cardinality: one, format_profile: counts-v1}
```

- `run_tag` 与完整进程名一起确定任务。显式标签匹配 `[A-Za-z0-9][A-Za-z0-9_.-]{0,126}`。十六进制编码后的目录名须在 255 字节内，编译与独立验读均拒绝 128 字符的产物标签。辅助标签沿用 S2f。标签恰好等于样本执行名时仍是运行级任务，矩阵成员由实际列和冻结映射证明。缺列或任务归属冲突时拒收。
- `glob` 决定交付、锚点和清单路径。来源默认同 `glob`。显式 `task_path` 是任务内的相对路径，此时来源和交付均须为字面量普通文件，基数仅限 `one` 或 `optional`。交付路径全局互斥，同一任务内的来源互斥。两条任务的同名文件即使字节相同，也必须各自核对链接文本并从所属工作目录逐件读取。目录链接不能代替逐件来源。

站点 `TaskImages` 锁定完整的 process 到镜像映射。Docker 用含 digest 的坐标和对应的 SHA-256，Apptainer 用准入的绝对 SIF 路径与文件 SHA-256。引擎在宿主使用站点离线 launcher，任务在站点选定的容器内执行。按 Attempt 独占标签核对 Docker 的实际容器清单，排空后凭终态、工作目录和镜像身份对账，才清除本次实例。只读计划目录在同 Run 保持不变。站点须保证已准入程序、引擎环境与镜像存储不可变。

**IRENE-552 E2。** 新回执标记 `TraceOnly`，核对同名 history 及本次 trace 的完整原始摘要。按列名读取任务 ID、短哈希、原生 ID、进程、标签、状态、退出码、镜像、尝试号和工作目录，拒绝重复列名和列错位。从本次受控工作目录取得完整且唯一的 128 位任务键，对照短哈希，以状态和实际生产链判定缓存命中。新锁在 trace 中注明 `index_source: "trace"`，`index_sha256` 为空，不伪造引擎索引摘要。验读该标记须使用本版或更新的接收端。旧锁不含新字段，旧回执及录制夹具仍按原有 17 字节索引验读。中断时只登记可验证的成功子集供复用。历史任务查询按排空回执的摘要重读该 Attempt 保留的原始 trace，按控制卷保留的计划摘要核对已冻结的规则和站点镜像。成功时必须覆盖全部适用任务，中断时允许只观测到部分任务，但报告必须逐行匹配实有记录。工作缓存回收后仍可核验，不依赖引擎索引或任务文件。预约前沿同一 Run、session 和输入封套逐级回放父链，每级核对排空回执、原始 trace、对应版本的任务键、镜像和文件证据。每项命中的来源必须追到实际 `COMPLETED` 的 Attempt。不能只采信父记录的来源和本地摘要。锁内启动前对可复用文件重验字节，恢复后用新 trace 对齐全部成功任务，保留首次产出的 Attempt。不得用相同 task_id 推导复用。未通过证据核对的失败 Attempt 不可续，正常退出但证据错误停在 `verification_failed`。

1.4 发布使用独立的执行锁版本 2。公开视图保存逻辑任务、输入封套、会话摘要、原始 trace 和 index 摘要、任务与镜像摘要、复用来源及逐件关联。每件产物证明的 receipt_sha256 同时覆盖排空回执摘要、部署映射、执行会话、任务和来源集合。离线验读由词典和样本重建适用任务与产物集合，核执行身份、逐件证明和缓存关系。原始 trace、会话 UUID、workdir、宿主镜像路径和资源明细保留在私有侧。1.0–1.3 不接收新字段，1.4 不降级。外部来源认证仍需交接时的可信 manifest 摘要。

#### 展示信息与任务身份

**ADR-08、ADR-13。** 对 S1e 的 Nextflow trace，保留原始字节摘要。显示名 `name` 不参与任务键、文件选择或复用判断。其值为空且其余证据均成立时，按实际任务记录核对，无需预推展示名。缺身份列、篡改原记录或用显示名代替 `process` 和 `tag` 仍拒绝。此处不改变其他驱动的契约。

1. 以一条合法记录为例，生成仅显示名不同或为空的独立回执。任务、成员、文件来源与验读结论一致。保留原始回执各自的摘要，不重签历史记录。
2. 同一记录换成另一名样本的身份标签或与实际镜像冲突时，拒绝交付和相关复用。运行级标签仍不能证明矩阵成员，目录仍须逐件归属。对缺失证据不宣称完整。
3. S2f 的显式角色、上游实际生产者和已使用缓存的父链照旧核对。S2g 的 `image_only` 仅声明镜像，未出现不补任务，出现仍拒收。旧执行版的 16 项按原锁处理。采用 S2i 的新修订不再依赖内部标签。

#### 普通流程接入

**单文件起步（IRENE-548）。** `pack scaffold SOURCE --out NEWDIR` 显式指定单个 Python 文件、Snakefile 或 .smk 文件时，在新目录复制该文件并生成可编辑的标准文件交付模板、锁和表单。默认用合法目录名作 ID、版本 0.1.0、许可 NOASSERTION，按单列 sample、参数 JSON 与运行级 result.txt 约定生成。仅处理选定文件，不执行、不推测依赖或额外交付。约定不同须调整并重编。目录输入维持已有草稿模式。模板不会登记到站点或获取运行权限。

按[首个 standard Pack](../development/first-standard-pack.md)使用原生配置、表单、结果词典和声明式 QC。优先减少示例中重复编写的映射，保留用户显式参数和独立的预期结果。已有合成示例须在不添加 Hook 或改核心的条件下得到 17，改错 QC 期望仍能报告差异。只有声明无法表达的行为才交给相应的 qualified Hook。

### S2e 本地提交与入口摘要

Nextflow 的 `upstream.git_root` 显式选择提交校验。例如在包内 `source/` 安装独立的只读检出，声明 `git_root: source`、`revision: <完整提交号>` 和 `engine.entrypoint: main.nf`。站点 Entry 必须是包内 `source/main.nf` 的规范绝对路径。编译从该树核对 HEAD、提交对象及工作区树，单独计算入口原字节 SHA-256 并写进 Pack 锁的 files。变更提交或入口后须重新编译和独立准入。不能用部署方填写的提交号代替源码证明。

私有 `SiteProfile` 可为这类检出显式设置 `IncludeNextflowConfig: true`。仅限已核验 Git 来源的 Nextflow，入口同目录须有普通文件 `nextflow.config`。驱动仍只传一份 `-C`，先用 `includeConfig "${projectDir}/nextflow.config"` 引入该文件，再写入站点执行、追踪、容器和发布规则。站点须按受信代码审核配置及其递归引用，确认只依赖准入的离线资源，各进程仍服从站点约束。开关参与站点摘要，关闭或省略时沿用原摘要与配置字节。切换时使用新站点配置，旧 Run 恢复保留原配置。

要选择上游已核准的单个具名配置，站点管理员在同一文件设置 `"IncludeNextflowConfig": true, "NextflowProfile": "example"`，将 `example` 换成上游声明的名称。只接受单个 ID。默认配置省略 `NextflowProfile`，不显式填写 Nextflow 缺省的 `standard`。具名时，预检用 `config`，启动与恢复用 `run`，均传同一 `-profile` 和一个独占的 `-C 上游文件,站点文件`，让站点规则在上游配置合并后生效。名称无效、配置解析失败或站点本地执行器未生效均不通过预检。用同一标记的不同值核对原生解析和实际启动，核对所选后端、镜像和隔离选项。名称参与私有站点摘要，切换后须重新预检，不能复用原会话。表单与 Agent 无此选项，原有 `Profile` 仍为环境摘要。

源码可由作者在制备时一次性导入。Linux 发行包的 [prepare-git-source](../../packaging/linux/SITE.md#从本地-git-工作树制备-nextflow-源码) 可把普通检出、打包对象或松散对象的工作树复制到新 Pack，保存同一提交的独立证明，再用编译器核对。已制备 Pack 的使用者无需安装 Git 或再次转换。直接对未经制备的打包对象执行 `pack compile` 仍受下段约束。

编译与离线验读只接纳独立的普通目录和文件，包括可执行位。支持 SHA-1 和 SHA-256 提交，HEAD 可直接固定或引用本地分支的松散引用。须保留该提交的松散对象。通过受控根只读访问，重建整个源码树，排除顶层 `.git`。不执行 Git，不读取配置、索引、替代对象或外部对象库。未跟踪文件、空目录、链接、子模块、缺失证明及超限都拒绝。上限为 32 层、4096 项、单件 32 MiB、源码合计 64 MiB、提交对象 1 MiB。站点在整个运行期仍须保持准入卷只读且不可替换。

启动、预检、预约、实际执行前及排空均复核代码。重建计划只比对已经绑定的来源身份，预约前由 CheckLaunch 核对现有目录，在 work.lock 下物化前由 Materialize 核对，不在同一操作中为重建计划再通读一次。任务计划、缓存封套、排空回执、任务记录及恢复父链同时绑定提交与入口摘要。词典 1.7 要求 `source` 同时给出 `commit` 和 `entry_sha256`，使用执行锁 5。无 validation 时沿用 1.4 任务规则，有 validation 时沿用 1.5 表证据，含 reference_required 时一并执行 1.6 交接检查。离线从词典重建冻结计划，与执行身份、任务、复用和逐件回执对账。离线一致性依赖外部保管的 manifest 摘要，不能独立认证原始 Git 仓库。

同一站点升级 Pack 后，历史任务按数据库中原 Attempt 的执行封套验读。控制卷的主计划、追踪计划和缓存回执须对应同一份追踪计划摘要。按留存的 Pack 锁、输入、参考和完整计划重算封套。旧入口使用版本 1 的入口摘要，Git 来源使用版本 2 的提交和入口摘要。沿用站点、镜像、排空和原始 trace 检查。即使局部摘要已重算，缺件或与原封套冲突也须在筛选和分页前返回 `TRACE_UNAVAILABLE`。读取无需原检出或工作缓存。当前启动、恢复及发布仍须通过当前部署准入。

合成录制重放时，声明 git_root 必须提供版本 2 回执，其中 `source` 的两项必须与本次编译实测值一致。版本 1 回执不接收该字段。

未声明 git_root 的旧 Nextflow 与 custom 仍按实际入口 SHA-256 核对 revision，不根据字符串长度切换模式。旧词典和执行锁 1–4 沿用原检查，不接纳新证据。声明 git_root 后缺失或冲突直接拒绝，禁止退回旧校验。Bulk 现有合成录制仍只验证夹具，未安装源码，保持 `ready=false`。

### S2f 完整进程清单与本次任务

**中断时的退出证据（IRENE-524）。** 仅当 Nextflow 引擎非零退出且 `ABORTED` 行退出列为 `-` 时，允许用已排空 Docker 清单中同一任务工作目录、同一获准镜像的唯一非零退出码核对该行。此时 `.exitcode` 可缺失，存在则须一致。保留原始 trace，仍核对索引和容器清单。中断任务不交付产物，也不能作为缓存来源。其他后端、缺证或冲突均不适用这条例外。

下列 S2f/S2g 行为保留给显式进程清单。允许内部步骤变化的新版本见 [S2i](#s2i-标准包的内部步骤)。

Nextflow Pack 可在 `engine` 下显式声明获准的全部进程。例如：

```yaml
processes:
  PREP: auxiliary
  UNUSED: auxiliary
  COUNT: output
  JOIN: output
```

进程名沿用精确 selector，区分大小写，最多 192 字符。清单含 1–4096 项。`output` 与所有产物规则（含未选中分支）引用的进程集合必须完全一致。`auxiliary` 显式允许无交接文件的任务，不能用于任何产物规则。未声明清单的旧 Pack 仍只准入原规则中的进程，不能据此推断生产清单。custom 不接受该声明。

即使进程未运行，其名称也会作为字符串写入 `trace.images[].process`。为符合执行锁的路径保护，Pack 编译与独立词典校验均拒绝以 `file:` 开头的进程名，仅此前缀忽略大小写。该规则覆盖所有清单键及新旧输出选择器。`FILE:IDLE` 和 `FiLe:IDLE` 均拒绝，`FILE`、`FILE_A:IDLE`、`OPS:FILE:IDLE` 仍合法。

站点 `TaskImages` 逐名与清单完全匹配，未运行的进程也要固定并核对镜像。多个进程可共用同一镜像。重复或冲突的站点字段、进程键、同一镜像的不同摘要、缺项或额外项均拒绝。站点负责批准镜像并保持不可替换，Pack 不指定宿主镜像路径。录制回执的 images 也必须覆盖完整清单。

每个 `auxiliary` 进程本次可不运行，运行时仅支持一条 run 级、tag 为 `-` 的记录。按常规核对镜像、索引、退出、排空及复用来源，不分配样本，不从工作目录收集文件，公开任务的 `source_artifact_ids` 必须为 `[]`。未执行的进程只留镜像映射，不补任务。所有 `output` 仍按 S1e 选择分支、核对每个任务和文件。禁止将未选分支、额外 tag 或缺失的必需任务当成辅助任务。

带标签且无交接文件的进程在 `engine.processes` 中用对象显式声明，例如 `{auxiliary_tag: build_index, when_config: {enabled: true}}` 或 `{auxiliary_tag: '{sample}'}`。固定 run 标签须符合 `[A-Za-z0-9][A-Za-z0-9_.-]{0,127}`。同一个 `s000001` 在声明固定标签的进程中归 run，在声明 `{sample}` 的另一进程中归对应样本，与记录顺序无关。`{sample}` 只查冻结执行名到样本的唯一映射，多行同样本共用一键。可选的 `when_config` 沿用产物分支条件，未选中时只核镜像。匹配、恢复和离线验读均保留原标签，每个完整进程名与标签组合允许零或一行。错名、错标签、重复键、跨样本复用或冒领文件均拒绝，辅助任务不能满足产物或 QC 要求。

显式清单写入词典 1.8 的 `processes` 和原 Attempt 的追踪计划。执行锁 6 的冻结计划用 `processes_sha256` 绑定按进程名排序的紧凑 JSON 对象，保留名称的大小写。沿用 S2e 对可选 Git 来源、表核验及交接证据的约束。离线从词典逐名核对 `trace.images`，从 `trace.tasks` 核对实有任务及每件归属，缺项、重复、错配或版本降级均拒绝。保留 S2e 的同站点历史验读边界和可信 manifest 摘要要求。旧词典与执行锁 1–5 不接收新声明。

S1e 的可选运行级字段仅用于词典 1.8、执行锁 6，参与词典和 Pack 锁摘要。使用时独立修订并重新核准。旧读取器拒绝新字段，省略时保留原序列化。冻结的 `TaskRule` 通过 `run.TaskPlan` 传递标签、交付路径和可选的任务内来源。私有 `TaskEvidence.Files` 按交付路径索引，显式来源保存在 `Member.TaskPath`。恢复按原任务内路径复核文件和缓存生产者。离线按冻结计划和 `source_artifact_ids` 对应每一件。

新旧历史查询均在筛选和分页前核对留存文件记录的路径、角色及逐规则基数。失败任务和辅助任务不得声称交接文件。矛盾时返回 `TRACE_UNAVAILABLE`，不返回部分记录。工作缓存已清理时仍可检查这些关联，不能据此重新证明已清理文件的原始字节。

### S2g 镜像清单和任务接收权限

生产核对副本 `1.0.0-alpha.4.production.3` 写入 `review_only: true` 并重新制锁。沿用 `.production.2` 的清单， 从随包编译结果读取全部产物规则，按固定清单生成 6 项 `output` 和 50 项 `image_only`。通用入口先核对全部名称和共享镜像摘要，再按镜像去重检查。任务归属、缓存和独立验读沿用 S2f 的显式许可规则。离线测试使用取消的 Docker 客户端调用和合成 SIF 替身，未核验镜像实物。

IRENE-319 的生产核对表包含 56 个进程名，其中 6 个已有产物规则。只用这 6 个名称核对站点会漏掉其他镜像。把其余名称全部声明为 `auxiliary` 又会给未经核实的任务分配执行记录。新增 `engine.processes` 枚举值 `image_only`，用于要求站点锁定镜像、尚无可接收任务的进程。

- 复用 S2f 精确名称、词典 1.8 和执行锁 6 的 `processes_sha256`。模式参与摘要。旧读者遇到新值须拒绝，既有锁和未使用此值的 Pack 不变。未知值、重复键、缺少产物规则对应的 `output` 或把产物进程降为 `image_only`，在编译和独立验读时均拒绝。
- 站点和交付代须包含所有声明的镜像。只锁镜像的名称在本次没有任务时不产生任务、文件、QC 或缓存记录。如果实际出现，任何标签、退出状态及缓存状态均不能使其成为已归属任务。已有失败诊断可以保留，禁止据此发布、确认复用或签收。离线验读不能只核对摘要而跳过任务权限。
- 新生产制备副本另起版本和锁。按对应版本清单和产物规则生成两组声明，禁止从某次运行反推集合。验证完整的 56 项可进入逐镜像检查，只给 6 项、遗漏 1 项、同数换名或混入测试流程均失败。增加合成反例，分别为未运行的进程删去镜像、为其添加一条未标记或带样本标签的任务、伪造缓存来源。原有 `output` 的必需交付、`auxiliary` 的重数和历史代的验读保持原约束。

镜像核对通过后仍维持生产核对副本 `ready=false`。有真实任务的进程需另行核准精确名称、触发条件、任务标签、归属、重数及恢复身份，再声明可接收规则。不得按名称后缀匹配，或把未知记录从 trace 中滤掉。

#### 安装入口与服务准入（IRENE-425）

制备入口在生成的 `workflow.yaml` 顶层写 `review_only: true`。该可选字段只接受布尔值 `true`。核对稿可以保留完整的产物、指标和镜像清单，允许编译、核对输入与只读导入。`init --pack` 验锁后在写出前拒绝，禁止登记为活动或恢复版本。产物非空和清单中存在 `image_only` 均不足以确定用途。执行版本省略该字段，仍需站点授权及完整绑定。

`pack.lock.json` 已记录整个 `workflow.yaml` 的摘要。增删限制须重新编译，旧锁不能沿用。此改动不改变输入、结果契约或既有执行版本的锁。既有未标记的核对副本缺少可供机器区分的用途信息，应保留原件并按核对模板另制新副本。不能把候选摘要抄入执行配置作为审批。

`start-site` 将原配置交给服务。首位管理员只在默认项和全部追加项通过同一次服务准入后创建。每项分别核对站点提供的 `PackLockSHA256`、安装内容、入口、计划、镜像和参考授权。错误指出配置项，禁止从本地文件自动补核准值。站点须对照包外可信发布记录核对来源。只读登记不参与执行选择，恢复项保留原锁和授权范围。加装与切换预览检查相同的包、入口、计划、镜像映射和参考授权。主机绑定缺项在离线预览中提示，激活时必须补齐。运行环境的镜像实测留给服务。老式 custom 站点未设置计划文件和引擎参数时保留原有参考浏览能力。运行时仍须核验封存计划与实际资源。

显式计划布局缺少必需的参数文件或占用保留文件名时，拒绝启动，保留控制库和历史计划。改成另一份有效布局后可重启，旧计划与新布局不匹配时仍须在执行前拒绝。

活动项的 `Program` 必须是绝对路径，容器内程序也遵守此约束。Nextflow 按进程绑定镜像。其他引擎必须选择本机、Docker 或 Apptainer 运行。Docker 的 `Image` 固定到摘要，Apptainer 填写绝对路径 `Image` 和 `ImageSHA`。缺少这些绑定时，离线预览提示待补项，启动在建号前停止。绑定齐全后，运行环境是否可用仍由服务探测。

验收使用临时合成站点。已核准、声明和绑定齐全的包能通过原入口到达预检，流程 ID、版本后缀、目录名和包外报告均不决定资格。缺声明或绑定时停止，追加项不能借用默认项的许可。首跑不要求已有任务记录、交付代或结果签收。

### S2h 官方测试草稿的清单成员核对

Linux 安装包的 `--bulk-test` 草稿预填 `IncludeNextflowConfig=true` 和 `NextflowProfile=test`，保留环境摘要和站点授权占位符，镜像表留空。打包时在源码树生成 [任务候选](../../packs/bulk-rnaseq/site/test/TASKS.md)，随包校验。候选只供对照，禁止并入输入锁或授予任务资格。制备不执行上游配置，草稿仍禁止建号和启动。

IRENE-379 在 `start-site --prepare 新目录 --bulk-test` 上增加可选的 `--test-source 本地仓库`。省略时仅生成输入核对稿。指定时只从该可信离线 Git 仓库取随包测试声明固定的提交，在安装包和原仓库之外新建独立副本。沿用 S2e 编译核对整棵检出，声明 `upstream.git_root: upstream`，将 Entry 指向副本内的 `pack/upstream/main.nf`。用随包测试清单的摘要核对输入声明、入口、`nextflow.config` 和 `conf/test.config`，不解析配置。保留 `bulk-rnaseq-test` 身份、输入参数和合成产物规则，版本见下表。`test-checks.json` 记录提交、入口和两份配置的摘要、新候选锁摘要及待核事项，保持 `ready=false`。

`--test-source` 只接受明确指定的工作树根（包括链接工作树）或裸仓库根。禁止从父目录或相邻同名 `.git` 仓库猜取提交。传入工作树的 `.git` 元数据目录时拒绝制备。

仅用临时无任务标记提交验收。核对独立副本能通过入口源码检查，缺少指定提交、散文件、缺件、摘要不符或已有目标均拒绝。副本发生变动时重新编译须拒绝。未核准锁仍在只读预览时被拒，旧副本和共享输入模板不动。源码核对不代表生效配置、站点预检或运行验收。

**IRENE-443 · 按生成件分别制锁。** 完整版本以 `1.0.0-alpha.4` 开头。保留原 `inputs.yaml` 及任务候选的输入摘要。不能用新版覆盖历史目录或复用核对锁。

| 制备入口 | 新版后缀 | 用途 |
| --- | --- | --- |
| `--bulk-test` | `.test.1.input.1` | 输入核对，声明 `review_only: true` |
| 再加 `--test-source` | `.test.1.source.2` | 源码核对，同样只读 |
| 默认 `prepare-pack` | `.execution.4.images.1` | 普通 Bulk，复用 `rnaseq-reference-v1`，增加 Salmon 表交接，结果词典 `.execution.4` |
| `prepare-pack --production-review` | `.production.3` | 历史生产核对稿，保留 `review_only: true` 和原 56 项 `processes` |
| `prepare-pack --test-execution` | `.test.1.execution.2.images.1` | 官方 test，按 S2i 声明交付和内部镜像，按 Standard 首装授权 |

**普通 Bulk 离线启动（IRENE-495）。** 原 `prepare-pack` 在普通执行声明 `1.0.0-alpha.4.execution.3.images.1` 中仅锁定 `pipelines_testdata_base_path: "."`。这样 nf-schema 校验未使用的测试目录时只需访问本地启动目录。保留原有双槽参考、结果词典和镜像映射及各自新锁；旧 `.execution.2` 与 `.execution.2.images.1` 仍按原声明、原锁核对和恢复。随包基础示例、生产核对稿和官方 test 均保持原样。

验收时用同一组合成输入比较新旧执行包。新包的 `plan/params.json` 只增加上述一项，样本表和驱动配置字节一致，上游参数校验保持开启。重新编译应得到同一新锁。替换目录值后重放须拒绝。

**IRENE-461、IRENE-462、IRENE-471 · 首装授权与普通 Bulk 执行入口。** 普通 Bulk（原 `bulk-rnaseq 1.0.0-alpha.4.execution.3.images.1`，结果词典 `1.0.0-alpha.4.execution.2`；旧 `.execution.2` 与 `.execution.2.images.1` 保留）与官方 test 执行版采用[同一站点契约](workflow-library-and-configuration-spec.md#首站补缺与来源复用)。提供模板后指定管理账号在终端确认一次，站点留存版本与锁摘要。`--json` 只读，显式 `--local-admin` 保留两步流程。已有独立核准原锁可显式改用 `--approval LOCK`。任何一路成功均满足 Pack 首装授权项。制备报告、核对稿锁和历史生产锁不能替代。追加、换版与恢复仍按各自的版本和摘要校验。授权不计入 S2 运行结果。

普通 Bulk 执行版沿用随包 `packs/bulk-rnaseq/workflow.yaml` 的样本表列、可读阈值、17 项固定参数（含 `aligner=star_salmon`、`skip_bbsplit=true`、`skip_pseudo_alignment=true`、`rseqc_modules=…,tin`）及双槽参考契约 `rnaseq-reference-v1`（`fasta`、`gtf` 与 `annotation_style` 派生的 `gencode`），并由普通执行声明追加本地目录固定参数 `pipelines_testdata_base_path=.`，不借用 `NextflowProfile=test` 或八槽参考。经逐文件核对 `nf-core/rnaseq 3.26.0`（`e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`）的真实工作流与模块配置，本版以词典 `1.10` 声明：

- **内部镜像键（55 项，24 个上游坐标）。** 覆盖普通 Bulk 固定参数与双槽参考下可达的完整调用路径，含缺 `transcript_fasta` 时由 `PREPARE_GENOME` 调用的 `MAKE_TRANSCRIPTS_FASTA`（`modules/nf-core/rsem/preparereference/main.nf`，已载入同版审计），以及 `strandedness=auto` 且无预建索引时调用的 `SALMON_INDEX`。不纳入 `BBMAP_BBSPLIT`、`FASTQC_FILTERED`、伪比对及 `STRINGTIE_STRINGTIE`。制备普通 Bulk 时（或对已制备 Pack 配 `--lock-sha256`）可通过 `--coordinates` / `--reuse-profile` 与 `--candidate-profile` 按已有坐标与固定摘要生成可供 `--profile` 直接使用的候选映射，显式报告缺失坐标与键，冲突、共享镜像不一致或短名猜配均拒绝，仍保留 `--check-images` 核对与换版确认。
- **交付规则（12 个进程，每样本 17 条 `source_bytes` 和 1 条 `tsv` 规则）。** 逐样本收取 STAR 日志与剪接位点、Picard 输出的 BAM（保留已标记的重复读段）、对应的 BAI 与最终 flagstat/idxstats、featureCounts biotype 汇总、四份 RSeQC 文本（`bam_stat`、`infer_experiment`、`read_distribution` 与 `RSEQC_TIN` 的 `{sample}.summary.txt`）、合并链向 bigWig，以及原始 FastQC 的 6 项可选 HTML/ZIP。早期同名统计任务不能代交，成功计划仍要求各样本必交产物齐全。
- **IRENE-542 · 普通 Bulk 新运行。** 在上述 12 个交付进程之外，另按完整进程名核验 BAM 路线的三个生产者。保留旧版原锁、原件、原有的内部任务和未交付状态。禁止从旧目录回填。新版本须独立核准，使用同版 TableValidator。
  - 词典 1.10 的必交逐样本 `salmon_quant` 可显式声明 `published_directory: "{sample}"`，仅用于固定的 `{sample}/quant.sf`。对 `SALMON_QUANT` 比较本 Attempt 发布链接的字面目标与 trace 工作目录加样本 token，全程不跟随链接。仅从对应任务目录独立安全打开、度量并封存该普通文件。不得枚举目录、取其他成员或以目录代替文件。未声明时仍须逐文件发布链接。
  - `CUSTOM_TX2GENE` 的 `run_tag` 为字符串 `"null"`。显式声明 `transcript_id,gene_id,gene_name` 三个 string/id 列，转录本唯一，一个 gene ID 只对应一个非空名称。定量必须覆盖全部映射转录本。采用该映射的词典中，每个矩阵须指定关联此类映射的定量见证，包含矩阵的交接也须包含其定量和映射角色。矩阵前两列按实体分别核对原转录本及 gene ID、原 gene ID 及名称。注释、完整 ID 集和各样本值均逐项核对，行序可异。
  - `TXIMETA_TXIMPORT` 的 `all_samples` 仅认领任务。转录本三表分别对同代 `quant.sf` 的 NumReads、TPM 和 EffectiveLength。基因计数和 TPM 显式声明 `matrix.sum_by_gene: true`，只允许三列映射关联的转录本 `quant_role`，按样本、基因精确求和 NumReads 或 TPM 验证原合并表，禁止用于 bp 或缩放表。所有表 `scaling=none`。沿用 12 位无损十进制与逐表成员检查，无排除证据时缺任一列拒收。
  - `salmon-matrices-v1` 仅交接上述五表、三列映射、每个样本的 quant.sf，均为可下载原件。参考沿用冻结闭包，ID 原样保留，协议未知显式记录为 null，此交接不要求协议。`rna-complete-v1` 保持 blocked，缺协议证据、tximport 基因有效长度、scaledTPM 与 lengthScaledTPM 的独立见证。不能用 quant.genes.sf 代替转录本汇总，不能截断或放宽精度。MULTIQC 目录和合成的 mapping_counts、star_mapping 不交付。
- **IRENE-476 · 单样本 QC。** 普通 `.execution.2`（新包 `.execution.2.images.1`）把 `tin_summary` 原件作为唯一指标来源，按 `Bam_file` 精确核对 `markdup_bam` 的同样本文件名。按顺序核对 `TIN(mean)`、`TIN(median)`、`TIN(stdev)`，闭区间上限分别为 100、100、50。只取中位数为 `rseqc.tin.median_score`，单位 `score`，实测仍为 `unclassified`。原件保留原字节。制备时 `qc_status=unknown`、`ready=false`。已制备的普通 `.execution.1` 按原锁和原字节规则读取，指标为空；无映射的 `.execution.2` 保留原锁和原 TIN 行为，`images.1` 后缀使用独立版本与锁。

**结果词典 1.10 的单样本分数表。** 公开 `tsv` 格式可显式声明 `sample_file_role`，指向另一项按样本必交的固定文件。两项均为无条件 `one`。原表严格一行，首列为 `string/id`，也是指标的 `owner_column`。该值必须逐字匹配冻结计划中指定角色、同一样本的完整相对文件名，不做路径裁剪、去后缀或标签推断。其余列为必填的 `decimal/score`，各自声明正整数 `score_max`。沿用有界机器十进制词法，先以精确值核对范围 [0, score_max]，再按最近偶数舍入到小数点后 12 位，非零舍成零时拒收。表头、归属、数值、文件摘要任一不符，交付和离线验读均失败。该声明不启用矩阵验证，不改变未声明的 TSV、旧词典或公开 Decimal 语法。

原 `.test.1.execution.1` 按完整进程名分别声明 12 个产物进程、40 个辅助进程和 16 个 `image_only`。后者包括 10 项资源相关标签、3 项空元数据、2 项同名矩阵和 1 项目录发布。原版遇到这些任务仍拒收。

[新版执行声明](../../packs/bulk-rnaseq/site/test/TEST.md#制备测试执行包)保留 12 个交付进程、23 条文件规则及原有镜像绑定。内部步骤依 S2i 记录，换版重新核准。运行级标签不能证明矩阵成员，目录链接不能代替逐件来源。候选保持 `ready=false`，QC 未判定。站点首跑只准备 test 与 Docker 本次所需的核准件，首次预检无需历史任务或结果。

IRENE-331 的 [check-members](../../packs/bulk-rnaseq/site/test/TEST.md) 在默认只读模式下用独立证据核对表内成员和可选的外部视图。匹配退出 0，拒绝退出 1，缺视图退出 3。管理员负责证据来源。此模式不向执行驱动交付额外成员，也不证明真实运行环境的可见性。

IRENE-320 的输入草稿有八个参考槽。`bbsplit_fasta_list` 的文件摘要只能证明清单字节。管理员在包外核对这份草稿时，还要能识别清单中缺少独立绑定的目标。按随包上游 schema 的两列格式，逐行核对名称、目标和获准成员，区分清单本身、目标文件以及隔离后的可见性。只核对明确选中的本地参考。禁止根据不可信文本打开未获准的宿主路径、联网取件或扩大挂载。

仅以合成文件验收。两行各能对应独立记录和选中视图时，报告成员匹配。清单不变但目标缺失、等长替换、重复或歧义名称、跨根引用、未绑定目标均须指出问题并停止。报告只给出槽位、行号和原因，避免公开本机路径。现有八槽输入准入、成员匹配和真实执行预检分开报告。没有可核对的视图就明确记录未验。清单核对不授予执行许可，不更改站点、生产配置或原锁。

**制备新修订（IRENE-365）。** 在原八槽文件草稿上，`check-members --prepare-revision <新版本>` 要求清单逐行匹配独立登记，目标集合与 `--selected` 完全一致。Pack 保留行序，把第二列改写为相对驱动启动目录的路径，在草稿内新建目录写入新表和 `reference.json`。新修订以新表为主文件，所选目标为同槽附属文件。通用层只按登记读取参考文件，不解析清单内容。该模式与 `--view-root` 互斥，已有目录不覆盖。退出 0 仅表示制备成功，视图和预检仍为未验，`ready=false`。

验收时在独立参考副本使用新修订。原绝对路径不可见或指向同名异文时，首启和同会话恢复都应从参数文件定位新表，在 `cache/launch` 读到两件只读副本，同目录未选的第三件不可见。漏选应阻止制备。新表或附属文件缺失、内容改变时，旧绑定须失效。上游在其他工作目录的解析及真实容器可见性另验。

### S2i 标准包的内部步骤

**ADR-10，IRENE-464。** 仅限 `qualification_tier: standard` 的 Nextflow 文件交付包。已有任务规则使用 S2f/S2g 的原契约。新修订可以只在 `engine` 中补充一份 `internal_images`，列出本包允许内部计算使用的站点 `TaskImages` 键。例如 `internal_images: [COUNT]` 允许任意内部步骤复用 COUNT 的固定镜像。包作者无需列出这些步骤或标签。

- 键沿用进程名语法，列表非空、无重复，与 `engine.processes` 互斥。完整的站点绑定集合由所有交付进程名和这份列表取并集，沿用 4096 上限和现有核准检查。同一键可同时是交付进程名。已有同名绑定仍须精确匹配。没有同名绑定的内部步骤只接受列表内的固定镜像，不能借未选镜像或任意相同仓库的标签。Docker 核对实际容器，Apptainer 沿用已核准 SIF 的核对，按运行时能力报告证据。
- 结果词典 `1.10` 带 `internal_images` 和完整的交付角色，不带 `processes`。使用执行锁 7。绑定列表、产物规则、版本与站点配置。保留 S2f 的可选 Git 来源、运行级标签、任务内路径和表格交接语义。更换版本需重新核准。旧词典与旧锁不接受新字段，不能通过改版本或重启改变旧 `image_only` 的语义。
- **先按进程划界。** 所有交付规则中的进程名均保留给交付，含未选分支。按原冻结任务键逐件核实生产者、路径、成员和必需 QC。错误或重复标签、额外分支、缺少必需件均不得发布。其余任务只记录实际观察，没有样本归属，不能提供文件、决定成员或填补 QC。保留上游原始记录，公开锁的内部任务统一用 `tag: "-"` 和 `source_artifact_ids: []`，不暴露路径等动态标签。
- **记录与复用。** 逐行核实本次执行、镜像、退出与索引。内部步骤可增减、重排、缺少标签或标签相同。使用尝试内唯一任务号与完整任务哈希区分。同一运行、封套、会话及来源下，内部缓存按进程和完整哈希定位直接父次成功记录，核对镜像、尝试及来源链并且只消费一次。允许未复用的内部步骤省略或重算。未证实的缓存命中、重复身份、记录矛盾仍拒收。保留交付任务的原复用条件。
- **验读。** 在线、重启、录制回放及离线交接使用同一边界。离线核对冻结角色和镜像集合、内部行的空文件集、原有生产者与复用证明。可信来源仍依赖交接时提供的清单摘要。追踪不全不能标记完整。

**验收。** 合成 A=8、B=9、合计 17。内部步骤共用已核准镜像，增加同名同标签任务，不改交付规则也可冷跑和中断后恢复，重启后可读，离线核验通过。额外 COUNT(C)、重复 COUNT(A)、缺 B、互换归属、内部任务认领文件、未核准镜像、未知缓存、缺行或版本错配均不得放行。旧版继续拒绝实际出现的 `image_only`。不得硬编码流程名称和进程数量。

### 安装用的上游镜像映射

**IRENE-475，已批准，待复核。** Standard Nextflow 执行包可在 `workflow.yaml` 的 `engine.task_coordinates` 声明一份非空映射。键集须与全部交付进程和已声明镜像键的并集完全相同，保留命名空间。值使用带仓库主机名与完整路径的 Docker 引用，显式给出标签或 `@sha256:` 加 64 位小写十六进制摘要。拒绝空值、重复键、缺项、额外项和动态表达式。多个键可共用同一引用。

制备工具只从所选配置已经核实的映射生成此字段。普通 Bulk 和官方 test 各用自己的 `task_coordinates`，结果词典版本不变，成品版本在原执行声明后加 `.images.1`（如 `.execution.3.images.1`、`.test.1.execution.2.images.1`）。不扫描运行分支，不按短名补全。映射由现有锁的 `files["workflow.yaml"]` 覆盖，不另发镜像锁。报告可显示同一份生成结果，安装时只读已验锁的包。此字段不改变结果契约、站点权限或任务归属，也不批准标签指向的内容。省略时旧锁、手工绑定和运行记录继续有效。详见[安装确认](workflow-library-and-configuration-spec.md#安装时准备-docker-镜像)。

### 部署资格

| 后端 | 主用环境 | v1.0 验证边界 |
| --- | --- | --- |
| **Docker（主路径）** | 现代本地 Linux、工作站和已有受管 Docker 的计算节点 | G1 优先跑通固定 digest、只读输入、受控 work/tmp、无 Docker socket 透传和两级清场；镜像必须带外准入，离线启动缺镜像即失败 |
| **离线 Apptainer** | 无 Docker 的现代 Linux 本地节点及已分配的现代计算节点 | G1 验证现代本地 rootless Apptainer、34 件 SIF 闭包和基本隔离。保留普通用户的本地执行路径 |

**用户级 Apptainer（IRENE-206）。** 站点管理员可在 Apptainer 的 SiteProfile 中指定可选的 `ApptainerPath`，为专用、受管理员控制的目录下名为 `apptainer` 的可执行文件绝对路径。只接受本地文件位置，拒绝相对路径、路径列表、参数和不可执行文件。执行身份沿用现有站点配置与版本锁，运营者变更执行环境时更新 Profile。此字段只进站点配置，不由客户端填写，不写入对外响应或交接包。

环境就绪检查与启动使用同一选择。指定时，直接执行的后端调用该程序。Nextflow 以裸命令名多次启动容器，系统在本次 Attempt 的私有目录放一个同名入口，只转交指定绝对路径，并将该目录放到受控搜索路径首位。不会引入安装目录的其他程序。指定程序在运行中失效时，下次调用失败，不改选另一套安装。未指定时保留原直接执行默认值和 Nextflow 受控搜索范围，不借用启动服务的个人 PATH。保留已有 SIF 身份、断网、挂载和工作目录隔离。验收覆盖系统默认、用户安装、路径无效、同名程序、无关后端，以及本地两镜像合成计数的冷启动、中断、恢复和交接。

以下条款专用于离线 Apptainer。准入单位是固定 release 的**进程 → 本地镜像**映射。nf-core/rnaseq 3.26.0 清单有 56 个进程和 34 个唯一 image_coordinate（15 个 Wave、19 个 quay）。操作者带外提供逐项 `{image_coordinate, absolute_sif_path, size_bytes, sha256}`，及 56 个进程到该清单的引用。每个路径必须是获准只读镜像根下普通 `.sif`，计算节点服务账号可读、用户不可替换。doctor 核文件原字节；同坐标异摘要、少一个文件、漏一个进程、有未准入 selector 或仍解析到 registry 都拒绝启动。部署侧私有镜像准入锁 `apptainer-images.lock.json` 保留 34 个实际绝对路径与摘要；进入代的执行快照用逻辑镜像 ID、摘要与 selector 映射，保留 S2 脱敏边界。仓内现有清单给出上游坐标，站点烧制 SIF 的绝对路径与实测摘要在部署时生成。[源清单](../../packs/bulk-rnaseq/site/container-inventory-3.26.0.json)

| runner/doctor 所有的配置 | v1 准入值 |
| --- | --- |
| 进程和镜像 | `process.executor='local'`，每个获准 process 用固定 withName 绑定绝对 SIF。v1 可在已分配的现代 Linux 计算节点本地执行，不代提交 Slurm/PBS。 |
| 运行时 | `apptainer.enabled=true`；docker/singularity/conda/podman/shifter/charliecloud/spack/wave/fusion/tower 均禁用。清除 Docker runOptions、socket、用户环境与站点任意覆盖。 |
| 缓存 | `NXF_APPTAINER_CACHEDIR` 和 `apptainer.cacheDir` 指向同一个显式可写目录；移除继承的 `NXF_SINGULARITY_CACHEDIR`。不依赖 libraryDir、用户 HOME 或在线缓存回填。 |
| 目录/挂载 | `apptainer.autoMounts=true`，`stageInMode='copy'`。引擎视图 `engine/work/tmp` 是 S2 的稳定 `W/cache/work/tmp`，将 `NXF_TEMP` 设为其绝对路径。宿主 `TMPDIR=W/cache/tmp`，任务容器的 TMPDIR 应指向其实际可写、已绑定的临时目录，并经 G1 读写探针核实。引擎视图复用 S2 的 work、launch、nxf-home、home。不得因新 Attempt 改输入路径或重写稳定样本表。 |
| 断网与清场 | 运行与预检均置 `NXF_OFFLINE=true`，按 25.04.3 支持的 CLI 入口设置 offline；预检和引擎均处于同一强制禁网边界。候选外层 `unshare --user --map-current-user --net`，内层 `--containall --cleanenv --no-home`。唯一 Attempt 运行名、清场级别和 resume 沿用 S2。 |

doctor 用实际计算节点的 UID、挂载和部署锁验证 Nextflow/JDK/Apptainer 可执行文件及版本、上游版本约束、隔离能力、references/inputs/sifs 可见、缓存/temp 可写、引擎有效 selector、资源限额及受控环境。必须在禁网下真正 exec 已准入 SIF，核工作目录内的输入读、输出写、清场结果。`nextflow config` 成功只能证明配置可解析。[Nextflow 进程容器配置](https://docs.seqera.io/nextflow/container)

**分阶段真机 Go/No-Go。** G1 先在现代 Linux（≥5.6）验证 Docker 主路径和现代本地 Apptainer，记录内核、Nextflow 25.04.3、容器后端版本、运行身份、站点策略、峰值空间/耗时和每项结果。任一该阶段必需能力失败则对应部署 profile 为 No-Go，禁止静默放开网络、切换后端或把配置解析记为通过。老旧 HPC 的支持、嵌套用户命名空间及站点兼容专项验证延至 v1.0 之后。该环境保持 `unverified`，不列入 v1.0 支持矩阵或放行条件。

| 用例 | 必须取得的观测 |
| --- | --- |
| rootless namespace 嵌套（老旧 HPC，v1.0 之后） | 在老旧目标 HPC 的真实 `unshare --user --map-current-user --net` 中启动 rootless Apptainer 并运行固定任务。探针证实无外网、进程退出且已排空。若遇 EPERM，记录内核/站点因素并拒绝该旧环境 profile。 |
| 现代本地隔离与 autoMounts（G1） | 在现代本地 rootless Apptainer 带三项 runOptions 读 staged 输入、只读 reference、写 work/tmp 和结果；宿主 HOME/凭据不可见。对比 TMPDIR/NXF_TEMP、XDG、需传入的任务变量与 `APPTAINERENV_*`/`SINGULARITYENV_*`，冻结最小 envWhitelist。 |
| 缓存与离线闭包 | 空 HOME、空缓存下完整 SIF 运行；设互异的 legacy/env/config 路径观察实际优先级，再还原唯一受控路径。删除/改坏一只镜像须在启动前有界失败，无下载、无重试挂死。禁网离线 keyring 签名验证如启用，另记结果。 |
| 部署/IO/恢复 | 对比绝对 SIF 的实际 inode、读写字节、scratch 峰值与 `stageInMode='copy'`，确认计算节点能读全量 34 件且配额覆盖；真实小任务中断后按 S2 核 cached task 集合、清场与本次 trace。 |

## 6. internal/track 封存与窗口查询

**代内路径约定。** 新代原件在 `results/<relative_path>`。从不带根前缀的规则路径构造一次，`artifacts.json`、manifest、读索引、下载和原生轨道共用此路径及摘要。禁止 `data/`、重复前缀或把展示副本登记为原件。新代使用唯一的 `manifest.tracks[]`，无轨道写空数组。原生 BAM 与 BAI 必须同代同 owner 配对，BigWig 只指向原件。BEDPE 的展示数据、索引与 provenance 另存 `tracks/<artifact_id>/`。

**历史兼容。** 已发布代和已持久化发布意图按原 manifest 字节、原词典与原路径验读和恢复，包括 `data/` 下的原件。禁止迁移、补写、试探相邻目录或回退 CURRENT。历史轨道允许原有内联清单或已封存的 `track-inventory.json`，二者同时出现即拒绝。两者均缺时只保留已有的 BED/BEDPE 按需准备能力，不凭后缀虚构 ready 原生轨道。未知版本、新旧格式混用或新代漏件均失败，禁止失败后改用旧校验。

`internal/track` 在科学校验完成、进入 `publishing` 前准备有界 BED/BEDPE/annotation 展示衍生物。在本 Attempt 的私有工作区生成并持久化冻结源，对应的最终位置为 `generations/<g>/tracks/<artifact_id>/`。目录末段原样使用通过第 3 节校验的 ArtifactID。原始 artifact 保留在 results/。每个 PET 源行产生两个 longrange anchor 展示行，score 是展示标志 1；原始 MAPQ、PET 数和 anchor 行数分别计。BigWig/bigBed/hic 为自索引原件，走原件 Range/索引读取，永不预生成 .tbi。BAM/BAI 等原生配对也绑定同一个 generation。

站点部署可选 `track_precompute`，缺省三项为零。内存预算按在用源、保留的成品、排序行和索引分配估算，每件另预留 8 MiB。该预算仅用于控制预生成分配，进程 RSS 由站点单独限制。单件展示数据、索引及来源记录合计限 64 MiB，展开索引限 16 MiB。验收夹具的 conformance 用 4,096 件、30 秒、256 MiB 的独立预算。

1. 固定源代/候选代、artifact_id、revision、converter_id 和格式。扫描/解压/排序/索引全程受限（源 ≤32 MiB、展开 ≤256 MiB、单行 ≤64 KiB、源记录及输出行各 ≤2,000,000）。单件超过硬上限为 `source_too_large`，不采样。BEDPE 输出行上限要计双端。单 Run 的 `track_precompute` 预算由部署锁给定 `{max_tracks,max_total_seconds,max_peak_bytes}` 三个非负整数，按 artifact_id 稳定次序处理，逐件预留并在运行中强制上限；达到预算后弃未完成临时文件并标 `deferred`。

   在上述单件硬上限内，conformance、发布、离线验读与重建均检查 BED、annotation 及 BEDPE 两端的源区间 `0 <= start < end`。预计算预算只决定是否生成展示，零预算、途中耗尽和 deferred 验读也要有界扫描源记录。遇到合法的超 TBI 坐标仍须检查另一端和后续源记录。非法坐标和越过真实 contig 长度仍按源格式校验失败。

   生成展示时，若任一 end 超出 TBI 可表示范围（`end > 2^29`），丢弃本轨道的临时衍生物，将整条轨道标为 `status:"unindexable", reason_code:"TBI_COORDINATE_RANGE"`。原始科学文件照常封存并可 verify/download。禁止截断、跳行或隐式切换 CSI。[HTSlib tabix 坐标范围](https://www.htslib.org/doc/tabix.html)

2. verifying 中成对生成并冻结 `track.bed.gz`（BGZF）与 `track.bed.gz.tbi`，再写 provenance.json，逐件 fsync 并同步目录。manifest 的 `tracks[]` 记录 `artifact_id,source_generation,source_revision,converter_id,role,kind,content_format,coordinate_convention,status`。展示衍生物的 ready 项另有 `data_path,data_sha256,data_size,index_path,index_sha256,index_size,provenance_path,provenance_sha256,provenance_size,score_meaning,pair_count,anchor_row_count,suggested_region`。无区域为 null。原生 ready 项只引用对应原件和格式要求的索引，不填展示衍生物字段。deferred/source_too_large/unindexable 在公共标识字段外仅有状态和 reason_code，无 data、index 或 provenance 文件引用。空 tracks 合法。科学 artifacts[] 排除展示文件。冻结包括词典和 tracks 在内的最终 manifest 字节及摘要。S2 发布者持单 Run 物理锁完成 BeginPublish 后才向目标卷 `B/.staging/<g>/` 复制冻结成员，最后写 manifest、fsync、同卷 rename、同步目录、原子更新 CURRENT 并幂等投影 SQL。
3. 预生成中断或取消不改变已发布代。半截 staging 只可按 S2 意图校验/恢复或隔离；缺失/损坏的 data 或 index 禁止以 ready 对外读，verify 报损坏，不改写原代。读时授权并 pin 同一代和源 revision，按对象实际摘要设置强 ETag，data/index 的 Range 和 If-Range 必须在同一代返回。两请求间由 session pin 保护。已回收代为 410。
4. 历史代没有 tracks 或状态 deferred 时，可显式 Prepare 至易失 `track_cache_root`，键绑定源 digest、converter_id、参数与原代，single-flight、配额/LRU、成对原子发布；只报 `cache_only`。缓存删除不影响档案 verify，重建不得写入原代或把 deferred 改成 sealed。对已封存的 unindexable，重复 Prepare 原样返回同一 status/reason_code，无需运行转换器或写缓存。deferred 或历史代首次 Prepare 也应用同一坐标检查和单件硬上限。
5. `region_summary` 按 tabix 索引在所选 contig 上 seek 至 BGZF 虚拟偏移，流式读命中块并复核半开区间重叠；控制索引、块、行、输出上限，超过 100,000 条以 100,001 哨兵报告截断，禁止整文件 join。空窗口为零，截断/损坏索引报错。长 Range 与旧代 GC 并发仍读完整的同代对象。[衍生物上限](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/browser_derivatives.py) · [窗口查询基线](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/browser_tracks.py)

G1 在 200 万行 BED 比较 Go 流式构建的 elapsed/RSS 与战线 D 的 Python 对照（约 70 s，tracemalloc 峰值约 1.3 GB，记录各自度量方法）。核 BGZF/Tabix 数据一致性与同代索引；对空窗口、边界重叠、多 BGZF member、超限和损坏输入与有界顺扫对照。96 样本实测总延迟/空间及 deferred 比例，预算写入该站点资格记录。

## 7. 科学护栏迁移、代码预算与黑盒验收

### 迁移对照与方法更正

- **工程接入。** 算法和分析含义不变时，按当前契约做最小验证。核对输入、实际生效的参数和默认值、必要产物、归属、单位与 QC 来源，不重验上游算法。共享表行序变化可接受，对调样本归属即使行数相同也须拒绝。
- **旧版对照。** 只在排查具体问题或验证明确的等价声明时使用旧实现。声明等价须说明比较范围，按[预注册对照](../development/real-execution-harness.md#pre-registered-native-parity-criteria)报告实测差异与容差。未比较的项不得宣称已对照或等价。
- **方法变动。** 方法或生效的默认值确有变化时，只对受影响项独立验证。疑似错误先用独立依据和最小反例核实，**看新结果前**明确修正目标、预期和评估方法。例如，FRiP 从按读段记录改为按片段计数，即使比值相同也改变了统计口径。列出适用范围、新旧版本、差异及用户可见影响，经独立复核后提请确认。更正不得称为旧版等价，不得事后放宽容差。

以下旧测试、路径与实现细节仅供定位历史证据。新包按当前角色、适用条件和实际来源核对，复用适用的黑盒用例，无须逐项移植旧断言或重跑旧流程。

`56056534` 的 [test/adapters](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/560565346103b3e5702e54c7b612080955e08a85/test/adapters) 有 33 个 Python 文件、23,452 物理行、675 个测试定义、2,328 个显式 AST assert 和 145 个 pytest.raises。按目录归集 bulk 12 件/14,637 行、ENCODE 8/4,985、Hi-TrAC 9/2,788、共享 4/1,042。IRENE-128 战线 B 附件 `B-test-inventory.tsv` 以路径、行号、断言表达式及迁移去向索引。原计划将 2,139 条 A 类按用户可观测行为迁移，189 条 B 类可退役或合并旧见证。同一测试可同时有 A、B，计数不等于新测试数。异常、无显式断言的成功路径、helper 内断言和参数化矩阵按当前契约选用。

| 基线见证 | A 类输入与结果 | B 类可退边界 |
| --- | --- | --- |
| bulk 样本、计量和身份 | 两 lane 同 owner 合法，跨样本/读端复用失败；UMI 后身份、阈值等于/低于、低 mapping 仍有列、全员无列、重复/外来列、来源替换分别验证。缺测、零、负 RSC、比例与比率逐值区分。 | FastQC ZIP 模块评级、STAR 日志重算和私有解析器布局；用于排除的同定义证据仍必需。[QC 基线](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_bulk_rnaseq_qc.py) |
| ENCODE 对照、peak×assay、strict IDR | use_control 开启时同实验 partial 或 mixed controls 拒绝，singleton 也核身份、genome、layout、index；关闭时忽略引用并隔离请求告警。分别测试 layout-only/index-only，拒外部 control_bam。ATAC 仅 narrow；MNase 仅 PE+nucleosome；ChIP/CUT&Tag narrow/broad 按路线。strict IDR 每合格组恰两个独立 treatment 生物重复，技术重复/control 不占数，独立验实验性 broad；narrow fallback 两个进 IDR、三个进 consensus，整批至少一组实际 IDR。 | 九个名似 BAM header 但更早被拒的用例可合并，保留严格拒绝、禁用时忽略和不可降级。[准入](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_encode_admission_a2.py) · [重复组](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/samples/test_replicates.py) |
| ENCODE 参考 V2 | 从同一 FASTA 实字节复算 FAI 名、长度、offset、line bases/width，检查六件同族 bt2/bt2l、sizes/dict、注释/blacklist、contig 与有效坐标。Picard 通过 FASTA 派生名打开的 sidecar 必须就是经校验的文件。测等长交换偏移、CRLF/末行、同名替换以及“声明正确、实际派生 sidecar 错误”。普通 admission 仍按 FAI/sizes 交集共有长度一致再取并集。 | 只锁对象/私有文件布局的见证；两个真实解析器看到不同文件不能退。[参考用例](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_encode_reference_profiles.py) |
| Hi-TrAC PET | 每样本排他新建 0600 私有临时 SQLite，磁盘索引乱序 qname/端角色/contig/起止/strand。每行源端须同名且 R1/R2 各有明确记录；允许整体交换两端、trans、secondary/supplementary 与同证多行。CIGAR 的 M/D/N/=/X 消耗参考，POS−1 起。noBg 先读合法 readID 两端的 linker 标记。至少一端有 linker 即入选（含短距 cis 和 trans）；双端均为 −1 时，只纳入未取整中点距离 ≥1000 bp 的 cis。对全部入选行按原六坐标保留首行；QC 去重含 strand、先截断中点，close 含 1000。yield 分母为 raw read pairs。测乱序输入、污染库、磁盘满、清理与有界 RSS；本路线不 resume。 | 私有表名、COUNT SQL、journal 后缀。不得删除同一用例内的逐 PET 溯源断言。[配对](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_hitrac_pairs.py) · [输出](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_hitrac_outputs.py) |
| 平台行为 | 未授权不执行，路径脱敏、参考/输入漂移拒绝、唯一发布、超时排空后代、重试可见性与 trace 来源在新入口重放。 | Python registry/SDK 反射、SQLAlchemy/Alembic 反射、旧命令逐字节与 Docker 专用内部对象。启用的 backend 仍验执行结果。[执行资格](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_bulk_rnaseq_execution_identity.py) |

### G1 读写链与兼容风险

以下文件位置固定在 `14669dad`。除 `cmd/` 外，Go 源文件路径均相对 `internal/`。旧代基准为[出口账本](../development/g1-exit-verification.md)记录的八件 `sample-count` 副本，`data/counts.tsv` 为 15 字节，`fragments=4656`。

| 链路 | G1 行为 | S1 必须保护的边界 |
| --- | --- | --- |
| 安装与计划 | `pack/inputs.go` 的 `Load` 重编并比对原锁。`run/plan.go` 已按动词分派，样本快照只存字符串列表。`hook/response.go` 只验证返回的锚点属于允许集合。 | 编译器或词典变更会改变 Pack 锁。先验旧副本，拒绝未知键的旧 Hook 需同步升级。换锁须审 diff、重新准入、重跑 conformance 并隔离旧计划。启动时核完整锚点集。 |
| 夹具与发布 | `cmd/helixweave/pack.go:269` 跳过未声明动词。`run/verify.go:45–60` 无条件调两次 Hook，`hook/run.go:112` 拒绝未声明动词。 | G1 对零 Hook 的 8+9 样例，期望 17 和 99 的一致性检查都成功，真实提交停在 `verification_failed`。须从两个入口验证同一结果。 |
| 收件与证明 | `run/executor.go:154` 默认只展开 run 锚点，`runner/evidence.go` 要求锚点非空，custom 只收一件 stdout，每件以 16 MiB 为限整读。`run/verify.go:72–90` 持有全部 FD。`pack/evidence.go` 要求指标匹配单一文件 owner。 | 补冻结清单、逐件流式读取及行级来源。`pack/contracts/intake.json`、`ValidateInputs` 与 `hook/contracts/qc.json` 的旧 ID 限制会截断含空格样本的通路。 |
| 冻结与恢复 | `run/verify.go:79` 写 `data/`。`run/publish.go` 的 `Freeze → inspect → readProjection` 按 manifest 取精确路径。`cmd/helixweave/recover.go` 与离线 CLI 都调 `bundle.Verify`，当前主要验证身份、文档和字节闭包。 | 新写入口统一路径并补语义核验。发布意图恢复沿用已冻结字节，不能重跑抽取。`bundle/verify.go` 不得引入本机 Pack 依赖。 |
| 读索引与下载 | `run/reindex.go` 重用 `readProjection`，`sqlite/control.go` 投影具体角色及单来源非空值。`httpapi/result.go` 按 catalog 路径下载。旧 QC 记录用 `id/value/source_artifact_id`。 | 新 `scope.id/value_decimal/source_artifact_ids`、缺测和多来源须与 HTTP、发布、重建同测。不能截取第一个来源或把缺测写零。缺测与多来源的 SQL 投影方式须先评审，相应改造未计入下表。 |
| 轨道与瘦身 | `track/range.go` 读取已签封的清单，`track/inventory.go:151` 仅准 `results/` 或本轨道目录。`track/derive.go` 可按旧 catalog 准备展示。`cmd/helixweave/serve.go` 传站点 HeavyRoles，经 `run.Collect` 到 `bundle.PruneSelection`。 | 改写旧路径会破坏发布摘要、pin 打开和瘦身墓碑。`PruneRole` 与真实选择路径都按具体 role 核准，禁止使用当前 Pack 替旧代重新分类。 |

### 手写 Go 规模与评审

按 gofmt 后生产 .go 物理行计，含空行、注释、CLI 和任何手改生成物。测试、可原样重生的 sqlc/OpenAPI、第三方库、前端、Pack 声明和外部 Hook 分列报告。禁止移出通用业务逻辑绕开计数。S2 定义存储/状态、11 个 `internal/` 包和命令入口的 DAG 与 runner 内部边界；S4 的 SPA/Agent 工作台契约固定为 **35 paths / 40 operations** 加一个可选 Agent 路径和操作，合计 **36 paths / 41 operations**。本规范不增加按下游或 Pack 的专用端点。

[检查器](../../scripts/ci/check_go_loc.py)复用[包依赖矩阵](../../ci/package-dag.yaml)，报告各包及全库的手写生产 Go 行数。指定基线时一并报告净增减。全库和各包均不设固定行数目标，行数增长本身不触发告警或阻断。未知包、越界依赖、源文件和生成物违规仍按原规则拦截。

审阅时结合实际差异判断新增职责是否必要、同一规则是否散落多处、能否复用既有实现。保留必要的校验和可读性，无需在其他模块凑数删行。

#### G1 与 S1 的历史估算

[S4 §9](frontend-and-agent-plugin-v1-spec.md) 的早期分包估算合计 **14,425 行**。[G1 出口](../development/g1-exit-verification.md) `14669dad` 实测手写生产 Go **14,596 行**，测试 6,189 行，登记生成物 1,079 行。下表保留当时的估算与实测，供追溯。

下表以物理行为单位。差额为目标减实测。后三个数字列均为**预计回收 / 预计新增**，按拟替换的函数和需补的校验分段估算。回收含替换旧实现时移除的行，替代代码计入新增。仅以每次实际 diff 确认节省。

| 包 | 目标 | G1 | 差额 | S1a | S1b | 后续 S1 | 回收或复用位置与复验 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `cmd/helixweave` | 805 | 1,096 | -291 | 12/20 | 0/0 | 12/32 | `pack.go:194–310` 的夹具分派复用正式路径，`serve.go` 复用清单摘要校验。验 17/99、四动词、站点装配。 |
| `internal/auth` | 595 | 268 | +327 | 0/0 | 0/0 | 0/0 | 不动鉴权。复跑双轨、无权限提交与读取。 |
| `internal/bundle` | 1,870 | 1,316 | +554 | 8/85 | 0/45 | 10/230 | 合并 `checkedDocument/metadata` 读校验，复用 `verifyInventory`。补读表、证明、成员与词典核验。验离线副本与瘦身。 |
| `internal/hook` | 740 | 734 | +6 | 0/0 | 24/28 | 8/20 | `sourceView` 复用候选索引与身份检查，扩充计划和证明投影。验配额、换源、重放和隔离。 |
| `internal/httpapi` | 1,555 | 2,613 | -1,058 | 0/0 | 0/0 | 25/18 | `result.go` 复用已验 header 和 QC 映射，保留 pin 与下载摘要校验。验新旧响应和分页。 |
| `internal/pack` | 2,250 | 2,049 | +201 | 8/65 | 28/88 | 22/162 | `CheckEvidence` 复用 role 与来源索引，合并 `inputs.go/intake.go` 的 lane、对照和 owner 检查。验编译、必需项、同源多行。 |
| `internal/proctree` | 700 | 347 | +353 | 0/0 | 0/0 | 0/0 | 不动清场。验取消、超时和残留进程。 |
| `internal/run` | 1,900 | 1,518 | +382 | 22/55 | 42/78 | 24/64 | 去掉 `verify.go` 重复的指标及清单转换，`plan.go/executor.go` 复用 owner 表。验提交、恢复、重验和重建一致。 |
| `internal/runner` | 1,300 | 1,273 | +27 | 0/2 | 34/58 | 20/110 | `trace.go` 与 `evidence.go` 合并哈希、逐件复制和重试比对，保留独立来源复核。验空锚点、低 FD、续跑。 |
| `internal/safefs` | 790 | 428 | +362 | 0/0 | 0/0 | 0/0 | 复用受控打开和写入。验越界、换文件与链接拒绝。 |
| `internal/sqlite` | 1,200 | 1,938 | -738 | 0/0 | 0/0 | 0/0 | 复用 `insertProjection`，暂按单来源实测索引估算。验事务、外键及两次 reindex。 |
| `internal/track` | 720 | 1,016 | -296 | 0/0 | 0/0 | 16/71 | `range.go` 复用封存清单校验，`derive.go` 复用有界索引生成。验同代 Range、坏配对与历史 Prepare。 |
| **合计** | **14,425** | **14,596** | **−171** | **50/227** | **128/297** | **137/707** | 净增分别为 **177、169、570**。 |

### S1 拆分和预算裁决

1. **S1a / IRENE-155** 先让零 Hook 的 run 级 TSV、必需度量和正式发布共用核验，连同 `results/` 及老代复验交付。预计 14,773 行。先跑下表的 17/99，再核四动词、部分动词和新旧副本。
2. **S1b / IRENE-156** 先验证逐件流式封存和有界证明，再验证冻结计划与共享表归属。预计累计 14,942 行。
3. **后续 S1** 覆盖 schema 与原生计划、复合参考、trace 与镜像闭包、矩阵和共享 QC、交接及轨道。按表估算合计 **15,512 行**，另计未定的 SQL 改造。优先复用命令和 HTTP 投影、manifest 摘要校验及字段映射。保留有实际用途的清晰实现，无需按超出行数删减。必要能力通过验收后再放行 S2。

保留 [12 节点、35 条允许边](../../ci/package-dag.yaml)。`run` 与 CLI 可同时调用 `pack` 和 `bundle`，通过公开词典和有界记录共享核验。禁止 `pack` 与 `bundle` 互相导入。轨道准备由装配入口注入，`run` 不新增对 `track` 的依赖。下游和历史 Intake 私有适配仍为 0 行。禁止挤行、排除生产文件、将通用业务逻辑外移或削弱科学检查、鉴权、字节完整性与清场。

每次以实际父提交为基线运行 `python3 scripts/ci/check_go_loc.py --base <sha>`、`python3 scripts/ci/check_package_dag.py` 和 `python3 -m unittest discover -s scripts/ci -p 'test_*.py'`。结合 `git diff --numstat` 核对逐包增删、测试及生成物，保留第 7 节黑盒及 G1 故障回归。

### G2 发布验收表

S1 从正式草稿确认、`validate --issue-snapshot`、`run submit --wait` 走到 Generation，核对原件、QC、交接、manifest 及 CURRENT。将下列正反例固化为 Go 黑盒测试。所有拒绝发布的用例都须断言没有新发布意图或新投影，原 CURRENT 不变，首发时仍不存在。

| 范围 | 正例与预期结果 | 反例与预期结果 |
| --- | --- | --- |
| S1a 零 Hook | 隔离复制 [two-samples](../../packs/sample-count/fixtures/conformance.json)，改为 `standard`、去掉 Hook、重新编译准入。8+9 由 `pack conformance` 和真实提交共用抽取、QC 及来源校验。前者期望 17 时 exit 0，后者实读 `results/counts.tsv`，QC 恰为 `fragments=17`、`count`，指向同一件原件。 | 仅改 QC 期望为 99，一致性检查必须非零、`ok:false`。正式入口不给 golden，分别注入缺列、空值、错来源、重复认领，两个入口都须识别失败。不能以未声明动词或空度量替代核验。 |
| S1a 逐动词 | 原四动词、仅 extract、仅 qc、无 Hook 分别提交相同有效输入。核声明动词的调用与缺省路径，结果语义一致。 | 声明了 Hook 但不可用、返回拒绝或回传 99 与原表 17 矛盾，禁止退回声明式成功。 |
| S1a 离线与兼容 | 新旧完整副本各移入独立目录，断网、空 HOME、无 Pack 缓存和站点配置运行 `helixweave bundle verify <copy> --json`，均须 exit 0。核两代轨道及交接，旧 `data/counts.tsv` 原字节、下载和重建索引不变。 | 仅改词典单位、把旧 `data/` 改名或漏原件均非零。另造摘要自洽但样本外键或度量来源错误的新代，须报语义错误。 |
| S1b 大原件 | 用 16 MiB 和 16 MiB+1 的合成原件、合规小证明及多输出，在低 FD 限额下封存。重启后原 Attempt 同字节重验，记录峰值 FD、RSS，核对数量增加时仍逐件关闭。 | Hook 单件或总量分别超限 1 字节、来源被换、重试改一字节、错校验程序或旧 Attempt 的 proof 均失败，不提高限额。 |
| S1b 共享证据与 S3 Hi-TrAC | S1b 用合成共享表实测重启和离线验读，S3 用实际 summary 复验。两样本含空格和尾空格，token 分别为 `s000001` 和 `s000002`，核四件 PET 加一份 summary。乱序行仍各得 15 个指标，30 项引用同一个来源 ID。共享 MultiQC 表同测。 | 保持独立来源不变，分别对调 token、删一行、重复一行、漏一个 owner 的原件或借用另一样本，均拒绝发布。 |
| 轨道、交接与回收 | 同代 BAM/BAI 和原生 BigWig 按摘要做 Range，BEDPE 查同代 BGZF/TBI 及 provenance。PET 可交接，loop 固定 blocked。人工选准入的具体重型 role 后仅该选择变为 pruned。 | 混代索引、损坏的数据、双份轨道清单、漏必需件均拒绝。按分类名、轻量 ID 或带 pin 瘦身均零删除。 |
| 计划与 schema | 真实 nf-core 两份 schema 离线编译。样本别名、行级参考和原生计划两次重放相同。空锚点但适用成员齐全可发布。 | 未知断言、嵌套 `extra_args`、非法路径、越权写、重放漂移、空锚点却缺必需成员均拒绝。 |
| S2 Bulk | 官方 test 与生产配置分别验收。独立冷跑对照另一 Run 部分成功后中断、排空再续跑，按第 5 节核新 trace 和最终矩阵、QC。 | 已发布 Run 续跑、缺 workdir、旧 trace 补件、混用镜像锁均拒绝。检查 UMI 适用的 transcriptome BAM 和精确 mate/stage 后缀，禁止公开排除清单中的 DESeq2 QC PDF。 |
| S4 ENCODE | 按当前规则、有效配置和原生 manifest 核各路线产物的适用性、必需性、归属和可见性。[原清单](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/artifacts/artifact-inventory.yaml)的 117 个唯一 ID 仅供排查。基线启用分析过滤时，`analysis_filtered/S/01_qc/S.frip.tsv` 与 `analysis_filtered/S/05_qc/S.analysis_policy.json` 来自 filtered，`S/02_align/S.final.bam` 仍在 raw。改目录仍须区分上述来源。 | 混合窄峰两重复缺 IDR、三重复缺 consensus、PE CUT&Tag 漏启用的 SEACR 均拒绝。MACS3 必须逐文件展开，原峰与过滤峰分角色。IDR 阈值证据只认真实重复的阈值峰（基线路径 `experiments/{experiment}/06_idr/true_replicates/idr.thresholded.narrowPeak`），不得重复认领 final 峰。 |

S1 的样例只验证通用路径。S2 → S3 → S4 分别记录真实运行、样本与产物归属、恢复隔离的证据及未覆盖项。Docker 和 Apptainer 分别实测，支持续跑的流程还须核对同版本冷跑与恢复的结果。这些检查无需运行旧版。旧实现及传递依赖的退役仍须双后端实测通过、独立签收及范围授权。

### 语言无关的 pack conformance

`helixweave pack conformance <pack-dir> --json` 使用 `--fixtures <dir>` 选择公开 fixture、`--site <id>` 选择已准入部署；CLI、Hook 和 immutable bundle 是观察入口。夹具含 `case_id`、输入快照/只读文件、预期退出类别、issues 的 code/path、预期 role/单位/列序/来源和允许写集合；使用同样数据跑 R/Python 或无 Hook 的 Pack。每例独立临时根、断网、限额，输出 `{pack_id,contract_sha256,cases:[{case_id,status,issues}],ok}`。所有必需 case 均 pass 时 exit 0；失败非零，缺少真实站点能力须明确标为 unverified，不能认作合格。case.status 为 pass/fail/unverified；任一必需项为 fail 或 unverified 时 ok 为 false。比较规范化 JSON 和文件原字节，排除宿主路径/时间戳。G1/G2 验收至少包括下列对照。

**夹具字段。** `conformance.json` 和独立的 `publication.json` 共用读取规则。每个对象内同一结构字段只能给出一次，包括嵌套的参考、计划、引擎和产物字段。沿用原有大小写兼容规则，分隔符必须一致。例如参考的 `name` 与 `Name` 各自可用，同时出现时按重复字段拒绝，与顺序和值无关。`results` 只接受 `validate`、`plan`、`extract` 和 `qc`。输入、参数和动词返回值内的数据键按原名区分，数值保留十进制精度。

**S2b · 本地 Nextflow 夹具。** 仅在 `local-fixture` 回放一次冷启动的合成任务，命令不执行 Nextflow、容器或夹具程序。可在 `conformance.json` 的正例中用 `publication` 指向独立的 `{engine,results}` 文件，复用该例的输入和 `plan_files`。与内联结果互斥。`--inputs-only` 不加载该文件，仍拒绝内联引擎和 inventory。完整检查缺引擎证据时必须报告 `publication=unverified`，退出非零。没有外部回放声明的 custom 示例仍执行原有隔离程序。

- `engine.nextflow` 固定 `attempt_id` 与独立采集的 `receipt_sha256`。从夹具根下的 `recording/<attempt_id>/` 读取[版本 1 回执](../../packs/bulk-rnaseq/fixtures/recording/hwtest-6564f4a1666abf99/receipt.json)、脱敏 `trace.tsv`、原始会话索引 `index.bin` 和 `files/<完整任务键>/<相对路径>`。该路径和回执 `files` 使用任务内相对路径，核对后才按规则映射到交付路径。`engine.outputs`、预期文件和正式清单使用交付路径，不能据此倒推来源。完整检查通过时追加 `publication=pass`，Nextflow 保留此用例名。
- 重新准入、渲染两次计划。`inputs_sha256` 取对象 `{case_id,pack,inputs,references,reads,plan,members}` 的 JCS 字节摘要。依次为用例 ID、Pack 锁 SHA-256、确认后的完整输入、已选参考清单、读端路径到 SHA-256 的映射、两份计划文件路径到 SHA-256 的映射、plan 返回的附加成员（未返回时为 null）。排除宿主路径、inode 和时钟。
- 使用正式 trace 解析器，工作目录前缀固定为 `<attempt_id>/<session_sha256>/cache/work/`。按每条 17 字节的索引核对完整任务键及缓存位。此版限 Docker 摘要坐标、首轮 `COMPLETED`、退出码 0。由确认后的输出计划分配 process/tag 和 owner。逐件核对独立记录的发布目标、任务退出码、镜像、文件大小和摘要。拒绝缺项、重复、未声明的成员、其他尝试和缓存行。每例实测文件总计至多 16 MiB、256 件。
- 按正式清单顺序对照 `engine.outputs`，原件与 `golden/` 下的预期文件分开读取。用原件执行同一抽取、表格归属核对及 QC，两种传输的结果都须与独立 `results` 一致。夹具不提供校验结论。来源信任以复核过的采集记录及其外部固定摘要为界，单独重写整套记录和基准无法自证来源。通过仅表示声明与合成记录一致，不授予部署、执行、恢复或发布资格。

**本地文件结果回放（Snakemake 和 custom files）。** 同一正例可用外部 `publication` 文件声明 `engine.recording`，固定 `attempt_id` 和 `receipt_sha256`。该机制只用于离线合成夹具。正式启动、站点授权和科研验收均不读取这些记录。

- `recording/<attempt_id>/receipt.json` 版本 1 绑定 driver、尝试、与上文相同的 `inputs_sha256`、成功退出和排空。逐件核对 `files/` 目录、大小与摘要。Snakemake 另核每件原生完成元数据的摘要和四步完成事件。记录缺失、复用错误输入或多出原件均不能通过。
- 按确认后的输出计划核对来源、独立 `golden/` 原件和两种传输的抽取及 QC，沿用正式结果判定。只有完整成功才报告 `publication=pass`。Nextflow 与带外部结果的套件保留 `publication` 作为汇总名。纯内联 custom 正例可以继续使用原例名。`--inputs-only` 不读取回放材料。没有回放材料的纯输入套件仍报告未验证。

| 入口 | 正例 / 反例与验收结果 |
| --- | --- |
| compile / submit | 等价 Draft 7、2020-12 输入生成等价且稳定的投影；原生升级留下可审 diff。注入每个保留键、未暴露字段、远程引用、模板或 Hook 计划越权，均在 runner 启动前失败。96 对 FASTQ 往返保留 lane、numeric 和 SE 空列。 |
| intake / bulk | Go 核只验收标准 `IntakeDraftV1` 的封闭结构、受控引用和确认 revision；历史 0.2/0.3 的真实转换、nullable role 与旧摘要由仓外 Intake 插件自己的 conformance 分别验证，未知版本 fail-closed。剪切阈值等号样本在告警表且有列，比对阈值等号样本不在告警表且有列，两者均为 published。若比对告警表包含等号样本，拒绝该证据。令两个不同 owner 经 MultiQC 1.33 固定清洗顺序得到同名，须在运行前拒绝；篡改 header 或证据后旧代不变。 |
| inspect / verify | 给一代真实 Salmon 结果，按 role 找到各 quant.sf、tx2gene 和 merged 文件，按真实表头重建有序列到样本映射。缺一列且无排除证据时 unknown 非空，阻断发布。无私有 cmd_info 也能 verify。交换样本、伪造整数 counts、来源循环、替换一字节均拒绝。全员淘汰/无矩阵须有完整证据。 |
| 离线副本 | 将完整代复制到新目录，在断网且 Pack 缓存为空时运行 `bundle verify <copy> --json`，须 exit 0 且 ok:true。只替换代内词典中的一个单位（等长改写、其余文件不动），再验同一副本须非零、ok:false，指出 result-contract.json 摘要不符。 |
| ArtifactID 往返 | 分配 `reads42`，经 SourceFile、R qc 返回的 source_artifact_id、qc.json 的 source_artifact_ids、manifest 轨道到 `tracks/reads42/`，各处字节相同。用 `42reads` 走分配/Hook 请求准入须在启动前拒绝；伪造该值的响应或代也须被拒绝。 |
| TBI 边界 | 在足够长的同一 contig、充足预算下，分别封存单行 BED。对 `[536870911,536870912)` 用 TBI 查最后一个碱基须取回原行。对 `[536870912,536870913)` 须能验证并取回原始科学文件，manifest 为 unindexable/TBI_COORDINATE_RANGE，无展示文件。连续 Prepare 两次结果相同且无缓存写入。 |
| S3 / S4 | 按上表的 ENCODE、Hi-TrAC 边界重放，分别核 PET 行、Hi-TrAC unique、cLoops2 去重中点对。预处理不得冒充 loop，后续独立 Pack 须另核交接闭包。noBg 夹具保留有 linker 的 trans 和短距 cis，无 linker 的 trans、999.5 bp cis 排除，1000 bp cis 纳入。 |
| hook | 4 动词、新进程、两种输入/输出通道、错摘要、非零退出、超限/超时分别断言。相同输入两次 plan 结果及文件相同；隔离探针核无网络、validate/plan 无子进程及无越权写。对照 R 与 Python 的 26 位整数和 12 位小数；Decimal 的 `1.0`、`0.0`、`-0`、`1.50` 拒绝，`-0.5` 与 `0.000000000001` 在允许负数的 score 词典中接受。另测非法指数、坏 path、禁用 Shell 动词和未准入 helper。 |
| 容器 / track / 规模 | G1 先跑现代 Linux Docker 主路径与现代本地 Apptainer。给站点 SIF 根植入唯一绝对路径标记，校验私有镜像锁可定位 SIF，代内 lock.json 和 manifest 均无宿主绝对路径。未实测的环境标为 `unverified`。第 6 节须流式定量及损坏、GC、预算耗尽对照。按 S2 在本地与共享盘中断并 resume，只封本次 trace。用同一纵向切片报告手写/生成/声明/Hook 实数及相对基线的增量。 |

G0 交付为可复核的规范。G1 需另记录目标节点、数据/Pack/参考版本、精确提交、判据与实际结果，供独立复核和维护者放行。
