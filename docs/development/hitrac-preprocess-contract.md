# Hi-TrAC H1：固定预处理契约与 tiny 基线设计

状态：H1政策A及中间产物保留政策已获用户确认，H2已独立验收。
H3早期并发返修、H4结果接线与F1/F2限定返修均已获独立验收。
H5真实平台全链已交付，核心功能已经独立复验（未发现新增生产缺陷）；
限定测试/文档收尾并入最终候选。最终本机Gate在最终clean commit上执行，
状态以该轮交付报告与roadmap最新记录为准；远端protected CI未执行。
第6～9节保留各阶段的设计、停止记录及验证范围；第10节描述当前H4结果契约；
第11、12节分别保留F1/F2返修与H5验收当时的验证边界。
实施次序以[roadmap](workflow-platform-agent-roadmap.md#后续-hi-trac-预处理-adapter五个-pr)
为准。

## 1. 上游与接入范围

科学范围严格等于 cLoops2 **`tracPre2.py` 预处理及其已有 BEDPE/QC**。
独立 workflow ID 拟为 `hitrac-preprocess`；不增加 loop/domain/peak calling、
bigWig、差异分析或新算法。薄启动器只负责输入/身份准入、原脚本执行、失败识别和
结果发布，不重写 trimming、比对、去重或 QC。

本轮重新核对官方 tag `v0.0.5` 指向 commit
`de6cc732fa00b408551b9f4272933640c08447f1`；[原脚本][trac] 16,962 字节，SHA256
`c3c4ef4e6287fa4ade97a6f5980d20c81ea345b8e8e13c88ae3b7c4bd3a67aec`。
同名 PyPI `0.0.5` 不构成相同源码身份。H2 须锁定整个所需包/CLI 闭包和 Python、
pandas、joblib、Biopython、Bowtie2、samtools、bedtools、gzip 的实际构建产物与摘要。
[setup.py][setup] 未声明 Biopython，[utils.py:36][utils] 使用 distutils；旧环境描述
不是可直接使用的锁定 runtime，固定组合及安装字节锁见第7、8节。分发保留
[BSD-3-Clause 许可][license]；尚未完成全部工具的许可核验。

## 2. 输入、参数与参考

以下区分原行为与拟议平台校验；不是当前已经发布的 schema。

| 对象 | 固定源码行为 | 首版接入设计 |
| --- | --- | --- |
| 样本/多 lane | `tracPre2.py:108–129` 发现一级目录的 `_R1.fastq.gz` / `_R2.fastq.gz`；占位列表长度检查不能发现缺 mate | 多样本，每样本一对 gzip FASTQ；按已有 roadmap，用户先合并多 lane，首版不自动合并、不分 lane 去重。各样本独立去重和 QC，不混样本 |
| 配对完整性 | `:185–188` 以 zip 遍历，不比数量/ID；`:214–216` 改写双方 read name | 先完整核验 gzip/FASTQ、SEQ/QUAL 长度、两端记录数和逐对 ID。ID 建议只规范化首个空白前 token 及 `/1`、`/2`，存在 Illumina mate 标识时核对角色；不排序/补齐/丢弃配对，不新增按 read ID 去重 |
| 安全映射 | 样本名既进入 shell，又被 `_all`、`_unique` 拆分 | 私有 sample→R1/R2 映射，内部名 `s000001` 等；受控目录/参考别名不含空白或 shell 元字符，原数据只读。不得直接限制为“用户必须重命名原始文件”或开放任意 shell 参数 |
| linker | `:140–154,170–223` 固定 `CTGTCTCTTATACACATCT`，匹配其或 RC 的 9bp 前缀，取首个命中；两端剩余长度均≥10才保留 | 不开放另一 trimming 算法/linker。保留末尾恰好9bp seed 起点未被扫描的现有边界，H2 单独验证 |
| 并行 | `:79–99` 的 n=1、p=5；`:427–429` 转换 worker 数为 `int(min(样本数,n*p/2))`，samtools 固定 `-@2` | H2 资格入口 n 固定1、p 默认2并限定2～8，拒绝零 worker；原脚本默认5不变。实际工具辅助线程另计，参数不是硬 CPU/RSS 限制 |
| MAPQ | 默认10；`:299` `samtools view -b -F 4 -@ 2 -q N` 对 alignment 筛选，随后 name-sort、`bamToBed -bedpe` | 保留默认10；H2 私有入口允许0～255的整数阈值，不增加 proper-pair/blacklist/UMI 政策。单端未比对/低 MAPQ 导致的不完整 BAM 配对由 H2 实工具验证，不先假定每 raw pair 都产生 PET |
| 参考 | `:372` 只检查 `prefix*.bt2` 至少一项 | 初版准入完整 `.1/.2/.3/.4/.rev.1/.rev.2.bt2` 六文件、FASTA 摘要、contig 集、构建命令与 Bowtie2 身份；只读且执行前复核。仅 `.bt2l` 不被当前原入口接受，暂不支持；不在线补建 |

配对校验和参考闭包是 HelixWeave 的接入边界，不是上游已经保证的性质。
空原始输入及执行后零结果的处理见第5节。先沿用可验证的外部输入模式；
冻结基线 `56056534` 的 `services/managed_input_verification.py:68–83` 拒绝 managed uses 的执行，不能
借新 adapter 自动解除总闸。`platform/adapters.py:653–661` 的 WorkspacePlan 不是
现成 FASTQ symlink 接口；受控映射在后续启动器设计中落实。

## 3. PET、输出和 QC 单位

[tracPre2.py:259–287][trac] 先去背景：cis **浮点中点距离 `<1000` 且两端均无 linker**
才丢弃；trans 两端均无 linker 也丢弃。随后以原 BEDPE **前六列字符串 tuple 的 hash**
去重，保留首先遇到的一行；不含 strand/name/MAPQ，不等同 Picard/samtools 的重复键。

[qc.py:66–107,140–154][qc] 的 TotalPETs 是可解析 BEDPE 行数，含重复；QC 去重键则经
[ds.py:44–86][ds] 规范化端点且包含 strand。cis/trans 及距离分布基于该 QC 独特集合。
QC 距离先取整数中点：close ≤1000、middle 1000<d≤10000、distal >10000；不要把
背景 `<1000` 和 QC `≤1000` 混成一条规则。

计划正式产物仅为各样本原 `*_all.bedpe.gz`、`*_unique.bedpe.gz` 和一份原
`tracPre_summary.txt`。BEDPE 按原十列端点/name/score/strand 校验；区间采用
[bedtools BEDPE 约定](https://bedtools.readthedocs.io/en/latest/content/general-usage.html#bedpe-format)
的0-based start、半开区间。该格式说明不是工具版本锁；本轮 H2 实际构建和证据见第7节。
BAM 是 name-sorted，不承诺坐标排序或 BAI。按已确认政策，原脚本留下的 BAM、裁剪 FASTQ 保留
在私有 attempt，首版不公开下载也不自动删除；原脚本会删除 SAM、压缩前 BEDPE 及
中间 `*_bedpeQc.txt`，不能承诺这些仍留存。原始 FASTQ 永不由此接入清理。
日志含私有路径，只经现有受控脱敏入口消费。

**最终 summary 是15个指标列，加独立样本索引列，共16个物理 TSV 字段。**
`tracPre2.py:467` 曾先写中间表，`:493–511` 才产生最终表。空白索引表头不能被当作
第16个科学指标；不得仅以文件存在或“15个物理字段”验收。

定义 R/L=原始/trim后配对数；T=all行数；U=all按QC键独特数；C/K/M/D=其cis及
close/middle/distal数；N=noBg行数；V/Cn/Kn/Mn/Dn=noBg按QC键对应计数。
下表顺序为原最终列顺序，正常公式仅适用分母有效且相应cis>0的情况。

| 原字段 | 单位/分子分母 |
| --- | --- |
| `total raw sequences` | R pairs，不是两端 read records 之和 |
| `after linker removing sequences` | L pairs |
| `mapping ratio` | Bowtie2 overall alignment rate百分数/100；不等同T/R |
| `total mapped PETs (mapq>=10)` | T PET行数；标题10随配置N代入 |
| `total mapped PETs redundancy` | 1−U/T |
| `total mapped PETs intra-chromosomal ratio` | C/U |
| `total mapped PETs close ratio (distance<=1kb)` | K/C |
| `total mapped PETs middle ratio (1kb<distance<=10kb)` | M/C |
| `total mapped PETs distal ratio (10kb<distance)` | D/C |
| `unique noBg PETs` | N PET行数 |
| `Yield` | N/R |
| `unique noBg mapped PETs intra-chromosomal ratio` | Cn/V |
| `unique noBg mapped PETs close ratio (distance<=1kb)` | Kn/Cn |
| `unique noBg mapped PETs middle ratio (1kb<distance<=10kb)` | Mn/Cn |
| `unique noBg mapped PETs distal ratio (10kb<distance)` | Dn/Cn |

映射率实际接线为 Bowtie2 输出→FLAG_A日志→`:330`读取倒数第二行百分数→`:472`除100，
依赖固定工具日志形状，H2 必须核实。不以另算的比率覆盖原值。
无cis时qc.py将cis置1，无unique时又将unique置1；TotalPETs仍可为0。
因此空/no-cis报告的cisRatio可能非零，不能当作真实计数发布。

## 4. 最小封装及失败边界

拟在H2资格验证启动器中：核身份和完整输入→准备全新、空的attempt输出目录→
运行固定原脚本→核顶层exit、最终表头/样本集合、gzip/BEDPE结构、参考端点与计数/比例
一致性→一次性完成标记；后续H3/H4再接平台生命周期和结果发布。原始数据只读，
旧attempt不复用，取消/失败保留私有诊断，不以部分产物发布成功。

依据：`tracPre2.py:363` 在建目录前打开日志；`:365–389,516–517` 缺工具/输入/索引
可return并退出0；`:177–179,236–241,261–262` 遇旧产物会跳过；`:457` 扫描日志。
[utils.py:103–123][utils] 忽略子命令退出码；Bowtie2的stat取得于固定 `tracPre2.py:245`（不是247），bamToBed位于310；二者均未被检查。
启动器应在运行前检查空目录，不能用日志创建后的“目录非空”消息判断污染。

后置条件不是所有子命令成功的充分证明。H2 要逐阶段注入失败；若发现原脚本退出0且
完整但错误的输出仍可通过，提交最小退出码收集方案待裁决，不擅改原科学代码。
不把原进程exit0、一个summary、canary或工具存在当作科学成功。

`services/defaults.py:97–157` 的默认runner仍明确装配Bulk准入配置；注册新metadata
不会自动授予执行能力。H3公共execution保持不可用，H4结果契约完成后才能开放，
不在通用平台/UI硬编码Hi-TrAC。共享闭包的改动另按实际diff评估身份和Gate。

## 5. H2之前已确认的政策（2026-09-24）

- **零PET/无cis：用户已确认政策A（2026-09-24）。** 任一样本all或noBg为空，或
  需要cis分母的QC集合无cis，则整个attempt不发布成功，不允许部分样本成功发布。
  保留原始输出与诊断，明确标识触发样本、集合及原因；不得修改上游计数。
  这是首版接入成功语义限制，不得据此描述实验没有科学意义。政策B（保留合法PET、
  受影响QC标为不可用）留作后续能力，本轮不实施NA映射或扩展结果/发布契约。
  H2对空输入、全部trim掉、全部unmapped、noBg为空、全trans分别保存原结果，再验证
  获批的封装策略。
- **中间产物：用户已确认BAM/裁剪FASTQ私有保留、不自动删除。** 首版平台不提供其下载，
  公开仅已有BEDPE/summary。成功、失败及取消的attempt均保留已有中间产物和诊断；
  原始FASTQ始终只读。后续清理或扩大公开范围需另行授权。原脚本内部清理边界见第3节。

多样本/预合lane已按roadmap边界设计；两项政策均已确认。依赖锁、
资源上限和参考兼容性须H2实测，不把H1源码阅读当部署准入。

## 6. 真实 tiny 基线设计（H2执行，H1未生成/运行）

使用seed `20260924` 设计两条100kb人工参考chrA/chrB；每端120bp，从目标参考正链取R1、负链
反向互补取R2，合法SEQ/QUAL等长、唯一配对ID。避开窗口和连接边界中意外的linker seed，
检查设计唯一性；仍须真实Bowtie2验证唯一比对/MAPQ≥10。保存生成器、FASTA/FASTQ及
真实`bowtie2-build`六文件索引的SHA、argv、版本和provenance。

下表为0-based半开目标端点，strand为+/−；a1/a2坐标相同但read ID不同。

| pair | 端1 | 端2 | linker | noBg预期 |
| --- | --- | --- | --- | --- |
| a1 | chrA:1000–1120 | chrA:1300–1420 | R1的120bp后追加完整linker | 保留，cis300 |
| a2 | 同a1 | 同a1 | 同a1 | 重复仅留一条 |
| b | chrA:3000–3120 | chrA:3300–3420 | 无 | 背景丢弃 |
| c | chrA:5000–5120 | chrA:6000–6120 | 无 | 保留，cis1000 |
| d | chrA:10000–10120 | chrA:15000–15120 | 无 | 保留，cis5000 |
| e | chrA:20000–20120 | chrA:35000–35120 | 无 | 保留，cis15000 |
| f | chrA:40000–40120 | chrB:1000–1120 | R1追加linker | 保留，trans |
| g | chrA:45000–45120 | chrB:5000–5120 | 无 | 背景丢弃 |

若8对都如设计比对，all有8行、QC独特7（cis5/trans2），noBg为a/c/d/e/f共5行
（cis4/trans1）。按第3节顺序手推15项：
`8, 8, 1, 8, 0.125, 5/7, 3/5, 1/5, 1/5, 5, 5/8, 4/5, 1/2, 1/4, 1/4`。
H2比较解压的端点/strand多重集合、重复次数、linker位置编码及最终表；计数精确，
比率建议绝对容差1e−12仅容纳浮点序列化，不能吞科学偏差。MAPQ和mapping ratio另与
真实比对日志逐项核对；不以手推值覆盖真实失败。gzip时间戳、行序及被改写的用户ID
不能作为科学等价要求，a1/a2保留哪条须按实际顺序解释。

H2增补矩阵：

| 用例 | 预期与验证方式 |
| --- | --- |
| 双样本、预合lane | 两个样本各得同一独立结果；跨lane重复仍在整样本去重，不跨样本去重 |
| linker/长度 | 单端、双端、RC、多命中、末尾9bp；trim至9bp丢弃、10bp保留trim计数，不能强求10bp通过比对 |
| 距离边界 | 999/1000/1001、10000/10001及奇数长度，分别核背景浮点中点、QC整数中点 |
| 低MAPQ/未比对 | 加等同重复参考窗口产生歧义，并亲核MAPQ<10；加入不比对pair，预期trim数增而PET不增；单mate失败单列，不凭序列随机性断言结果 |
| 输入/参考负例 | 缺mate、数/ID不匹配、坏gzip/FASTQ、空输入、缺/混配索引、身份漂移：拟议准入拒绝，原输入不改 |
| 零/无cis | 全部trim/未比对、仅b、仅f、仅g；保留原exit与原QC，按获批政策验收，不为通过而修上游数字 |
| 失败/旧结果 | 缺工具、子工具非零、部分输出、中间summary、旧BAM/trim/QC；全新attempt拒绝旧结果，故障注入与真实科学正例分开报告 |

H2必须实际运行原脚本与固定真实工具，记录合法FASTQ、参考、命令、退出码及全部原输出；
H1没有该证据。H3–H5才覆盖平台执行/取消、QC与产物发布、真实下载和桌面/移动产品链。

## 原生结果与 QC

### 准入、原始来源与公开范围

[results.py](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/hitrac_preprocess/results.py)的Results子类
提供实际artifact/QC能力，部署组合仅在服务器runtime准入成功后提供执行能力。
未配置、绑定漂移、输入/参考/实现身份不匹配仍拒绝；H3基类仍保持关闭。
未加入用户绕过开关。真实结果测试经过当前adapter、原planner/materializer、
command及默认ProcessRunner；没有用availability替身开放产品。

提取重新核对本次私有计划、workspace/attempt、完整调用记录、退出状态、输入及
参考字节、当前实现和完成标记。随后复用H2后验及独立BAM配对来源核验。仅有
`complete.json`、summary或exit0不构成发布依据。内部token必须与冻结的有序样本
映射精确一致；缺少、重复、额外、错配样本或任一样本失败，整批拒绝发布。
H1政策A、原始输入只读以及所有已有中间产物和诊断私有保留均不变。

公开登记仅为每样本原`*_all.bedpe.gz`、原`*_unique.bedpe.gz`（上游noBg集合）
及原`tracPre_summary.txt`。分别使用`hitrac_bedpe_all`、`hitrac_bedpe_no_bg`、
`hitrac_summary`类型；只有summary作为QC来源。H4核验gzip、十列BEDPE、参考端点、
实际集合、计数、来源及输出SHA，再按原字节投影到现有`results/`边界。
不覆盖不同的既有投影，不删除原产物。BAM、裁剪FASTQ、请求、日志、调用记录和
其他私有文件不登记、列出或提供下载。正式下载继续使用平台原身份/路径检查，
没有新下载旁路。

### 原15指标与平台投影

原summary严格为15个指标加一个样本索引，共16物理TSV列；列名按实际MAPQ参数
生成，不硬编码10。原文件字节保留；内部token仅在平台metadata及QC坐标映射回
原用户样本名。计数/比例、分母、有限值及原输出一致性在投影前验证；非法或部分
结果不改写成零、NA或成功，也不新增科学好坏判级。

| 平台metric_key | 原统计含义 | 单位 |
| --- | --- | --- |
| raw_pairs / trimmed_pairs | total raw sequences / after linker removing sequences | count（read pairs） |
| mapping_ratio | 原mapping ratio | fraction |
| all_pets | MAPQ过滤后的all PET数 | count（PET） |
| all_redundancy | all集合的原redundancy | fraction |
| all_cis_ratio | all集合QC unique PET的cis比例 | fraction |
| all_close_ratio / all_middle_ratio / all_distal_ratio | all集合QC unique cis PET的原距离分组比例 | fraction |
| no_bg_pets | 原unique/noBg集合PET数 | count（PET） |
| yield | noBg PET / raw read pairs | ratio |
| no_bg_cis_ratio | noBg集合的cis比例 | fraction |
| no_bg_close_ratio / no_bg_middle_ratio / no_bg_distal_ratio | noBg cis PET的原距离分组比例 | fraction |

all集合QC中的unique统计不等于`unique/noBg`文件的计数。原算法和距离边界沿用
第3节定义，不重新计算新科学指标。平台既有Decimal契约最多12位小数：比例投影
沿用既有Bulk的ROUND_HALF_EVEN方式，最多舍入至12位；误差至多0.5e-12，计数不变。
原summary、完整科学核验值和BEDPE均不改变，下载保留完整原值。

### 原子发布与通用样本名

用户已批准内部原子bundle方案。Hi-TrAC在提取所有artifact、解析全部QC并完成
公共候选校验后，通过原RunService/repository提交同一bundle：artifact、QC、
二者generation、attempt、事件及append-only publication处于同一SQLite事务；
内存repository有对应原子语义。异常回滚不得留下部分可见的新结果；相同attempt
重复调用只观察同一批结果，陈旧或不同bundle拒绝。原ENCODE/Bulk普通分支保留。
这是实际Hi-TrAC消费者使用的内部协议，未增加公共字段或表结构。

用户另行批准只扩展QC `sample_id`：原ASCII字母、数字、点、下划线、连字符之外
仅增加ASCII空格U+0020，长度1～255。空串、纯空格、控制字符、其他空白、路径分隔符、
冒号及`.`/`..`拒绝。候选、来源metadata、持久化与公共响应同步；不strip、不折叠
空格、不替换为内部token。`experiment_id`、`assay`、数据注册表及其他ID契约不变。
既有metric ID算法不变，`ab`、`a b`、`a  b`为不同坐标，尾空格逐字节往返。

通用QC/产物页面使用[SampleIdentity](../../frontend/src/components/SampleIdentity.tsx)：
含空格ID以带引号、保留空白的等宽文本展示，并提供原样复制；不依赖workflow_id。
连续空格和末尾引号让尾空格可辨识。正式OpenAPI导出与原JSON逐字相同，因此未修改
生成客户端；字段的运行时字符校验改变在此明确记录。正式构建及资产打包已同步。
