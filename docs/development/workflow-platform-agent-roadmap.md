# HelixWeave Product Roadmap

## 2026-12-24 · 独立仓库本地候选

IRENE-606 已确认首次分仓的三项修订。复核发现原生测试会借用本机工具。独立 ENCODE 仓将测试引擎版本写入开发依赖，文档和 CI 都指定开发环境内的命令。交接时使用空用户目录复测，普通安装保留原依赖。原生开发安装、打包与平台发布分别验收。

IRENE-605 首次分仓复审要求修正开发安装、发行包提示和漏迁测试。原生仓修订开发依赖，补回输出契约、启动器和安装来源测试，新增独立打包检查。平台已标明旧对照的执行位置，CI 同时覆盖 `main` 与开发分支，夜间任务跟随默认分支。两仓修订需独立复核。远端切换前，核对 `go-core-gate`、固定两端提交联测，并在时钟稳定的 Linux 上复验 Go 全套测试。

本节更新下方同仓过渡记录。原生历史由 `e55b46a1` 的完整谱系按路径提取，保留提交映射。平台保留原历史、四份 Pack、故障测试、前端及 HelixFolio。原生项目保留工具、配置、锁、测试与说明。两端仅在联测期间通过显式选定的原生检出衔接。

同仓基线 `e55b46a1` 保留三套科学对照、交叉验证、旧库读取与下载。未验收的对照不得销毁。核对两仓离线构建、交付与历史引用后提交独立复审。线上仓库、站点、历史结果及已安装副本均保持原状。

## 2026-12-24 · 分仓前的联测与打包

本地候选 `c22db137` 经 gimi（IRENE-603）和 HW-Review（IRENE-604）分别复审通过。范围为 `1a19b5f3` 的复审反馈。原站点、四份锁和历史结果未变，尚未切换仓库。

1. **联测已通过。** IRENE-601 的旧安装干扰已排除。完整检出可在同仓、分仓及旧包共存时预览，缺件或来源不符仍被拒绝。今后改动预览调用时按 [Pack 复验说明](../../packs/encode-chipseq/README.md) 在带旧安装的环境复测实际调用。
2. **独立构建已通过。** 按 IRENE-602 将 Bulk 打包输入归到平台。排除整个 `src/` 后重建 Linux 包，清单 305 项及四个 Pack 的 19 项离线检查均通过。前端证据页的测试等待路由更新后检查任务选择。
3. **复审后跟进。** 开发用的 Bulk 审计脚本也改读平台和 Pack。当前机器上 Go 全量测试曾在系统时间回拨后拒绝新会话，相关失败用例单独复测通过。发布前须在时钟稳定的环境复跑全量。软件联测与各工作流的正式等价验收分别记录。

## 2026-12-23 · 清理旧平台的剩余依赖

**本地候选，基于 `8b949560` 单独复核。** Tibo 按[重构时同步退役旧实现](development-workflow.md#重构时同步退役旧实现)清理已停用的发布工具和旧前端容器，核对旧输入格式的最后使用者，缩小原生命令的默认安装依赖。复验 Python 分发物、当前输入入口、历史读取和 Linux 包。IRENE-600、602 对清理和架构的复核已交付。联测问题见 12 月 24 日记录。

三套对照、原生工具及旧库读取的保留范围见[共享代码边界](../architecture/platform-overview.md#python-compatibility)。不迁移站点或历史数据。

## 2026-12-23 · HelixWeave 与 ENCODE 分仓

**同仓过渡。** 在 IRENE-594 已签收的 `72825329` 上合入分仓分支 `54d4ee9a`。IRENE-599 对 `8b949560` 的复审要求暂缓切换。公开文件名和归属经 IRENE-601 复验通过，旧安装干扰见上方 12 月 24 日记录。保留平台仓库历史，原生工作流拟独立为 `encode-style-workflows`。Tibo 负责集成，按[仓库边界](../architecture/platform-overview.md#encode-repositories)和[跨仓验收](../architecture/workflow-pack-and-hook-v1-spec.md#encode-checkouts)复核。阶段编号独立于 Python 退役。

1. **验证独立构建。** 已从 `e50e1e2c` 起用分开的源码目录验证平台打包和原生工具。整合后以 `72825329` 为对照复验，保留 Bulk 仍在读取的静态资料。
2. **收拢重复判断（进行中）。** 原生清单和站点已共用四项样本路径、三项实验路径。路径由 ENCODE 的产物目录定义，允许下载的角色和公开名称由 Pack 定义。接着对照配置与分组在两端的语义，逐项替换重复判断，保持旧结果、权限和现行安装步骤。
3. **提取与切换（待实施）。** 按相关路径提取 ENCODE 历史并保留来源映射。在独立检出验证原生命令、平台打包和两端联调。通过独立复审后，按工作流版本切换 Pack，再移除主仓冗余副本。移除对应源码时同步迁移文档引用，历史证据指向核对过的固定提交，原生配置和清单说明跟随原生仓。分别在两仓运行文档检查。
4. **发布交接。** 完成引用、许可、CI、文档与项目仓库地址核对。新仓公开、原仓改名为 `helixweave`、打标签和部署另行确认。HelixFolio 此轮留在原处。

## 2026-12-23 · 旧版 Python 退役，P3 至 P5

**本地候选 `72825329` 已通过 IRENE-598 联合复审及 IRENE-594 总审。** P3 撤下旧服务入口，P4 撤下内置注册、默认工厂与旧轨道处理，P5 撤下外部发现、SDK、自检、FASTQ 示例及旧草稿建议服务。新流程以 Pack 接入，按需使用 Hook。旧接口见下方 M1 历史记录和冻结版本 `56056534`。

三套科学对照及其必要依赖按 [Pack 规范第 7 节](../architecture/workflow-pack-and-hook-v1-spec.md) 分别验收后再退役。原生工具、资源与历史结果读取按[共享代码边界](../architecture/platform-overview.md#python-compatibility)保留。用隔离副本核对旧库归属与下载，用临时站点验证当前演示重启后仍读取同一代。

## 2026-12-23 · 旧版 Python 退役，P2 分离共享代码

**本地候选，基线 `f94c6b7b`。** 按[共享代码边界](../architecture/platform-overview.md#python-compatibility)先固定打包资源、来源识别和原生工具的行为，再移除无人使用的产物转发层，分离 SDK 契约与插件自检。验收比较固定生成件、原生工具输出、新旧类型身份和隔离安装的插件。保留现有服务、适配器与历史结果，后续按实际调用方退役。

## 2026-12-23 · 旧版 Python 退役，P1 统一命令入口

**本地候选，基线 `f82ac494`。** [Linux 命令归属和验收](local-workflow-site.md#linux-command-ownership)明确由随包 Go 程序提供 `helixweave`。旧容器演示迁往 `./start-demo`，已配置站点继续用 `./start-site`。检查新 Python 安装、旧命令在前的环境、重启下载及旧模块的独立联测。仅退役同名注册和旧演示构建入口，保留原有站点、科学流程、SDK、辅助命令与历史结果。

## 2026-12-22 · 样本信息与独立归档（IRENE-588）

**本地集成候选。** 基线 `387850ee`。在 `df3beb22` 固定[样本说明契约](../architecture/sample-source.md#样本显示名与可选说明)和 [HelixFolio 方案](../architecture/helixfolio.md)。工作台 `5a0feb9f` 支持逐行和批量编辑，快照及交接 `76dc7627` 默认不外发说明。独立工具支持完整结果归档、组合检索和批量导出。合成站点联测与独立复核证据记入 IRENE-588。HelixFolio 不加入 v1.0 核心依赖。

## 2026-12-22 · 选样与增装的日常使用（IRENE-585）

**本地集成候选。** 基线 `e8d59006`，约定 `23c628b6`。选样 `a0fb75ac` 与增装 `2526362c` 经独立复审后集成于 `9f8593dd`。同版安装包、合成站点联验、逐页启动 CLI 的性能对照与未测范围见 IRENE-585。

| 用户动作 | 预期行为 | 验收依据 |
| --- | --- | --- |
| P0 在多流程站点[按目录选样](../architecture/sample-source.md#大批量文件与已保存样本) | CLI 和 MCP 指定流程与目录即可开始。Web 仍定位到正在编辑的草稿 | 2,000 行草稿与 2,000 个短名文件的 20 页分组只需 20 次扫描请求。换修订拒接旧页，整批只确认一次 |
| P1 给[本地站点增装](../architecture/workflow-library-and-configuration-spec.md#34-从本地目录接入) | 先精简确认与环境选择，再让受管理站点沿用原路径启动 | 连续增装两项，重复安装无变化时零写入。同一路径重启一次后核对实际加载与参考就绪情况 |

**联合验收。** 隔离站点在重启前不能把新流程请求导向原流程。重启后用同版 CLI、Web 和 MCP 核对新流程的分组、确认和重开草稿，完成最小运行并复查原流程与历史结果。

## 2026-12-22 · 结果词典与样本扫描的维护范围（IRENE-578）

**本地集成候选，基线 `8d964750`，代码集成于 `01bb9a15`。** 沿用 [ADR-14](../architecture/platform-overview.md#adr-14-共用整批确认与按需读取) 和 [ADR-15](../architecture/platform-overview.md#adr-15-普通文件用途与参考授权)。现有 Pack、命令和工作台操作不变，无需重编旧包或改写历史结果。同版安装包、复验记录和未测范围见 IRENE-578。

| 维护场景 | 改动范围 | 兼容性检查 |
| --- | --- | --- |
| 沿用已有 QC 与交接方式的结果版本 | `pack` 按编译后的声明为每份词典选一次版本。`bundle` 分别判断 QC 读法和恢复时的交接要求。命令入口、发布和重建复用读端判断 | 同一输入的词典和锁逐字节一致。保留 1.0 QC、1.6 原锁的表格校验、1.11 普通文件和条件式 Nextflow。独立验读仍要求完整交接 |
| 分组页的消息大小 | `httpapi` 计算转义后的大小。`pack` 从同一份提案取完整组，按需缩页 | [整批确认](../architecture/sample-source.md#大批量文件与已保存样本)核对同一提案和摘要。长路径不拆对，末页冲突仍阻止写入 |
| 文件分组规则 | `pack` 用遍历所得的有序文件列表分组，可在内存中单测。保留扫描锁范围、游标和确认时的文件复核 | 对照单文件、跨目录配对、重名和缺失时的行、文件绑定及提示顺序 |

## 2026-12-21 · 从安装和选样到普通文件交付（IRENE-570）

**本地集成候选，基线 `54151253`。** 承接 IRENE-568、569 复审，取舍见 [ADR-15](../architecture/platform-overview.md#adr-15-普通文件用途与参考授权)。七项提交、同版安装包、集成实测与未验范围记在 IRENE-570。实验室站点保持原版。

| 使用场景 | 本轮变化 | 验收依据 |
| --- | --- | --- |
| 脚本输出普通文件 | Python 与 Snakefile 可给字节文件标注主要结果，接收端需支持词典 1.11 | 无表格校验器时执行、发布和离线验读。旧 1.6 锁、结构化表与归属校验不变 |
| 先保存草稿再补选参考 | 用原目录和包含该流程的配置显式补选 | 确认只写新配置，重启生效，重复选择零写入，保留原任务 |
| 多流程选样 | CLI 指定流程即可按组扫描。Web 把文件与变更放在一起，分页核对，整批确认 | 变更修订拒接旧页。2,000 项核对末组、冲突、一次确认和重开后的全部绑定 |
| 降低重复开销 | 只读快照查草稿和尝试，单次渲染复用表单索引，分批核对容器，复用 Go JSON 解码 | 写入期间可读已提交值，容器清单不全可重试，比较调用次数、分配和耗时。保留 MCP 独立续页和 JCS 溢出拒绝 |

## 2026-12-21 · 精简日常操作与交付（IRENE-561）

**本地候选已实现，基线 `a1cebb5b`，验收记录见 IRENE-561。** 采纳 IRENE-558 复审。沿用 [ADR-14](../architecture/platform-overview.md#adr-14-共用整批确认与按需读取) 和[验收场景](../architecture/sample-source.md#大批量文件与已保存样本)。仅交付本地候选，历史结果和现有站点保持原样。

| 次序 | 本轮交付 | 衡量方式 |
| --- | --- | --- |
| P0 | 文件核对与执行器收尾并行 | 有意跨目录仍可配对，确认前后可见路径。临时查不到镜像时能在原运行恢复 |
| P1 | 从第一页起按需返回扫描组，目录只取摘要，历史按位置续查，安装前可离线看帮助 | CLI、Web、MCP 核对同一批输入，2,000 个短文件名可分页。查列表不重建编辑器，插入新运行不重复历史样本 |
| P1 | 正式结果发布与测试共用行为，按测量取舍开源模块 | 保留中断恢复、撤回、旧产物验读。报告真实行数、首屏体积与性能，不设删行配额 |
| 后续 | 大型 Git 来源读取、额外文件角色和索引 | 遇到实际瓶颈或自建流程需求再扩展。保留参考独立登记和已见效的本地读取缓存 |

独立复核修正了无布局字段时的必填文件、重名文件定位、跨页时新增运行混入和样本编号中转义连字符的兼容问题。流程目录在一次只读查询中投影样本行和更新时间，沿用编辑器的行规则，保留异常草稿的原有反馈。这里不直接取数组长度，避免把无效行显示为有效样本。

## 2026-12-21 · 普通流程接入与核心精简（IRENE-552）

**本地候选已实现，验收记录见 IRENE-552。** 从实验室同版候选 `52fc5aad` 出发。按 [ADR-13](../architecture/platform-overview.md#adr-13-按工作流声明交付) 和 [验收用例](../architecture/workflow-pack-and-hook-v1-spec.md#普通工作流的交付边界) 实施。本轮支持一个普通文件列和按样本声明的文件。已有专用格式继续沿用原读表器。含打包对象的 Git 源由作者用 `prepare-git-source` 一次制备，新 TraceOnly 回执需使用本版读端。

| 顺序 | 使用者可观察的变化 | 签收依据 |
| --- | --- | --- |
| P0 执行 | 上游调整统计字段或内部记录格式后，正确结果仍可交付 | 新运行独占目录，核对退出、排空、声明产物和实际缓存来源。另验取消、替换与恢复 |
| P0 结果 | 按声明收取样本目录中的文件。新增私有格式无需改宿主 | 两个样本、必需 QC、错位、离线验读和历史原件。按包迁出专有判断，记录仍需旧读表器的范围 |
| P0 接入 | 普通文件保留自己的列名。正常 Git 克隆可导入 | 同一个 TSV 示例从声明到三端共用操作，原双端配对不变。相同提交的不同 Git 存储形式得到相同身份 |
| P1 性能 | 缩短同一次运行里反复等待大文件核对的时间 | 用同一合成输入比较实际读量和复制次数，同时验证变更、重启、发布中断 |

Tibo 维护决策与集成。各项使用独立工作树，可按先后顺序并行实施不相交的部分。按改动影响做独立复核，SHA、实测和限制记在 IRENE-552。签收时用已有引擎接入一个普通自建流程，核对声明、选文件、执行、下载全程不需要给该流程写 Go 分支。不上线、不改站点设置或历史结果。

## 2026-12-21 · 缩短本地接入路径（IRENE-547、548）

[首装与增装](../architecture/workflow-library-and-configuration-spec.md#34-从本地目录接入)共用一次交互确认。已适配的本地文件流程复用站点环境。自建单文件流程可直接生成可编辑的最小包。保持只读预览，耗时的参考与 SIF 内容检查放到交互确认后，安装无需跑科学验收。以下为先前版本的实测记录。

## 2026-12-21 · v1.0 本地实验室版

面向一家实验室管理的 Linux 工作站或内网服务器。12 月 20 日实验室站点升级至 `c222dc9f`，原 Bulk 绑定和结果保留，另增装 Hi-TrAC alpha.5（IRENE-534）。下表按证据区分站点运行、隔离验收与合成测试。带日期的历史记录保留当时的限制。使用步骤见[中文手册](../../packaging/linux/GUIDE.md)。

| 范围 | 已有证据 | 仍待验证 |
| --- | --- | --- |
| 工作台与 CLI | 从 **Workflows** 选择本站流程，从 **Runs** 查执行记录和结果。可映射 TSV 表头、检索和复用样本、扫描目录配对、重开草稿和整表换批。`pack search` 可查流程目录。计数演示下载的 `counts.tsv` 合计为 17，候选以 **Whole-run download only** 区分整批下载和下游交接阻塞 | 本候选的正式站点切换与视觉确认 |
| [普通 Bulk RNA-seq](../../packs/bulk-rnaseq/README.md) | 实验室 Web 首跑完成 52 项，清单 22 件。另在隔离站用原核准 `.execution.2.images.1` 和 Docker 验证中断恢复，复用 9 项、完成 34 项并发布。独立冷跑 43 项。各 16 件下载与同机离线验读通过（IRENE-524） | [部分字节和内部估计值不同](../../packaging/linux/SITE.md#从-bulk-输入到下载)，IRENE-537 查明两个运行各 8 张原表的列对应同一确认样本。旧交付没有封存矩阵。新版 `.execution.4.images.1` 独立核验五张 Salmon 矩阵与同代来源，合成双样本可交接（IRENE-542）。协议及另三张矩阵未验。未签科学等价、新锁、官方 test、Apptainer、异机交接或本候选现场验证 |
| [ENCODE](../../packs/encode-chipseq/site/SITE.md) | IRENE-523 隔离站点执行副本 `1.0.0-alpha.4`，无对照人源 ChIP-seq 两份共 8 件，公开 CUT&Tag 窄峰和宽峰各 5 件。授权下载和重启后同代复读 18/18。另在隔离站用 `alpha.5` 处理 K562 CTCF 两个重复和共用对照，各取前 1,048,576 条。交付 6,876 和 4,502 个窄峰，重启前后均能取回 13 件（IRENE-536） | 小样 IDR 自一致性比值 2.482，判级 `fail`。不能外推到完整实验。容器和 S4 科学等价待验。不支持同次续跑。演示包仍为 `alpha.2` 只读，合成结果回放通过 |
| [Hi-TrAC](../../packs/hitrac-preprocess/site/SITE.md) | 已安装 `1.0.0-alpha.5`。三组人源切片首组更正为 506/228。[双文库复算](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/f82ac4944ce2fe6ea9b106b9161d943cafe51f2d/test/hitrac_qualification/alpha5/README.md)覆盖 225,000 对、119,100 条 all、42,835 条 noBg 和 30 个汇总值。重启后复核 5 份原件（IRENE-538） | 两库均为前缀。末端 9 bp 边界和文库差异需独立科学判读。保留旧件仅供追溯。新旧版都不用于定量或下游分析，不支持同次续跑 |

本机双流程与 Agent 配置委派已签收（IRENE-207、208、540）。手填与 Agent 共用草稿，覆盖 CLI、MCP、换批、成员隔离和第 101 个参考修订。整批参数遇到多修订时，在快照前提示用户核对修订或分批。普通 Bulk 可用本地 SIF 映射首装，五表版还需核对同版校验程序。实际运行按引擎和执行包版本分别记账。

本轮合成包完整检查为 Bulk 6/6、Hi-TrAC 3/3、ENCODE 4/4、计数示例 6/6。断网 QEMU 中 5.4.0-26 与 6.8.0-31 两个内核均实测只读验收，临时四卷和五个目录访问测试通过。跨内核复制合成结果后，清单摘要、运行、尝试、结果代、QC 相符，错误摘要、缺件和损坏均拒绝。两个隔离系统分别接受两组完整离线交接、拒收 16 组异常副本（IRENE-539）。仅 6.8 + crun 跑通四包检查。低版本真机、异机实物和正式站点证据各自保留。

### 候选版操作路径

配对文件换批时先核对提案中移除和保留的原行，向 Agent 核实新文件与样本的对应关系，再手动采纳。旧版中断记录能否续跑以原站点的恢复目标为准。

- **P0 工作台**　从 **Workflows** 浏览并选流程，从 **Runs** 找到运行并打开结果，先看本次已有的 QC、报告和样本，再取文件。无 QC 仍能下载。按[工作台验收目标](../architecture/frontend-and-agent-plugin-v1-spec.md#工作台导航与结果展示)核对桌面和窄屏，视觉另待确认。
- **P1 外部表头**　从实验室台账导出 TSV → **Import TSV** → 列名不匹配时人工映射，明确忽略多余列 → 审阅后写入草稿。
- **P1 [检索复用样本](../architecture/workflow-library-and-configuration-spec.md#样本登记与跨运行复用)**　保存样本 → **Reuse samples** 按已有字段检索 → 对照来源勾选 → 预览后追加到新分析草稿 → 复核文件与参考。仅检索本人当前流程的已保存草稿及同流程、同契约、同包锁的未删除运行。未创建运行就被覆盖的旧稿无法找回。沿用内置 SQLite，不引入外部数据库直连或后台同步。

### 本地候选交付检查表

- [ ] **同版**　记录提交、树和归档 SHA-256。核对源码增量可回放，解压后 `SHA256SUMS` 通过，归档名、`version.json`、CLI、内嵌工作台与依赖清单对应同一构建。
- [ ] **可照做**　从空目录按[随包说明](../../packaging/linux/README.md)走通离线演示，下载 `counts.tsv` 得到 17。逐项核对实际界面、命令和链接。开发目标经同版验证后才移入使用步骤。
- [ ] **变更复验**　用合成资料核对新旧表头、错列拒绝、同名不同批次、权限隔离、失效配对、参考缺项及有无 QC 的下载路径。升级另记原站点保留项和回退办法。
- [ ] **交接**　非作者复核同一候选，逐流程列出执行、交付与恢复的证据和未验项。区分合成、原生计算和站点实测。仅交付脱敏记录，保留[正式科学验收](../architecture/workflow-pack-and-hook-v1-spec.md#g2-发布验收表)与 [G3 发布要求](#g3v100-发布验收)。公开发布、打标签和仓库更名仍需另行授权。

---

## 2026-12-18 · Workflow 发现与离线目录搜索（IRENE-503）

本轮新增 CLI 流程发现入口 `helixweave pack search <词> [--json]` 与显式目录刷新入口 `helixweave pack refresh [--json]`，衔接 [IRENE-207](../architecture/workflow-library-and-configuration-spec.md#32-多工作流站点irene-207)、[IRENE-497](../architecture/workflow-library-and-configuration-spec.md#4-agent手填和找不到资源时的处理) 与 [ADR-12](../architecture/platform-overview.md#adr-12-流程发现与离线目录索引)。

- **四层状态边界。** **发现**只读展示候选和可用下一步；**已安装**指 Pack 已登记到本站（含 `ReadOnlyPacks` 与 `ExecutionPacks`）；**已启用**指位于默认或活动执行项、可供成员建草稿和查看表单（缺失运行时、隔离或参考时仍可发现和填表，`ready=false`）；**准备运行**指完成输入校验签发快照、绑定参考并 `createRun` / 预检。**Reference 独立于流程**，`pack search` 与 `pack refresh` 不要求预先准备或读取站点参考。
- **已实现范围。** 保留 `pack list` 原义与 36 paths / 41 operations 契约；`pack search` 复用 `listWorkflows` 本站可见列表与权限，并读取本地轻量索引中的 [nf-core](https://nf-co.re/pipelines.json) 与 [Snakemake 目录](https://raw.githubusercontent.com/snakemake/snakemake-workflow-catalog/main/data.json) 元数据，普通搜索不联网；单源失败或未刷新时仍返回其余结果，区分 `ok`、`no_match`、`unrefreshed` 与 `unreachable`；本地优先且不合并同名不同来源或不同版本；纯上游源码候选不误报 `installable`。
- **后续项（本轮不做）。** Web 工作台发现页面（界面另行衔接）、自动适配或自动下载安装社区源码/镜像、独立参考下载器（如 `genomepy`）、受信任外部 Pack 市场索引与常驻后台拉取服务均留待后续单独排期。

## 2026-12-17 · P0 安装时准备 Docker 镜像与普通 Bulk 样本 QC（IRENE-475、IRENE-476、IRENE-480）

已批准，开发中，待独立验收。基线为 IRENE-471 的 `d8c79f8d`。普通 Bulk 与官方 test 从各自的制备结果生成[随包映射](../architecture/workflow-pack-and-hook-v1-spec.md#安装用的上游镜像映射)。[首装和增装](../architecture/workflow-library-and-configuration-spec.md#安装时准备-docker-镜像)共用本地缓存检查与一次确认。IRENE-480 合并两条已签收增量：普通 Bulk 制备 `1.0.0-alpha.4.execution.2.images.1`（结果词典仍为 `.execution.2`），一次制备同时携带 55 键镜像映射和单样本 TIN 中位数原件；旧 `.execution.1` 保留原锁和原字节读取。先用隔离替身复验热缓存、共享缺项、失败重试、离线和换版，保留原锁与恢复资料。站点可运行性及实际联网下载另验。

并行工作仍在开发或复核中。IRENE-473 和 474 分别简化 Hi-TrAC 与 ENCODE 的本地配置，IRENE-477 独立复现首站预检。真实站点授权与实跑仍由 IRENE-206 跟踪。以下各节保留当时的版本和验收范围。

## 2026-12-17 · P0 普通 Bulk RNA-seq 轻量执行入口（IRENE-471）

普通 Bulk（`bulk-rnaseq`）沿用 [ADR-10](../architecture/platform-overview.md#adr-10-上游内部步骤与交付归属) 和 [S2i](../architecture/workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)，以独立版本 `1.0.0-alpha.4.execution.1` 和新锁接入默认 `prepare-pack` 入口，不再默认落到只读的 `.production.3`。一次制备后直接走标准 `init --pack` 或 `pack install` 预览与首装确认，复用现有 `rnaseq-reference-v1`（FASTA、GTF、`annotation_style`）、输入目录和兼容站点环境（`--include-nextflow-config`），无需借用官方 `test` 配置或八槽参考。历史 `.production.3` 改由 `--production-review` 保留只读，与 `test` 输入和源码核对稿一同保持 `review_only: true` 和原锁不变。

对照固定提交 `nf-core/rnaseq 3.26.0`（`e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`）的真实入口与模块配置，本版显式声明 12 个交付进程、每样本 18 条文件规则（含 `RSEQC_TIN` 的 `{sample}.summary.txt`，按字节归属），以及 55 个进程键、24 个上游镜像坐标（补齐缺 `transcript_fasta` 时必经的 `MAKE_TRANSCRIPTS_FASTA` 与 `strandedness=auto` 所需的 `SALMON_INDEX`）。原生上游不存在随包合成夹具的 `mapping_counts.tsv` 与 `star_mapping.tsv`；`SALMON_QUANT` 和 `MULTIQC` 为目录输出且当前逐件见证拒绝目录链接；`CUSTOM_TX2GENE` 无样本元数据且默认三列与两列读取器不符；`TXIMETA_TXIMPORT` 合并矩阵尚无原生浮点兼容和成员证人支撑。因此本版不把合并矩阵和结构化 QC 标作完整，保持 `qc_status=unknown`、`ready=false`，真实容器与科学运行仍待现场单独验收。

其余三项现状与下一步（详见各包指南）：**官方 test**（[TEST.md](../../packs/bulk-rnaseq/site/test/TEST.md)）已具备 `.test.1.execution.2`（S2i、68 键、27 坐标、八槽参考与 `NextflowProfile=test`），下一步是在 IRENE-206 补齐真实 Docker 镜像、离线启动器与实跑验收；**Hi-TrAC**（[SITE.md](../../packs/hitrac-preprocess/site/SITE.md)）已用替身验证建站、人工预览与 5 件合成下载，下一步是真实上游容器运行与结果核验（仍不支持恢复）；**ENCODE**（[SITE.md](../../packs/encode-chipseq/site/SITE.md)）仅覆盖副本制备、只读预览与 Snakemake 合成暂存，下一步是原生流程、真实容器和结果规则验收。

## 2026-12-17 · P0 实验室管理员交接（IRENE-468）

维护者已批准，待本地独立验收。按 [ADR-09](../architecture/platform-overview.md#adr-09-本地实验室部署与首次授权) 分开 Linux 维护人与 Web 账号。管理员通过 System 管普通成员。由已登记维护人在维护窗口[任免 Web 管理员](../architecture/workflow-library-and-configuration-spec.md#42-权限与兼容性)。不改变首装、重启、日常登录和获准工作流的使用方式。

**维护人账号（IRENE-493）。** 用于本机确认和任免的 Linux 身份可沿用维护人已有非 root 账号，并在该账号内委托自己信任的本地工具做配置准备、预检、日志排查和日常运维，无需另开账号或停用本地 Agent；只向受信任的工具开放相应操作。普通成员仍各用自己的 Web 账号，不共用密码。工具不受信任或需在技术上隔离审批与执行时，应使用独立权限边界。管理员任免与首次授权由维护人明确决定，Agent 不代签。登记只核对进程实际与有效 UID，属操作约定，同一 UID 无法证明真人在场。

同版 Linux 包须核对正常交接、唯一管理员失联且无人接任、同级与本人保护、最后一人、登记与占锁拒绝、旧站兼容和成员管理。仅用临时合成站点，交接前后的历史归属和访问规则保持不变。

## 2026-12-17 · 统一候选的优先顺序（IRENE-466）

[本地接入](../architecture/workflow-library-and-configuration-spec.md#34-从本地目录接入)已在 IRENE-465 的 `f28c57b7` 通过软件复核。优先把分开验收的改动放进同一份 Linux 安装包。以下顺序与 IRENE-206 首组站点核对并行，实际通过范围以各自的记录为准。

1. 在[编辑器](../architecture/frontend-and-agent-plugin-v1-spec.md#33-条件字段fulldocument--visibilityprojection)重开草稿并修改其他设置，已清除的字段须保持缺省，显式默认值、零和关闭状态须保留。核对 IRENE-398、410、449 的累计改动和 444 的输入法选字。
2. 在仅有一个结果文件时，原 ZIP 因断线中断也能看见重试入口（428）。MCP 大目录可跨页续读（432），保留原有只读权限和 465 新增的公开交付说明。作者仍从 `pack scaffold` 起草，按已有本地声明提示可核对的样本表列（440）。
3. 在同一提交上核对工作台、MCP、安装包和合成计数。接着按 IRENE-206、207、208 的实际证据验收恢复与离线交接、多包隔离和配置委派。未获站点授权前，现场状态保持单列。

## 2026-12-17 · 从本地目录接入工作流（IRENE-465）

维护者已批准 IRENE-463 第三轮方案。依据 [ADR-11](../architecture/platform-overview.md#adr-11-本地工作流接入) 和[工作流与资源配置 §3.4](../architecture/workflow-library-and-configuration-spec.md#34-从本地目录接入)，按以下顺序交付。每步以独立工作树、合成计数和本地候选复核为界。

1. **P0 已有站点增装。** Tibo 主笔 CLI。先在运行 A 的站点预览 B，复用匹配的环境和固定镜像，提示缺项及参考选择。一次本机确认即可生成可回退的新配置。涵盖只读登记转执行和重复操作零写入。
2. **P0 首装、换版和可见性。** 共用首装的准备逻辑与目录的换版逻辑，旧任务保留原锁和参考。Web 说明当前可用能力、限制和下一步。离线启动器兼容修复独立测试，现场结果仍由 IRENE-206 记录。
3. **P1 帮助作者。** 由本地原生参数声明生成可编辑草稿，支持手工补充。先交付已声明的主结果，按需增加结构化 QC。独立审核覆盖从预览到重复启用、换版和回退的全过程。

首批支持已适配的 Standard Nextflow + Docker。保留现有驱动和高级入口。暂缓远程市场、插件宿主、常驻安装服务及执行项热加载。

## 2026-12-17 · Standard Pack 接入精简（IRENE-464）

依据 [ADR-10](../architecture/platform-overview.md#adr-10-上游内部步骤与交付归属)，先落实[交付与内部任务的边界](../architecture/workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)，再用合成计数检查冷跑、重启、续跑及离线交接，最后独立复核。内部步骤增减且沿用已核准镜像时，无需逐步编写适配规则。保留原有授权和交付证明。旧版 16 项仅锁镜像的记录只描述原修订，不作为新契约的接入清单。IRENE-206 的正式现场验收单列。

## 2026-12-16 · v1.0 交付顺序（IRENE-246 / 299 / 314 / 343 / 350 / 359 / 390 / 399 / 411 / 443 / 446）

**部署范围（IRENE-458）。** v1.0 面向一家实验室自管的 Linux 工作站或内网服务器。管理员在本机登记流程、镜像和参考版本，同组成员通过 Web 或 CLI 按原权限复用。保留离线使用、Docker 和 Apptainer。公网托管、跨机构多租户和集中审批平台不在本版范围。

**首装 P0（IRENE-461 本地 `bae839a4` 已复验，IRENE-462 默认本机确认）。** 官方 test 执行版与其他已适配的 Standard Nextflow 执行包[共用首次授权](../architecture/workflow-library-and-configuration-spec.md#首站补缺与来源复用)。只给包时只读核对。指定站点模板后按 IRENE-547 直接在本机确认，实验室指定的 Linux 管理账号（可沿用维护人已有非 root 账号）核对可信发布记录和配置后在终端明确确认一次。已有包外核准原锁时才显式改用该记录。随包中文手册分别说明初次体验、站点配置与日常操作。同一站点按已确认的版本和锁摘要复用，换版或内容变化需重新核准。输入、源码和生产核对稿仍只读。

**先打通官方 test 与 Docker 的首次运行。** G1 已合入 `refactor/go-core`（[PR #302](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/302)，`14669dad`）。G2 在本地交付，正式 v1.0 尚未签收。用户应能从[安装包](../../packaging/linux/README.md)接入[自己的站点](../../packaging/linux/SITE.md)，选流程、填参数和参考、审核、启动、看状态、按能力恢复、查 QC 并下载。演示包只能运行合成计数，三个科学 Pack 仅供浏览。

### 精简版方案 C 与首跑

**2026-12-16，IRENE-452 已在本地集成，待独立复核。** 在 IRENE-451 复核的 `a84d7119` 上以 `f118b232` 固定 [ADR-08](../architecture/platform-overview.md#adr-08-执行交付和恢复分别判定) 和以下契约。Tibo 汇集五项增量至 `6f25ef9b`，整版提交和合成证据见 IRENE-452。首跑具备条件即可进行。

| 优先级 | 用户能完成的事 | 本轮验收 |
| --- | --- | --- |
| P0 | 看懂一次运行，分清核验失败、执行失败和可恢复 | [运行与恢复](../architecture/go-core-storage-lifecycle-v1-spec.md#执行事实与恢复证据)和[工作台](../architecture/frontend-and-agent-plugin-v1-spec.md#36-taskevidence-正交状态与日志游标)共用已有状态。单独缺失恢复资料时仍能查看已核实的记录，来源冲突不发布、不复用 |
| P0 | 复用现有站点，按缺项准备独立测试环境 | [站点配置](../architecture/workflow-library-and-configuration-spec.md#首站补缺与来源复用)一次说明待补项。预览零写入，确认只建草稿。IRENE-206 单独记录管理员核准、预检与实际执行 |
| P1 | 重复使用已核准的版本 | 同一受保护来源按变化范围核验。先量出重复读取，再删有等价证据的检查。记录前后测量次数及不能复用的边界 |
| P1 | 借用上游配置接入普通流程 | [零 Hook 示例](first-standard-pack.md)沿用原生输入、参数和声明式 QC，减少手工转写。沿用现有驱动，通用核心无需增加流程特例 |

IRENE-453、455 将已核实的失败任务和续跑入口分开。IRENE-454 用一份补充文件填写多项镜像，仍须独立核准。IRENE-457 将最小声明和独立预期放进示例。IRENE-456 仅增加测量回归。合成 Git 目录在工作锁内仍可变，首次成功保留 6 次整树核验，100 次状态查询为 0 次。跨进程复用仍需证明同一版本持续受保护。

P2 历史分页索引等性能改动等实测后再决定。21:06 的巡检范围继续有效，保留交接、明确缺陷修复和独立审核。只按本轮批准的计划派工，不恢复自动寻找功能、扩展边缘场景或逐项补内部标签。

### 已有交付及未验范围

**IRENE-206 / 446 · 样本文件与目录可以并存。** 在 `e8f69f39` 上接入 `23b27c41` 的[路径判定](../architecture/workflow-pack-and-hook-v1-spec.md#1-workflow-pack-与静态编译)。日志文件和同一执行名的目录可一同声明。仍须逐件核对来源，目录链接不能证明其中每个文件的归属。执行声明、词典和核准要求不变。IRENE-451 已独立复核 `a84d7119` 的本地组合增量。

**IRENE-443 · 本机合成候选 `e8f69f39` 已由 IRENE-447 独立复核。** 从 IRENE-411 经复核的 `480011db` 接入通用准入（425）、[首站配置复用](../../packaging/linux/SITE.md#用本站已确认的设置准备独立测试站点)（426）、[测试执行声明](../../packs/bulk-rnaseq/site/test/TEST.md#制备测试执行包)（427）和[同名文件逐任务核验](../architecture/workflow-pack-and-hook-v1-spec.md#s1e-逐任务执行与复用)（438）。在新目录制备，逐项补缺，核对 `next` 后才写出。输入、源码、生产三种核对稿只读。合成同名执行包验到 `planned`，0 次执行尝试、0 个结果代。本批不含自动加装、独立的前端及作者工具增量。

**真实 S2 仍为 0/4。** IRENE-206 单列本次 test 执行版的站点授权与真实验收证据。任一路授权可满足首装条件，本站尚无确认记录。仍需核实参考、输入、离线环境和镜像，生成草稿不计首跑。[新版测试包](../../packs/bulk-rnaseq/site/test/TEST.md#归属范围与最小反例)依 S2i 记录内部步骤，旧版 16 项标签不再是新版首跑的前提。旧锁沿用原规则。Bulk 保持 `ready=false`。首组具备条件后，用同一候选在隔离环境核验导入、预检、冷跑和结果归属。另一次运行再验中断恢复、交付和 QC，随后补异机和其余组合。保留 207、208 的正式依赖。

**保留已签收的 Linux x86-64 下载。** IRENE-304 核收 `d1f8c903` 的首启、新建运行和驱动暂存。IRENE-306 核收 `49a03be5` 的随包任务、规范和质控文件联动。IRENE-308 核收 `5b4d7dbb`，其中 IRENE-307 的 `pack add-execution` 可为已有站点增加第二个流程。IRENE-206 保留 IRENE-246 原包 `5b4d7dbb` 的同机合成记录。

**IRENE-411 · [打包 ZIP 时重连](../../packaging/linux/README.md#历史任务与下载重试)。** Tibo 在 `75ca4ba5` 上集成 IRENE-400 的两笔修复（`be045dd2`，含 IRENE-404，源码经 IRENE-406 独立复核）。读取中断后，工作台确认账号、结果代未变且原件全部可读，才提供原清单的手动重试。新勾选独立保留。写盘结果未定时不能重复打包，保存成功后不再提示取消或重试。Linux x86-64 本机合成候选交 HW-Review 独立复核。旧下载保留，分目录回退。真实 S2 仍为 0/4，IRENE-206 的原验收对象和 IRENE-207、208 的正式依赖不变。

**早期安装包的草稿限制。** IRENE-398、410 尚未集成时，重开草稿再修改别项可能把清除的设置按默认值写回。旧版用户请先导出副本。IRENE-466 汇入累计修复，按[工作台操作说明](../../packaging/linux/GUIDE.md#2--在实验室站点准备一次运行)核对实际保存的设置。

**IRENE-399 · 首次配置和工作台共用一个 Linux x86-64 本地候选。** IRENE-402 已独立复核 `75ca4ba5`。该版在 `e9e84cc1` 上组合以下两项。

- [首次配置](../architecture/workflow-library-and-configuration-spec.md#3-管理员准备成员复用)（IRENE-386，`b40d94a0`）。`helixweave init` 在新目录写入两份配置，保留显式选择，列出缺项和单独的检查命令。草稿保持 `ready=false`，计数演示继续独立使用 `demo-state/`。
- [导入提案与手工配对](../../packaging/linux/README.md#导入提案与手工配对)（IRENE-375，`9c8c392f`，已含 IRENE-393）。创建回执丢失且无手改时，导入明确被拒仍可手动重试原请求。写入结果不明时先查运行，再核对草稿修订和版本。不会自动重写旧稿、重新创建或启动运行。

**IRENE-390 · 本机合成演示。** IRENE-396 已独立复核 `e9e84cc1`。该版在 `a81e57ec` 上加入以下增量，保留[历史任务与下载重试](../../packaging/linux/README.md#历史任务与下载重试)。

- **历史任务**（IRENE-355，`c2e85508`）。刷新、重开或从 Results 后退后，按网址中的运行、尝试和任务键核对当前可读的记录。任务在后页时手动续读。切换尝试清掉旧选择，恢复目标仍由服务端指定。
- **下载重试**（IRENE-348，`026967ac`）。重连时等账号、交接和清单核对完毕。同账号同代可按原清单重试，也可下载当前勾选。换代或换号不沿用旧操作，缺件时不把原清单缩成剩余文件。
- **离线核对**（IRENE-206，`c434a650`）。沿用 IRENE-389 签收的离线范围。保留官方测试配置的独立来源和任务核对材料，核对副本不能用于建号或启动。未改变原验收对象和后续阶段依赖。

**IRENE-359 · 本机合成演示。** 基于 `da719685` 的首包 `fa428f6d` 已由 HW-Review 在 IRENE-361 独立复核，包含共站首启和任务证据两项。更新包 `a81e57ec` 加入 IRENE-360 的运行清单修复。

- **共站首启**（IRENE-206，`3a1cf611`）。[启动器](../../packaging/linux/SITE.md#预览配置与首次登录)在建号前检查默认项和每个追加执行项，含仅用于恢复的版本。缺少自己的 `PackLockSHA256` 时指出具体字段并停止。普通启动仍由服务验锁。Bulk 生产核对副本和官方测试输入草稿均为 `ready=false`，不能用于建号或启动。
- **任务证据**（IRENE-337，`b28caddb`）。在 **Tasks** 中，已读部分没有匹配时可点 **Load more evidence** 继续查找。读完才显示完整无匹配。[证据不可用](../architecture/frontend-and-agent-plugin-v1-spec.md#36-taskevidence-正交状态与日志游标)时撤回旧任务、计数、详情和日志。有效刷新时，所选任务的详情跟随当前记录更新。访问被拒后重试的时序未验证。
- **重连后查找运行**（IRENE-360，`14fdaddb`，源码经 IRENE-374 独立复核）。重新联网时，等当前账号确认后再查看清单、最近记录和搜索。确认期间不显示旧记录或续读按钮。账号已改变时从新账号的首页开始。仍为同一账号时，续页暂时失败可点 **Retry**。

**切换账号后仍请刷新旧标签页并核对身份。** 未断线时在其他标签页切换账号的情形尚未验证。旧包 `fa428f6d` 和 `da719685` 在短时重连后可能混显两个账号的记录。请在新目录解压试用，不同版本不要共用 `demo-state/`。

**IRENE-350 · 准备运行后没收到回执。** 刷新后先在[审核页](../architecture/frontend-and-agent-plugin-v1-spec.md#web-新建运行)点 **Check Runs**。若前 100 条里没有目标，点 **Load more runs** 继续查找。搜索只覆盖已加载的记录。同名流程请核对 Run ID，再打开 **Run details** 或 **Results**。查找不会创建或启动运行。账号和前页可见范围不变时，已读后页刷新遇到临时断连可点 **Retry**。

Tibo 在 IRENE-345 已核收的 `0e878df7` 上集成 HW-Design 的 IRENE-321 四笔补丁（末版 `6c17b74e`，IRENE-342 独立复核）。IRENE-352 在组合包 `da719685` 的合成演示中从 209 条记录里找回第 201 条，查找阶段零写入。换号核对覆盖会话已过期的情形。

**IRENE-343 从已签收的 `a049779b` 打包本地工作台。** HW-Design 主笔以下两项，分别经 IRENE-328 和 335 独立复核。HW-Review 在 IRENE-345 核收组合包 `0e878df7`。

- IRENE-325（`856e07b3`）· 换选同名[参数文件](../architecture/workflow-library-and-configuration-spec.md#41-保留上游的参数选择)后，只有最后选择的文件可供确认。显式的 `0` 和 `false` 会保留。取消后，迟到的读取不会重开预览或改写草稿。
- IRENE-333（`31c1fd6e`）· 查看历史任务和日志不改变 **Resume same Run** 的目标。确认框和请求沿用服务端核准的父尝试、修订和缓存摘要。遇到 409 先回读原运行，不自动重发。

**IRENE-314 从 `5b4d7dbb` 单独集成。** HW-Review 在 IRENE-317 核收首批 `639c388a` 的站点就绪、提案修订及演示回退，在 IRENE-326 核收 `a049779b` 的新增差异。

- IRENE-309 · durandal 统一 Nextflow 和本地程序就绪判断。服务加载时按运行账号检查执行权限，修正权限后重启刷新。
- IRENE-310 · HW-Design 主笔，Codex 返修。在[导入提案](../../packaging/linux/README.md#保留设置换一批输入)预览中选择 **Back to edit**，可保留原文、修改后再看差异。只有明确采纳才保存。

**继 `639c388a` 之后的本地增量**

- IRENE-316 · HW-Bio（`842e5f7e`）让只读 MCP 客户端[继续读取同一次尝试的任务](../../packaging/linux/SITE.md#通过-mcp-续读任务)。合成样例中可跨过第 100 条，末页仍须检查证据完整性。
- IRENE-315 · durandal（`f29fc845`）提供[站点换版草稿](../../packaging/linux/SITE.md#为已有流程换版)。管理员核准并重启后，新任务使用新锁，旧任务保留原执行设置和参考范围。合成站点的首次预检已分别核对新旧锁，真实恢复仍归 IRENE-206。
- IRENE-313 / 318 · HW-Design（返修版 `1a36f004`）让用户[核对取消对象](../../packaging/linux/SITE.md#核对取消对象)。运行修订或活动尝试变化后须重新确认。修订冲突和发布冲突分开提示，拦截浏览器识别的跨弹窗连击。

| 交付与主责 | 前置与范围 | 完成证据 |
| --- | --- | --- |
| 首启返修 · Tibo | IRENE-298 发现 `8f138c68` 在核准锁缺值时仍会写入管理员，原包未获签收 | [五种缺锁输入](../architecture/workflow-library-and-configuration-spec.md#3-管理员准备成员复用)都在建号前停止，有效配置仍可用 |
| 组合增量 · HW-Design、durandal 分别主笔 | 首启修复后，集成 [IRENE-294 新建运行](../architecture/frontend-and-agent-plugin-v1-spec.md#web-新建运行)和 IRENE-296 Snakemake 驱动增量 | 同页重试只建一条 Run，手动启动前零 Attempt。按封存计划只读暂存选中成员，不误用同名旧件，缺件或替换不发布。具名任务不支持续跑 |
| IRENE-300 · HW-Design | 从 [QC 定位文件](../architecture/frontend-and-agent-plugin-v1-spec.md#从-qc-定位文件) | 样本归属与指标来源分开，S1、S10、同名实验和共享表互不混淆，保留下载勾选 |
| IRENE-301 · durandal | 首批只随包交付 [`helixweave-author`](../architecture/frontend-and-agent-plugin-v1-spec.md#保留设置并更换输入) | Prompt 和 Skill 共用任务说明。无提示菜单也能用工具换输入，返回待审核提案即停止 |
| IRENE-302 · HW-Bio | 在含 294 的版本更新现有路线图与规范 | 保留 294 的准备、启动和重试语义。核对实现、文档链接及增量差异 |
| IRENE-303 · HW-Design | 301 完成后，用包含该任务的版本和合成输入试用真实客户端 | 记录任务载入、工具调用、澄清、提案与手填对照，单列夹具代演。试验包结果不证明候选包已收录，单客户端试用不替代[最终验收](../architecture/frontend-and-agent-plugin-v1-spec.md#114-双轨鉴权mcp-与-ag-ui) |

出包前复用同版证据，只补构建、安装启动和受影响的操作检查。每次交付注明版本、包与校验值、最短用法、环境要求及未测项，逐流程区分可浏览、可配置、可执行和已实跑。HW-Review 作为非作者独立复验整包差异，Peri 协助复现。

**正式验收沿用原依赖。** 具备获准站点和资源后，Tibo 与各 Pack 负责人用交付包从实际入口依次签收 [S2 Bulk RNA-seq → S3 Hi-TrAC → S4 ENCODE](../architecture/workflow-pack-and-hook-v1-spec.md#g2-发布验收表)。合成测试、只读演示和预览仅证明各自覆盖的操作。以下证据不阻塞开发和候选包交付。

- **IRENE-206 · Tibo 主持单包实跑。** 生产与官方测试配置各按 Docker、Apptainer 分列。一次独立冷跑，另一次中断并排空后在原 Run 恢复。对照两次运行，核实复用来源、样本、产物及 QC。接收者在另一台机器以空 HOME 断网[独立复验完整一代](offline-handoff.md)，按独立记录核对 Run、Attempt、Generation 和清单摘要，缺件或错代须失败。同机容器结果单列。
- **IRENE-207 · 站点与资源组。** 扩大生产部署前须有 206 的真实恢复和离线复验证据。[第二个 Pack 加入或换版](../architecture/workflow-library-and-configuration-spec.md#32-多工作流站点irene-207)后，原流程参数、资源权限、旧稿、恢复位置及历史下载保持隔离。
- **IRENE-208 · 配置与 Agent 组。** 正式验收同样依赖 206。可先做单包对照，第二个 Pack 和资源就绪后复验切换与绑定。用相同输入、版本和权限比较手填和实际外部代理的有效配置与样本表，核对歧义、冲突和手动回退。工具夹具和归档收录另记。

**发布另行授权。** 保留 G2、G3 的正式签收要求。开发交付不授权推送、合并、部署、旧版退役、更名或公开发布。老旧 HPC 专项、独立官网和文档站延至 v1.0 之后。独立 TUI、在线市场、动态图形或代码插件、ACP 桥和大表引擎均后置。保留随包指南、现代 Linux 双后端与离线交付，旧 Linux 通用兼容性仍按 G3 验证。

## Go 重构记录与验收依据

以下按版本记录已验证的范围。G0 的 `Accepted` 指架构契约获批。开发只在 `refactor/go-core` 推进，保留 `main` 和冻结分支 `refactor/public-core`（`560565346103b3e5702e54c7b612080955e08a85`）。旧实现用于排查具体问题或核对明确的等价声明。

### 2026-12-16 · G2 新建运行

**Web 审核与准备（IRENE-294）。** 在本地候选 `8f138c68` 上回放 `eb6c08ff`，用 `c542cce2` 修复创建回执丢失后重试被拒时的重复建单。[普通新草稿](../architecture/frontend-and-agent-plugin-v1-spec.md#web-新建运行)从审核到启动由三次主操作减为两次。**Prepare run** 完成检查、建记录和预检，**Start run** 单独启动。保留只检查、原请求重试和独立恢复入口。原下载未含此增量，真实运行与恢复仍在 IRENE-206 验收。

### 2026-12-16 · G2 新站点准备

**Bulk 草稿预填（IRENE-293）。** 在本地候选 `e639d92f` 的安装摘要和参考清单工具上接入[新站点草稿](../architecture/workflow-library-and-configuration-spec.md#3-管理员准备成员复用)（本地增量 `6083647d`）。合成例的四处跨文件转抄降为零。站点权限、运行环境和版本核准仍由管理员负责。`8f138c68` 已收录预填。`d1f8c903` 纳入了首启返修 `17801b1d`，父单在合成站点核对五种缺锁情况，控制目录均为空。

**驱动暂存（IRENE-296、305）。** 候选 `d1f8c903` 以 `26b3d996` 接入 `1fe8c86b` 的变更。预检不复制文件，明确启动后按本次尝试只读暂存。305 在该包用本机 Snakemake 9.17.1 和文本替身核对所选文件、QC 与下载。20 为替身固定输出，同名旧件仍为 99。未验真实科学流程、容器、恢复或异机接收。ENCODE 站点仍限[副本制备和配置预览](../../packs/encode-chipseq/site/SITE.md)。

### 2026-12-15 · G2 接入与方法复核

**IRENE-284 已签收 Linux x86-64 单机预览 `a980d187`。** 预览与用户站点入口分开，执行范围由站点核准的配置决定。

IRENE-248 的两笔契约修订已通过复核并纳入本地集成（`273d0150`、`a16dff4c`）。从用户任务和当前算法的输入、有效参数、可核验产物设计界面、命令和 Pack。核实原生入口、版本、样本归属、分析含义和 QC 单位。合用的规则和工具可复用，无须沿用旧字段、目录或内部步骤。新包运行不依赖旧封装。历史记录和产物原样保留。支持续跑的任务按原锁恢复，缺版时明确提示。

**Bulk 接入已安装的 nf-core/rnaseq 3.26.0。** IRENE-244 已核对入口、配置加载和传参。[逐样本合成复验](../../packs/bulk-rnaseq/README.md#逐样本交付契约)已覆盖转录本表、基因表及共享映射。IRENE-255、265 和 262 已核对[五张基因矩阵和三张转录本矩阵的列归属及缺失判定](../../packs/bulk-rnaseq/README.md#查看汇总矩阵的样本归属)。`1.0.0-alpha.4` 用新锁重采 31 件合成文件，沿用原生 `tx` 表头。旧版 28 件回执只适用于原锁。逐行基因映射和两张缩放表的缩放值尚未独立核验。IRENE-206 的真实部署、恢复、跨机交接与结果核验仍待验收，保持 `ready=false`。

**Bulk 站点准备。** IRENE-271 在本机合成测试中核对首启与恢复的只读文件。每个运行需留一份所选输入和参考的缓存空间。IRENE-206 用整数示例验证 Java 21 上的离线任务缓存，无法补齐旧运行缺失的缓存。演示不带站点运行环境。

**Hi-TrAC 和 ENCODE 在演示中仍为只读，离线合成结果回放已通过。** IRENE-272 与 273 在隔离合成用例中展示原表 15 项并保留长小数。仅两项计数经独立核对，其余 13 列、真实来源及 loop 分析未签收。IRENE-268 与 274 只验证本机合成 `mito_fraction` 原件与完成后替换拒收。IRENE-276 的 MultiQC 首屏按样本展示现有汇总，未开放真实运行。

**IRENE-247 已完成自研 ENCODE 的独立方法复核。** IRENE-250 的 FRiP 汇总归属与数值修复、IRENE-252 的报告展示与结果解释已分别通过合成表验收。SEACR 1.3 两种模式的峰、衍生共识和支持统计仍暂缓签收。S4 真实运行尚未验收。

### 2026-12-15 · G2 本地站点与离线提案

[站点操作指南](local-workflow-site.md)补充两个入口。IRENE-233 让管理员为站点指定用户目录中的 Apptainer，按同一配置检查和启动。IRENE-234 允许用户从文件读入外部提案，沿用粘贴时的本地预览与人工采纳。用合成整数计数复验恢复和离线交接，用窄屏浏览器核对未确认前无写入。真实站点验收仍跟踪 IRENE-206。

### 2026-12-14 · G2 本地验证记录

S1 组合 `f832c14d`、S2a–S2f `08e3dfc5` 和双工作流 `de757ea0` 均为本地记录。IRENE-202 保留参数分组、显式选择和导入预览。IRENE-204 按所选结果代下载，选集 ZIP 与完整 Bundle 分开。视觉确认仍归 IRENE-151。IRENE-205 减少计划回放的重复读取，保留执行时的来源核验。

IRENE-207 用合成包验证只读目录刷新、原锁分派与恢复、缺版隔离、创建回执重放、历史下载及兼容参考与镜像复用。[本地目录管理](local-workflow-site.md)支持只读导入、缺件提示、指定参考核对和停用。IRENE-208 已覆盖换版确认、换表差异和可选的 MCP 提示。手填和提案首次保存均绑定所选参考修订。

**论文证据随交付采集。** 同一版本、输入、硬件与后端下，分别记录手动与 Agent 首次正确交付的耗时和人工修订次数、冷启动与复用时的读取量、控制面峰值内存、失败恢复重算量及结果一致性。统计新接入样本中零 Hook、部分 Hook、需新驱动的数量和接入工时，报告分母与失败案例。合成样例和真实工作流分列。

### G0 契约与合入台账

| 切片 | 交付与正式契约 | 合入证据 |
| --- | --- | --- |
| G0-S1 / IRENE-134 | 本 Roadmap、[架构总览](../architecture/platform-overview.md)、根工程纪律，以及 S2/S3 跨文档纠偏 | [PR #292](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/292)，merge `24e12754` |
| G0-S2 / IRENE-131 | [Go 存储与运行生命周期 v1](../architecture/go-core-storage-lifecycle-v1-spec.md)：三平面、12 表、完整 11 包 DAG、四卷安全、删除与保留策略 | [PR #290](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/290)，merge `87291feb6363674c8c1639c49e554e1460de93f9` |
| G0-S3 / IRENE-132 | [Workflow Pack、科学交接与 Hook v1](../architecture/workflow-pack-and-hook-v1-spec.md)：声明式 Pack、五类核心科学不变量、四动词、双容器后端与轨道 | [PR #289](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/289)，merge `bf03bb81a616ca02c1bca6c24f0d88563d0b14ef` |
| G0-S4 / IRENE-133 | [前端与开放 Agent 插件 v1](../architecture/frontend-and-agent-plugin-v1-spec.md) 及 [视觉与交互蓝图](frontend-visual-direction.md)：五页工作台、36 paths / 41 operations、三通道适配 | [PR #291](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/291)，merge `52f3666ccc6c7e540708c4365509cb39a74de8db` |

G0 完成判据是四份架构契约与共享 Roadmap 相互一致，11 个 `internal/` 包和 `cmd/helixweave` 的依赖允许矩阵可机械执行，并经独立复审、CI 和维护者 `Accepted`。草案合入不自动等于科学结果已验收。

G0 当时估算各包合计 **14,425 行**，采用 **15,000 行**的全局目标。这些数字仅留作历史记录。当前按[手写 Go 规模与评审](../architecture/workflow-pack-and-hook-v1-spec.md#手写-go-规模与评审)跟踪逐包变化，复核重复逻辑、职责归属与依赖关系。

### Pre-G1：先换 CI，再一次性清创

IRENE-135 的 3:0 裁决已获维护者批准，执行拆为严格串联的 IRENE-136（Pre-G1-A）与 IRENE-137（Pre-G1-B），均在 `refactor/go-core` 上交付：

1. **Pre-G1-A / IRENE-136：Go-Era CI。** 先落地目标 3–5 分钟的 `go-ci.yml` 与稳定汇总检查 `go-core-gate`，覆盖文档、契约、前端、静态 Go 构建、独立竞态检查、lint、LOC、DAG、Pack 故障注入和浏览器门禁；确认真实可绿、违规可拦后，再退役合计 64 KB 的 `ci.yml`、`lint.yml`、`lock-check.yml` 及写死旧 Job 名的测试。重型 ENOSPC、断电和集群压测进入夜间任务。未来脚本名只作为规划记录，不在本阶段创建。
2. **Pre-G1-B / IRENE-137：工作区清创。** 用一笔可审计 PR 直接删除约 341 份旧文档、11 个旧 Agent Skills、395 个旧脚本、`deployment/` 以及已废弃的 LIMS/Catalog/Peri 控制面代码与测试，不另建历史归档目录。在 `docs/` 下新建 `README.md`，索引活跃 Go 契约、科学真值和不可变 Python 快照 `560565346103b3e5702e54c7b612080955e08a85`。
3. **科学红线。** ENCODE ChIP-seq/CUT&Tag、Hi-TrAC、Bulk RNA-seq 三条科学管线及其传递依赖原样保留到 G2；每个 Pack 只有在科学等价验收通过后才能退役对应旧实现。清创前后都必须证明导入闭包、科学夹具和真实入口未断。

### G1：最小垂直 PoC 验收范围

- 交付 `CGO_ENABLED=0` 的 Go 单二进制、内嵌五页精简 SPA、SQLite WAL 控制面、Local 执行驱动和一个可端到端运行的 Workflow Pack；CLI、浏览器与 MCP 共用同一鉴权业务入口。
- 打通草稿校验 → Run/Attempt → 受控执行 → 提取/QC → Generation 发布 → Bundle verify/handoff，落实取消、同 Run `-resume`、两级清场、work TTL、代级 pin 和三级删除的最小闭环。
- 在现代 Linux 上完成发布五节点崩溃/掉电、并发 resume/cancel/双 GC、96 样本、恶意 Agent Patch、双轨鉴权和体积/许可门禁；实测手写 LOC 与 DAG，未执行项记 `unverified`。
- 容器验收先覆盖 Docker 本地/工作站主路径与现代本地 Apptainer。真实科学数据只用于声明过的 PoC 锚点，不把配置解析或单元测试写成科学等价。

### G2：科学验收、正式入口与生态交接

- 算法和分析含义不变时，按当前契约做最小验证。交付无需并跑新旧版本，也不要求结果与旧版相等。方法或有效默认值改变时，按 [Pack 规范 §7](../architecture/workflow-pack-and-hook-v1-spec.md#迁移对照与方法更正)独立验证受影响项。旧实现按原要求保留，切换与退役仍须经双后端实测、独立签收并另获授权。
- 复验完整 36 paths / 41 operations 工作台契约、四动词 Hook conformance、三通道 Agent、安全 Range/轨道、现代 Linux 上的 Docker 与 Apptainer 两种配置及本阶段全部故障用例。
- 固化通用 `BundleHandoff`，让下游、Viewer 与 Archive 插件只读标准交接文档；`omics-intake` 与 `rnaseq-downstream` 都在仓外各自修订后接入，不在 Go 核恢复历史私有特判。

### G3：`v1.0.0` 发布验收

- 在公开数据上按当前契约核验真实运行与科学结果，复验离线安装、恢复、删除/归档与公开导出审计。发布 Go 静态二进制和 `v1.0.0`、仓库更名 `helixweave` 另行确认。
- 发布前仍须在旧版 Linux（内核 <5.6）真机验证逐级 `openat` 回退。此项通用兼容性验证独立于 HPC。v1.0 对两种预留的 Slurm/PBS 模式验收只读兼容和启动拒绝。今后启用真实调度驱动时，在对应站点验收提交与排空。
- 离线安装包附快速上手、合成示例、环境要求、使用限制和必要的操作说明。根 README 指明可试用的入口、预期结果和实际站点要求。独立接收者按说明完成安装、运行、恢复与交接，保留软件测量方法、限制和复现脚本。

### 现代 Linux 优先策略

G1/G2 的目标环境是现代 Linux（内核 **≥5.6**），优先使用原生 `openat2` 与 `cgroup v2`。保留 Docker、离线 Apptainer 和普通用户的本地运行路径。各环境均须遵守 FD 绑定、排空证明和离线准入要求。未实测的环境标为 `unverified`，不列为支持。

### 三层数据归档划界：统一集装箱，不统一货物

1. **单次运行封存（核心内置）。** 每个 Generation 保存零绝对路径的科学 Bundle、全文件 SHA-256 manifest、QC、谱系和有界轨道，可直接复制到冷盘并离线 verify；大型原始输入与参考以不可变逻辑引用和摘要记录。
2. **多数据类型封箱推冷盘（独立 Archive 插件）。** 外壳统一为 manifest、通用 bundle 面单与原样 data 载荷；单细胞、Hi-C、空间组、成像或外部交付都不迫使核心新增表和二进制解析器。
3. **跨课题长期检索（独立目录应用，永久在核心外）。** 只读消费前两层 bundle 建索引，不与上游 Intake 或主控制库共享写模型；跨年份、跨硬盘检索不是 Go 核职责。

### 可控删除、按角色瘦身与保留策略

**保留策略。** 维护者于 2026-12-11 批准方案 A。只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。活跃代存续期间不原地改写，读者不跨代读取。所有删除复用执行排空、单 Run 发布锁与代级 reader/session pin，具体状态机见 [S2 删除契约](../architecture/go-core-storage-lifecycle-v1-spec.md#三级可控删除与保留策略)。

| 级别 | 行为与可见结果 |
| --- | --- |
| 1 · work Purge | 手动或 TTL/配额清理执行缓存；成功封存或放弃续跑后回收临时空间，不影响已发布 Generation |
| 2 · Artifact Pruning | 按角色删除 BAM 等重型产物，保留轻量 counts/peaks/BigWig/QC/谱系；原 manifest 不改写，索引显式记 `pruned`，后续请求返回 `410 GONE / ARTIFACT_PRUNED` |
| 3 · Run / Generation Delete | 无活动 Attempt、已证实排空且无活跃 pin 后，先审计并标 `deleting`、阻断新访问，再移出目录彻底回收；保留安全墓碑，不静默跳到其他代 |

`retention_policy` 三级为：`ephemeral`（测试/试跑，可按显式 TTL 自动清理）、`standard`（常规运行，可授权瘦身或删除）、`pinned`（论文/重要成果，须显式解除保留锁才可瘦身或删除）。pin 不阻止无科学结果影响的终态 work 缓存清理。

### 永久 Anti-Scope（6 条）

1. 永不内置下游差异分析、科学绘图引擎或托管 Notebook。
2. 永不在 Go 核硬编码单一模型供应商 SDK、托管模型密钥/计费账本或私有 Agent 会话表。
3. 永不把跨项目 LIMS、冻存盒/试剂库存或跨课题目录表放进主内核。
4. 永不做可视化拖拽 DAG 编辑器。
5. 永不自研分布式调度器或多云基础设施编排；只经窄驱动对接既有 Slurm/PBS。
6. 永不在运行时自动联网拉取管线/镜像，也永不向普通用户暴露自由配置、执行器或额外参数透传逃生口。

## 历史快照：2026-12 M1 公共核心解耦、插件化与旧发布计划

以下 M1 内容保留为 Python 阶段历史记录，不再描述当前 Go 主线排期。其中旧 `v1.0.0` 导出计划由上述 G3 取代；准确 PR、SHA 和当时验收证据不倒写。

M1 在独立集成分支 `refactor/public-core`（基线 `0c4d817b`，不直接改动 `main`）推进 HelixWeave 的公共核心解耦、外部插件化与纯 MIT 开源发布准备。

### 核心目标

- **保留高壁垒本地可信执行底座**：保持 `vsnap_*` 两阶段校验快照、FD 级 `O_NOFOLLOW` 文件绑定、SQLite CAS 生命周期与单 worker 认领、`PR_SET_CHILD_SUBREAPER` 进程树清理，以及 `QC -> source_artifact_id -> result_generations` 代际溯源契约。
- **0 Core 改动外部插件化**：内部保留 `src/encode_pipeline/` 既有包路径不动，Stage 2 计划新增顶层稳定公开门面 `helixweave.sdk` 与 `helixweave.testing`；Adapter 仅通过 `helixweave.sdk` 接入，并以 `importlib.metadata.entry_points(group="helixweave.adapters")` + 轻量包名 allowlist 完成发现与准入。
- **极简哈希与轻量四层身份**：退役跨层源码树 SHA-256 自锁、宿主工具/二进制字节锁、Alembic 迁移字节清单锁与 allowlist wheel 哈希；核心仅保留 `ValidatedInputSnapshot` 规范输入摘要，其余记录版本、Git commit 或容器原生 digest，同时保持旧 SQLite 历史记录只读兼容。
- **纯 MIT 公开核心与 `v1.0.0` 独立仓库导出**：剥离前端非商用依赖 `wuepgg` 与入库大体积静态产物，移除实验室私有脚本、历史开发日志与专用运维部署包，在独立候选公开仓完成门禁与双路径公开数据等价验证后放行 `v1.0.0`。

### Stage 0–Stage 4 阶段路线

| 阶段 | 核心交付 | 完成判据 |
| --- | --- | --- |
| **Stage 0** | 更新 `AGENTS.md`、本 Roadmap、`adapter-conformance.md` 与 `platform-overview.md`，新建两份 M1 核心 Spec（纯文档定契约 PR，base=`refactor/public-core`） | 6 份 Markdown 实证核对源码路径与符号无误，相对链接全部有效，经技术复审与维护者确认 `Accepted` 后放行 Stage 1 |
| **Stage 1** | 退役源码/迁移/宿主字节自锁；拔除 `services/defaults.py`、`results_visibility_fixture.py` 对 `docs/` 与 `test/profiles/` 的活依赖并放宽 `cli/local_platform.py` 版本硬锁；升级 `containers/Dockerfile.runner` 改读现仓 20 份 Linux Conda `*.lock` 并使 Bulk 资源限额可配置 | 既有确定性单测与旧库升级回归通过；不再触发跨文件源码树/迁移清单/宿主二进制自锁误报 |
| **Stage 2** | 落地 Stage 2 计划包 `helixweave`、`helixweave.sdk`、`helixweave.testing`、四层轻量身份、`entry_points` + 包名 allowlist、拆解 Core 硬编码（`defaults.py` / `registry.py` / `authoring.py` / `browser/catalog.py`）+ 仓外独立小插件端到端验证 | 在全新隔离 `venv` 安装 Core + 仓外独立插件 wheel：0 Core 改动、0 前端改动，完成真实微缩 FASTQ 校验 → 快照 → 执行 → QC 发布并通过 `AdapterConformanceSuite`；未授权插件/重复 ID/漂移快照均 fail-closed 拒绝 |
| **Stage 3** | 脚本化薄 CLI（`helixweave validate --workflow ... --json`、`helixweave run --snapshot ... --wait --json`）；前端剥离 `wuepgg@62.0.2`、28 MB 静态产物与硬编码中文，保留中立后端轨道接口并预留 `HELIXWEAVE_VIEWER_URL`；Peri 路由/装配/UI 默认开关隐藏 + `docker-compose.yml` 10 分钟体验包 | 薄 CLI 严格复用快照契约且测试通过；前端构建无非商用依赖、静态大产物已清理、无硬编码中文；Peri 默认关闭且旧 SQLite 库无缝升级；`docker-compose` 在干净环境可执行完整端到端流程 |
| **Stage 4** | ChIP-seq（`ENCSR000DRZ` + control `ENCSR000DRV`）与 Bulk RNA-seq（`nf-core/rnaseq 3.26.0` `test` + `GSE52778` 子集 `SRR1039508`/`SRR1039509`）双路径原生 CLI 等价对照；导出纯 MIT 公开仓 `helixweave` 并完成 `v1.0.0` 门禁复验 | 双路径对照脚本按预注册容差通过断言（peak Jaccard/overlap、FRiP、mapped reads、逐基因计数、MultiQC）并产出规范化内容摘要；新导出仓库不含 `scripts/peri_a0*`、`docs/development/`、`deployment/` 与 28 MB 静态产物，SBOM 确认零非商用组件，独立重跑 Gate、仓外 CLI 启动与前端资源加载及 10 分钟冷启动基准全部通过 |

### M1 Stage 0–3 合入台账（2026-12-09）

以下均为 `refactor/public-core` 的历史合入记录；`main` 保持基线 `0c4d817b6aa59e9054da3600c8a8d2ccee900548` 未动。M1-S3C 为当前切片，只有在实际合入后才补写其 merge SHA。

| 切片 | PR | Reviewed head | 准确 merge SHA |
| --- | --- | --- | --- |
| M1-S0 | [#278](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/278) | `cfb5d0b6e1f2fe0b756458fe6a483f0e6820f25e` | `224e463a29fc3a16494d0870887fffc228f94e93` |
| M1-S1A | [#279](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/279) | `b8daa89f` | `89400d6670154446e62f3607f99c38cb0b9fe00f` |
| M1-S1B | [#280](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/280) | `26ca2ed2` | `a7b680ece8ba6d54fe669fa44b2d55135b8371be` |
| M1-S1C | [#281](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/281) | `9abe2b51` | `25b051e85769ceeaf5e9da9464e22a1a9dd6a63a` |
| M1-S2A | [#282](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/282) | `e82f2fba` | `f2812f7909bbef5c3812cf5315fa9efa8cbe97b8` |
| M1-S2B | [#283](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/283) | `e4af16979c8704675aeead7c1eb41e72cf6d320b` | `c0d2b3a26848871c53396dd36fa4ba1e9ee5ad0e` |
| M1-S3A | [#284](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/284) | `7a546a969ac18a42f06215d45768899ebb2dfb27` | `2668c1691bedfdba5ca80e5a59ba29c5b42aa8cd` |
| M1-S3B | [#285](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/285) | `7f63e7647efed4d3cebb369286c6c276c8fa4325` | `28a73fe6c9f6d916c5c827988834737dab5142f4` |

### M1 范围边界（Out-of-Scope）

- **队列机制**：保留 Redis + RQ（通过 `docker-compose.yml` 封装），一期不重写本地队列。
- **基因组浏览器**：先剥离前端内嵌 `wuepgg@62.0.2` 与非商用提示，保留后端 `browser_tracks.py` 与 `browser_derivatives.py` 中立轨道数据服务及前端可选 `HELIXWEAVE_VIEWER_URL` 扩展槽，供实验室独立 sidecar 挂载 WashU。
- **Peri 与历史迁移链**：Peri / Agent 路由与入口默认通过配置开关隐藏，不动既有 SQLite 历史表与 Alembic 迁移链；MCP 协议与 Agent 写操作留待 M2。
- **Bulk RNA-seq 内部实现**：不重写 `adapters/bulk_rnaseq/` 约 1.1 万行科学业务，以仓外独立小插件证明 0 Core 改动扩展能力。
- **公开数据等价验证范围**：M1 聚焦 ChIP-seq（Snakemake）与 Bulk RNA-seq（Nextflow）双引擎原生 CLI 等价验证。
- **后续演进（M1.5 → M2）**：M1 完成后将按 M1.5（运行时声明式字段/上游 Schema 投影与薄脚手架，先 Bulk 133→16 只读等价再收敛 Hi-TrAC 逃生口）→ M2（真实外部需求驱动的短命无状态跨进程桥）顺序推进（详见 [Adapter SDK v1 规范](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/adapter-sdk-v1-spec.md#13-非目标与后续演进m15--m2)）。

### 核心规范索引

- [Adapter SDK v1 规范](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/adapter-sdk-v1-spec.md)（`Accepted`）：包结构、3 条导入边界铁律、最小必选接口与能力分组、`entry_points` 准入、四层轻量身份模型与硬验收用例。
- [M1 公开核心解耦与 v1.0 发布规范](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/public-release-m1-spec.md)（`Accepted`）：薄 CLI、MIT 合规与 Viewer 解耦、Peri 默认开关与 Docker Compose、双路径公开数据等价验证与 `v1.0.0` 导出门禁。

## 2026-11-25 实验网页取回历史轨道

首轮试用包含「实验记录 → 结果第一版 → 在 WashU 查看」。用两份同名、同大小且信号不同的轨道验收，第二版存在时须能从网页重开第一版。操作员在终端处理长期盘上的文件。[历史版本设计与验收](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/experiment-archive-track-history.md)

## 2026-11-19 当前进度

以下按主干 `6e29d2d` 核对。合入状态和部署到具体机器的状态分别记录。

| 方向 | 主干交付 | 下一次验收 |
| --- | --- | --- |
| WashU | 独立同源页面内可以选择、加载和移除当前运行的轨道。[#222](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/222)、[#237](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/237)。早期草案 [#227](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/227) 的验收用例已纳入实现契约。 | 与目录网页合成同一份前端包后，从实验入口打开实际选中的轨道。 |
| Peri 与 adapter | 运行时会话已分离，离线建议传输和 Hi-TrAC mapq 的 adapter 审阅已合入。[#223](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/223)、[#232](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/232)、[#234](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/234) | 已保存草稿的实验校验入口待真实用户试用。[#242](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/242)。供应商外发及 Agent 写操作先审设计。 |
| 实验目录 | M0、目录基础、验证快照绑定及历史列表两种视图已合入。[#224](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/224)、[#225](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/225)、[#236](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/236)、[#241](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/241)。目录 CLI 可只读预览分类导入。[#230](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/230) | 目录网页、分类建议预览与采用、按结果反查分别验收。[#235](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/235)、[#229](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/229)、[#240](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/240)、[#243](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/243) |
| 存储与科学结果 | 外部结果登记读取契约、单份结果恢复演练、三种工作流的科学验收证据台账已合入。[#228](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/228)、[#233](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/233)、[#231](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/231) | 合成环境验证迁盘后旧链接读取、外部结果按版本下载及组合前端。[#238](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/238)、[#239](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/239)。实验室归档 SOP 见 [#244](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/244)。 |

**外部生信分析结果归档。** 实验室用其他流程或工具得到的结果也纳入长期归档。按课题、样本或细胞、实验整理；文件保存在长期存储目录，目录数据库记录来源、版本和存储位置。验收时，应能从实验找到指定版本并取回文件，无需为该数据类型实现查看器。Hi-C 矩阵、单细胞分析结果都是归档示例；[#248](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/248) 只记录可选的查看场景，有具体需求再单独立项。

**下一阶段设计。** Agent 创建与取消运行见 [#245](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/245)，本地试用到服务器发布的差距见 [#246](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/246)，Peri 首次获准外发见 [#247](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/247)。11_17 的试用单由 IRENE-34 准备，实际样本和同事的试用反馈是另一步。涉及供应商、预算、允许外发的字段和正式部署的选择留给项目负责人。

11 月 19 日列入设计的 Peri 创建和取消现已随 #254 交付。成员在草稿中预览、确认，并以返回的 run ID 读取状态。[Peri 工作台操作与验收](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/peri-run-actions.md)

架构解耦的后续范围见下文「P1b 后续维护」。各里程碑以其主干实现和验收证据分别收口。

## 快照：2026-11-17T08:13:19Z

2026-11-16T08:22:10Z 及更早快照保留在后文，不倒写。
本次查询 origin/main 为 `ff3f7d981592a844750dba502f980a356becc874`，
即 [#220](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/220)
的普通 merge。父提交是 roadmap 合入 `b21d941…` 与 #220 head `a299db9…`。
本文件将由新的文档 Draft 交付，不写回本提交 SHA。根工作区未提交的 roadmap 未搬入。

已合入且不再是当前阻塞：

- A1 在 `1b1db4…`。Gate 与 C4 的实际运行 SHA 仍以 08:22:10Z 入口为准，不改写成在后续 SHA 上新跑。
- Viewer 在 `2a6c22a…`，批准 head `04e5075…`。
- roadmap 文档在 `b21d941…`。
- #220 合入后的 push attempt 1 全部 success：
  [CI 44039567042](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/44039567042)、
  [Lint 44039567053](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/44039567053)、
  [Lock Check 44039567123](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/44039567123)。
  coverage job `133900520618` success，完整覆盖率门槛通过。
  四个条件执行 job 为 skipped，不是执行通过。没有派发新的 Bulk Gate。

下一轮分工。下面未列出的实现都还没开始。ACP 兼容不是自动获得工具、外发或运行资格。
新增目录整理的管理员规则不改变已有 A1 草稿采用权限。

| 会话 | 范围 | 状态 |
| --- | --- | --- |
| `HW-Agent-P1-Boundary` | 先做 P1a runtime 边界 | 尚未实施 |
| P1b | ENCODE authoring 投影与窄 repository 接口 | 后续单独收口，不并进 P1a |
| P2 | 真实外部模型 API。依赖稳定接点和明确 provider 配置 | 设计与实施尚未开始。不要求本地模型 |
| `HW-Viewer-V2-Isolation` | 独立构建、同源嵌入与全页 | 尚未实施 |
| Frontend | 配合 Viewer | 不新开重叠实现 |
| Science | 无新增任务 | 不启动新确认批次 |
| 数据目录 M0/M1、AI 整理、Agent 运行操作 | 各自契约和验收 | 仍待开始 |

非阻塞维护，不因此自动开新测试批次：#220 的全进程 FD 断言隔离建议，
以及 relay 第三连接断言补强。两者都不改生产行为，也不改写已有 C4 或 Gate 身份。

### P1b 后续维护：实验配置服务与工作流适配器解耦

`services/authoring.py` 直接调用 ENCODE 的 `project_encode_fields()` 和
`normalize_encode_workflow_sample_plans()`。在 P1b 中将字段投影和样本组织规则交给对应的
workflow adapter，由公共服务通过适配器接口调用。草稿保存、版本检查和提交仍由公共服务负责。

验收时，已有 ENCODE 草稿应能正常回读、校验和提交。选取另一个工作流的真实配置需求
（例如 HiTrAC 的专属字段），验证改动能集中在该适配器及其测试中，公共服务无需增加工作流专用分支。

## 快照：2026-11-16T08:22:10Z

2026-11-15T12:18:06Z 及更早快照保留在后文，不倒写。
本次查询 main 为 `1b1db421ba3172bc39cf31ce0d03976511379fda`，
即 [#219](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/219)
的普通 merge。父提交是 `101983f…` 与批准 head `e112223…`。
两者文件树同为 `1f9ac53f6b34625fcbb6c09965427a3d6867e1ef`。
本文件在 Draft #213，仍未合并，不写回本提交 SHA。根工作区既有修改未动。

**受限配置建议与校验 A1 已交付并进入 main。**
C4、launcher 生命周期和最终 Bulk Gate 不再是当前阻塞。
它们的证据分别属于下面的准确 SHA，不能写成在 merge SHA 上重新跑过。

| 证据 | 实际运行身份 |
| --- | --- |
| Bulk Gate | `e112223…`，[CI 43792685991](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43792685991) attempt 2 success。job `133061548271` 通过 4 项执行测试和 5 项产品浏览器测试。Artifact `14195706467` 的 ZIP SHA256 为 `54ffa1c4aa24454ffc0dc63e8d6a0728004345c977c2633b0e05b5985adb88a6` |
| C4 | `82d091278a5cf46f5c33b40f4cbb26d3d12fe2a8`。Vite 页面、真实平台、固定 Peri、模型 API stub，5 passed |
| 合入后 push | [CI 43816767856](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43816767856)、[Lint 43816767900](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43816767900)、[Lock Check 43816767895](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43816767895) 均为 attempt 1 success，head 是 merge SHA |

相同文件树支持把 `e112223…` 的 Gate 和 `82d0912…` 的 C4 复用到这次 merge。
push CI 的 real-execution、platform-real-execution、container-smoke、
bulk-rnaseq-real-execution 为 skipped，不是执行通过。
本次查询核对了 run、attempt、head 和 job 结论，没有重新下载 Gate artifact。

GitHub 已把 #212、#214、#218 标为 merged，其已审阅内容包含在这个 main 中。
#216 的内容此前已在 `101983f…`；本次查询它也被标为 merged，记录的 merge 提交仍是那个较早 SHA。
不需要再次合并。

当前进行中：

- #217 仍是 open Draft，head 仍为 `c4c4909…`。它独立推进，与新 main 的组合仍需核验。
- #213 本身仍是文档 Draft，未合并。

后续路线。设计尚未实施；ACP 兼容只是接入条件，不是自动通过接入。
现有 A1 草稿采用权限不因下面的目录或 AI 设计而改变。

| 后续 | 状态 |
| --- | --- |
| 真实模型 API | 设计与实施都还没开始。不要求本地模型 |
| Agent runtime 适配 | 设计要求：平台拥有授权、项目范围、草稿、确认、回执和生命周期；Peri 协议与版本留在适配层。尚未实施 |
| Agent 提交与取消运行 | 独立操作契约、确认和幂等仍是设计，尚未开始 |
| 数据目录 | 按课题、细胞类型、实验类型分类与查询仍是设计，尚未实施 |
| AI 整理 | 设计：成员查询和建议，管理员在网页或终端确认。不改变已有 A1 草稿采用权限 |
| managed execution、生产容量、科学确认 | 另列，不属于这次 A1 交付 |

非阻塞注记：`test_relay_refuses_a_third_connection_and_closes` 仍只证明某个 handler 启动。
可用两个 handler 屏障加第三连接结束和计数断言补强，不需要改生产 relay。
若以后另交测试提交，保留 `82d0912…` 的 C4 身份，不整批改写。

## 快照：2026-11-15T12:18:06Z

2026-11-15T07:21:49Z（#213 `23681d9…`）及更早快照保留在后文，不倒写。
本次查询 main 仍为 `101983f…`。#216 代码已在 main，PR 对象仍 open，不因此再次合并。
本文件在 Draft #213，仍未合并，不写回本提交 SHA。

集成 Draft [#219](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/219)
的已审阅 head 是 `6d570822620ccb873c26a1dabad1a8baebe5593b`。
当前不再把 `d2a0cc…` 加未提交接线、没有集成 Draft 当作现状。
短命创建线程已由常驻 launcher 修复。新的待返修是创建超时后晚到进程可能无人接管；
不能靠加长超时掩盖。

C4 本地记录有 5 passed，完整验收未完成：没有采用后再校验；丢响应测试实际阻止请求发送；
未执行 Reject；所谓过期保存实际是 revision 冲突。原先 2 passed、1 failed、2 skipped 仍是更早历史证据。
pull_request [CI 43693526422](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43693526422)
attempt 1 success。同一 head 的 workflow_dispatch
[43693536449](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/actions/runs/43693536449)
attempt 1 failure：Bulk 在 runner 执行前被分支保护拒绝，coverage 为 85.37%，低于 87.28%。
不能写成只剩环境准入。

#217 `c4c4909…` 的取消恢复增量已通过独立定点复审。`db3d8a5…` 的 P2 不再列为未修复。
该准确提交的生产浏览器证据仍待收口。#214 `a566943…` 与 #218 `ca40bce…` 已纳入 #219。
Frontend 待命，Science 没有新增任务。169 项真实执行证据仍属于 `0fef7a2…`。
C4、整个 A1、最终组合 Gate、真实 provider 和 Agent 运行操作仍分别记账。

`23681d9…` 的 CI 里 PID 123 的 SIGKILL 是测试 mock 记录的 `os.kill` 调用，
不是已证明向宿主 PID 123 实际发信号。

| 工作线 | 下一步 |
| --- | --- |
| #219 | 返修创建超时后的进程归属，并补齐尚未执行的 C4 场景。覆盖率按未覆盖行为补齐，不降低门槛 |
| Viewer | 收口 `c4c4909…` 的生产浏览器证据。不把取消恢复复审写成 Viewer 全部通过 |
| 前端 / 科学 | Frontend 待命。Science 无新增任务，不重跑 `0fef7a2…` 的 169 项 |

## 快照：2026-11-15T07:21:49Z

2026-11-14T19:18:06Z 及更早快照保留在后文和集成清单，不把后来的结果写进那些段落。
本次查询 main 仍为 `101983f…`。#216 代码已在 main，PR 对象仍 open，不因此再次合并。
本文件已在 Draft #213，仍未合并，也不写回本提交 SHA。

C4 已尝试，未完成。手工保存、刷新回读和真实 snapshot 成功。
native 在短命请求线程中创建，线程正常退出后触发 `bwrap --die-with-parent`，native 收到 SIGKILL。
这是创建线程生命周期缺陷，不是 OOM 或资源不足。原 JUnit 为 2 passed、1 failed、2 skipped。
集成 HEAD 是 `d2a0cc683aefd3a05fe507dce0fba60e79ecc320` 加未提交接线；交接时没有集成 Draft。
下一步只修 owner 线程生命周期，然后回到该 worktree 完成采用、拒绝、解释和重新登录回执。

#217 `db3d8a5…` 的生产外发 P1 已通过复审。新 P2：取消预检后再选择不能恢复，等待窄修复。
这不是 Viewer 全部通过。#214 `a566943…` 继续可消费，没有新的 C3 任务。
#212 `ff4bdd5…` 的文案与署名增量、#218 `ca40bce…` 的单行文档增量已通过复审，生产和测试代码未变。
169 项真实执行证据仍属于 `0fef7a2…`。
C4、整个 A1、最终组合 Gate、真实 provider 和 Agent 运行操作仍分别记账。
某个 session 的 goal complete 不表示这些全部完成。

| 工作线 | 下一步 |
| --- | --- |
| C4 | Backend 在现有集成 worktree 修复 native 创建线程生命周期，再完成被阻断的提案及后续步骤。不提高内存、不删除 `--die-with-parent` |
| Viewer | 只修取消预检后的失败状态残留，保留已通过的生产 CSP。不扩大成 V2 |
| 前端 / 科学 | #214 保持可消费。#218 不重跑科学层，不改写 `0fef7a2…` 的测试身份 |

## 快照：2026-11-14T19:18:06Z

本文件记录当前产品边界、优先级和交付顺序。准确 PR/SHA/CI 快照见
[集成清单](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/current-delivery-integration.md)，实施分工见
[session 计划](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/next-delivery-session-plan.md)，新设计见
[数据目录、Agent 与 Viewer 边界](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/catalog-agent-viewer-boundaries.md)。
本次只更新当前状态，没有修改产品、运行迁移、新的科学数据批次、Gate 或发布。

2026-11-14T17:40:08Z 的入口保留为集成清单中的同名快照，不在这里改写。
2026-11-14T19:18:06Z 查询，main 仍为
`101983f9480bb72306da69875e79dc6ad65bca5a`。#216 的代码已在该 merge 中，
PR 对象仍 open、未标记 merged；这个异常不表示需要再次合并。
本轮只采纳各 owner 交回的最终 head，不追逐其间的中间提交。
根工作区仍为 `ff303296…`，其既有未提交修改未动。
当前入口取代历史文档中“当前”“下一步”的指向；历史实验、失败、SHA 和裁决不追改。
本文件已在 Draft #213 中，该 PR 仍未合并。本次更新不把随后生成的提交 SHA 写回本文件。

## 产品边界与已确认决策

- 保留一个仓库、SQLite 和现有文件存储。SQLite 管身份、元数据和生命周期；
  BAM/bigWig/PET 等字节在文件存储中，Redis/RQ 只承担执行交接。
- 数据目录、科学 adapter、计算执行、Agent 接入和 Viewer 有明确接口及写入归属。
  查询和已有结果浏览不以计算 worker 或 Peri 在线为前提。
- 保留实验室成员共享项目模型，不在本轮引入项目 ACL、多租户或新数据库。
- AI 整理：成员可在选定项目内查询和生成建议；管理员可在网页或终端审阅、
  批量确认。两种入口共用 API、权限检查、版本比较和回执。Peri 不取得数据库管理权限。
  此规则只针对新增批量整理，不顺带改变已有手工编辑或 A1 草稿采用权限。
- Viewer 先用 WashU；在本仓库独立构建并嵌入平台是下一阶段目标，当前 #217
  仍与平台前端共享构建。无需另建 HelixViewer 仓库；IGV 等第二引擎等具体需求。
- 科学分析已决定收成单一路径，不保留 legacy 第二政策或旧键别名过渡期。
  auto 候选矩阵为 ChIP/ATAC/MNase exclude、CUT&Tag retain；Picard 只标记，
  分析 BAM 执行政策，MACS3 显式 `--keep-dup all`。`analysis_profile` 与 `remove_dup`
  会被拒绝，不能静默改义。narrow/broad 不改变 auto 选择；显式 exclude/retain 作用于整次运行。
  外部 `control_bam` 不被接受。科学政策修订号是 7，新运行使用新的 outdir，历史结果目录不重写。
  #216 `85ac7a2…` 已通过整体独立审阅，可作为 A1 的已审阅科学 schema 目标。
  main 上已有包含该 head 的 merge 提交，但查询时 PR 对象仍 open、未标记 merged。
  这不等于 C4、A1 完成，也不等于科学默认已获生物学确认。
  完整范围和不顺带改变的参数见[原决定](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/workflow-platform-agent-roadmap-history-through-20261112.md#科学分析单路径收口2026-11-12已决定待-cursor-实施)。

### Peri 运行操作（2026-11-30）

**主干已交付。** 成员在配置草稿连接 Peri，预览并确认从当前 snapshot 创建 run，
或预览并确认取消同工作流的指定 run。工作台用确认返回的 run ID 读状态，停止
请求以 GET 的终态为准。 [#254](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/254) ·
[Peri 工作台操作与验收](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/peri-run-actions.md)

**运行页。** Peri 创建后，在运行页触发预检，等到 `planned` 再明确启动。
通用 Agent 聊天使用只读工具，受管输入执行仍未开放。#254 的验收使用合成
Peri 和停止回执，具体部署上的原生 Peri 和实际队列停止仍需现场复验。
[确认、重试和执行边界](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/agent-run-operation-boundaries.md)

## 已交付与尚未验收

已进入 main 的基础包括项目/样本及不可变修订、受管输入和参考身份、运行/取消、
结果发布与下载；科学实现及 SCI-7 本批记录、skills、源码身份和两批测试精简；
#210 取消竞态修复、#211 固定边界内 A0 的归档、#215 浏览器依赖镜像修复。

SCI-7 本批记录已交付，结论仍为 no conclusion。JUND 三臂及登记比较已完成，
是跨靶点检查，不是 NR2F2 的生物学重复。组蛋白、ATAC、可选 CUT&Tag/MNase
confirmation 未执行；MNase 原登记 500-arm 指标未评估。本计划不启动新数据批次。

#214 `a566943…` 的保存返修已通过复审和普通 CI，可进入 C4 准备。这不是整个 A1 批准。
`399c3b3…` 上的返修要求留在该 SHA。
#218 `0fef7a2…` 的科学真实执行已通过：169 passed、零失败、零错误、零跳过。
workflow `43628729299` 的整次结论是 success；bulk job 为 skipped，不是执行通过。
`101983f…` 上原来的 dispatch 失败仍只属于那次 run。禁止再次合并 #216。
#212 现为 `a08aa62…`。相对 `e00130e…` 的窄增量是绑定已接受的 `5cc82caf…` 摘要，
该增量复审通过，普通 CI 也已 success。`e00130e…` 的边界复审不自动扩大到别的提交。
#217 `aa0ef9f…` 的 gzip 与空白返修已通过，但新增 P1：生产读取失败会尝试外部 CORS 代理。
这不是 Viewer 全部通过。Viewer 返修独立推进，不阻塞 A1 准备，也不能当作已验收 Viewer 纳入交付。
C4、整个 A1、真实 provider、Agent 运行操作和最终组合 Gate 仍分别记账，本轮都未执行。

原 binary `60144bbe…` 的缺失和历史 A0 验收记录保留，不改写成失败，也不转给新摘要。
`5cc82caf…` 已在固定受限范围内被接受为替代运行身份。该接受不是整个 A1、C4、
真实 provider 或生产容量结论，也没有恢复旧 binary 身份。

## 后续交付计划

每项记录范围、依赖、下一步、验收标准和关联 PR。细节以设计及 session 计划为准。

| 工作线／范围 | 依赖 | 下一步 | 验收标准 | 关联 PR |
| --- | --- | --- | --- | --- |
| A1：受限配置建议与校验 | #212 `a08aa62…`、#214 `a566943…`、#218 `0fef7a2…` 均已有本轮最终复审 | Backend 在独立 worktree 主导 C4 准备，Frontend 配合。不加入新分类系统 | C4 本身仍待执行：真实 HTTP、snapshot、回执和已接受的 `5cc82caf…` runtime。整个 A1 与最终 Gate 另计 | #212、#214、#218；集成 PR 待创建 |
| 科学单路径 | #218 `0fef7a2…` 的整次 workflow `43628729299` success；真实执行 169 passed | 保留该 head。非阻塞的 sample-sheet 文案可另改，不因此重跑科学层。禁止重复合并 #216 | 代码与测试身份不改写。不是生物学确认，也不是 Gate | #218 |
| WashU 首版 | `aa0ef9f…` 的 gzip/空白返修通过；生产 CORS 代理回退仍是 P1 | 在现有生产页面限制受保护轨道的外部代理，并用生产约束证明失败路径没有外部请求 | 正例仍可读；失败不发外部请求、不显示部分成功。不是 V2，也不是 Viewer 全部通过 | #217 |
| 数据目录 M1 | 本轮设计；A1 共享 API/迁移接点稳定 | 字段契约复核后开发课题/样本/实验分类与查询 | 手工管理先可用；组合筛选/分页准确；旧修订不改写；不夸大结果归属 | 独立 PR 待创建 |
| Viewer 隔离 V2 | WashU 首版通过；版本化轨道契约 | 同仓独立构建与样式/依赖隔离，保持同源认证 | 独立构建可嵌入；不直接查 SQL/调执行；worker/Peri 停止后仍可读已有结果 | 独立 PR 待创建 |
| Peri 收口 P1／真实模型 P2 | `5cc82caf…` 只在固定受限范围被接受；旧 binary 记录保留。业务适配层尚未实现 | C4 可使用该已接受摘要。真实 provider 和 Agent 运行操作仍不开始 | 更换 runtime 不改业务 API，但新实现单独验收。不新增通用 Agent 框架 | #212 后续独立 PR |
| AI 元数据整理 M2 | M1、P2、目录投影及工具资格 | 先读与建议，再接管理员批量采用；网页/终端共用契约 | 无 SQL 工具；有来源、差异、版本、期限和回执；撤权/冲突拒绝写入 | 独立 PR 待创建 |
| Agent 运行操作 | A1、真实 provider、业务确认设计 | 设计 create/preflight/start/cancel 与既有生命周期的映射 | 不另造任务 API；确认范围、重试、取消请求/确认及审计有明确契约 | 尚未开始 |
| 文档、skills、测试与 CI 运维 | 实际反馈及已确认缺陷 | 当前入口保持一份；按具体收益处理维护 | 历史不倒改；skip 不当通过；不为省测试弱化契约 | 本状态在 Draft #213，未合并；#194/#195 待审 |

## 顺序与并行规则

1. 现有五个 Cursor session 为 Backend、Frontend、Science、Viewer 和维护。
   维护继续在 Draft #213 更新当前入口，不另开文档 PR。加 Codex 主会话共六个。
   Codex 复审准确 head；CI 成功不会自动冻结接口或批准合并。
2. #216 的代码已经在 main，禁止再次合并。C4 准备使用 #212 `a08aa62…`、
   #214 `a566943…` 和 #218 `0fef7a2…`。Backend 主导独立 worktree，Frontend 配合。
   Viewer 的 CORS 返修独立推进。集成前检查 #212 与 #214 的祖先，避免重复补丁。
3. M1 现在可准备设计/fixture；共享后端契约稳定后再开始数据库与 API 写入。
   M1、V2、P1/P2 在写入目录互不重叠且各自依赖满足后可并行。
4. M2 等 M1/P2；运行操作另设目标。不给当前 A1 无限追加能力。
5. 每条 session 使用独立 worktree；迁移/OpenAPI/生成客户端有一个明确写入者。
   Codex 负责设计与独立审阅，Cursor 负责 coding、测试及交付。
   subagent 可做独立检查或不相交的实现；主 session 负责集成和最终核验。

## 后置工作与交付纪律

不把 PostgreSQL、对象存储、多机执行、长期 Peri fork、自由文本、第二 viewer、
新的 confirmation、科学默认冻结或发布作为本批隐含工作。
它们保留为后续决策，不因本设计自动授权计算、下载、合并或发布。
早期维护条目先按当前代码复核，不把历史待办直接重开为新目标。

测试从实际变更层开始，CI 绑定准确 head，并记录 PR 合成 checkout。
Gate 按最终执行闭包和身份影响裁决；相同闭包的复用要给出证据，不能将历史
Gate 写成新 SHA 的执行。禁止降门槛、加 skip 或无依据反复重跑。

当前入口已纳入 Draft #213，该 PR 仍未合并，也不并行维护第二份“当前”。
本次状态更新不关闭、不合并它，也不把本提交 SHA 写回文件。
根工作区已有的单路径决策已逐字保全。

## 历史入口

[整理前的完整 roadmap](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/workflow-platform-agent-roadmap-history-through-20261112.md)
与[旧集成记录](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/current-delivery-integration-history-through-20261112.md)保留原字节。
其中“当前”“未开始”“待授权”只描述原记录时点。本轮未重写 A0、科学或 Gate 证据。

以下锚点保留给已有文档链接；它们是历史入口，不是当前排期。

<a id="已确认的维护顺序与审核边界2026-09-22"></a>

- [2026-09-22 维护顺序原记录](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/workflow-platform-agent-roadmap-history-through-20261112.md#已确认的维护顺序与审核边界2026-09-22)

<a id="后续-hi-trac-预处理-adapter五个-pr"></a>

- [Hi-TrAC 五阶段原计划](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/development/workflow-platform-agent-roadmap-history-through-20261112.md#后续-hi-trac-预处理-adapter五个-pr)
