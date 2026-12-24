# HelixWeave Architecture Overview

**设计状态：`Accepted`。** 本文是 `refactor/go-core` 的 Go 时代架构入口；Python `refactor/public-core` 固定为科学对照基线 `560565346103b3e5702e54c7b612080955e08a85`，不再描述目标控制面。实施顺序与发布门禁见 [Roadmap](../development/workflow-platform-agent-roadmap.md)。 维护者于 2026-12-11 批准方案 A：只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。

<a id="encode-repositories"></a>

## 架构决策 · 平台与 ENCODE 原生工作流独立维护

**2026-12-23，采用，迁移中。** 从 v0.3.0 起平台沿用现仓发行历史，Go 模块名已使用 `helixweave`。平台保留现仓、已有版本、讨论和提交引用。原生工作流拟在 `encode-style-workflows` 延续相关历史。保留旧仓库地址的重定向，不重新占用旧名。两个项目各自发版，过渡期同仓只维护一份实现。

| 维护者 | 所有内容 | 与另一端的边界 |
| --- | --- | --- |
| HelixWeave | Go、Web、CLI、MCP、站点、发布构建、`packs/encode-chipseq` 及其交付测试 | 选用固定版本，约束允许公开的结果，核对文件、归属与读取权限 |
| ENCODE | 根 `workflow/`、原生配置与环境锁、原生命令、实际调用的脚本、样本规则、质控和清单 | 独立解释输入和声明输出，不导入平台服务。保持已发布格式可读 |
| Bulk Pack | 上游来源、许可、固定的契约资料和验证工具 | 留在平台一侧。按调用者归类，避免随 `src/encode_pipeline/` 整目录移走 |

沿用现有版本绑定和[站点入口](../../packs/encode-chipseq/site/SITE.md)，不增加子模块、常驻服务、强制 SDK 或用户确认。历史安装继续引用原有副本和锁。独立提交的版本与旧工作流版本分别记录，禁止把适配入口的摘要当成上游 Git 提交。见[跨仓验收](workflow-pack-and-hook-v1-spec.md#encode-checkouts)。

跨仓使用 ENCODE 已随原生包发布的 `artifact-inventory.yaml`。清单从包内取路径，站点制备时从指定检出静态读取同一份定义，仅绑定已选角色的相对路径。原生新增产物不会自动公开，公开名称仍由 Pack 约定。制备过程不导入、执行原生代码。

<a id="python-compatibility"></a>

## Python 共享代码边界

旧发布模块退出后，同时移除其专属的序列化和错误类型。已退役的 Compose 服务所用的独立前端镜像及 Nginx 配置一并撤下。发行包继续由 Go 程序提供内嵌前端，开发时仍可使用 Vite。工作流运行镜像的定义及锁保持独立。

Linux 打包只从平台的 [Bulk 静态资料](../../contracts/nfcore_rnaseq/) 读取源码清单、进程审计和结果契约。来源记录与运行身份供测试核对，原始模式、许可和镜像清单复用 Bulk Pack 已有文件。安装包只带生成的声明，不要求用户安装对照工具。

旧 Python 对照发行物保留冻结版本的资源。同仓测试比对固定版本的字节，平台构建和联测不回读 `src/encode_pipeline/`。原生工具继续核对 `pyproject.toml`、`encode_pipeline/__init__.py` 和当前检出目录。样本、清单、QC 与产物目录由原生工具共用，产物定义直接取自 `encode_pipeline.artifacts`。

P3 后，Linux 包由同一提交的 Go 命令和内嵌 Web 提供站点能力。工作流通过 Pack 声明，按需调用 Hook。演示启动器和计数脚本使用系统 Python，无需安装旧 SDK。HelixFolio 独立分发。旧 Python 启动器、Web、API、Worker、队列、Agent 和邮件发送链路已退役。旧库中的任务归属、队列标识、账户偏好及历史结果仍按原格式读取。

P4 已撤下 Bulk RNA-seq、Hi-TrAC、ENCODE 的 Python 入口注册、默认工厂和旧浏览器轨道处理。三套科学对照实现仍由原生对照或资格检查显式引用。整套退役仍按 [Pack 规范第 7 节](workflow-pack-and-hook-v1-spec.md) 分别核对双后端实测、适用的同版恢复和独立签收。Hi-TrAC 原版与修正版的锁和追溯证据分别保留。

P5 撤下 Python SDK、自检、FASTQ 示例和外部入口发现。新工作流使用 Pack 和按需 Hook。旧接口见[冻结基线](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/560565346103b3e5702e54c7b612080955e08a85)。私有值类型和显式实例注册表仍供科学对照及历史读取使用，构建坐标中的 `sdk_api_version` 原样保留。

旧 Python 宿主的 Omics Intake 0.2 检查服务和专属 ENCODE 映射已退役。历史输入格式需由数据提供方或仓外插件适配为 `IntakeDraftV1`，见[导入边界](omics-intake-bundle-consumption.md)。旧库读取不使用这个检查服务。

三个原生 Python 命令的默认安装只依赖 PyYAML。Bulk 对照和资源准备脚本使用的 Python `jsonschema` 随 `legacy` 安装。对照环境保留原锁，详见[环境说明](../environments.md#python-package-dependencies)。

旧草稿建议服务和模型桥已退役，保留字段投影、历史草稿标识及仓储授权检查。历史 SQLite 的仓储读取和结果下载仍需 SQLAlchemy、原迁移链与归属检查。下载还要核对结果代、修订和原件。Go 站点使用自己的存储与迁移，不接管旧库。

## 定位与系统边界

核对冻结 Python 基线中的样本身份、数据来源和历史迁移时，参见当期的[数据基础架构决策](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/architecture/data-foundation-decision.md)。

HelixWeave 是 **Local-First、Air-Gap-Ready 的上游可信生信批处理控制台**。它把经人工确认的样本和参数变成可追溯的科学 Generation，并通过开放文件与协议连接工作流、录入工具、Agent、查看器、归档和下游生态；它不是下游统计分析套件、跨课题 LIMS 或模型供应商控制台。

```text
reviewed IntakeDraft
  -> Workflow Pack validation / snapshot
  -> Run + Attempt control state
  -> site-locked container and executor
  -> generic scientific checks
  -> immutable Generation + manifest
  -> Bundle / Track / Archive / Downstream handoff
```

核心只拥有安全、身份、状态机、执行清场、可复现封存和通用科学不变量。组学或下游私有规则位于 Pack、Intake 或 Handoff 插件，不进入通用控制面。

## ADR-15 普通文件用途与参考授权

**2026-12-21 · 本地候选，IRENE-570。** 作者给普通文件标注用途时，复用原有选择快照、归属和逐件字节证明。[结果词典 1.11](workflow-pack-and-hook-v1-spec.md#s1g--交接与留存)让接收端明确选择读法。按原锁核对的 1.6 仍需表格校验器。站点独立管理参考，流程授权为空时允许管理员从[原安装入口补选](workflow-library-and-configuration-spec.md#34-从本地目录接入)，沿用确认和重启边界。

草稿和尝试详情在同一只读事务内核对身份、权限和已提交数据。MCP 每次续页重取当时的详情，缩页只重查分页内容。表单只在一次参数目录渲染中复用定义和引用索引。Pack 解码复用 Go JSON v2，保留精确数字检查与 JCS。标准库直接规范化会改写原文，并把溢出数值改成有限值。

## ADR-14 共用整批确认与按需读取

**2026-12-21 · 已接受，IRENE-561。** 站点持有完整的文件提案，浏览器、CLI、MCP 可按样本组读取，整批确认沿用既有标识和摘要。列表只读取当前用户有权查看的行数和时间，正文在编辑时加载。已保存样本沿用只读快照与原有库，不增加同步服务。详见[文件与历史样本](sample-source.md#大批量文件与已保存样本)。

Nextflow 使用 Docker 时，镜像身份查询暂时失败必须保留重试所需的容器和未完成状态，后续对账可以继续。确实不匹配时拒绝交付。执行与恢复沿用 `run.Service.Publish`，发布行为测试应覆盖此入口，夹具只准备测试数据。历史回执、并发发布仲裁、撤回与读者保护保持原契约。

用户查帮助先在本地完成，无需站点、网络或凭据。预览标明环境设置来自何处，继续区分待补参考、可运行与版本变更，保留机器可读预览语义和原有授权。普通流程不增加配置、核准或上游内部任务说明。

浏览器复用支持本地引用和严格 CSP 的 Draft 2020-12 解释器。工作台保留字段和错误呈现逻辑，独立草稿和 RJSF 使用同一适配器。具体取舍见[前端契约](frontend-and-agent-plugin-v1-spec.md)。

## ADR-13 按工作流声明交付

**2026-12-21 · 已接受，IRENE-551 / IRENE-552。** 保持 ADR-08 的三个独立判断和 ADR-10 的上游边界。保留单一 Go 服务、SQLite、同一身份下的 Web / CLI / MCP 操作、Run / Attempt / Generation 和原子发布。对已支持的引擎，普通新流程只声明实际输入、参数、输出和必要 QC。专有算法、命名和解释归上游或 Pack。优先使用已有文件交付、表格和 Hook 接口。禁止靠新增逐任务规则、全局宽松开关、并行状态机或为每个格式升级宿主词典完成接入。

此前按引擎私有事件判定文件、按测序读端命名所有文件，甚至让 Git 对象的压缩方式影响导入。这些限制与样本归属无关。改为在导入时取得可信源码身份，在本次排空后锁定实际交付，重试时核对已使用的来源。展示统计不参与结果成败。运行目录必须隔离，可信边界仍包括授权、路径、样本、镜像、原件与复用来源。不能凭退出码单独发布。保留旧记录的原语义与只读验证，禁止静默降级。

[验收契约](workflow-pack-and-hook-v1-spec.md#普通工作流的交付边界) 规定本轮替换顺序和反例。仅在获取等价外部证据后退役旧检查。尚未迁移的执行包、恢复路径和旧结果沿用既有规则。

## ADR-12 流程发现与离线目录索引

**Accepted · 2026-12-18 · IRENE-503。** CLI 流程发现（`pack search`）与目录刷新（`pack refresh`）分离，遵守运行时不自动联网与三平面边界：

- **发现不越权、不联网、不触发安装。** `pack search` 复用 `listWorkflows` 鉴权可见性与本地缓存索引，不拉取源码或镜像、不启动常驻服务、不写入站点或控制库；社区网络获取仅在显式 `pack refresh` 时发生，仅抓取公开目录元数据并携带真实 `HelixWeave` 应用标识，绝不外发查询词、站点配置或凭据。
- **阶段与参考独立。** 发现明确区分「候选源码」「已安装只读」「已启用」「就绪可运行」；Reference 由站点独立管理，搜索不依赖参考目录或站点启动配置。只有具备确定适配 Pack 与版本依据的条目才可提示安装，纯源码候选引向查看上游或现有 `pack scaffold` 等手工适配入口。

## ADR-11 本地工作流接入

**Accepted · 2026-12-17 · IRENE-463 / 465。** 管理员从一个本地目录开始。已有执行包走[配置变更预览](workflow-library-and-configuration-spec.md#34-从本地目录接入)，只有源码时先为作者生成可编辑草稿。复用首装的环境与资源选择、目录变更和现有授权。站点配置与 Pack 声明继续作为唯一依据，不增加安装状态表或后台服务。

只读登记是站点的选择，可由管理员确认后原子转为执行登记。只读核对稿是包本身的约束，仍需单独执行版。新配置保留旧任务的恢复身份和权限，执行器变更安排一次重启。允许上游内部实现保持黑盒，逐项兑现已声明的结果和必需 QC。运行、交付、恢复分别按 ADR-08 判定。

## ADR-10 上游内部步骤与交付归属

**2026-12-17，IRENE-463 二轮复议，IRENE-464 实施。** 允许 Standard Nextflow Pack 将上游内部实现视为黑盒。上游负责算法、调度和缓存命中，HelixWeave 负责传入已确认的参数、记录实际执行，并核对承诺交付的文件、成员和必需质控。用户无需为每个中间步骤解释镜像用途或预测标签。发现上游算法问题时记录受影响版本，交上游修正。

[新契约](workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)按所有交付进程划界。内部任务可以使用本版选定的已准入镜像，保留执行和复用证据，不参与样本归属和交付。一个交付进程额外提交样本 C 时，即使总数正确也不能当成内部计算。旧版据原锁验读。沿用 ADR-08 的单一执行路径和 ADR-09 的首次授权。

## ADR-09 本地实验室部署与首次授权

**2026-12-16，IRENE-458。** v1.0 服务于一家实验室自管的 Linux 工作站或内网服务器。管理员负责核对可信来源、版本及配置，同组成员按已有权限复用登记项。保留 Web、CLI、离线使用与两种容器后端。沿用现有监听和访问控制，不引入公网托管、跨机构租户或集中审批服务。

**首次建号前的授权已确定。** 实验室在受控 Linux 主机的 `/etc/helixweave-admin.uid` 一次登记维护人指定账号的数字 UID。维护人可沿用已有非 root 账号，无需另开账号或停用本机 Agent；在该账号内可委托自己信任的本地工具做配置准备、预检、日志排查和日常运维，只向受信任的工具开放相应操作。普通成员仍各用自己的 Web 账号，不共用密码。文件由 root 管理，普通成员和其他账号无权修改，也不能切换到该身份或改写系统登记、安装目录和站点配置。工具只核对进程的实际与有效 UID；这是操作约定，同一 UID 无法证明真人在场。若工具不受信任，或需在技术上隔离审批与执行，应使用独立权限边界。授权依据由系统管理员维护，独立于待装包、站点模板、工作目录及调用参数。

管理员可在没有站点配置时[只读核对](workflow-library-and-configuration-spec.md#首站补缺与来源复用)。核对独立可信发布记录和有效配置后，由指定账号在本机终端明确确认一次；首次授权由维护人明确决定，Agent 不代签。预览摘要绑定本次内容，单独提交它不授予权限。站点保存版本和锁摘要，复用时仍按锁验包。指定站点模板后，首装和增装默认在同一次交互中确认，显式两步模式保留 `--local-admin`（IRENE-547）。这一步不自动批准，保留终端确认与指定身份。仅在显式提供 `--approval LOCK` 时复用包外独立核准原锁，两种依据互斥。官方 test 执行版与其他已适配的 Standard Nextflow 执行包遵循同一规则（IRENE-461）。资格由声明和绑定确定，包名与“官方”标签不授予权限，也不增加审批。`start-site --bootstrap` 仍先检查执行配置和锁，之后才创建管理员。该决定不扩大成员、Agent 或启动权限。

**2026-12-17 · IRENE-468 身份边界。** Web 仅有 Admin 和 Member。Admin 管普通成员，不能处置其他 Admin 或自己。实验室指定的 Linux 维护人凭上述主机登记及该站控制库的合法写权，在本机独占维护窗口[任免 Web 管理员](workflow-library-and-configuration-spec.md#42-权限与兼容性)。任意 shell、服务账号、目录属主、Web 身份和包核准各自均不授予任免权。任免由维护人明确决定，Agent 不代签；任命需在交互终端由接手人设置新密码，撤任没有同样的终端询问。程序无法区分同 UID 下的不同操作者，需在技术上隔离时另用独立权限边界。仅持独立包核准记录的站点继续照常使用，首次任免前补登记即可。

正常交接和失联共用一条路径。先任命、再由接手人独立登录核实、最后撤任。撤任保留原账号和启停状态。复用控制库事务、独占锁、登录及审计记录，无需增加站主、恢复凭据或第二套建站流程。

## ADR-08 执行、交付和恢复分别判定

**已批准，2026-12-16，IRENE-152。** 精简版方案 C 沿用一条执行路径。上游负责调度和缓存命中，驱动记录本次实际发生的事，Go 服务决定能发布什么、能否续跑。工作台、CLI 和 Agent 使用同一结论。实施与验收范围见[产品路线图](../development/workflow-platform-agent-roadmap.md)。

预先推算所有上游展示名会让一次改名牵动适配代码。只看退出码和文件名，又可能把残留文件或来源不明的缓存当作本次结果。核准清单只说明获准范围，不能证明任务实际使用了哪份资源。

- **执行**看本次 Attempt 的退出与排空回执。保留已经核实的事实。任务记录不全时不能报完整，缺行不能推断上游主动过滤。
- **交付**看冻结计划、实际生产者、文件和成员以及必需的 QC 证据。来源冲突或必要证据不足时停止整代发布。上游中间缓存影响成品且来源不明时，末端文件吻合也不足以交付。
- **恢复**看原 Run、父 Attempt、执行封套、会话和可验证缓存。仅供以后恢复的缓存丢失，不能撤销已发布的结果。当前产物确实用过的缓存仍须证明来源。

先问缺少某字段会不会混淆任务、样本、版本或缓存来源。能独立排除混淆时才允许省去展示信息。沿用[原状态转移](go-core-storage-lifecycle-v1-spec.md#执行事实与恢复证据)和[任务契约](workflow-pack-and-hook-v1-spec.md#展示信息与任务身份)，不新增宽松模式、第二套状态机或按流程名分支的规则。旧记录按原版本验读，不重写历史结果。

## Go 单二进制控制面

CI 按 [Pack 规范 §7](workflow-pack-and-hook-v1-spec.md#手写-go-规模与评审)报告手写生产 Go 的总量、逐包行数及相对基线的净变化。审阅关注同一规则是否由多处维护，以及一次改动是否牵连无关模块。`cmd/helixweave` 与 11 个 `internal/` 包保持 **12 节点、35 条允许边**。[存储规范 §1](go-core-storage-lifecycle-v1-spec.md)维护允许矩阵，CI 以 `go list -deps -json` 与同源 `depguard` 阻断未知包、环依赖和越界导入。

- `CGO_ENABLED=0` 构建静态二进制，`//go:embed` 内嵌精简 SPA；隐藏 shim 负责进程隔离与清场，竞态检测在独立 cgo 作业运行。
- HTTP、JSON CLI 和 MCP 复用同一鉴权业务操作，不能绕过服务层直开数据库或受控文件根。
- 浏览器使用 HttpOnly Cookie + CSRF；CLI/MCP 使用带 `read/draft/execute` scope 的 Bearer Token。请求携带 Bearer 时服务端强制忽略 Cookie。
- Go 与前端生产依赖统一采用 `MIT / Apache-2.0 / ISC / BSD-3-Clause` 严格白名单。SPA 首包 `<=650 KB gzip`，全量 `<1.5 MB gzip`，硬上限 3 MB。

## 三平面各自单主权

| 平面 | 唯一权威 | 可以决定什么 | 不能做什么 |
| --- | --- | --- | --- |
| 执行缓存 | 同 Run 的可变 work、引擎缓存、Attempt 私有回执和 trace | 哪些任务具有受控 `-resume` 复用证据 | 目录存在不能证明授权、启动或成功；缓存清理不能改科学代 |
| 控制状态 | 本地持久盘 SQLite WAL、12 张业务表、租约、ACL、取消/发布意图与 pin | 谁可执行、取消、发布、读取、瘦身或删除；CURRENT 的数据库投影 | 不能用队列回执替代状态事务，也不能把 SQL 写事务跨越进程启动或文件同步 |
| 科学结果 | 每代目录、原子 CURRENT 指针及不可变 manifest | 一次选定一整套 Bundle、产物、QC、轨道和索引字节 | 引擎与 Hook 无写权；读者不得跨代拼接，已回收对象不得静默跳 CURRENT |

每次引擎调用都有独立 Attempt；同 Run 续跑只在父 Attempt 已排空、缓存 envelope 相符且 CAS 获胜时创建。发布经过冻结、fsync、同卷 rename、CURRENT 原子切换和 SQL 幂等投影；取消与发布竞争时，已提交发布意图返回 `409 PUBLISH_IN_PROGRESS`。详见 [S2 存储与生命周期](go-core-storage-lifecycle-v1-spec.md)。

## 官方五大插件体系

站点核心之外只有以下五类开放插件槽位，全部通过文件、JSON、HTTP 或开放协议解耦，不允许进程内侵入核心。

| 插件 | 标准接入契约 | 典型实现 | 核心边界 |
| --- | --- | --- | --- |
| **Workflow Pack** | `workflow.yaml`、静态编译的 Draft 2020-12 Workbench Schema、结果词典和可选无状态 Hook | 优先复用原生配置和 `standard` 声明。Bulk 零 Hook，Hi-TrAC 与 ENCODE 仅在声明不足时用 `qualified` 补相应 Hook | Go 按编译能力逐动词分派，runner 独占执行，拒绝通用条件或循环 DSL |
| **Intake** | `IntakeDraftV1`、opaque `file_ref`、受控扫描和人工配对对账 | 修订后的 omics-intake、测序中心模板导入器 | 历史 0.2/0.3 格式由外部插件转换；核心不硬编码版本哈希，人工确认前不得运行 |
| **Agent 适配三通道** | JSON CLI + Agent Skills；内置 MCP；可选 AG-UI SSE AgentDock 与人工 Diff 审批 | 终端/IDE Agent、网页 Sidecar | 核心无模型 SDK、密钥托管和 Agent 私有表；未授权工具不注册，AI 不自动启动 Run |
| **Viewer / Track** | 同代 Range、External Viewer Link、隔离查看器页面；未来只读外挂轨道工具 | 桌面查看器、后续离线 igv.js | 查看器固定 Generation；大型解析故障域与主二进制隔离，不外发私有路径或凭据 |
| **Archive / Handoff** | `bundle.json`、`artifacts.json`、`samples.json`、`qc.json`、manifest 与 `bundle inspect/verify --json` | 修订后的 rnaseq-downstream、cLoops2、冷盘 Archive 插件 | 下游统计、跨课题检索和多组学封装均在外部；核心只提供标准自描述集装箱 |

`omics-intake` 与 `rnaseq-downstream` 同步解绑：两者后期分别修订，前者对接 `IntakeDraftV1`，后者消费标准 `BundleHandoff`；核心不恢复任何一个项目的历史私有校验或版本特判。

### 插件与四个管理对象

**插件决定外部工具怎样接入，管理对象决定一次运行选中了什么。** Workflow 由 Workflow Pack 描述，Reference 表示有版本的资源，Environment 由站点提供，Run 记录已确认的选择和执行历史。Intake 和 Agent 协助形成草稿，Viewer / Track 和 Archive / Handoff 消费固定的结果代。安装目录、镜像库和参考库沿用已有边界，五个开放槽位保持不变。

多 Pack、按需准入和 Agent 与手动切换的设计见[工作流与资源配置草案](workflow-library-and-configuration-spec.md)。草案只描述目标行为，现行权限、已发布接口及验收范围按各 v1 契约判定。

## 站点驱动，不是用户插件

以下能力由站点管理员在部署时锁定，普通用户、Pack 和 Agent 都不能在每次运行时切换：

| 驱动 | v1 口径 |
| --- | --- |
| 容器 | 现代 Linux 本地与工作站优先 Docker。无 Docker 的现代节点使用离线 Apptainer，绝对 SIF 路径和 SHA-256 全量准入。运行时不联网拉取镜像 |
| 执行 | v1.0 仅启用 Local；接口和 schema 预留 scheduler-single-allocation 与 scheduler-native，未来对接既有 Slurm/PBS，不自研调度器 |
| 控制库 | v1.0 只有本地 SQLite WAL 实现；窄业务事务接口保留未来 PostgreSQL 等价实现，不做 Day-1 双驱动 |
| 科学解释器 | `interpreters.yaml` 固定 R/Python/Shell 别名、绝对入口和权限；R/Python 可四动词，Shell 仅 extract/qc 且 helper 须准入 |
| 隔离 | 现代 Linux 优先 `openat2` + `cgroup v2`。无委托时仅按显式部署策略降级至 `subreaper_pgid`，无法证明边界或排空即拒绝 |

G1/G2 聚焦内核 ≥5.6 的现代 Linux，保留普通用户的本地执行路径。G3 仍须在旧版 Linux 上验证逐级 `openat` 回退。老旧 HPC 的支持与专项验证延至 v1.0 之后。

## 科学不变量与交接

G2 三条路线均须落实 [Pack 规范 §1–4](workflow-pack-and-hook-v1-spec.md#1-workflow-pack-与静态编译)的 `validate / plan / extract / qc` 四项职责。按编译锁逐项分派，未声明 Hook 时走声明式路径，已声明的 Hook 失败即停止。`pack conformance` 和实际发布共用抽取、QC 读表与来源校验。Bulk 由通用核对账，Hi-TrAC 限预处理且禁止续跑，ENCODE 的对照拓扑、原生参数组装、条件产物和专有 QC 由 Pack 负责。动词数量不改变数据访问、执行或发布权限。

计划冻结样本与执行 token、实验、参考、路线和预期成员。两条路径都由核心校验样本和读端、矩阵四分区、MultiQC 身份与缺测、参考闭包、产物及计量。发布前按本次 Attempt 的来源逐件对账，共享表按行核 owner。大原件由 runner 流式核验，Hook 仅读有界描述符、小表及证明。必需件缺失、归属冲突、矩阵 `unknown` 非空或摘要漂移均不得切换 CURRENT。

新代科学原件统一写入 `results/`，展示衍生物在 `tracks/<artifact_id>/`。旧代沿用原 manifest 及其精确路径（含 `data/`）。代内公开词典和脱敏执行证据支持无 Pack 缓存的离线验读。具体 `role` 决定成员身份，`artifact_role` 仅供策略分类。只有映射到站点允许的具体重型角色，才可进入人工瘦身选择。

[前端与 Agent 插件 v1](frontend-and-agent-plugin-v1-spec.md) 定义五个核心界面、36 paths / 41 operations 的 SPA OpenAPI，以及 CLI/MCP/AG-UI 三通道。特权运维删除复用既有 Run/Generation 路径，不新增 REST 资源，也不计入 SPA 的 41 个操作。

## 归档、删除与保留

**ADR-16**　[HelixFolio](helixfolio.md) 以独立的 Archive 和 Catalog 模块消费标准交接。运行所有者可另附冻结的样本说明。索引可在新盘重建，核心不读取插件数据库，禁用插件不影响分析。

三层归档边界是：核心封存单次 Generation；独立 Archive 插件以统一集装箱封装任意数据类型并推冷盘；独立目录应用只读建立跨课题长期索引。后两层永不倒灌主控制库。

不可变不等于只能只增不减。核心支持 work Purge、按角色 Artifact Pruning、Run/Generation Delete 三级可控回收；`retention_policy` 为 `ephemeral / standard / pinned`。Pruning 不改写旧 manifest，显式记录 `pruned` 并返回 `410 GONE / ARTIFACT_PRUNED`；删除须先排空、清 pin、审计并标 `deleting`，`pinned` 必须显式解除后才可瘦身或删除。完整状态转换见 [S2 三级删除契约](go-core-storage-lifecycle-v1-spec.md#三级可控删除与保留策略)。

## 永久边界与验证入口

六条永久 Anti-Scope 是：不内置下游分析/绘图/托管 Notebook；不内置单一模型 SDK/密钥/计费/私有会话；不内置跨项目 LIMS 或目录；不做拖拽 DAG；不自研分布式调度与多云 IaC；不运行时联网拉取或开放任意参数透传。详细解释与阶段顺序见 [Roadmap](../development/workflow-platform-agent-roadmap.md)。

契约实施前后分别按 [开发 SOP](../development/development-workflow.md) 复审。G1 以故障注入和最小垂直切片取得实测证据，G2 按当前契约复验三条管线的正式入口、真实运行和结果归属，G3 完成公开数据、旧版 Linux 文件访问回退和 `v1.0.0` 发布验收。未执行的站点或科学能力一律标为 `unverified`。
