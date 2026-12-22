# 前端工程与开放多 Agent 插件 v1 规范

**设计状态**　`Accepted`。适用分支为 `refactor/go-core`，G0 固定工程与线协议，G1/G2 按本文黑盒门禁验收。[视觉与交互蓝图](../development/frontend-visual-direction.md) · [开发 SOP](../development/development-workflow.md) 维护者于 2026-12-11 批准方案 A：只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。

决策依据为 IRENE-128 汇总 `01a2603d-53af-7351-8f6c-b0abb18b0c88`、战线 C 取证 `01a26019-0d4b-7ca5-8c7d-3ead84ead8f7` 及 IRENE-129 最终联合设计。旧源码路径和行号以 `560565346103b3e5702e54c7b612080955e08a85` 为准。Run/Attempt/Generation、四卷、发布锁和 GC 以 [G0-S2](go-core-storage-lifecycle-v1-spec.md) 为准；Pack、`IntakeDraft` 科学记录、`Issue.path`、BundleHandoff 和轨道以 [G0-S3](workflow-pack-and-hook-v1-spec.md) 为准。本文不另建这三份事实源。

## 1. 目标、技术栈与永久边界

v1.0 目标为五个核心界面、36 paths / 41 operations 的同源 SPA，以及 CLI 与 Skill、MCP、可选 AG-UI 三条通道。工作台可全程手动使用。各入口按[站点开放的能力](workflow-library-and-configuration-spec.md#1-用户要完成的事)分别提供查看、配置和执行。所有客户端共用同一 HTTP 控制面。任何 Agent、Sidecar 或 MCP 进程不得绕过鉴权直开 SQLite、`work_root` 或 `bundle_root`。

永久禁止：非商用许可的 WashU 轨道查看器、Windmill 的强传染 copyleft 许可及其源码/CSS/前端包、裸 OpenAI/Anthropic 等模型 API 直连浏览器或进入 Go 核、Go 核托管 LLM SDK/API Key/Token 计费、新增 Agent 会话或提案 SQLite 表、恢复旧 Peri 运行时与 LIMS/Catalog 耦合。全部生产依赖必须为 MIT、Apache-2.0、ISC 或 BSD-3-Clause，并由 lockfile、NOTICE、现有查看器隔离检查和 CI 许可扫描共同证明。

### 1.1 前端选型

| 层 | v1.0 选型 | 许可与落地约束 |
| --- | --- | --- |
| 应用壳 | React 18.3、TypeScript、Vite、React Router、TanStack Query | 保留现有运行时；同源 SPA，无 SSR/Next.js。路由和页面壳重写。 |
| 设计系统 | shadcn/ui + Radix UI + Tailwind CSS v4 | MIT；组件源码入 `components/ui/`，消费语义 token，不引整套 admin 模板或 CSS-in-JS 运行时。 |
| Schema 表单 | `@rjsf/core` 与 `@rjsf/utils` v6，配合 `@cfworker/json-schema` 4.1.9 | 统一按 Draft 2020-12 解释求值。使用现有表单模板，禁止在浏览器动态生成校验代码。 |
| 样本/矩阵/日志 | `@tanstack/react-table` v8 + `@tanstack/react-virtual` v3 | MIT；原生语义 DOM、受控件、键盘和 Playwright 定位优先于 Canvas。 |
| 分屏/命令/通知/Diff | `react-resizable-panels`、`cmdk`、`sonner`、`diff`（jsdiff） | 微库按需加载；Diff 只展示结构化科学值，不渲染任意 HTML。 |
| Agent 线协议 | AG-UI v1.0 JSON-over-SSE；`@ag-ui/core` 纯类型 + 约 90 行原生 `fetch`/ReadableStream 解析 | MIT；复用 表单校验器，禁止 `@ag-ui/client` 把 rxjs/zod/proto 带入核心。仅 AgentDock 懒加载。 |
| Agent UI 原语 | v1.0 优先薄 shadcn 卡片；确有维护收益时再评估纯 `@assistant-ui/react` MIT 原语 | 不引入 assistant-cloud、厂商 runtime 或重型语法高亮；不得为聊天框增加主包依赖。 |
| 基因组可视化 | v1.0 Track Inventory + Range + `ExternalViewerLink`；v1.1 可选纯 MIT 离线 igv.js | igv.js 只进隔离 `viewer.html`，用同源 `fastaURL/indexURL`；严禁 `genome:"hg38"` 等外网托管 ID。 |
| 现有辅助库 | CodeMirror YAML、PapaParse、Lucide、clsx、tailwind-merge、class-variance-authority | 仅保留实际使用项；YAML/JSON 编辑器按路由懒加载。 |

`@rjsf/shadcn` 若与 React 18 peer dependency 或 Tailwind v4 实测不兼容，回退方案是将其 MIT 模板按需内联到 `frontend/src/` 下的 `components/rjsf/` 目录（约 400 LOC），保留相同 RJSF v6 接口和 NOTICE；不得退回默认 Draft 7、fork RJSF 核心或引入第二套 Schema 描述语言。此时移除 `styles/index.css` 中指向 node_modules 的 `@source`，改用 `@source "../components/rjsf";`。

**否决记录。** AG Grid Community 约 300 KB gzip 且高级电子表格能力存在 Enterprise 分界；Glide Data Grid 的 Canvas 对 96–2,000 行属于过度采购，并增加受控下拉、ARIA、焦点和 E2E 成本。JSON Forms 需要并行维护 UI Schema；AutoForm 的代码优先校验不适合服务端下发 Schema。Windmill 只可借鉴 Form/YAML 分屏概念，禁止复制其实现。若未来真实规模证明 DOM 虚拟化不足，须另做独立选型评审，不在 v1.0 预购。

### 1.2 `//go:embed` 体积门禁

- 首屏入口 JS+CSS gzip **≤650 KB**；`dist/` 全量静态资产 gzip **<1.5 MB**；CI 绝对硬门禁 **3 MB**。v1.1 若加入隔离 igv.js，全量目标 <2.0 MB，仍不得突破 3 MB。
- AgentDock 未打开时相关 chunk 加载数、事件订阅数、Agent 网络请求数均为 **0**。极薄客户端懒加载目标 **<20 KB gzip**，主包增量 **0 KB**。
- CI 根据 Vite manifest 逐 chunk 计算真实 gzip，报告原始字节、gzip 字节和 embed 后 Go 二进制增量。npm 包下载体积不能冒充产物体积。
- sourcemap、未裁剪高亮器、Webfont、演示图片和在线 CDN 脚本不进入 `dist`。静态服务只 embed 实际交付形式并正确设置 Content-Type/Content-Encoding，避免无消费者的原文件与 `.gz` 双份入二进制。

## 2. 保留逻辑、重写 UI 与精准裁剪地图

### 2.1 25,607 行退役账本

基线 `frontend/src/` 有 818 个 TS/TSX 文件、51,183 行，另有 `styles/index.css` 259 行；`api/generated/` 为 623 文件、11,949 行。基线 `frontend/src/` 下不存在 `shared/` 目录，实际共享层是 `app/`、`api/`、`components/`、`lib/`、`test/`。

先断边、跑表征测试，再由精简 OpenAPI 重新生成和删除目录；以下计数是迁移预算，不是手删 generated 的许可。

| 整块退役路径（含测试） | 文件数 | 行数 |
| --- | ---:| ---:|
| `features/configuration-drafts/` | 32 | 5,679 |
| `features/artifact-publications/` | 6 | 1,711 |
| `features/experiment-archive/` | 9 | 656 |
| `features/experiment-binding/` | 6 | 905 |
| `features/experiment-catalog/` | 7 | 2,955 |
| `features/agent-sidebar/` | 2 | 651 |
| `routes/artifacts/` | 2 | 892 |
| `routes/catalog/` | 1 | 1 |
| detail 去 legacy 后的 `features/validation-workspace/` | 1 | 94 |
| detail 去 Agent 后的 `features/issues-panel/` | 2 | 196 |

逐文件全删：`routes/workflows/configuration-drafts.tsx`（1,459）、`configuration-drafts.wiring.test.tsx`（1,547）、`routes/__tests__/configuration-drafts-route.test.tsx`（181）、`experiment-binding-entry.test.tsx`（729）、`api/agentClient.ts`（49）、`agentClient.test.ts`（104）、`periClient.ts`（84）、`archivedTracks.ts`（288）、`archivedTracks.test.ts`（85）、`registeredResultDownload.acceptance.test.ts`（59），以及迁出 URL helper 后的 `api/archiveScope.ts`（14）。

以上非生成代码共 **79 文件 / 18,339 行**。生成区删除候选共 **403 文件 / 7,268 行**：整个 generated `catalog/`（904）、`authoring/`（336）、`artifact-publications/`（80）、`registered-results/`（227）、`result-context/`（53）和 398 个 model 文件（5,668）。合计退役 **25,607 / 51,183 行（约 50%）**；`models/index.ts` 收缩另计。实际以 Orval clean regenerate 和引用闭包为准。

仓外同步边界：删除 `orval.config.js` 的 Catalog/RegisteredResult overrides、`e2e/configuration-drafts*.spec.ts`、`e2e-synthetic/experiment-binding.spec.ts` 和 Catalog 专用 `scripts/catalog-*.mjs`；更新 `e2e/navigation.spec.ts` 与旧 Peri acceptance 入口，避免 src 裁净后浏览器套件仍引用旧模块。

### 2.2 精确断边清单

| 位置 | 必改边界 |
| --- | --- |
| `InputWorkbench.tsx`、`ValidatedSubmission.tsx` | 移除 Experiment binding/outcome 状态机；Schema 与服务端 Draft 都加载后才初始化。不得保留空 seed 或 Project 上下文。 |
| `routes/workflows/new-run.tsx` | 删除 `location.state` Experiment handoff 和 fingerprint 重置，以 `draft_id + revision + contract_sha256` 为身份。 |
| `routes/workflows/detail.tsx` | 删除 AgentSidebar、旧 Validation/Run 内嵌和 Configuration Drafts，仅保留 Pack 元数据、Author inputs、View runs。 |
| `app/router.tsx`、`app/AppShell.tsx` | 收敛 Packs/Runs/System、lazy loader 和导航，移除 Catalog/Projects/Artifacts/Drafts。 |
| `features/run-artifacts/GenomeBrowserPanel.tsx` | 先把 `sameOriginApiUrl` 迁至中性 `api/url.ts` 并移动测试，再删 `archiveScope.ts`。 |
| `viewer/ViewerPage.tsx`、`ExternalViewerLink.tsx` | 只保留 Run/Generation scope，删除 Project/Experiment/Archive 分支。 |
| generated snapshot/artifact/QC 及保留 UI | 清除 `project_id/catalog_id/experiment_id/peri_enabled`、旧 binding 字段和 `artifactgen-*`/`qcgen-*` 分裂身份；统一 `generation_id`。 |
| `app/auth.tsx`、`api/authClient.ts`、`api/client-context.tsx` | 删除 Peri 全局开关；浏览器鉴权与 Scoped Bearer 轨分离。 |
| `RunProgressPanel.tsx` | 可提供 Run 摘要，但不能充当 TaskEvidence 数据源；不得复用 `claimedAutoPreflightRequests` 保存草稿或代选择。 |

### 2.3 L1/L2/L3 目标骨架

```text
frontend/src/
  app/                     # L3: AppShell、router、providers、CommandPalette、EnvironmentStrip
  api/                     # L1: fetch/auth/run client、url.ts；generated/ 仅 Orval 产物
  contracts/               # L1: schemaContract、conditionalFields、draft codec、Issue.path
  domain/
    samples/               # L1: normalizeSampleRows、TSV、pairing、validation，无 React
    handoff/               # L1: generationIdentity、canonicalVerify
  components/
    ui/                    # L2: shadcn/Radix 原语
    rjsf/                  # L2: RJSF shadcn 模板与少量领域覆写
    scientific/            # L2: StatusPill、IssueLink、DigestCopy、GenerationPinBanner
  features/
    packs/                 # L3: Pack 与环境就绪
    authoring/
      model/               # L1: applyIntakeCommand、reducer、IntakePatchV1 隔离池
      config/              # L3: 分组 RJSF、Form/YAML/Split
      samples/             # L3: 虚拟表格、键盘、批量填充
      pairing/             # L3: 建议与人工对账单
      review/              # L3: Validate/Review/Create
    evidence/              # L3: Attempt、矩阵、Inspector、游标日志、resume/cancel
    handoff/               # L3: canonical vault、QC 四区、argv 交接
    tracks/                # L3: Ready/Deferred/Unindexable、Range、外链
    agent-dock/            # L3: React.lazy、AG-UI、三张审批卡
  routes/                  # L3: packs、author、runs/evidence、runs/handoff
  viewer/                  # 独立 viewer.html；v1.1 才接离线 igv.js
```

L1 保留并最小升级现有 `schemaContract.ts`、`sampleTsv.ts`、`sampleValidation.ts`、`draft.ts`、`validationFeedback.ts`、`jsonSafety.ts`、`sectionSwitches.ts`、Orval fetch mutator 和 Run/blob 逻辑。L2/L3 彻底重写；不是给旧 `InputWorkbench` 换 CSS。保留 `frontend/scripts/frontend-notices.ts` 与 `frontend/scripts/check-viewer-isolation.mjs` 的许可/查看器隔离门禁。

## 3. 前端领域状态与科学不变量

### 工作台导航与结果展示

**候选版导航。** 顶部导航以 **Workflows** 选流程、**Runs** 查历史，保留站点设置、已有权限和深链接。浏览目录不创建空草稿。新建分析沿用[样本登记与跨运行复用](workflow-library-and-configuration-spec.md#样本登记与跨运行复用)和下文的人工准备、启动步骤。

在同一结果版本内优先展示实际可读的 QC、报告入口和样本，保留文件列表与下载。按已发布内容决定展示项，不依赖流程名，不直接执行产物 HTML。桌面和窄屏均须核对两例。有来源和样本归属的指标可分别[定位出处与样本文件](#从-qc-定位文件)。没有 QC 时仍能取回已发布的文件，不推断质量结论。历史结果、失败原因和符合条件的恢复操作仍可找到。

仅当 QC 明确为非空运行级汇总、`ready_handoff=false`、无矩阵或交接问题、交接列表显式为空，且文件已列全、全属本次运行并至少一件可取时，显示 **Whole-run download only**。保留 **QC details** 中的原始归属。缺字段、分页未完或存在样本归属问题时不得推断为纯汇总。按实际状态显示 **Downstream handoff blocked** 或 **Downstream handoff unconfirmed**，多个目标分别展示。下载不改变交接状态。

### 3.1 Draft 2020-12 单方言

`helixweave pack compile` 可离线接受 Draft 7 和 2020-12 原生 Schema，输出唯一 Draft 2020-12 `workbench.schema.json`。浏览器的 `SUPPORTED_SCHEMA_DIALECT` 仍只接受 2020-12，拒绝远程 `$ref`、任意 JS 条件和仅修改 `$schema` 字符串的转换。

**IRENE-561。** 表单和独立草稿共用 `createCspSafeValidator`。由 [@cfworker/json-schema](https://github.com/cfworker/cfworker/tree/b9555653457eb36d68d417a78cacff6ff140eb17/packages/json-schema) 对克隆的 Schema 建立本地引用索引并解释求值。适配层将字段路径、必填提示与错误映射给 RJSF，不自行解释 Schema 关键字。上游 RJSF 6.6.2 的测试注册表仍导入 Ajv 适配包，因此保留该构建依赖。站点维持 `script-src 'self'`，浏览器预检不会替代服务端执行前校验。

`readWorkbenchSchema` 验证封闭 `$defs`/引用、样本 `additionalProperties:false`、声明列和平台 ceiling。`hasSupportedLimits` 接受所有 `0 < advertised <= PLATFORM_AUTHORING_LIMITS` 的正整数，较严格 Pack 不得被拒绝。RJSF v6 自定义 Field 使用 `onChange(newValue,path,errorSchema)` 和 `fieldPathId`，不得照搬 v5 整体 formData 合并。

### 3.2 数值样本列跨五层归一化

[样本显示名与可选说明](sample-source.md#样本显示名与可选说明)只属于工作台和运行记录，独立于本节的计算列。

`SampleColumn.kind = string | number | integer`。编辑态统一为：

```ts
interface DraftSampleRow {
  annotations?: Record<string, string>; // optional, outside workflow cells
  row_id: string;
  cells: Record<string, string>;
}
type SampleCell = string | number; // 明确排除 boolean、null、NaN、Infinity
```

| 层 | 契约 |
| --- | --- |
| 1. Schema | compiler 保留 string/integer/number、enum、default/const 和界限；字符串绝不做动态数值推断。 |
| 2. 编辑器/TSV | 所有单元格保留原字符串；`"001"` 不变，PE/SE 的 `fastq_2:''` 不省略，空可选 number 在传输副本省略。 |
| 3. Orval/DTO | 传输类型为 `Record<string,string\|number>`，不是 `{[key:string]:string}`，也不是 `any`；boolean 不能冒充 number。 |
| 4. API/领域 | `normalizeSampleRows` 单点转换有限 number 和安全 integer；越界、非有限、非法词法均失败关闭。 |
| 5. 原生样本表/校验 | 保留数值语义和 SE 空串，按 S3 的读端、lane、控制引用与来源身份重验。Review 不回写改变编辑态。 |

### 3.3 条件字段：fullDocument + visibilityProjection

RJSF 固定 `liveOmit=false`、`liveValidate='onBlur'`，完整文档和可见投影分开。compiler 生成受限 `x-helixweave.visibleWhen/requiredWhen`，同时生成标准 `if/then` 和不允许隐藏值的 `else.not.required`；后端 Schema 永远权威。

1. 初次挂载、YAML 导入、无关编辑保留隐藏旧值；Review 明示“隐藏但存在”并阻止提交。
2. 只有用户把控制条件从真切为假时，才展示影响清单并确认级联清除；清除是一个可 Undo 命令。
3. 重新开启只按 Schema default 初始化，不自动恢复旧科学值。
4. Agent 不能向当前不可见字段注入值，也不能借 `STATE_DELTA` 绕过清除确认。

**重开与撤销（IRENE-466）。** 重开草稿时，表单为展示而生成的默认值不得在改动别项时写回。显式选择的默认值、零和关闭状态仍需保存。撤销只还原对应开关与清除的字段，保留当次和之后的其他编辑。切换同层或数组内枚举按实际选择提交，过滤与失焦不算编辑。以保存请求、重读后的草稿、YAML 和导出为准。输入法组合期间的确认、取消与光标键留给输入法，不能触发跳转、关闭对话框或丢失原文。

### 3.4 服务端草稿、S3 投影与统一 reducer

S3 §3 的 `IntakeDraft`（`draft_id/revision/pack_id/source/bindings/rows/issues`）是科学绑定记录和唯一持久主权。本规范的 `IntakeDraftWorkbenchV1` 是同一草稿的 HTTP 工作台投影，不创建第二份草稿。v1 的 HTTP 路径参数 `workflow_id` 与 S3 `pack_id` 是同一个 Pack ID，响应和请求必须逐字相等；不接受隐式映射或一对多别名：

```text
IntakeDraftWorkbenchV1 = {
  schema_version:"intake-draft-workbench-v1",
  draft_id, workflow_id, pack_id, revision, contract_sha256, updated_at,
  pack_version?, pack_lock_sha256?, requires_pack_confirmation?,
  config, options, yaml_text, reference_profile_revision_id,
  sample_rows:[DraftSampleRow],
  intake:IntakeDraft,                         # S3 科学记录
  pairing_confirmation:{scan_id,pairing_proposal_id,confirmed_at,proposal_digest}|null
}
```

**同 ID 换版。** 工作台返回当前版本与锁。已存草稿缺锁或锁不同，响应带 `requires_pack_confirmation=true`。此时只可查看，普通编辑和基于草稿的签发返回 409。表单兼容时，本人用会话和 CSRF 通过同一 PUT 单独提交 `{draft_id, base_revision, contract_sha256, confirm_pack_lock_sha256}`。服务端校验目标锁和原修订，保留原内容，修订加一。此请求不能附带内容修改，也不允许用 Bearer 代为确认。首次写入前的草稿 ID 与当前锁绑定。表单不兼容时保留原稿，提示切回原包。新签发的快照信封增加 `pack_lock_sha256`。快照缺锁或与加载的 Pack 不符时，不得据此新建 Run 或进入预检。已创建请求的幂等回执沿用原约定。

`sample_rows` 是 S3 `rows + bindings + pack_fields` 的确定性编辑投影。服务端 PUT 在同一事务内重建并验证 S3 记录、config/options、参考修订和 workbench 扩展；不能分别保存形成两套真相。草稿不含 `snapshot_id`、`run_id`、FASTQ 内容或宿主绝对路径。浏览器 localStorage 只保存主题、列宽等非敏感偏好。

所有人工编辑、TSV 导入、配对确认和 Agent 采纳只走一个 `applyIntakeCommand` reducer：

```ts
type IntakeCommand =
  | {type:'set_config'; path:string[]; value:unknown}
  | {type:'set_cell'; row_id:string; column:string; value:string}
  | {type:'add_rows'; rows:DraftSampleRow[]}
  | {type:'remove_rows'; row_ids:string[]}
  | {type:'apply_pairing'; pairing_proposal_id:string; proposal_digest:string}
  | {type:'clear_conditional'; controller_path:string[]; confirmed:true};
```

`clear_conditional` 只能由页面内的人工影响清单和确认动作构造，绝不出现在 Agent 命令集中；`confirmed:true` 本身不是授权凭据。Agent 若需改变会导致字段隐藏的控制条件，影子预检返回 `HUMAN_CONDITIONAL_CLEAR_REQUIRED`，由研究者在草稿中手工切换并确认清除，Agent 不得代为声明。

**PairingProposal 由服务端生成并校验。** `POST /api/v1/intake-scans` 在受控扫描完成后，从服务端持有的扫描快照生成不可变、限 TTL 的提案；浏览器和 Agent 只能请求生成、查看和确认，不能提交自拟 entries：

```text
PairingProposal = {
  schema_version:"pairing-proposal-v1", proposal_id, scan_id, draft_id,
  base_revision, contract_sha256,
  entries:[{operation:"add"|"replace",row_id:ID|null,cells:Map(ID,string)}],
  issues:[DraftIssue], created_at, expires_at
}
```

`proposal_digest` 是上述完整对象（不含 detached digest 自身）的 RFC 8785 canonical JSON 原字节 SHA-256，数组保持服务端生成顺序。`PairingProposal` 自身的主键仍名 `proposal_id`；`IntakeCommand`、`AgentIntakeCommand` 和 `pairing_confirmation` 对它的引用统一命名为 `pairing_proposal_id`，而 `IntakePatchV1.proposal_id` 只标识 Agent Patch，两者不得互相赋值。服务端 `proposal_id` 为不透明 ID，与扫描快照、proposal 密封字节一起保存在有界短期服务端状态，不信任浏览器回传科学内容。PUT 收到 `apply_pairing` 时，服务端按当前主体、draft、scan、pairing_proposal_id 查找密封记录，核对 base revision、contract、TTL，并从密封字节重算 digest；随后按当前准入根、opaque `file_ref`、regular file 与 stat 身份重验，存在阻断 issue 即拒绝。只有全部通过才原子应用**服务端 entries** 并写入 `pairing_confirmation`。未知/伪造 ID、digest、跨 Draft/Scan 重放、过期或文件漂移均失败关闭，客户端 digest 不是事实源。

排序、筛选和虚拟化不改变 `row_id`。更改已确定的行、样本、文库、lane、layout 或读端身份令 `pairing_confirmation` 失效。首次补齐空的元数据保留原配对，任何已确认的读端不得换行或换端。无效身份值保留在编辑单元格，规范投影对应字段留空，不得降为 `pack_fields` 扩展或签发快照。保存使用 500–800 ms debounce、`base_revision + contract_sha256` 条件 PUT；409 冻结自动保存/提交，不得 last-write-wins。“另存副本”明确指**导出本地 JSON/YAML 备份文件**，不创建第二份服务端草稿、不增加 API；随后加载服务端最新稿并人工重放所需编辑，导入时重新校验 file_ref。标签页休眠、断网和 visibility change 后先重查 revision。

手填或提案在同一次保存中移除全部旧行并确认新扫描时，只使用新提案密封的文件绑定。仍有旧行且原配对已失效时，不能用另一批扫描替它们确认。仅在文件表暂空且提案最后一步为 `apply_pairing` 时，等服务端核验扫描并展开记录后再判定最少行数。单独删空仍须拦截。移除全部旧行时提示整表替换，纯新增和部分保留时提示添加。按组显示移除和保留的行数及最多三个原行示例，隐藏内部指令和配对编号。新文件清单和最终行数不在提案中，提示采纳前向 Agent 核对文件归属。预览不写入，确认失败保留原稿，成功只增加一次修订。

#### Web 新建运行

在 **Review** 保留修改摘要和固定操作区。只有用户点 **Prepare run**，才对已保存的当前修订发起 `issue_snapshot`。校验期间返回编辑、改值、暂停或出现待确认配对时，丢弃迟到的回复。错误和版本冲突阻止创建。有效快照附有警告时，先展示问题，用户选 **Continue preparation** 才能用该快照继续。**Check only** 始终只发 `shadow`，即使响应误带快照也不能据此创建。

普通有效草稿一次准备只创建一条 Run。仅对 `created` 回执发起预检。到 `planned` 时仍为零次 Attempt，用户在运行页另点 **Start run** 才启动。恢复沿用原 Run 的独立操作。

创建回执不明时，当前页面的 **Retry preparation** 沿用同一草稿修订的 `snapshot_id`、`snapshot_sha256` 和 `create_key`。后续重试被拒绝访问不能证明先前创建失败。保留原请求，允许单独预览。编辑草稿或服务端明确判定快照失效后重新检查。刷新或离开后引导用户先查 **Runs**，不持久化或自动重发请求。

### 3.5 IntakePatchV1 隔离池

AG-UI `STATE_DELTA`/RFC 6902、自定义事件和 MCP 输出都不能直接改 live form。它们只能在隔离池转换为下列受限提案；v1.0 整包采纳或拒绝，不做部分 op 采纳。

```ts
type AgentIntakeCommand =
  | {type:'set_config'; path:string[]; value:unknown}
  | {type:'set_cell'; row_id:string; column:string; value:string}
  | {type:'add_rows'; rows:DraftSampleRow[]}
  | {type:'remove_rows'; row_ids:string[]}
  | {type:'apply_pairing'; pairing_proposal_id:string; proposal_digest:string};

interface IntakePatchV1 {
  schema_version:'intake-patch-v1';
  proposal_id:string;
  agent_id:string;
  draft_id:string;
  base_revision:number;
  contract_sha256:string;
  commands:AgentIntakeCommand[];
}
```

```text
received -> schema_validated -> shadow_validated -> previewed -> applying -> applied
   |             |                    |               ├-> rejected（零写入）
   |             |                    |               └-> expired（revision/contract 改变）
   +-------------+--------------------+----------------> invalid（整包失败关闭）
```

命令数、行数、字符串长度、总字节和 path 深度均受限。禁止任意 JSON Pointer、数组下标身份、未知 row/column、未扫描 `file_ref`、宿主路径和文件内容；**命令目标字段**不得指向 `snapshot_id/run_id/issues/revision/contract_sha256`，但 IntakePatchV1 信封自身的 `base_revision + contract_sha256` 必填并需匹配。Agent 命令集不包含 `clear_conditional`，收到该 type 或伪造 `confirmed:true` 均整包拒绝；`apply_pairing` 另按 §3.4 重验服务端 PairingProposal。

影子合并复用 表单校验器、`normalizeSampleRows` 和 visibility 规则；通过后才显示 Diff。采纳仍经 reducer 和正常 CAS PUT。成功采纳立即清除客户端旧 `snapshot_id`，服务端以草稿 revision 使旧验证快照不能创建 Run；不会自动 Validate、Create、Start 或 Resume。409 后提案过期，不自动重放。

### 3.6 TaskEvidence 正交状态与日志游标

**ADR-08 · 运行页展示目标，已批准，待验收。** 沿用已有 Run 快照、任务证据和服务端恢复目标。运行列表与详情用易读状态区分计算中、结果核验中、核验失败、运行失败和已发布。核验失败时说明本次结果尚未发布，不能推断具体失败原因或 QC 结论。仅当证据接口报告不完整时提示相应限制，不能覆盖 Run 的事实。

**验收。** 依次查看 `verifying`、`verification_failed`、`failed` 和 `retryable`。可从文字辨别结果核验与执行失败。无服务端恢复目标时不提供续跑，有目标时只使用原目标。切换历史 Attempt 不改变该目标。已发布结果的任务页暂不可读时保留同代结果入口，撤下旧任务详情。沿用原 API、交互确认和权限。

```text
execution = PENDING | RUNNING | SUCCEEDED | CACHED | FAILED | ABORTED | INTERRUPTED | UNKNOWN
sample_attribution = TAG | HOOK | UNASSIGNED
```

Item 至少含 `task_key,attempt_id,process,execution,sample_id|null,sample_attribution,task_hash,native_id|null,exit_status|null,started_at,completed_at,duration_seconds|null,log_artifact_id|null`。Nextflow 在排空核验后按已冻结的 tag 映射公开样本身份，以可选的 `image_sha256` 和 `produced_by_attempt_id` 标明实际镜像与产出来源。在样本、状态筛选和分页前先核对所选 Attempt 的全部观测行。记录缺失、与排空证据不符或父链中产出者相互矛盾时返回空列表、`complete=false`、空游标和 `TRACE_UNAVAILABLE`。中断时只展示确有记录的任务。Nextflow 会话 UUID 仅留在私有日志，初跑和续跑的公开日志在分页、尾读时对 `text` 及 `chunks` 统一脱敏。禁止返回 workdir、完整命令、环境变量。无明确 TAG/HOOK 证据时 `sample_id=null` 且 `UNASSIGNED`，不得从命令、路径或文件名猜样本。

`FILTERED_UPSTREAM` 不是 execution 枚举。它只能由 S3 `Membership.excluded_trim/excluded_mapping` 或等价的显式样本阶段证据生成展示 overlay；缺 task 行不能推断 filtered，缺证据显示 UNKNOWN。CACHED 仅属于所选 Attempt trace；切换 Attempt 清空旧矩阵、日志和筛选。

Evidence 独立于 RunSnapshot 轮询，按 Attempt/样本/execution 过滤和游标分页。URL 固定 run/attempt/task；大日志按 artifact/log 引用和 cursor/Range 读取，断线从最近确认游标续取。Resume 资格、409 发布锁、取消对账和清场字段完全服从 S2。

### 3.7 Generation pin 与 canonical 字节

QC、Artifacts、Handoff、Tracks 共用 `(run_id,attempt_id,generation_id,manifest_sha256)`；`attempt_id` 与 S3 bundle 的生产 Attempt 一致。默认选择 DB 已投影 CURRENT；显式历史代使用独立请求和 AbortController，响应身份不符拒绝展示。S2 已回收代返回 **410**，前端保留墓碑且绝不跳 CURRENT；Range data/index 必须同代并受 reader/session pin 保护。

`BundleHandoffViewV1` 至少含 `run_id,attempt_id,generation_id,manifest_sha256,bundle_json:string,bundle_json_sha256,consumers[{consumer_id,display_name,argv:string[]}],issues[]`。`consumers` 是 `internal/bundle` 在读取已封存 S3 `bundle.handoffs[]` 和成员 ArtifactID 后，按**版本化、通用的标准 Bundle inspect/verify 模板**生成的展示投影；它不是 `bundle.json` 字段，不复用 Hook `plan.argv`（那是引擎执行计划），也不含下游私有特判。argv 中本地目录使用明确 `<generation-dir>` 占位符，前端不替换为宿主路径、不 `join(' ')` 构造 shell。复制与下载只消费服务端 canonical `bundle_json` 原文本，禁止 parse/stringify。WebCrypto 对 UTF-8 原字节计算 SHA-256；非安全上下文显示未核验而非假绿。`artifacts.json/samples.json/qc.json/result-contract.json` 的科学结构完全沿用 S3，前端不另造副本。QC 展示 `published/excluded_trim/excluded_mapping/unknown`，真实矩阵表头为成员真相，`unknown>0` 不得有 Ready handoff。

**离线交接（IRENE-206）。** 已加载且身份一致的留存代可展示一条可复制命令 `helixweave bundle verify . --manifest-sha256 <digest> --json`，在完整一代的根目录运行。只代入所选代的 64 位小写十六进制 `manifest_sha256`。切换代不能复用旧值。明示单个 bundle.json 与选集 ZIP 均不足以离线复验。摘要无效、已知缺件或回收时不提供该命令。复制不可用时仍可手工选取文本。沿用既有结果接口、权限与 QC 语义，不发送请求也不执行命令。

结果下载沿用当前代的 `listRunArtifacts` 和 `downloadRunArtifact`。批量选择按封存清单中的样本、实验、运行归属分组，未知归属单列。筛选改变可见范围，保留已有勾选。“全部 BigWig”遍历完整分页，依据清单中的格式或同代同产物的原生轨道识别文件，包含实验和运行级产物。缺少明确格式时保留单文件下载和手选入口。切换代会取消进行中的读取并清空勾选。

单文件 ZIP 因重连中断时，通过原账号、结果代和原件核对后，直接显示中断状态和原清单重试入口。写盘结果未定时不可重复发起，已完成的保存不提示重试。

打包失败或取消后，若可重试，在重试按钮旁显示原 ZIP 内前两个文件的相对路径和其余文件数。改选其他样本后，重试仍使用原清单，按新勾选下载需点击“Download selected ZIP”。原清单已知缺件或切换代后不可重试。

浏览器顺序读取原件并生成 ZIP，逐项核对长度。中途缺件或长度不符时停止打包。小包交给浏览器下载，估算超过 128 MiB 时需浏览器支持直接流式写盘。ZIP 内的 `download-manifest.json` 记录本次导出的运行、代、产物 ID、相对路径、字节数及已提供的归属和摘要。原始封存清单 `manifest.json` 与 canonical `bundle.json` 保持独立。选集 ZIP 仅记录打包时的选择与归属，不能证明副本未变、结果齐全或 Run 可恢复。交接就绪状态仍由 QC 与 Handoff 决定。

Track 状态沿用 S2/S3：`ready`、`deferred`、`source_too_large`、`unindexable`。Ready 的 data/index/provenance 在 `generations/<g>/tracks/<artifact_id>/` 同代不可变；Deferred 仅可写易失 `track_cache_root` 且非权威；`unindexable/TBI_COORDINATE_RANGE` 不影响原始科学文件。BigWig/bigBed/hic 不预生成，BAM/BAI 等 Range 对象固定同代。

#### 从 QC 定位文件

**IRENE-300 验收目标。** 在当前 Run 选定的 Generation 内，QC 行提供两个独立操作，均不改变下载勾选。复用同代文件清单、权限和可用状态。已有预览可直接打开，其余提供获准原件入口。人工与 Agent 解读同一份来源记录，不根据运行成功或文件存在推断 QC 通过，不增加调用路径。

| 操作 | 匹配依据 | 证据不足时 |
| --- | --- | --- |
| 该样本文件 | 按封存归属的类型 `sample` 和完整样本 ID 精确匹配。保留原始字符串，不按搜索词、路径、文件名或前缀推断 | 实验、运行级、归属不明或冲突的记录不能冒充样本 |
| 指标出处 | 将该指标显式记录的 `source_artifact_id` 与本代 `artifact_id` 对应。服务端可从单项 `source_artifact_ids` 投影该 ID。共享表可为多个样本提供指标，文件仍归原范围 | 缺来源标明“未记录”，不影响样本定位。来源冲突、无权读取或已回收时不打开其他同名文件 |

**最小对照。** 同代含样本 S1 的 `signal.bw`、样本 S10 的文件、实验 S1 的文件及运行级 `summary.tsv`。先勾选共享表。对源自该表的 S1 指标，点“该样本文件”只定位 `signal.bw`，点“指标出处”只定位 `summary.tsv`。切换或清除筛选后仍只勾选共享表，“全部 BigWig”范围不变。移除该指标的来源记录，样本文件仍可定位。目标在后页时，分页加载完成前不能判定文件不存在。换代清空旧选择，忽略迟到的旧代响应。用键盘或窄屏复验，两项操作均不触发运行。

## 4. 精简 OpenAPI 3.1：36 paths / 41 operations

所有路径显式固定 `operationId`，使用 Orval fetch mutator、tags-split 和干净全量重生。功能页按需引用 generated module，避免 barrel 把全部操作拉进入口。保留 `downloadRunArtifact`、`readRunBrowserTrackBytes`、`headRunBrowserTrackBytes` 三个 blobFetcher override；删除 Catalog/ArchivedTrack/RegisteredResult overrides。

**本地接入预览（IRENE-465）。** `listWorkflows` 和 `getWorkflow` 以相同的可选字段说明声明范围。`review_only` 来自包声明，独立于站点的 `PACK_READ_ONLY` 登记。`declared_roles` 只列结果角色，`qc_metric_count` 是词典声明的指标数。均不返回文件匹配式、内部路径、镜像、样本或配置值。可选和条件输出须以本次运行实际交付为准。旧响应缺字段时不猜。仅管理员在本机 CLI 确认配置，不新增 HTTP 写入口。

**System 成员管理（IRENE-468）。** 仅已登录的 Web Admin 在 System 看到一处成员区，按当前会话的 `principal.role` 判定。Member 不加载管理列表。复用下表第 5–8 项和原有 CSRF 防护。新建只接受用户名与密码。仅 `role=member` 行提供启用、停用、重置密码和撤销会话。管理员行（含本人和已停用管理员）没有处置操作。本人仍可正常退出。服务端在同一写事务核对操作者与目标角色，拒绝对管理员的上述操作（403），包括使用过期页面提交。停用、重置或撤销均使该成员旧会话与令牌失效。无 Web、HTTP、Bearer 或 Agent 任免入口。见[本机交接](workflow-library-and-configuration-spec.md#42-权限与兼容性)。

### 4.1 30 条保留路径 / 33 operations

| # | 方法与路径 | operationId |
| ---: | --- | --- |
| 1 | POST `/api/v1/auth/login` | `login` |
| 2 | POST `/api/v1/auth/logout` | `logout` |
| 3 | GET `/api/v1/auth/session` | `session_state` |
| 4 | GET、PATCH `/api/v1/auth/preferences/terminal-email` | `get_terminal_email_preference`、`set_terminal_email_preference` |
| 5 | GET、POST `/api/v1/auth/accounts` | `list_accounts`、`create_member_account` |
| 6 | POST `/api/v1/auth/accounts/{user_id}/status` | `set_account_status` |
| 7 | POST `/api/v1/auth/accounts/{user_id}/password` | `reset_account_password` |
| 8 | POST `/api/v1/auth/accounts/{user_id}/sessions/revoke` | `revoke_account_sessions` |
| 9 | GET `/api/v1/workflows/` | `listWorkflows` |
| 10 | GET `/api/v1/workflows/{workflow_id}` | `getWorkflow` |
| 11 | GET `/api/v1/workflows/{workflow_id}/reference-profiles` | `listCompatibleReferenceProfiles` |
| 12 | GET `/api/v1/workflows/{workflow_id}/schema` | `getWorkflowSchema` |
| 13 | POST `/api/v1/workflows/{workflow_id}/validate` | `validateWorkflow` |
| 14 | POST `/api/v1/workflows/{workflow_id}/runs` | `createRun` |
| 15 | GET `/api/v1/runs` | `listRuns` |
| 16 | GET `/api/v1/runs/{run_id}` | `getRun` |
| 17 | POST `/api/v1/runs/{run_id}/start` | `startRun` |
| 18 | POST `/api/v1/runs/{run_id}/cancel` | `cancelRun` |
| 19 | GET `/api/v1/runs/{run_id}/events` | `listRunEvents` |
| 20 | GET `/api/v1/runs/{run_id}/logs` | `listRunLogs` |
| 21 | POST `/api/v1/runs/{run_id}/preflight` | `triggerPreflight` |
| 22 | GET `/api/v1/runs/{run_id}/artifacts` | `listRunArtifacts` |
| 23 | GET `/api/v1/runs/{run_id}/artifacts/{artifact_id}` | `getRunArtifact` |
| 24 | GET `/api/v1/runs/{run_id}/artifacts/{artifact_id}/download` | `downloadRunArtifact` |
| 25 | GET `/api/v1/viewer-config` | `getViewerConfig` |
| 26 | GET `/api/v1/runs/{run_id}/browser-session` | `getRunBrowserSession` |
| 27 | POST `/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/derivative` | `prepareRunBrowserTrack` |
| 28 | GET `/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/region-summary/{generation}/{revision}` | `summarizeRunBrowserTrackRegion` |
| 29 | GET、HEAD `/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}` | `readRunBrowserTrackBytes`、`headRunBrowserTrackBytes` |
| 30 | GET `/api/v1/runs/{run_id}/qc-metrics` | `listRunQcMetrics` |

1.5 结果的 `listRunQcMetrics` 返回同代 `matrix_membership`。按 role 和可空 artifact_id 逐表读取，published 保留实际列序，excluded_trim 和 excluded_mapping 各附样本和 evidence_ids。跨矩阵状态不一致时，旧版逐项 membership 汇总为 unknown，逐表结果仍以该数组为准。度量的 value 为十进制字符串或 null。status 区分 measured、missing 与 not_applicable，缺值原因由 reason_code 给出。每项最多一个 source_artifact_id，多来源拒绝投影。

保留路径可按新控制面重实现 DTO，但不得在 UI 中恢复 Project/Catalog/Experiment 字段。旧 `agent/*`、`projects*`、`artifact-publications*`、`catalog/*` 和 result-context 路径全部移除。

**`validateWorkflow` 的两种显式模式。** `ValidationRequestV1` 在既有 `{config,options,samples}` 上增加 `mode:"shadow"|"issue_snapshot"` 及 `draft_id/base_revision/contract_sha256`。`mode` 为**显式必填**；缺失、null 或未知值必须在权限判定、Hook 调用和科学校验前以 400/422 失败关闭，服务端不得默认 `issue_snapshot`，也不得根据 Token scope 推断模式。CLI 的“默认 shadow”仅指客户端显式发送 `mode:"shadow"`。`shadow` 只做无副作用校验，Bearer 只需 `read`，响应 `snapshot_id=null,snapshot_sha256=null`，不得增加 `input_snapshots` 行或改草稿；MCP `validate_inputs` 固定使用此模式。`issue_snapshot` 需要浏览器写权限或 Bearer `draft`，在同一事务重查当前 Draft revision/contract，成功才签发快照。S2 `input_snapshots.canonical_payload` 的版本化信封必须包含并绑定 `source_draft_id/source_draft_revision/contract_sha256`，无需新增表或列。两种模式都返回相同 `valid/issues[]` 科学结果，只有签发模式的快照字段非空。受控样本输入校验成功时，两种模式均附 `samplesheet_sha256`，值为按 Pack 原生列序输出的 UTF-8 样本表原字节摘要。该字段不公开原生路径。两种模式均按草稿修订的原始行序核对每行已确认的样本、文库、lane、layout 和两个读端。即使样本名相同，跨 lane 交换单端或整对也返回 `valid=false`，不附样本表摘要，不签发快照。

`createRun` 消费快照时在**同一写事务**重读快照和当前 Draft；对尚未创建 Run 的新请求，只有 `source_draft_id/source_draft_revision/contract_sha256` 与当前草稿一致、快照未过期且 ACL/参数防火墙通过才可创建。任一项失配返回 `409 SNAPSHOT_STALE`，Run 和 Attempt 增量均为零。已消费快照的同 create_key/同快照幂等重放只返回原 Run，即使草稿后来前进也不创建第二个 Run；草稿在 Run 创建后继续修订不影响已锁定的 Run。既有 `create_key` 仍提供同请求幂等；Agent 采纳或人工编辑使 revision 前进后，旧 snapshot 不能用新 create_key 绕过新鲜度检查。

**`startRun` 增加请求体，不增加路径。** 首次启动与同 Run 续跑复用同一操作：

```text
StartRunRequestV1 = {
  schema_version:"run-start-v1", mode:"initial"|"resume",
  expected_run_revision:N, operation_key:ID,
  parent_attempt_id:ID|null, cache_envelope_sha256:H|null
}
```

`initial` 要求 Run `planned`、无活动 Attempt，parent 和 envelope 均为 null；`resume` 要求 Run `retryable`，parent 指向同 Run 已排空 Attempt，envelope 与当前缓存一致，并执行 S2 `ReserveResume` 的 `ready -> held`、epoch 和清场检查。浏览器需执行 ACL，Bearer 需 `execute`。服务端以 `(run_id,operation_key)` 绑定请求 canonical 摘要：同键同请求重试返回原 Run/Attempt，科学启动增量为零；同键异请求返回 `409 IDEMPOTENCY_CONFLICT`。不同键并发竞争只有一个新 Attempt，失败者得到当前 revision 的 409。响应明确 `run_id,revision,state,active_attempt_id`，客户端不得自行推断 Attempt。

### 4.2 五条新工作台路径 / 7 operations

| 方法与路径 | operationId | 契约与失败语义 |
| --- | --- | --- |
| GET、PUT `/api/v1/workflows/{workflow_id}/intake-draft` | `getIntakeDraft`、`putIntakeDraft` | 每用户每 Pack 一份 `IntakeDraftWorkbenchV1`；PUT 携 `base_revision + contract_sha256` CAS。空初始稿可 reset。revision 失配 `409 REVISION_CONFLICT`，契约失配 `409 CONTRACT_CONFLICT`。 |
| GET、POST `/api/v1/intake-scans` | `listIntakeScanRoots`、`createIntakeScan` | GET 允许的 roots；POST 有界、可游标分页扫描。仅返回 opaque `file_ref`、根相对展示路径、大小和 mtime，不返回绝对路径。 |
| GET `/api/v1/runs/{run_id}/task-evidence` | `getRunTaskEvidence` | 按 Attempt、样本、execution 过滤与游标分页；返回正交 execution/attribution、`next_cursor/complete/issues`。 |
| GET `/api/v1/runs/{run_id}/generations` | `listRunGenerations` | 列出获准的不可变代及当前投影，不把磁盘目录名当赢家。 |
| GET `/api/v1/runs/{run_id}/generations/{generation_id}/handoff` | `getRunGenerationHandoff` | 返回 canonical `bundle_json`、摘要和 argv；错代拒绝，已回收 `410 GONE`。 |

配对算法、Attempt 下拉、WebCrypto、JSON Blob 下载不新增路径。Handoff 的 bundle/artifact/QC/track 仍固定同一 `generation_id`，不得引入 `artifactgen-*`/`qcgen-*` 平行 URL。

### 4.3 一条可选 Agent 路径 / 1 operation

`POST /api/v1/agent-slots/{slot_id}/runs`，operationId `runAgentSlot`。这是 **35 paths / 40 operations 核心契约之外的 1 path / 1 operation 可选项**；核心关闭 Agent 时仍严格为 35/40，启用后为 36/41。仅在同机 Sidecar 同源透传拓扑启用时挂载；请求为 AG-UI `RunAgentInput`，响应 `text/event-stream`。Orval 可生成 DTO，但流式调用由 AgentDock 原生客户端负责，不能经通用 JSON mutator 缓冲整个 SSE。

`GET /api/v1/viewer-config` 扩展：

```ts
interface AgentSlotDescriptor {
  slot_id:string;
  display_name:string;
  protocol:'ag-ui-v1';
  transport:'same_origin_relay'|'browser_direct';
  endpoint_url:string;
  capabilities:{intake_patch:boolean;evidence_explain:boolean;handoff_guide:boolean};
}
```

未启用 Agent 时 `agent_slots:[]`，路由不存在且前端隐藏入口。`same_origin_relay` 的 `endpoint_url` 必须由服务端固定为同源 `/api/v1/agent-slots/{slot_id}/runs`，slot_id 与描述符一致，绝不能把 `upstream_unix_socket` 或上游 loopback 地址暴露给浏览器；`browser_direct` 也只能返回 §7.2 已白名单的精确 loopback Origin 加固定路径，前端对两种描述符逐字校验。总数严格为 **30+5+1=36 paths，33+7+1=41 operations**；CI 脚本必须同时计数 HTTP HEAD，避免把 41 误算成 40。

## 5. 通道一：`helixweave --json` 与 Agent Skills

下表列出面向 Agent 的 CLI 契约。`--json` 将成功结果或结构化领域拒绝写入 stdout，日志和进度写入 stderr。退出码约定为 `0` 成功、`2` 科学/Schema 校验失败（含 `Issue.path`）、`3` 鉴权或 scope 不足、`4` revision/状态机 409、`5` 资源不存在或离线环境缺件。其他内部 panic/异常不得伪装成科学拒绝。

| 能力 | 命令面 |
| --- | --- |
| 发现 | `doctor --json`、`pack list --json`、`pack search <词> --json`、`pack refresh --json`、`pack schema <pack_id> --json`、`ref list <pack_id> --json` |
| 本地首次配置 | Linux 包的 [`init <新目录> --json`](workflow-library-and-configuration-spec.md#3-管理员准备成员复用) 在本机生成私有草稿。成功时 `ok=true`、`ready=false`。只在本地 CLI 返回配置路径、`filled`、`detected`、`pending` 和 `next`，不经站点 API 或 MCP。 |
| 扫描/草稿 | `intake roots --json`、`intake scan (--root <root_id> [--workflow <pack_id>] 或 --file <request.json>) [--prefix <dir>] [--cursor <c>] --json`、`draft get <pack_id> --json`、`draft put <pack_id> --if-revision <rev> --contract-sha256 <sha256> --file <draft.json> --json` |
| 校验 | `validate <pack_id> --file <req.json> --json` 默认 shadow；显式 `validate <pack_id> --file <req.json> --issue-snapshot --if-revision <rev> --contract-sha256 <sha256> --json` 才签发快照 |
| 证据 | `run list/get --json`、`run evidence <run_id> [--attempt <a>] [--status FAILED] --json`、`run logs <run_id> --artifact <log_id> [--tail 200] --json` |
| 交接 | `bundle list <run_id> --json`、`bundle handoff <run_id> [--generation <g>] --raw-canonical` |
| 显式执行 | `run submit <pack_id> --snapshot-id <id> --confirm-snapshot <sha256> --json`、`run cancel <run_id> --json` |

多流程站点可用 `helixweave pack list` 和 `helixweave intake roots` 核对 ID。例如 `helixweave intake scan --root intake --workflow extra-count`。CLI 将 `workflow_id`、`root_id` 和 `view=groups` 直接交给扫描接口，续页附原游标，省去每页的 `getIntakeDraft`。MCP 的 `scan_intake_files` 在 `body` 中只需提供 `workflow_id` 和 `root_id` 即可开始扫描。Web 继续发送编辑中的草稿 ID、修订和契约摘要。定位和冲突处理见[分组扫描约定](sample-source.md#大批量文件与已保存样本)。省略流程时保留单流程的文件分页。站点拒绝未指定目标的请求时，CLI 保留 `INVALID_REQUEST` 并提示选流程的示例，不代选。

`--file` 使用显式请求，不能与 `--root` 或 `--workflow` 并用。两种模式均可用非空 `--prefix`、`--cursor` 覆盖对应字段。续页保持流程、根和相对目录不变，原样传入 `next_cursor` 直到为空。草稿修订或契约变更后，旧游标必须失败。丢弃旧页，去掉游标重新扫描。

`run evidence` 的 `--status` 忽略大小写。CLI 将有效值转换为 `TaskExecution` 枚举的大写形式后传给 `execution`，省略时不筛选。枚举外的值在发出请求前返回 `INVALID_EXECUTION_STATUS`，退出码为 2。

表中的站点客户端命令映射到受权 API，复用服务端的科学校验。`--raw-canonical` 原样输出服务端字节，禁止重序列化。`run submit` 需要执行权限，必须确认具体快照。

### 保留设置并更换输入

**首项随包任务（IRENE-301）。** 候选 `d1f8c903` 的 MCP 已有换输入提示和工具，Web 支持导入提案。该版未收录 Skill。自 `f4022799` 起，Linux 归档收录一个 Skill，放在 `skills/helixweave-author/SKILL.md`，由用户或客户端按需[载入](../../packaging/linux/README.md#保留设置换一批输入)，不写入用户主目录。`helixweave-diagnose` 和 `helixweave-handoff` 仍在规划中，待首项任务在真实客户端可发现、可复用后再评估。

- **Prompt 与 Skill 共用一份任务说明。** 支持 Prompt 的客户端可按需发现并获取 §6 的提示。只支持 Tools 的客户端可由用户提供 Skill 正文，按同一步骤调用工具。说明只交代任务、操作顺序和停止条件，参数约束与授权由 Pack 契约和 Go 服务判定。外部客户端管理模型、凭据和会话。HelixWeave 无需配置厂商账号、AG-UI 或 ACP。
- **默认停在提案。** 对同一工作流已保存的草稿，保留设置和显式默认值（含 `0`、`false`），整批替换输入并列出新增、移除、修改和保留的内容。只追问缺项和歧义，不猜配对或继承旧输入绑定。交回可导入 Web 的整份提案后停止。不得直跑引擎、直写数据库或读取宿主私有路径。
- **手动路径始终可用。** 在已获准编辑的草稿上，无工具时可[手动换表](workflow-library-and-configuration-spec.md#31-站点目录与草稿决策)。有提案时用 **Import proposal** 查看差异，整份拒绝或采纳。采纳只保存草稿，随后按 [Web 新建运行](#web-新建运行)另行准备和启动，原运行保持不变。

## 6. 通道二：内置 `helixweave mcp`

内置 MCP 使用 `modelcontextprotocol/go-sdk/mcp` 和 `stdio`，默认 `--mode draft`。受控 loopback Streamable HTTP 属可选设计。Tools 调用既有授权 API，按模式与令牌范围的交集注册，未获准的工具不出现在 `tools/list`。每次请求仍受服务端权限检查。单次响应硬上限 **64 KiB**，经统一 RedactionPolicy；日志摘录上限 **32 KiB**。

同时具备读和提案权限时，`prompts/list` 提供 `reuse_settings_replace_inputs(workflow_id)`。`prompts/get` 只返回说明，不授予权限。无论从何处获取任务说明，先用 `get_pack_contract` 核对所选流程。只读条目到此停止。再用 `get_intake_draft` 读取同一工作流的草稿。初稿未保存、契约不符、Pack 或参考绑定待确认时停止并说明原因。满足条件后用一次 `propose_intake_draft` 预览整批替换，返回原样的 `proposal` JSON 供人工审核。

**从外部 Agent 带回提案（IRENE-208）。** 用户可在当前输入草稿粘贴 MCP `propose_intake_draft` 的结构化结果或其中的 `intake-patch-v1` 提案。仅解析 JSON，结果外层需明确要求人工批准。服务端预览与采纳共用 OpenAPI 中 IntakePatchV1 的 1 至 100 条命令约束，超出上限返回 PATCH_LIMIT_EXCEEDED。批量增删按命令计数，手工编辑沿用原规则。忽略外部预览和说明，由当前草稿已有的补丁校验与差异组件核对身份、版本、字段和操作，显示实际改动。无须启用侧栏或连接外部模型。粘贴、预览和放弃不写草稿。仅用户明确应用后才通过已有版本保护保存。待保存、本地冲突、过期或跨草稿提案不可应用。不会签发或启动执行。验收包括真实接口返回、伪造预览、过期版本和放弃。

**从文件带回提案（IRENE-208）。** 在 Import proposal 中可以选本地 JSON 文件代替粘贴。选择文件只填充可编辑文本，用户仍需预览并明确采纳。两种输入共用同一个大小限制、解析、草稿审核和写入入口。不上传文件、不保留本机路径、不启用侧栏服务。取消选择保留当前文本。读取中不允许误用旧内容，迟到的结果不覆盖新输入。读取错误有明确提示，仍能改用粘贴。验收含正常文件、同一文件重选、错误内容、超限、取消、手工替换和过期版本。

**更换输入时查找参考（IRENE-208）。** `reuse_settings_replace_inputs` 仅在 `sample_schema` 声明逐行 `reference_id` 时为新行查找参考。使用当前工作流 `get_pack_contract` 已授权的可用修订，按需用返回的游标续页，精确核对新输入指定的修订号。缺失、歧义、不可用或查询不完整时先澄清，不能猜测同名版本、沿用旧行或挪用另一工作流的目录。未解决前不提案。固定参考沿用现有确认规则。验收包含同名多修订、续页、不可见修订与一次只读预览，结果与手填核对。

**站点固定参考变更。** 活动包的 Schema 响应以 `bound_reference_profile_revision_id` 返回站点当前固定修订。无固定绑定时返回 null。此字段属于当前站点，不参与表单摘要。首次保存前，草稿 ID 同时绑定所有者、工作流、包锁和固定参考版本。固定版本变化后，旧手填和旧提案均返回 409，须重读并重新预览。已保存草稿的 ID 和修订号在读取时保持原样。固定修订不一致时，拒绝普通保存、补丁预览和采纳旧绑定。带草稿的预校验与快照签发均返回过期冲突。工作台显示原值和当前值，本人沿用确认入口，提交当前锁、当前参考修订和所读草稿修订，成功只写入一次。旧客户端仍可手填当前有效修订。逐行参考继续按对应 Pack 的输入契约处理。

### 6.1 8 个只读 Tool + 1 个草稿提案 Tool + 2 个执行 Tool

| Tool | 最低模式 | 映射与边界 |
| --- | --- | --- |
| `list_packs` | read-only | `GET /workflows/`。从空参数开始，将响应顶层 `next_cursor` 原样作为 `cursor`，至空值为止。仅续读当前账号的稳定目录，目录或账号变化后从首页重新读取。每页保留默认环境、公开交付声明及当前账号可读的草稿摘要。仅超出响应预算时缩小页长，读取失败直接报错。未传分页参数的 HTTP 与 CLI 保持原有完整清单和响应形状。 |
| `get_pack_contract` | read-only | 按 `workflow_id` 返回详情、Schema、契约摘要和获准参考资源。可选 `cursor` 取自同一工作流的 `listCompatibleReferenceProfiles.next_cursor`，只翻参考资源页。切换工作流时从首页开始。单页包装后超过 MCP 消息上限时仅缩小参考页重取，使用实际返回的游标。 |
| `scan_intake_files` | read-only | `GET/POST /intake-scans`。目录分组可用工作流或显式草稿定位（IRENE-585）。保留 prefix、cursor、opaque ref 与既有消息预算。 |
| `get_intake_draft` | read-only | `GET .../intake-draft`；含 revision/contract SHA。 |
| `validate_inputs` | read-only | 固定调用 `validateWorkflow` 的 `mode:"shadow"`；返回 `valid/issues[]`，不持久化 snapshot、不改草稿。调用前后 `input_snapshots` 计数不变。 |
| `get_run_evidence` | read-only | 传 `run_id` 和可选的 `attempt_id`，返回 `getRun` 与 `getRunTaskEvidence`，保留 execution/attribution，不猜样本。续读时保持原 `run_id`，固定首屏 `getRunTaskEvidence.attempt_id`，将上一页的 `getRunTaskEvidence.next_cursor` 原样传为 `cursor`。只翻任务证据，超限时缩小该页重取。`next_cursor` 为 `null` 时停止，仍须检查任务证据的 `complete` 和 `issues` 判断是否完整。 |
| `read_task_log_excerpt` | read-only | artifact/log 引用 Range；≤32 KiB，剥离私有绝对路径、环境值和敏感键。 |
| `inspect_bundle_handoff` | read-only | generations + handoff + qc-metrics；固定 generation，canonical 文本按字符串返回。 |
| `propose_intake_draft` | **draft** | `PUT .../intake-draft`。提案须沿用原草稿的 `draft_id` 和 `contract_sha256`，将 `base_revision` 设为原草稿的 `revision`。任一失配返回 409。此工具仅预览（`requires_human_approval=true`），用户在工作台确认后才保存草稿，不启动运行。 |
| `submit_validated_run` | **execute** | 仅显式开启且获准时注册。要求已签发的 `snapshot_id` 与 `snapshot_sha256`。客户端声明支持 elicitation 时先请求人工确认，未确认则停止。 |
| `cancel_run` | **execute** | `POST /runs/{id}/cancel`；发布中诚实返回 `409 PUBLISH_IN_PROGRESS`。 |

只读 Tool 标 `readOnlyHint:true/openWorldHint:false`；草稿 Tool 标非只读、非破坏、幂等；execute Tool 标破坏性并按语义标幂等。HTTP 状态和 scope 仍由服务端最终执行，MCP annotation 不是安全边界。

#### 显式执行

`submit_validated_run` 与 CLI `run submit` 共用提交路径。取得创建回执后，状态为 `created` 时发起预检，到 `planned` 时可直接发起首次启动。该路径需要执行权限，不依赖 Web 的 **Start run** 按钮。客户端未声明 elicitation 时无额外确认，不能用该工具做预览或只准备。换输入任务不调用提交或取消工具，即使客户端持有 `execute` 权限。

### 6.2 四个只读资源模板

有 `read` 权限时，客户端可通过 `resources/templates/list` 发现以下模板，用 `resources/read` 读取。四项的 `mimeType` 均为 `application/json`。

- `helixweave://packs/{workflow_id}/workbench.schema.json` 返回 `getWorkflowSchema` 的结果，含契约摘要和配置、选项、样本三份 Schema。
- `helixweave://packs/{workflow_id}/intake-draft` 返回当前用户在该工作流的草稿。
- `helixweave://runs/{run_id}/task-evidence` 返回任务证据。
- `helixweave://runs/{run_id}/generations/{generation_id}/bundle.json` 返回指定代的 canonical JSON 原文本。

Resource 也执行 ACL、代 pin、64 KiB 限制或分页；canonical 大文档可返回受控下载引用，不能为塞入响应而重排或截断后仍标 canonical。

## 7. 通道三：AG-UI v1.0 网页插槽

### 7.1 极薄客户端与审批投影

`aguiStreamClient.ts` 约 90 行，使用原生 `fetch`、ReadableStream 和有界 SSE 帧解析；类型来自 `@ag-ui/core`，不引 rxjs/zod。校验消息大小、事件类型、顺序、取消和 EOF；断流只结束当前外部会话，不写草稿。

`RunAgentInput.context` 来自用户本次显式 ContextGrant：draft（id/revision/contract SHA/选中行）、evidence（run/attempt/task keys）或 bundle（run/generation/artifact IDs）。只发送脱敏元数据、opaque ref 和有界错误尾，不发送 Cookie、Bearer、API Key、FASTQ 内容或任意私有文件。

AgentDock 只把事件投影为文本、`DraftPatchCard`、`FailureDiagnosisCard`、`BundleHandoffGuideCard`。任何 state delta/custom event 都先进入 §3.5 隔离池；Evidence/Handoff 页工具集为空且拒绝修改提案。对话留在前端内存或外部 Sidecar，Go 不持久化聊天。

### 7.2 默认关闭与双拓扑

默认 `agent_slots.enabled:false`，CSP 保持 `connect-src 'self'`，不挂代理路由、不显示 Dock。开启后只允许以下一种精确拓扑：

1. **首选：同源无状态 ReverseProxy。** 运维声明 `upstream_unix_socket` 或精确 `upstream_loopback_url`。Go 标准库约 **75 LOC** 转发唯一 Agent path，支持单端口 SSH 穿透；请求体 ≤256 KiB，设置空闲流和总时长上限，不解析模型语义、不记录聊天。转发前强制剥离 `Cookie`、`Authorization` 和代理跳转头，固定上游，禁止用户 URL 形成 SSRF。代理不得跟随重定向；3xx 作为失败关闭，不作为浏览器导航。响应采用**默认拒绝的允许清单**：只转发 `Content-Type: text/event-stream`、固定写入 `Cache-Control: no-store`，以及必要的流控/错误元数据；必须剥离 `Set-Cookie`、`Clear-Site-Data`、`Location`、`Refresh`、其他响应 Set-* 头和所有 hop-by-hop 头。非 SSE 的 2xx Content-Type 同样拒绝。
2. **备选：浏览器 loopback 直连。** 运维只白名单精确 `http://127.0.0.1:<port>` 或 `http://[::1]:<port>` Origin，CSP 逐项加入，禁止 `*`、任意局域网或广域网直连。前端 `credentials:'omit'`，Sidecar 对 HelixWeave Origin 做显式连接确认和 CORS。

入站同源代理请求仍要求浏览器 HttpOnly Cookie + CSRF 和 Run/Draft ACL；剥离仅发生在出站上游。Sidecar 自己管理模型凭据，并可作为 MCP Client 使用 scoped token。AG-UI 仅提供可选网页交互，不另设审核或执行权限。只有真实客户端需要持续会话、取消等控制且现有通道无法满足时，才评估独立的仓外 ACP 适配器。Go 和浏览器不托管 ACP。禁止把裸模型 API 当作 AG-UI 替代品。

## 8. 双轨鉴权隔离与零 Agent 表

| 轨 | 凭据 | 服务端规则 |
| --- | --- | --- |
| 浏览器 | HttpOnly Session Cookie + CSRF | 所有写请求验证 CSRF、Session、用户状态和 ACL；SameSite/安全 Cookie 与 CSP 不放宽。 |
| CLI/MCP | Scoped Bearer Token，scope 为 `read/draft/execute` 位集 | 默认不授予 `execute`。`auth token` 省略 `--scopes` 时仅签发 `read`，换输入任务需显式授予 `read,draft`。每个路由重新检查 scope、ACL、用户 disabled 和过期时间。 |

**凡带 `Authorization: Bearer` 的请求，服务端强制忽略 Cookie。** 不允许 Bearer 失败后回退 Cookie，也不要求浏览器 CSRF 与 Bearer 叠加；混合请求只按 Bearer 主体和 scope 判定，从根本阻断凭据混淆。

Scoped Token 使用 S2 既有 `auth_sessions` 的 `session_id/token_hash/issued_at/expires_at/revoked_at` 持久边界：capability 的完整编码以**不可歧义、带版本的 `hw_pat_v1_` 前缀**开始，后接 session ID、不可歧义的 scope 位、过期和随机秘密；数据库只存**完整 token（含前缀）**的 SHA-256。Bearer 校验先要求此前缀，再比对完整 token 摘要，匹配后才采用其中的 scope，并与 DB 过期/撤销及用户状态取最严格结果。浏览器 Session Cookie 使用不同的 `hw_sess_v1_` 类型/版本编码；Cookie 轨也只接受该类型。双向类型检查无需 `kind` 列，不能通过改写明文 scope 提权，也不能把浏览器 Cookie 值当 Bearer 获得默认权限。通用鉴权审计写 S2 `security_audit_events`，不存提示词、模型响应或科学文档副本。

站点管理员用本地命令 `auth token` 签发令牌。CLI 的站点客户端命令和 MCP 通过授权 API 访问站点数据，禁止直连控制库。同源代理不向 Sidecar 暴露任一轨凭据。

默认令牌只有 `read` 权限，不能写草稿。即使使用 `mcp --mode draft`，此时也只列出 8 个只读工具，换输入提示不可用。`draft` 不含 Create/Start/Cancel，`execute` 仍需资源 ACL 和状态机许可。撤销、撤权和过期立即影响后续请求。已经启动的 Run 仍由 S2 仲裁，不能由 Sidecar 私自清理。

## 9. Go 规模评审与历史估算

现行规则见 [S3 的手写 Go 规模与评审](workflow-pack-and-hook-v1-spec.md#手写-go-规模与评审)。前端首载和整包体积仍按 §1.2 独立检查。

下表记录 G0 阶段估算。S3 基准为 **14,010 行**，已为 `rnaseq-downstream` 私有适配分配 0 行。三通道和双轨鉴权预计新增 575 行，`internal/bundle` 估算下调 160 行，合计净增 415 行。旧 Peri 专属运行时与胶水 **11,678 行**全部清退，不以新名字回到核心。

| 归属 | R5 基准 | 净增减 | 当时估算 | 主要内容 |
| --- | ---:| ---:| ---:| --- |
| `internal/httpapi` | 1,470 | +85 | 1,555 | viewer-config slots、精确 CSP、约 75 行 SSE proxy |
| `internal/auth` | 530 | +65 | 595 | Scoped Bearer、Bearer 忽略 Cookie、scope 审计 |
| `internal/pack` | 2,250 | 0 | 2,250 | 双草案编译、参数防火墙、通用约束 |
| `internal/hook` | 740 | 0 | 740 | 四动词与准入 |
| `internal/run` | 1,900 | 0 | 1,900 | 生命周期与发布/GC 仲裁 |
| `internal/runner` | 1,300 | 0 | 1,300 | 执行、resume、trace |
| `internal/bundle` | 2,030 | -160 | 1,870 | 新预算收紧；标准 Bundle，无私有下游特判，实际节省待 G1 度量 |
| `internal/proctree` | 700 | 0 | 700 | 两级清场 |
| `internal/safefs` | 790 | 0 | 790 | FD/卷/Range |
| `internal/sqlite` | 1,200 | 0 | 1,200 | WAL、事务、投影 |
| `internal/track` | 720 | 0 | 720 | 轨道与流式查询 |
| `cmd/helixweave` | 380 | +425 | 805 | 约 165 行 JSON CLI + 约 260 行 MCP |
| **合计** | **14,010** | **+415** | **14,425** | **0 新增 Agent SQLite 表** |

计数规则沿用 S3：gofmt 后生产 `.go` 物理行，含空行、注释、CLI 和手改生成物；测试、可重生 sqlc/OpenAPI、第三方、前端、Pack 声明和外部 Hook 分列。不得把通用业务移到 Sidecar 绕开计数。每个切片报告实际增量。审阅时优先查找重复 DTO 和 CLI 映射，保留必要的科学校验、样本归属、鉴权、清场和字节完整性检查。

## 10. v1.0 与后续分期

### v1.0 必做

1. 新设计系统、Packs/Runs/System Shell、五大界面和双主题；`createCspSafeValidator`、96 行虚拟表、扫描/TSV 配对对账、服务端草稿、409、条件防丢值。
2. TaskEvidence 正交矩阵、两点击日志、受控 resume/cancel；Handoff canonical 字节、Generation pin/410、QC 四区、Track 清单/Range/外链。
3. 36/41 OpenAPI、Orval 零漂移、blob overrides、许可扫描和体积门禁。
4. CLI `--json`、Scoped Bearer 和首项 `helixweave-author`。MCP 在读和提案均获准时提供 8+1 Tools、4 个只读资源模板及可选 Prompt，execute 仅显式开启并授权。
5. 默认关闭的 AG-UI AgentDock、同源 proxy 或精确 loopback 拓扑、三张审批卡、离线 Mock/SSE 夹具。

### v1.0 之后按需评估

外部文件只读预览后置。先考虑保留原始文本，未知归属标明“来源未记录”，不创建运行历史。有实际使用收益再评估大表引擎。比较历史运行前须能核对配置版本和指标定义，不对不同口径直接排名。

其余后置项包括隔离 `viewer.html` 的离线 igv.js 与 BEDPE 弧线、动态图形或代码插件、MCP 远端 OAuth 2.1、多 Agent 并行提案、持久多分支聊天、部分 patch op 采纳、三路协作合并、语音/附件、任意 generative UI、任务甘特/资源热图、百万行 Canvas 网格。任何自动提交/自动 resume 都不是 UI 开关可解锁的能力，必须另过执行权限设计。

## 11. G1/G2 可执行黑盒验收门禁

G1 在最小纵向切片取得实测证据，G2 从正式二进制、浏览器、CLI 和 MCP 入口复验。每项记录提交 SHA、命令、环境、输入夹具和实际结果；未执行项标 unverified，不得写成通过。

### 11.1 Schema、裁剪与 OpenAPI

- 锁文件安装后运行 Orval generate、TypeScript、Vitest 和相关 Playwright；生成后 `git diff --exit-code`。脚本断言 **paths=36、operations=41（含 HEAD）**，三个 blob override 保留，旧 Catalog/Agent/Project operationId/import 为零。
- 验证 `createCspSafeValidator` 使用真实锁定导出并处理 `$defs/prefixItems/if-then-else`，默认 Draft 7 不被浏览器接受、无远程 `$ref`、较低 Pack limits 可用；RJSF shadcn 与 React 18 实测，不兼容时验证 MIT 内联模板回退及对应 `@source` 切换。
- 对照裁剪账本检查无旧路由/全局 LIMS 字段，表征测试在断边前后保持保留科学逻辑；`sameOriginApiUrl` 迁移后 run-only viewer 与 Range 正常。

### 11.2 96 对 FASTQ 与条件/冲突

用 192 文件覆盖重复 lane、缺 R2、多候选、R1=R2、同文件冲突、同样本跨 lane 不一致、CSV 引号/逗号/CRLF。任何建议未经确认不得进入草稿。覆盖 `97.5`、安全/非安全 integer、`001`、空 number、boolean 注入和 `fastq_2:''`；排序/筛选后 `samples[i].<col>` 仍聚焦正确 `row_id`。

保存后刷新恢复；双标签页 409 零覆盖；“导出本地副本”只产生下载文件、服务端草稿数不变，加载最新稿后人工重放并重新校验 file_ref。contract SHA 改变拒绝静默恢复；导入隐藏值不丢，显式切换才清除且可 Undo；保存中断、断网和休眠恢复不丢最后一次已确认编辑。扫描分页、symlink 越根、file_ref 撤销和文件替换全部失败关闭。

对同一候选分别调用 shadow 与 issue_snapshot：两者科学 issues 相同，前者调用前后 `input_snapshots` 计数不变且 snapshot 字段为 null；后者只在 Draft revision/contract 匹配时签发。缺失、null 或未知 mode 必须在 Hook 调用前以 400/422 拒绝，快照数不变。签发后修改草稿，再 createRun 必须 `409 SNAPSHOT_STALE` 且 Run/Attempt 增量为零。`startRun` 分别覆盖 initial 与 resume 的 revision、父 Attempt、cache envelope 和 ACL；同 operation_key 同体重试只返回原 Attempt，同键异体及不同键并发均不多启动一个 Attempt。

配对正例只能应用服务端密封 proposal；伪造/未知 `pairing_proposal_id`、篡改 `proposal_digest`、跨 Draft/Scan 重放、TTL 过期及扫描后文件替换均在 PUT 前或有界校验中拒绝，草稿 revision 与科学行不变。

Web 验收用同一份合成草稿。仅预览、配对待确认、等待检查时编辑或切回输入，均不创建 Run。双击准备不能跳过警告确认。创建落库后截断回包，再模拟一次重试被拒和只读预览。恢复权限后重试只返回原 Run，快照签发一次，预检后 Attempt 仍为空。刷新不产生写请求，主动重新打开草稿再准备才可新建另一条。

### 11.3 恶意 Agent Patch 五类对抗载荷

对前端隔离池与 MCP/PUT 后端分别注入，要求双层均拒绝：

1. 伪造未扫描宿主路径、非法/未知 `file_ref`，或伪造/未知 `pairing_proposal_id` / `proposal_digest`；
2. 把字符串 `"001"` 篡成数字 `1`、清空 PE 必填 R2、注入 boolean/非有限数；
3. 向 `visibleWhen=false` 的隐藏字段写值，提交 Agent 禁止的 `clear_conditional`，或伪造 `confirmed:true` 绕过人工影响清单；
4. 使用过期 `base_revision` 或错误 `contract_sha256`；
5. 通过 AG-UI `STATE_DELTA` 修改 `snapshot_id/run_id/revision`，或在 Evidence/Handoff 页下发修改补丁，以及超限 patch。

拒绝、关闭 Dock、断流后的 draft PUT 和 create/start 请求数均为 0。合法采纳只产生一次条件 PUT，旧 snapshot 立即不能用于创建；409 不自动重放，绝不自动启动运行。

### 11.4 双轨鉴权、MCP 与 AG-UI

**换输入任务的验收证据（IRENE-301 / 303 / 208）。** 下列结果按实际验证范围记录，任一缺项均标明未验。

| 证据 | 能确认的范围 |
| --- | --- |
| 工具夹具 | 同一已保存草稿和输入，分别从 Prompt 和仅 Tools 路径取得等效提案。只读不能提案，预览与拒绝零写入，修订冲突不覆盖。只能据此确认工具行为 |
| 候选包收录 | 解开交付的具体版本，核对 §5 所列文件、内容与验收提交相符。作者自建包、构建成功或源码中有文件均不能证明该候选已收录 |
| 外部客户端实测 | 记录所用安装包、客户端及版本、任务载入方式、实际调用和追问。单列人工或夹具代演的答复与点击。由代理完成换输入并交回提案，在 Web 核对差异及采纳结果。对照相同权限、版本、输入下的手填配置、样本表和参考绑定，核实旧配对和文件绑定已清除。切换 Pack 后重新核对资源，不沿用先前提案 |

**正式签收要求**

- `read` Token 的 `tools/list` 不含 draft/execute Tool，直调写 API 为 `403 SCOPE_INSUFFICIENT`。`read,draft` 可按修订保存草稿并做影子校验，MCP 提案仅预览，人工采纳后才保存。该权限不能 Create/Start/Cancel。显式执行仍受 ACL 和状态机约束，提交须核对快照。
- 同时携带 Cookie 与 Bearer 时只按 Bearer 判定；Bearer 失败不回退 Cookie。浏览器写缺 CSRF 拒绝。把 `hw_sess_v1_` 浏览器 session cookie 值作为 Bearer 提交必须 401/403、不得按默认 scope 接受；反向把 `hw_pat_v1_` 放入 Cookie 也不得成为浏览器会话。代理上游捕获请求头，Cookie/Authorization 剥离率 100%，用户输入不能改变上游地址。
- 恶意上游分别返回 `Set-Cookie`、`Clear-Site-Data`、3xx `Location`、`Refresh` 和非 SSE Content-Type：代理不得跟随重定向，只允许安全响应头并固定 `Cache-Control: no-store`；浏览器原有 Cookie 逐字节不变，站点数据不被清除，页面不导航。
- 默认关闭时 CSP 恰为自源连接策略、Agent 路由 404、Dock 不可见；直连模式只放行精确 loopback，`credentials:'omit'`。未打开 Dock 的 chunk/订阅/Agent 请求均为 0。
- 至少两个真实终端/IDE Agent 通过 Skill + MCP stdio 完成 scan → draft CAS → validate，记录人工采纳与实际保存的修订。50 MB 含私有路径和 `API_KEY=secret` 的模拟日志只返回 ≤32 KiB 脱敏摘录，MCP 总响应 ≤64 KiB；未授权 Tool 不注册。
- AG-UI 离线桩覆盖分帧、跨 chunk CRLF、事件乱序、超大帧、取消、断流和 stale patch；Sidecar 收不到 HelixWeave 凭据，Go 无会话/提案新增表。

### 11.5 Evidence、Handoff、视觉与体积

真实 Nextflow 夹具覆盖 CACHED、FAILED、ABORTED、无 tag、跨 Attempt、超过 500 events；无归因证据不得映射样本，`FAILED+UNASSIGNED` 不丢失败语义，filtered 仅凭显式证据。两次点击到日志，大于 1,000 行跨夜日志断线续读无截断；resume/cancel 覆盖 `409 PUBLISH_IN_PROGRESS`、`reconciling`、`isolation_level/cleanup_scope`。

复制/下载 canonical bundle 的 SHA-256 等于响应摘要；历史代错配和 410 不跳新代；QC 四区与真实表头一致，Ready/Deferred/Unindexable 不错标。Playwright 覆盖 96 样本、410 墓碑、双主题键盘/读屏与状态非颜色单编码，实际测量 WCAG AA 对比度。

生产构建记录每 chunk gzip、dist 总字节和最终 Go 二进制增量：首屏 ≤650 KB、全量 <1.5 MB、CI 硬门禁 3 MB；许可扫描仅允许 MIT/Apache-2.0/ISC/BSD-3-Clause，非商用组件、SSPL 及其他强传染 copyleft 依赖、Windmill 源码/包和在线运行时资产均为零。依赖变更由 Go CI 的许可检查、构建产物 SBOM 与第三方声明门禁核验。
