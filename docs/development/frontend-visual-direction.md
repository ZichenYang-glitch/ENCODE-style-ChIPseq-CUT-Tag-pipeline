# HelixWeave 前端视觉方向与核心交互蓝图

**设计状态**　`Accepted`。适用分支为 `refactor/go-core`，G0 定义目标体验，G1 以真实构建和浏览器验收。工程契约、OpenAPI 与 Agent 安全边界见[前端与开放多 Agent 插件规范](../architecture/frontend-and-agent-plugin-v1-spec.md)，流程遵循[开发 SOP](development-workflow.md)。 维护者于 2026-12-11 批准方案 A：只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。

本文取代此前“Light theme only / 保留旧组件结构”的视觉探索。新方向不是给旧页面换肤，而是在保留科学契约和纯逻辑核的前提下重写信息架构与表现层。

## 1. 设计定位与原则

**Precision Scientific Instrument（精密科研仪器控制台）**：面向本地优先、离线可用的生信批处理，让研究者在同一张仪器台上完成 Pack 选择、批量录入、长作业排错和不可变结果交接。

1. **证据优先。** 状态、样本归属、QC 结论和代际身份均来自服务端证据；界面不猜样本、不伪造进度、不把缓存结果写成新计算。
2. **高密度、低噪声。** 使用 1 px 精细边框、4/6 px 圆角和克制阴影；禁止装饰性渐变、光球、营销卡片和卡片套卡片。
3. **长会话舒适。** 默认 Lab Day，提供 Dark Room 供跨夜监控；紧凑但不牺牲焦点、命中区和读屏语义。
4. **科学值不失真。** 数值、哈希、坐标、耗时和退出码使用等宽数字；canonical JSON 只按服务端原字节展示、复制和下载。
5. **写入都有边界。** 配对建议、Agent 提案、条件清除、续跑和取消均需明确反馈；危险操作不能由颜色、动画或默认按钮代替确认。

## 2. 应用壳与信息架构

桌面端使用精简左轨，只保留 **Packs / Runs / System**。`Catalog`、`Projects`、`Artifacts`、`Configuration Drafts` 不再作为页面、导航或路由存在。System 是轻量 doctor/账户区，不恢复 LIMS 或部署管理后台。

```text
┌──────────┬──────────────────────────────────────────────────────────────────┐
│ Packs    │ Environment Readiness Strip                         [⌘K] [Agent] │
│ Runs     ├──────────────────────────────────────────────────────────────────┤
│ System   │ 当前路由标题 / Run、Draft 或 Generation 身份                     │
│          ├──────────────────────────────────────────────────────────────────┤
│          │ 主工作区：Pack / Authoring / Evidence / Handoff / Tracks         │
│          │                                                                  │
│          │                                        AgentDock（按需，默认卸载）│
└──────────┴──────────────────────────────────────────────────────────────────┘
```

- 顶栏只放当前任务需要的身份和动作；环境条在 Packs 完整展示，在其他页保留可展开的异常摘要。
- `⌘K` 首版只负责 Pack、Run 和基础路由跳转，不做跨私有文件的全文索引。
- AgentDock 开关仅在 `viewer-config.agent_slots[]` 非空时出现；未打开时抽屉不占像素、不加载 chunk、不建立网络连接。
- 1280 px 及以上为一等工作台；较窄视口允许左右面板改为顺序区域和底部抽屉，但不得删除证据、状态文字或确认步骤。移动端深度编辑后置 v1.1。

## 3. 设计 Token 与字体纪律

Tailwind CSS v4 使用 CSS-first token。组件只消费语义变量，不在业务 TSX 中硬编码状态色。以下片段固定位于 `frontend/src/styles/index.css`；这些值是实现基线，G1 必须对实际前景/背景组合做自动对比度检查，而不是仅凭色板宣称合规。

```css
@import "tailwindcss";
@source "../../node_modules/@rjsf/shadcn";

@theme inline {
  --font-sans: var(--hw-font-sans);
  --font-mono: var(--hw-font-mono);
  --color-canvas: var(--hw-canvas);
  --color-surface: var(--hw-surface);
  --color-surface-inset: var(--hw-inset);
  --color-surface-selected: var(--hw-selected);
  --color-border-hairline: var(--hw-border);
  --color-border-strong: var(--hw-border-strong);
  --color-ink: var(--hw-ink);
  --color-ink-muted: var(--hw-muted);
  --color-accent: var(--hw-accent);
  --color-accent-ink: var(--hw-accent-ink);
  --color-focus-ring: var(--hw-focus);
  --color-status-published: var(--hw-published);
  --color-status-cached: var(--hw-cached);
  --color-status-running: var(--hw-running);
  --color-status-failed: var(--hw-failed);
  --color-status-filtered: var(--hw-filtered);
  --color-status-reconciling: var(--hw-reconciling);
  --color-status-unassigned: var(--hw-unassigned);
}

:root, [data-theme="lab-day"] {
  --hw-font-sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  --hw-font-mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
  --hw-canvas: #f8fafc; --hw-surface: #ffffff; --hw-inset: #f1f5f9;
  --hw-selected: #f0fdfa; --hw-border: #cbd5e1; --hw-border-strong: #64748b;
  --hw-ink: #0f172a; --hw-muted: #475569; --hw-accent: #0f766e; --hw-focus: #0369a1;
  --hw-accent-ink: #ffffff;
  --hw-published: #047857; --hw-cached: #0f766e; --hw-running: #1d4ed8;
  --hw-failed: #b91c1c; --hw-filtered: #92400e; --hw-reconciling: #6d28d9;
  --hw-unassigned: #475569;
}

[data-theme="dark-room"] {
  --hw-canvas: #0b0f14; --hw-surface: #111821; --hw-inset: #1a2330;
  --hw-selected: #0f2928; --hw-border: #475569; --hw-border-strong: #94a3b8;
  --hw-ink: #f1f5f9; --hw-muted: #cbd5e1; --hw-accent: #2dd4bf; --hw-focus: #7dd3fc;
  --hw-accent-ink: #0b0f14;
  --hw-published: #34d399; --hw-cached: #2dd4bf; --hw-running: #60a5fa;
  --hw-failed: #f87171; --hw-filtered: #fbbf24; --hw-reconciling: #a78bfa;
  --hw-unassigned: #cbd5e1;
}

@utility tnum { font-variant-numeric: tabular-nums; }
```

若采用内联 MIT RJSF 模板回退，删除上述 node_modules `@source`，改为 `@source "../components/rjsf";`，不得保留指向不存在包的扫描路径。

- **零 Webfont 体积税。** 不下载、不打包 Inter、JetBrains Mono 或其他在线字体；使用本机系统字体。图标使用按需引入的 Lucide 与文本几何符号，不用图标字体。
- **数值纪律。** SHA-256、task hash、文件字节数、QC 数值、退出码、行列号、基因组坐标、时间和 duration 必须同时应用等宽字体或 `tnum`；样本表数值右对齐，ID 左对齐。
- **密度。** 样本表默认行高 32 px，普通列表 36 px；面板间距 8/12/16 px，页面留白优先给证据区。输入控件视觉紧凑，但键盘焦点和指针命中区不得小于 24×24 CSS px。
- **焦点与控件边界。** 所有交互元素具有不被 `outline: none` 移除的 2 px focus ring；焦点颜色与相邻背景至少 3:1，正文和状态文字至少 4.5:1。`border-hairline` 仅用于结构分割线和网格线；输入框、下拉、复选框及表格焦点边界必须使用对比度 ≥3:1 的 `border-strong`。实心 accent 主按钮固定使用 `accent-ink` 前景（Lab Day 白字、Dark Room 深字），禁止 Dark Room 继续使用白字。

## 4. 状态双编码与基础组件

状态不得只依赖颜色。矩阵格可显示符号并提供文字 tooltip，抽屉和列表必须同时显示完整文字；读屏名称包含状态，不包含无意义的 Unicode 发音。

| 科学语义 | 符号 | 使用边界 |
| --- | --- | --- |
| Published / Succeeded | `●` | 本次计算成功或已封存不可变代 |
| Cached | `◎` | 仅所选 Attempt trace 明确报告的缓存命中 |
| Running / Publishing | `◔` | 执行中或发布中；发布中取消显示 `409 PUBLISH_IN_PROGRESS` |
| Failed / Blocked | `✕` | 进程失败、校验阻断、配对冲突或能力不准入 |
| Filtered Upstream / Warn | `◆` | 有显式证据的上游过滤，或非阻断告警；两者文字必须区分 |
| Reconciling / Cancelled | `■` | 对账排空中或已确认取消；不能把“已发停止信号”画成已取消 |
| Unassigned / Neutral | `□` | 无样本归属、排队或中性信息；不能覆盖其正交执行状态 |

TaskEvidence 的 execution 映射固定为：`PENDING → □ Pending`、`RUNNING → ◔ Running`、`SUCCEEDED → ● Succeeded`、`CACHED → ◎ Cached`、`FAILED → ✕ Failed`、`ABORTED → ✕ Aborted`、`INTERRUPTED → ■ Interrupted`、`UNKNOWN → □ Unknown`；Run 的 Reconciling/Cancelled 同样使用 `■`，但必须显示各自完整文字。G1 用等尺寸内联 SVG 几何图元实现这些符号，`aria-hidden="true"` 配显式读屏状态文字，避免紧凑格中的系统字体缺字或跨平台形状漂移。

核心科学组件保持薄且可复用：`StatusPill`、`IssueLink`、`DigestCopy`、`GenerationPinBanner`、`EmptyStringBadge`、`CanonicalCodeBox`、`CodeCommandCard`。shadcn/Radix 原语负责焦点、dialog、sheet、tabs、tooltip 等通用行为；科学组件不得另造一套状态事实。

通知分级：自动保存和复制结果用非阻塞 toast；409 草稿冲突、陈旧 Agent Patch、条件清除和 410 代墓碑必须留在页面内，不能只用会消失的通知。动画只用于表示真实进行态，遵循 `prefers-reduced-motion`，不得用无限脉冲掩盖失联。

## 5. 界面一：Workflow Packs 与环境就绪

路由为 `/workflows` 和 `/workflows/:workflowId`。页面先回答“这个 Pack 现在能否在本站运行”，再让研究者进入录入。

**Environment Readiness Strip** 聚合 doctor 的当前事实：容器就绪数（如 Apptainer `34/34 .sif`）、`isolation_level`（`cgroup_v2` 或 `subreaper_pgid`）、`cleanup_scope`、参考基因组可用性、受控 intake 根目录数。异常可展开到具体原因；不使用笼统“环境正常”替代缺件列表。

Pack 卡片显示名称、上游及锁定版本、引擎、Tier 1 Standard / Tier 2 Qualified、声明 Hook、离线/参考就绪状态。存在当前用户的服务端草稿时显示样本数、更新时间和 **Resume Draft**；主操作只在所需准入通过后为 New Run，否则为 Inspect Readiness。筛选仅覆盖 Tier 和 Ready，搜索不读取私有输入内容。

验收焦点：缺失参考或 SIF 时在进入 Authoring 前可见；清场降级明确显示；草稿恢复与新建不会互相覆盖。

## 6. 界面二：Run Authoring 与 96 对 FASTQ 工作台

路由为 `/workflows/:workflowId/new-run`。加载 Schema 和草稿后显示 **Inputs → Review**，顶部保留保存状态和修订号。**Inputs** 编辑样本与工作流设置。**Review** 显示修改摘要和固定操作区，主按钮为 **Prepare run**，也可选 **Check only** 单独预览。警告和断线时在原处显示确认或重试动作。**Start run** 只在运行页就绪后出现。详见[新建运行契约](../architecture/frontend-and-agent-plugin-v1-spec.md#web-新建运行)。

### Config 与条件字段

采用 `nf-core/launch` 的降噪范式：左侧粘性分组大纲、参数搜索、**“仅显示核心与已修改参数（隐藏 N 个默认值）”** 开关。隐藏默认值只是视图过滤，不等于从文档删除。

- 初次挂载、YAML 导入和无关编辑均保留隐藏值；隐藏但存在的值在分组头和 Validation Tray 显示 `◆ Hidden value retained`，提供展开和显式清除。
- 只有用户把控制条件从真改为假时，才列出将清除的字段并要求确认；整组清除是一个可 Undo 的命令。
- 重新开启条件只按 Schema default 初始化，不暗中恢复旧科学参数；需要恢复时使用 Undo。
- Form / YAML / Split 是同一文档的视图，不允许各自维护科学值。

### Samples 与人工配对对账单

样本区使用原生 DOM 的虚拟化电子表格，冻结身份列，支持方向键、Tab/Shift+Tab、显式 fill-down 和 TSV 多格粘贴。批量操作先显示影响行数；排序、筛选和虚拟滚动不改变稳定 `row_id`。

字符串编辑态保留 `"001"`；SE 的 `fastq_2: ''` 以 `<"">` 明示，不能像缺失单元格一样省略。数值列仍显示用户原字符串，Review/Validate 前才按声明类型归一化。只读 const、非法值和错误单元格均具有文本/ARIA 标记。

扫描只显示受控根相对路径、大小、mtime 和不透明 `file_ref`。扫描或 CSV 的结果先进入独立 **Pairing Reconciliation Sheet**，分为新增、修改、未匹配和歧义；以下情况阻断确认：重复 sample+lane、R1=R2、PE 缺 R2、多候选、同一文件跨冲突行、同样本跨 lane 属性不一致。系统不按文件名静默合并 lane。用户点击 **Apply Confirmed Pairs** 后才进入草稿；此后任一身份单元格改变都会令配对确认失效并要求重新对账。

### 保存、冲突与 Issue 双向定位

自动保存使用 500–800 ms 防抖和 revision CAS。刷新、休眠恢复和断网重连先比较服务端 revision；409 出现常驻冲突条，展示本地/服务端差异，提供“加载服务端稿”和“导出本地 JSON/YAML 副本”，禁止 last-write-wins 或自动覆盖回写。导出只保存备份文件，不创建第二份服务端草稿；加载最新稿后由研究者人工重放所需编辑并重新校验 file_ref。`contract_sha256` 变化时拒绝静默恢复，只允许只读导出备份。

`Issue.path` 如 `samples[40].fastq_2` 可聚焦目标单元格，目标格也能反向定位对应 issue；`config.salmon_index` 跳回相应分组。定位按稳定 `row_id` 映射，不能把当前排序下标当持久身份。Review 只发送归一化副本，不回写改变用户看到的字符串。

## 7. 界面三：TaskEvidence 两点击排错

路由为 `/runs/:runId?view=evidence`。Attempt 条、矩阵、Inspector 和长日志是独立数据视图，不从最多 500 条的 RunSnapshot 推导任务真相。

```text
Attempts [#1 ✕ Failed] [#2 ◔ Active · 42 ◎ CACHED]   Cleanup: cgroup_v2 · local_controller
Filters [✕ Failed] [◔ Running] [◎ Cached] [◆ Filtered] [□ Unassigned]   [Matrix | Table]
┌───────────────┬──────┬──────┬──────┬──────┐   ┌────────────────────────────────────┐
│ Sample/Process│ FQC  │ TRIM │ STAR │ MQC  │   │ Task Inspector                     │
│ CTRL_01       │  ◎   │  ◎   │  ◎   │  ●   │   │ execution=FAILED · exit=137        │
│ TREAT_21      │  ◎   │  ◎   │  ✕   │  ·   │   │ attribution=TAG · TREAT_21         │
│ LOWMAP_09     │  ◎   │  ◆   │  —   │  ·   │   │ [.command.err] [Open Full Log]     │
│ □ UNASSIGNED  │ 全局任务单独列出，绝不猜样本     │   │ [Ask Agent to Explain Failure]   │
└───────────────┴──────┴──────┴──────┴──────┘   └────────────────────────────────────┘
```

- `execution` 与 `sample_attribution` 正交。`FAILED + UNASSIGNED` 仍是失败任务，并进入 Unassigned 区；样本来源仅接受 trace `TAG` 或 Hook 明确证据。
- `FILTERED_UPSTREAM` 是显式 QC/发布证据叠加层，不是执行状态，也不能由“缺少 task 行”推断；证据缺失显示 `UNKNOWN`。
- 切换 Attempt 必须清空旧矩阵、日志流和筛选结果。`CACHED` 只来自所选 Attempt 的 trace，不能跨 Attempt 拼接成功。
- **第一次点击**单元格打开 Inspector，显示 process、task key、attempt、exit status、时间、归因来源及日志可用性；**第二次点击**日志名打开完整阅读器。URL 固定 run/attempt/task，刷新可恢复。
- 日志使用服务端引用和游标/Range 分页，支持 stdout、stderr、`.command.err`，断线后从最近确认游标续读；不把跨夜长日志塞入轮询快照。
- Resume 仅按服务端 `resume_eligible/reasons` 可用，确认卡列出父 Attempt、缓存身份和清场范围。Cancel 后展示 `reconciling`、`isolation_level` 和 `cleanup_scope`；遇到 `409 PUBLISH_IN_PROGRESS` 保留页面并解释，不自动重试。

## 8. 界面四：BundleHandoff 与基因组轨道

QC、Bundle Handoff、Genome Tracks 共享顶部 **GenerationPinBanner**，固定 `(run_id,attempt_id,generation_id,manifest_sha256)`。切换代会取消旧请求并重新核验每个响应身份；任何错代响应拒绝展示。已回收代显示 **410 GONE — Generation Reclaimed** 墓碑，保留原代标识和返回入口，绝不自动跳 `CURRENT`。

Canonical Vault 把 `bundle_json` 视为只读字符串：复制直接写原字符串，下载直接构造 Blob，禁止 `JSON.parse -> stringify`。HTTPS 或 localhost 下用 WebCrypto 对原字节计算 SHA-256，与 `bundle_json_sha256` 相符后才显示 Verified；不可用时明确标为“未在浏览器核验”，不伪报成功。

交接区显示服务端 `consumers[].argv[]`，不由前端拼宿主路径或 `join(' ')` 生成 shell。产物表按 `role / entity_level / unit / scaling / protocol` 过滤，清楚区分 per-sample `quant.sf`、`tx2gene.tsv`、merged matrices，以及 Hi-TrAC 原始 PET、cLoops2 中点对和已调用 loop anchors。

QC 对账固定四区：`published / excluded_trim / excluded_mapping / unknown`，并提示“告警不等于矩阵淘汰；真实表头才是成员真相”。`unknown > 0` 不应出现 Ready handoff。缺测显示 `missing/not_applicable + reason_code`，不画成零。

Tracks 区分：

- **Ready / Immutable**：`generations/<g>/tracks/<artifact_id>/` 中 data、index、provenance 同代封存，支持 Range 下载。
- **Deferred Cache / Non-Authoritative**：来自易失 `track_cache_root`，缓存消失不改变科学代。
- **Source Too Large / Unindexable**：显示具体 `reason_code`；`TBI_COORDINATE_RANGE` 不影响原始科学文件下载。

v1.0 提供 Track 清单、Range 下载和受控 `ExternalViewerLink`。v1.1 才可在隔离 `viewer.html` 懒挂载纯离线 igv.js，严禁传入会访问外网的托管 genome ID。

## 9. 界面五：默认关闭的 AgentDock

AgentDock 是可拖拽右侧抽屉，不是常驻聊天侧栏。标题明确当前插槽、协议和权限 `Read + Draft Patch Only`；上下文区逐项列出本次授权的 Schema、Draft revision、选中行、Task 或 Generation，声明“metadata only · 0 FASTQ bytes”。密钥和完整私有日志不进入浏览器上下文。

只提供三种标准卡片：

1. **DraftPatchCard**：按 Config 和稳定 `row_id + column` 显示 before/after、新增/删除行、影响数量和 Ajv2020 影子预检。绑定 `base_revision + contract_sha256`；过期即 `STALE_REVISION`，禁止应用。首版整包采纳或拒绝，不做部分 op 采纳。采纳只更新草稿并立即使旧 `snapshot_id` 失效，绝不自动 Create/Start Run。
2. **FailureDiagnosisCard**：严格分区“实证摘录”和“排查建议”。实证可跳回 `task_key / exit_status / .command.err`，建议不得伪装成日志事实；快捷动作只允许跳转或生成待审草稿修复。
3. **BundleHandoffGuideCard**：只读解释产物语义和单位，生成引用确切 `generation_id + manifest_sha256` 的指导或 argv 展示，不修改代内字节。

拒绝、关闭 Dock、断流均零草稿写入；Evidence/Handoff 上下文不接收任何状态修改提案。会话内容只在前端内存或外部 sidecar 中，HelixWeave 不新增聊天表。

## 10. 可访问性与 G1 视觉验收

- Lab Day 与 Dark Room 的所有正文、状态文字和交互组件满足 WCAG AA：正文 ≥4.5:1，大字/非文本关键图形 ≥3:1；色盲模拟下仅凭符号和文字仍可区分全部状态。
- 全程键盘完成 Inputs → Review → Evidence，能够核对设置、编辑样本并单独确认启动。dialog/drawer 有焦点圈定和关闭后焦点恢复，虚拟行聚焦不会滚动丢失，读屏能读出样本、列、错误和状态。
- Playwright 以 96 对 FASTQ 验证配对对账、`"001"`、`fastq_2:''`、排序后的 Issue 定位、双 Tab 409、条件清除 Undo；以 `FAILED+UNASSIGNED`、显式 filtered、跨 Attempt、大于 1,000 行日志验证排错。
- 以历史代、错代响应和 410 验证 GenerationPinBanner；复制/下载 canonical 文本的 SHA-256 与服务端摘要一致。
- AgentDock 未打开时相关 chunk 请求和网络订阅均为 0；打开后以离线 AG-UI 桩验收三卡和 stale patch，不依赖外网。
- 在 1280×800、1440×900、1920×1080 和较窄视口做截图复审；200% 缩放不遮挡冲突条、Issue Tray 或主要确认按钮。

这些均为 G1 待执行门禁，本 G0 文档交付不声称 TypeScript、Playwright、对比度或真实浏览器验收已经通过。
