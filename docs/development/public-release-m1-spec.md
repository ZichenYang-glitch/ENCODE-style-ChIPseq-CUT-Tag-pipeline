# M1 公开核心解耦与 v1.0 发布规范

- **状态**：`Accepted`
- **基线提交**：`0c4d817b`（分支 `refactor/public-core`）
- **关联工单**：IRENE-110 / IRENE-111
- **关联架构规范**：[Adapter SDK v1 规范](../architecture/adapter-sdk-v1-spec.md)

本规范定义 HelixWeave M1（Stage 1–4）除 Adapter SDK 本身外的四项工程与科学交付，以及最终导出纯 MIT 公开仓 `helixweave` 并放行 `v1.0.0` 的全部门禁条件。所有条款仅涵盖工程架构、许可证合规与科学可复现性验证。

---

## 1. 脚本化薄 CLI（`helixweave validate` / `helixweave run`）

### 用户行为

- 命令行用户或外部调度脚本从 `helixweave` 主入口（`src/encode_pipeline/cli/app.py`）执行：
  - `helixweave validate --workflow <id> ... --json`：校验输入并在标准输出打印结构化 JSON 结果（可执行工作流成功时返回不可变快照 `vsnap_*` ID 与规范化元信息；纯校验型或执行未就绪工作流成功时返回 `ok=true` 与 `snapshot_id=null`；失败时返回结构化 `Issue` 列表且以非零退出码退出）。
  - `helixweave run --snapshot <vsnap_id> --wait --json`：消费已校验快照创建并等待运行结束（`--wait` 期间收到 `SIGINT`/`SIGTERM` 时转发至平台取消流程并等待终止确认后退出），以单行/规范化 JSON 输出最终生命周期状态、产物列表与 QC 摘要指针。

### 设计与边界

- **严格复用快照与幂等消费契约**：
  - `helixweave validate` 复用 `ValidatedInputService`（`src/encode_pipeline/services/validated_inputs.py:159,200`）而非仅调用 `ValidationService`；对不支持执行就绪（`availability.execution != "available"`，L330–341）的工作流保留**纯校验成功但 `snapshot=None`** 的合法分支（返回 `ok=true`、`snapshot_id=null`）。
  - `helixweave run --snapshot <vsnap_id> --wait --json` 严格执行持久生命周期链路：**消费快照建单 → preflight 进入 `PLANNED` → 显式 `start`（`RunSubmissionService` / `POST /api/v1/runs/{run_id}/start`，`api/routes/runs.py:642`）→ 等待终态**，禁止绕过快照直接建单或跳过 `PLANNED` / 显式 `start`。
  - **幂等重放、过期边界与断线重试（对齐 `services/validated_inputs.py:720`、`persistence/repositories.py:491,543`、`test/api/test_routes_runs.py:357-390`）**：未消费且已过期的快照（`consumed_run_id is None` 且 `now >= expires_at`）被 fail-closed 拒绝；同一已消费 `snapshot_id` 配合相同请求参数（含 `tags`）重试建单时返回原 `run_id`（即使此时已超过原 `expires_at` 到期时间亦返回原 `run_id`，不误报过期或失败）；若更改 `tags` 重放则 fail-closed 返回 `VALIDATED_SNAPSHOT_REPLAY_CONFLICT`。CLI 在断线重连后使用同一 `--snapshot <id> --wait` 重试须续等同一 `run_id`，保证**最多派发一次（at-most-once dispatch）**。
- **子命令路由**：在 `src/encode_pipeline/cli/app.py`（L13–33）挂载 `validate`（对齐现有平台校验而非仅 ENCODE 专用 `cli/validate.py`）与 `run` 子命令，不破坏既有 `encode-*` 兼容入口与 `local_platform` 行为。
- **脱敏与退出码**：`--json` 输出严禁泄露宿主机私有路径、环境变量或原始异常堆栈，所有失败模式通过稳定错误码和退出码反映。

### 验收

- 给定合法输入调用 `helixweave validate --workflow <id> ... --json`：可执行工作流返回 `ok=true` 与 `snapshot_id`（`vsnap_*`）；纯校验型或未配置运行时的工作流返回 `ok=true` 与 `snapshot_id=null`；非法输入返回 `ok=false` 与非零退出码。
- 使用合法 `snapshot_id` 调用 `helixweave run --snapshot <id> --wait --json` 按“建单 → preflight 到 `PLANNED` → 显式 `start` → 等待”完成执行并返回终态与 `result_generations` / QC 标识；同一已消费 `snapshot_id` + 相同 `tags` 重试（含断线续等，且即使已过原 `expires_at` 到期时间）返回同一 `run_id` 且仅派发一次；更改 `tags` 重放触发 `VALIDATED_SNAPSHOT_REPLAY_CONFLICT`；传入不存在或未消费且已过期的快照被 fail-closed 拒绝；在 `--wait` 阶段发送 `SIGTERM` 可触发真实取消并返回已取消终态。

---

## 2. MIT 合规与 Viewer 解耦

### 用户行为

- 公开 Core 发行版与前端构建不再内嵌非商用组件或自带 28 MB 预编译静态产物；前端页面统一英文界面，不出现非商用授权横幅或硬编码中文提示。
- 在运行详情页与轨道面板中，当未配置外部查看器时，用户看到工作流中立的轨道元信息、制备状态与下载入口；当实验室环境配置了 `HELIXWEAVE_VIEWER_URL` 时，可通过可选外部扩展槽在独立 sidecar 查看对应轨道。

### 设计与边界

- **前端非商用依赖与大产物清理**：
  - 从 `frontend/package.json`（L40）移除 `"wuepgg": "62.0.2"`，并清理前端源码及测试中的 `wuepgg` 导入与声明（涉及 `frontend/src/viewer/ViewerPage.tsx`、`frontend/src/features/run-artifacts/GenomeBrowserPanel.tsx`、[`frontend/src/features/run-artifacts/wuepgg.d.ts`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/0c4d817b6aa59e9054da3600c8a8d2ccee900548/frontend/src/features/run-artifacts/wuepgg.d.ts)、`frontend/src/features/experiment-archive/ArchivedTrackViewer.tsx`、`frontend/src/features/experiment-archive/archiveView.ts`、[`frontend/src/viewer/local/contract.ts`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/0c4d817b6aa59e9054da3600c8a8d2ccee900548/frontend/src/viewer/local/contract.ts) 等）。
  - 移除 `frontend/src/viewer/ViewerPage.tsx`（L122–126）中的 `"WashU Epigenome Browser is included for non-commercial use."` 提示与 `/third-party-notices/wuepgg-62.0.2-LICENSE.html` 链接。
  - 从 Git 历史工作树及构建清单移除 [`src/encode_pipeline/frontend_assets/static/`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/0c4d817b6aa59e9054da3600c8a8d2ccee900548/src/encode_pipeline/frontend_assets/static)（当前约 `28M`，含 `14 MB` `viewer-*.js` 与 `wuepgg-62.0.2-LICENSE.html`）以及无用的重型前端基因索引拷贝（如与 Viewer 强绑定的 `mm10-gene-index.json` / `hg38-gene-index.json`），修改 `pyproject.toml`（L61–80）使静态资产不再作为巨型预编译产物直接入库。
- **清理硬编码中文**：
  - 清理 `frontend/src/app/AppShell.tsx:134`（`打开本地轨道`）、`frontend/src/features/run-artifacts/GenomeBrowserPanel.tsx:792,896`（`当前声明`、`叠加已授权运行`）及 [`frontend/src/viewer/local/LocalTrackPicker.tsx:206`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/0c4d817b6aa59e9054da3600c8a8d2ccee900548/frontend/src/viewer/local/LocalTrackPicker.tsx#L206) 中的中文硬编码文案，统一为英文产品文案。
- **保留后端中立轨道服务与命名去耦合**：
  - 保留 `src/encode_pipeline/api/routes/browser_tracks.py`、`src/encode_pipeline/services/browser_tracks.py` 与 `src/encode_pipeline/services/browser_derivatives.py` 提供的 tabix/bigWig 轨道数据与衍生服务。
  - 移除 `wash_u_type` 命名耦合（现存于 [基线轨道目录](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/0c4d817b6aa59e9054da3600c8a8d2ccee900548/src/encode_pipeline/adapters/browser/catalog.py#L66)、`src/encode_pipeline/api/browser_models.py:69`、`src/encode_pipeline/services/browser_tracks.py:473,537`、`src/encode_pipeline/services/archive_sealing.py:329`），重构为由 SDK `track_descriptors` 能力驱动的工作流中立轨道描述模型（如 `track_type` / `format`）。
  - 变更 API schema 后按 `AGENTS.md` 执行 `npm --prefix frontend run openapi:regenerate` 保持零漂移。
- **可选扩展槽 `HELIXWEAVE_VIEWER_URL`**：
  - 前端与配置层预留可选 `HELIXWEAVE_VIEWER_URL` 环境变量/运行时配置槽位；未配置时零外部请求、不渲染 WashU 组件；配置有效 URL 时允许实验室挂载独立非商用 WashU sidecar（具体 sidecar 镜像与部署不随公开仓分发）。

### 验收

- `frontend/package.json` 与 `frontend/package-lock.json` 中不存在 `wuepgg` 及其非商用传递依赖；前端源码扫描无中文硬编码字符；`npm --prefix frontend test -- --run`、`typecheck` 与 `build` 全部通过。
- `git ls-files src/encode_pipeline/frontend_assets/static` 为空。
- 未设置 `HELIXWEAVE_VIEWER_URL` 时，后端真实轨道接口 `GET /api/v1/runs/{run_id}/browser-session`（`api/routes/browser_tracks.py:58-79`）、`POST /api/v1/runs/{run_id}/browser-tracks/{artifact_id}/derivative`（L82–114）、`GET /api/v1/runs/{run_id}/browser-tracks/{artifact_id}/region-summary/{generation}/{revision}`（L117–152）仍返回工作流中立轨道描述；按响应返回的 `content_path` 和可选 `index_path` 访问字节路由 `GET /api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}`（`api/routes/browser_tracks.py:183,203`，其中数据请求 `{file_token}` 为 `revision`，索引请求为 `revision.tbi`）可正常读取可下载字节，前端正常渲染轨道目录与下载入口而不报错。

---

## 3. Peri 默认开关隔离与 Docker Compose 10 分钟快速体验

### 用户行为

- 公开默认部署启动后，Web UI 与 OpenAPI 文档不暴露 Peri / Agent 交互入口与运行动作按钮；新用户只需克隆公开仓库并执行一条 `docker compose up` 命令即可在单机拉起 Redis、API、Worker 与前端并完成一次示例运行。
- 已有实验室内部部署可通过显式开启特性开关继续启用 Peri/Agent 相关能力，且既有 SQLite 库可无缝迁移回读。

### 设计与边界

- **Peri 默认开关隔离（不动历史迁移链）**：
  - 引入显式特性开关（默认关闭，例如 `HELIXWEAVE_ENABLE_PERI=false` / `HELIXWEAVE_ENABLE_AGENT=false`）控制：
    1. `src/encode_pipeline/api/routes/__init__.py`（L39、L45）对 `agent_router`（`/workflows/{workflow_id}/agent/chat`）与 `peri_run_actions_router`（前缀 `/agent/authoring-sessions/{sid}/run-actions`，实际两个 `POST` 端点为 `/preview`（`peri_run_actions.py:76`）与 `/confirm`（L97）；注意基线 `L45` 已设 `include_in_schema=False`）的路由挂载，以及 `authoring_router`（前缀 `/agent/authoring-sessions`，`api/routes/authoring.py:57`）中的助理连接与对话入口（`api/routes/authoring.py:257` `POST /agent/authoring-sessions/{sid}/connection`、L285 `POST /agent/authoring-sessions/{sid}/turns`）；
    2. `src/encode_pipeline/api/main.py`（L314、L343）中 `authoring_bridge = load_authoring_bridge(...)`（owner bridge 装配）与 `app.state.agent_service = create_default_agent_service(registry=registry)`；
    3. 前端导航与工作台中的 Agent/Peri 面板入口。
  - **严禁删除或修改已有 Alembic 迁移链与 SQLite 历史表**（`20261110_16_agent_authoring`、`20261126_40_peri_bound_proposal_source` 等保持原样）；MCP 接口与 Agent 写操作留待 M2。
- **包资源自包含与版本锁放宽**：
  - `src/encode_pipeline/services/defaults.py`（L53–57）、`src/encode_pipeline/services/workflow_builds.py`（L238）与 `src/encode_pipeline/cli/local_platform.py`（L399）全部移除对 `docs/architecture/artifact-inventory.yaml` 的运行期硬编码路径依赖，统一走包内 `encode_pipeline.artifacts` 资源（`src/encode_pipeline/artifacts/catalog.py:12`）。
  - `src/encode_pipeline/cli/results_visibility_fixture.py`（L103–118、L189–192）解除对检出树 `pyproject.toml`、`src/`、`test/profiles/platform_worker_tiny/` 与 `docs/architecture/artifact-inventory.yaml` 的目录强依赖，改为使用随包分发的内置资源与配置。
  - `src/encode_pipeline/cli/local_platform.py`（L31–32、L46–50、L298–323）放宽 `LOCKED_PYTHON_VERSION = (3, 12)` 与 `LOCKED_SNAKEMAKE_VERSION = (8, 30, 0)` 精确版本锁为兼容区间检查，并以动态注册表替代固定 `EXPECTED_WORKFLOW_IDS` 顺序断言。
- **Docker Compose 10 分钟快速体验**：
  - 保留 Redis + RQ 架构，提供仓库根目录 `docker-compose.yml` 与免手动配置的单机初始化流程（自动迁移 SQLite、初始化队列并拉起 API/Worker/Frontend）。
  - 升级 `containers/Dockerfile.runner`（当前 L3–6 仅读取 `workflow/envs/runner.yml` 现场求解），改为基于现仓 `workflow/envs/` 下 20 份 Linux Conda `*.lock` 文件构建确定性 runner 环境。

### 验收

- 使用**已认证且有权限的合法主体/会话**分别验证开关开启前后（严禁仅用未定义前缀或 OpenAPI 缺席判断 404）：
  - 默认开关关闭时：`POST /api/v1/workflows/{id}/agent/chat`、`POST /api/v1/agent/authoring-sessions/{sid}/run-actions/preview`、`POST /api/v1/agent/authoring-sessions/{sid}/run-actions/confirm`、`POST /api/v1/agent/authoring-sessions/{sid}/connection` 与 `POST /api/v1/agent/authoring-sessions/{sid}/turns`（`api/routes/authoring.py:57,257,285`、`test/api/test_authoring_routes.py:250`）均不可访问（404 / 禁用），且 `app.state.authoring_bridge` 不装配活跃 owner bridge；
  - 显式开启开关后，上述授权端点与原有测试全部恢复可用。
- 将 Core wheel 安装到无 `docs/`、`test/`、`pyproject.toml` 检出目录的仓外干净环境中，从仓外目录启动 `helixweave` CLI 与加载前端资源，registry、validation、workflow build、results visibility demo 与静态资产加载全部正常工作，无 `FileNotFoundError` 或 `ModuleNotFoundError`。
- 在干净 Linux 环境执行 `docker compose up` 后可执行一次完整示例验证。

---

## 4. 公开数据双路径原生 CLI 等价验证（Result Parity）

### 用户行为

- 仓库提供可复现的公开数据等价验证脚本与配置，任何维护者或第三方评估者可在同一宿主环境分别使用 HelixWeave CLI（`validate` + `run --wait`）与上游原生 CLI（`snakemake` / `nextflow run`）运行相同公开样本并自动输出对比报告。

### 设计与边界（执行前预注册契约）

所有输入文件、参考注释、参数、对比指标算法与通过阈值必须在运行前通过版本化 parity manifest 固定，**严禁根据运行结果事后放宽容差**。双路径（HelixWeave CLI 臂 vs. 原生上游 CLI 臂）必须使用**完全一致**的输入 FASTQ、参考基因组/GTF/Blacklist、样本表、科学参数、容器/Conda lock 身份与 CPU/内存资源上限。

1. **ChIP-seq（Snakemake 路径）**：
   - **固定数据集与对齐输入**：ENCODE `ENCSR000DRZ`（GM12878 CTCF 双生物学重复）+ 对照 `ENCSR000DRV`（运行前在 parity manifest 中锁定具体 FASTQ accession/校验和、GRCh38 主基因组与 ENCODE blacklist、开启 `replicate_analysis=true`、`chipseq_idr=true` 及 `macs3` 窄峰参数）。
   - **对照对象**：HelixWeave CLI（`validate` + `run --wait`）vs. 原生 `snakemake` 直接执行相同 `workflow/Snakefile` 与配置。
   - **比对目标、算法与预注册阈值**：
     - **比对阶段**：逐样本峰（`macs3_peak`）、pooled 峰与 IDR 终峰（`idr_conservative` / `idr_optimal`）；
     - **Jaccard 与双向 overlap 算法**：对主染色体规范排序合并重叠区间（`bedtools merge`）后计算 exact-bp **merged-bp Jaccard** 与双向覆盖率 `overlap(A->B)`、`overlap(B->A)`；
     - **空峰集合处理**：parity manifest 预期非空的样本/阶段若任意一臂峰数为 `0`，直接判定失败（禁止 `0/0` 静默通过；单臂空峰 Jaccard 记为 `0.0` 并失败）；
     - **硬阈值**：merged-bp Jaccard `>= 0.999` 且双向 bp overlap `>= 0.999`；FRiP 分子（`reads_in_peaks`）与分母（`total_reads`，**严格保持 `scripts/calc_frip.py` L24–108 基于 `samtools view -c` 与 `bedtools intersect -u -abam ... | samtools view -c` 的 read-record 口径**）相对误差 `<= 1e-6`（确定性比对预期为 `0`）；mapped reads 整数差异 `= 0`；MultiQC 核心指标相对误差 `<= 1e-4`。
2. **Bulk RNA-seq（Nextflow 路径）**：
   - **固定数据集与对齐输入**：（a）`nf-core/rnaseq 3.26.0`（commit `e7ca46272c8f9d5ceee3f71759f4ba551d3217a4`）官方 `test` profile；（b）公开 `GSE52778` 轻量 2 样本子集 **`SRR1039508` 与 `SRR1039509`**（两臂共用锁定 GRCh38 FASTA/GTF 注释、默认 `star_salmon` 路由参数及完全相同的容器/资源配置）。
   - **资源限额可配置化**：将 `src/encode_pipeline/adapters/bulk_rnaseq/execution.py`（L78–80）当前写死的 `LOCAL_RESOURCE_LIMIT_CPUS = 4`、`LOCAL_RESOURCE_LIMIT_MEMORY = "24.GB"`、`LOCAL_RESOURCE_LIMIT_TIME = "2.h"` 改为可通过部署配置覆写（保持合理默认值），并要求两臂在同次对照中采用完全一致的 CPU/内存/时限配置。
   - **比对目标、矩阵匹配与预注册阈值**：
     - **目标矩阵与匹配规则**：比对默认 STAR+Salmon 产出的基因级定量矩阵（如 `salmon.merged.gene_counts.tsv`），按完整 `gene_id`（保留原始 ID/版本号并按字典序排序）与样本列（`SRR1039508`、`SRR1039509` 等）严格对齐；
     - **缺失行与异常值规则**：两臂基因集合对称差必须为 `0`（零缺失行、零多出样本列），任何 `NaN`/`Inf` 直接判定失败；
     - **硬阈值**：逐基因定量计数相对误差 `<= 1e-4`（接近零的低计数浮点值允许绝对误差 `<= 1e-2`；整数计数矩阵差异 `= 0`）；MultiQC 核心指标（比对率、重复率、链特异性比例）相对误差 `<= 1e-4`。
   - **硬性禁令**：**禁止用 `rapid_quant` 模式验收外推默认 STAR+Salmon 路径**；默认 STAR+Salmon 路径与可选轻量定量路径必须独立跑通并各自报告证据。
3. **跨机器等价摘要口径**：
   - 核对 `src/encode_pipeline/platform/result_generations.py`（L21、L64–84、L99–120）：当前系统仅对 `<= 16 MiB` 的有界 QC 源文本使用 `bounded-content-sha256-v1`，而大型产物路径可能使用基于底层文件描述符元数据的 `build_artifact_path_identity`（`descriptor-relative-path-sha256-v1`）。
   - 因此，**跨机器等价验证禁止直接比对 `result_generations` 的 `artifact_revision` 字符串**，必须由等价对比脚本对科学输出文件额外计算规范化内容摘要（去除时间戳、运行路径等非确定性头注释后计算 SHA-256 或按上述预注册数值容差比对）。

### 验收

- 两条路径均产出机器可读 JSON/Markdown 等价对照报告，显式记录两臂参数、软件/容器版本、规范化内容摘要、所有科学指标实测值与预注册阈值、以及平台封装运行开销；
- **失败退出契约**：任意一臂运行失败、预期产物缺失、空峰异常、基因行集合不匹配或任意指标超出预注册阈值时，等价对比脚本必须**断言失败并以非零退出码退出**（不得仅输出报告却返回退出码 `0`）。

---

## 5. 导出纯 MIT 公开仓 `helixweave` 的 `v1.0.0` 放行门禁

### 裁剪与导出清单

从 `refactor/public-core` 导出独立纯 MIT 公开仓库 `helixweave` 时，必须排除以下私有/非 MIT/历史目录与产物：

| 排除目标 | 基线核实位置 / 规模 | 排除原因 |
| --- | --- | --- |
| `scripts/peri_a0*` | `scripts/peri_a0`、`peri_a0_closeout`、`peri_a0_reproduce`、`peri_a0_revision` | 实验室内部 Peri A0 演练与固化脚本 |
| `docs/development/` | 历史交付日志、bug log 与内部规划文档 | 仓库历史过程记录（公开仓仅保留精简开发文档与架构指南） |
| `src/encode_pipeline/deployment/` 与 `test/deployment/` | 约 5.9 万行代码与 systemd/sudoers 模板（注：需先解除 `src/encode_pipeline/cli/app.py:10` 与 `src/encode_pipeline/frontend_assets/manifest.py:17-22` 对 `encode_pipeline.deployment` 的直接导入） | 实验室特定 Linux 宿主机运维部署系统 |
| [`src/encode_pipeline/frontend_assets/static/`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/0c4d817b6aa59e9054da3600c8a8d2ccee900548/src/encode_pipeline/frontend_assets/static) | 约 28 MB 预编译前端静态产物（含 `wuepgg`） | 含非商用组件且不应将大体积构建产物提交入源码仓 |

### `v1.0.0` 放行硬门禁（全部满足方可打 tag 发布）

1. **许可证与 SBOM 零污染**：生成前后端完整 SBOM 与 `THIRD_PARTY_NOTICES`，自动化扫描确认零 GPL/非商用（如 `wuepgg`）或未知许可证依赖进入公开源码、Python wheel 与容器镜像。
2. **候选 SHA 独立重跑 Gate**：在导出后新公开仓 `helixweave`（已裁剪 `deployment/`）的候选发布提交 SHA 上**独立重跑全部单元测试、契约测试与集成门禁**（严禁移记原仓库 `main` 或 `refactor/public-core` 早期 SHA 的测试结果）。
3. **裁剪后仓外启动、兼容与插件实测**：在新仓候选提交构建并安装 wheel 到**仓外隔离环境**，复验（a）在无源码检出树与无 `deployment/` 包条件下成功启动 `helixweave` CLI 并通过 `frontend_assets` 正常加载前端静态资源；（b）旧 SQLite 数据库升级、历史回读与失败恢复；（c）仓外独立插件 0-Core-Change 端到端及 `AdapterConformanceSuite`；（d）双路径公开数据原生 CLI 等价对照（断言全部通过）。
4. **干净 Linux 环境 10 分钟复现基准**：在一台无预置缓存的干净 Linux 主机执行官方快速启动指南并计时，**分别记录“冷下载拉取镜像/依赖耗时”与“环境就绪后启动运行耗时”**，确认就绪后交互与验证闭环符合 10 分钟体验目标。

---

## 6. 交接

- **Stage 0（已完成）**：本 Spec 经 `Tibo` 与 `kk` 复审并由维护者确认 `Accepted`，作为 Stage 1–4 实施与验收唯一基准。
- **Stage 1–4 实施映射**：
  - Stage 1：拆字节自锁、拔 `docs/` 与 `test/profiles/` 活依赖、放宽 `local_platform.py` 版本锁、升级 `Dockerfile.runner` 改读 20 份 Conda 锁与 Bulk 资源限额可配置；
  - Stage 2：SDK 落地与仓外插件端到端实测（见 [Adapter SDK v1 规范](../architecture/adapter-sdk-v1-spec.md)）；
  - Stage 3：薄 CLI、剥离 `wuepgg` 与中文 UI、Peri 默认开关与 `docker-compose.yml`；
  - Stage 4：公开数据双路径原生 CLI 等价对照、导出纯 MIT 公开仓并验证 `v1.0.0` 门禁。
