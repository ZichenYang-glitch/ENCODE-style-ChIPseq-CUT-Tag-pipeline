# Adapter SDK v1 规范

- **状态**：`Draft`
- **基线提交**：`0c4d817b`（分支 `refactor/public-core`）
- **关联工单**：IRENE-110 / IRENE-111

## 1. 背景、目标与非目标

### 1.1 现存耦合与过重自锁清单

对照基线 `0c4d817b` 源码核实，当前公共核心与内置适配器之间存在以下直接耦合与跨层字节自锁点：

1. **服务默认装配与内置适配器强绑定（`src/encode_pipeline/services/defaults.py`）**：
   - `create_default_workflow_registry`（L38–66）直接导入并装配 `EncodeStyleWorkflowAdapter`、`load_default_bulk_rnaseq_adapter` 与 `load_default_hitrac_adapter`，且将 `legacy_execution_fallbacks=(encode_adapter,)` 硬编码为 ENCODE 专属回退；同时在传入 `project_root` 时硬编码读取 `project_root / "docs" / "architecture" / "artifact-inventory.yaml"`（L53–57）。
   - `create_default_process_runner`（L101–172）直接导入 `encode_pipeline.adapters.bulk_rnaseq.deployment`（L109–112）与 `encode_pipeline.adapters.hitrac_preprocess.deployment`（L149–151），并硬编码 `settings.encode_runner_root / "bin" / "snakemake"`（L158–166）。
   - `create_default_command_builder`（L404–435）直接导入并调用 `encode_pipeline.adapters.encode.configure_encode_execution`（L422–431）。
2. **注册表硬编码 ENCODE 特殊身份（`src/encode_pipeline/platform/registry.py`）**：
   - 顶层硬编码 `ENCODE_WORKFLOW_ID = "encode-style-chipseq-cuttag-atac-mnase"`（L24）与 `_ENCODE_EXECUTION_CAPABILITIES`（L25–35），并通过 `WorkflowRegistry.uses_encode_execution_fallback`（L148–152）和 `_matches_encode_execution_fallback`（L169–181）对特定 workflow ID 豁免校验。
3. **本地平台 CLI 硬编码工作流列表与环境锁（`src/encode_pipeline/cli/local_platform.py`）**：
   - 硬编码 `RESULTS_VISIBILITY_WORKFLOW_ID`（L28）和 `EXPECTED_WORKFLOW_IDS = ("encode-style-chipseq-cuttag-atac-mnase", "bulk-rnaseq", "hitrac-preprocess")`（L46–50），以及 `LOCKED_PYTHON_VERSION = (3, 12)` 与 `LOCKED_SNAKEMAKE_VERSION = (8, 30, 0)`（L31–32、L298–323）。
4. **Authoring 服务导入适配器私有模块（`src/encode_pipeline/services/authoring.py`）**：
   - 模块顶层直接导入 `encode_pipeline.adapters.authoring_read_plan.normalize_read_plan`（L13），且 `_projection_callable`（L1546–1567）在适配器未实现 `AuthoringFieldProjectingAdapter`（L1555）时回退动态导入 `<adapter_package>.authoring.project_authoring_fields`（L1558–1567）。
5. **Browser 轨道目录硬编码工作流与前端类型（`src/encode_pipeline/adapters/browser/catalog.py`）**：
   - 硬编码 `_HITRAC_WORKFLOW = "hitrac-preprocess"`、`_ENCODE_WORKFLOW = "encode-style-chipseq-cuttag-atac-mnase"`（L8–9）及多组工作流专属 `output_type` 集合（L10–59）；`BrowserArtifactDescription`（L63–74）携带前端专用字段 `wash_u_type`（并向 `src/encode_pipeline/api/browser_models.py:69`、`src/encode_pipeline/services/browser_tracks.py:473,537`、`src/encode_pipeline/services/archive_sealing.py:329` 透传）。
6. **跨层源码树 SHA-256 自锁（`src/encode_pipeline/adapters/bulk_rnaseq/execution_identity.py` 与 `src/encode_pipeline/adapters/hitrac_preprocess/qualification.py`）**：
   - `execution_identity.py` 的 `EXECUTION_IMPLEMENTATION_PATHS`（L79–194）与 `verify_execution_implementation`（L313–367）跨 `adapters/bulk_rnaseq/`、`adapters/hitrac_preprocess/`、`platform/`、`persistence/`（含 12 份 Alembic 迁移）、`services/`、`api/`、`workers/` 对 119 个文件实施字节级 SHA-256 锁（对应 `src/encode_pipeline/contracts/nfcore_rnaseq/default-execution-qualification-1.1.0.json`）。
   - `hitrac_preprocess/qualification.py` 的 `implementation_identity()`（L50–113）跨 `hitrac_preprocess/*.py`、`platform/`、`services/`、`persistence/`、`api/`、`workers/` 与 `scripts/` 共 63 个文件计算聚合 SHA-256；另在 `runtime-identity-3.26.0.json`（及 `bulk_rnaseq/runtime_assets.py`）中锁定宿主 `/usr/bin/unshare` 可执行文件 SHA-256 与 457 个 JDK 文件的树哈希。
7. **Alembic 迁移字节清单锁（`src/encode_pipeline/persistence/migration_admission.py`）**：
   - 通过字面量锚点 `MIGRATION_EXECUTION_INVENTORY_SIZE_BYTES` / `MIGRATION_EXECUTION_INVENTORY_SHA256`（L27–30）与 `verify_migration_execution_inventory`（L175–243），对 `alembic/env.py` 与全部 23 份迁移文件实施字节级清单自锁（对应 `migration-execution-inventory-1.0.0.json`）。

### 1.2 目标

- 建立 `helixweave.sdk` 与 `helixweave.testing` 作为唯一对外插件契约与一致性格校验门面。
- 实现公共核心与具体科学工作流的彻底解耦：外部插件通过标准 Python entry points 接入，无需修改 Core 源码、API 路由或前端代码。
- 落地轻量四层身份模型，退役跨层源码树、宿主工具与迁移清单字节自锁，同时保留 `ValidatedInputSnapshot`、`O_NOFOLLOW` FD 文件绑定、SQLite CAS 与 `QC -> source_artifact_id -> result_generations` 代际溯源。

### 1.3 非目标

- **不追求“零代码 YAML 替代全部科学解析”**：样本校验、工作区规划、执行命令构造及科学产物/QC 解析仍由受信任的 Python Adapter 代码实现。
- **M1 一期不重写 Bulk RNA-seq 内部科学业务**：保留 `src/encode_pipeline/adapters/bulk_rnaseq/` 现有约 1.1 万行科学校验与契约实现，仅清理其跨层源码自锁与资源配置硬编码。
- **不整体迁移既有内部包名**：一期保持 `src/encode_pipeline/` 内部模块路径不破坏兼容性，由 Stage 2 计划新增的顶层公开模块 `helixweave`、`helixweave.sdk` 与 `helixweave.testing` 提供稳定公开面。

## 2. 包结构与公开模块面

### 2.1 Stage 2 计划目录与包布局

以下目录结构为 **M1 Stage 2 计划落盘布局**（Stage 0 文档基线尚未创建 `helixweave` 源码目录）：

```text
src/
├── encode_pipeline/          # 一期保留内部实现（platform, services, api, persistence, workers, adapters, testing）
└── helixweave/               # Stage 2 新增唯一对外公开包门面
    ├── __init__.py           # 仅导出公开包版本与 sdk_api_version 元数据
    ├── sdk/                  # 稳定插件契约、值对象、能力协议、Result/Issue 原语与上游投影辅助
    └── testing/              # 导出 AdapterConformanceSuite（AdapterConformanceCase, verify_adapter_conformance 等）
```

`pyproject.toml` 中的 `[tool.setuptools.packages.find]`（L58–59）保持 `where = ["src"]`，构建产物同时包含 `helixweave` 与 `encode_pipeline` 两个顶层命名空间；CLI 入口 `helixweave = "encode_pipeline.cli.app:main"`（L52）保持兼容。

### 2.2 三条可自动测试的导入边界铁律

1. **铁律 1 · 插件仅依赖 `helixweave.sdk` / `helixweave.testing`**：
   - 仓外插件及 M1 重构后的适配器，运行代码只允许导入 `helixweave.sdk`（及其标准库/自身依赖），测试代码只允许追加导入 `helixweave.testing`；**禁止导入任何 `encode_pipeline.*` 内部模块**。
2. **铁律 2 · Core 对具体适配器零依赖**：
   - `encode_pipeline.platform`、`encode_pipeline.services`、`encode_pipeline.api`、`encode_pipeline.cli`、`encode_pipeline.persistence`、`encode_pipeline.workers` **禁止静态或动态导入任何 `encode_pipeline.adapters.*` 模块或外部插件私有包**，且禁止在分支逻辑中硬编码具体 `workflow_id` 常量（Stage 2 完成 `defaults.py`、`registry.py`、`authoring.py`、`browser/catalog.py`、`local_platform.py` 拆解后强制生效）。
3. **铁律 3 · 公开门面纯净性（No Reverse Leakage）**：
   - 公开包 `helixweave.sdk` 与 `helixweave.testing` 仅转发平台稳定契约与 Conformance 工具，禁止反向导入具体 Adapter、FastAPI 路由、SQLAlchemy ORM 表模型或 Redis/RQ 实现。
4. **自动化门禁联动**：
   - 在 CI 中通过 AST 静态扫描测试强制校验上述 3 条导入边界，并与 `pyproject.toml` 包发现及 `[tool.setuptools.package-data]`（L65–80）保持同步。

## 3. 最小必选接口与按能力分组协议

基于现行 `src/encode_pipeline/platform/adapters.py`（L58–85、L788–924）与 `src/encode_pipeline/platform/authoring.py`（L328–360）重构为“最小必选核 + 按能力分组协议”。

### 3.1 最小必选接口（仅 3 个核心成员）

任意合法插件仅需声明身份与能力集合，并实现以下 3 个必选成员（其余能力均按声明按需调用）：

1. **`describe() -> WorkflowMetadata`**：返回稳定的 `workflow_id`、`name`、`version`、`engines`、`tags` 及所声明的能力集合 `WorkflowCapabilities`（含 `sdk_api_version`）。
2. **`schema() -> WorkflowSchema`**：返回基于 JSON Schema 2020-12 的配置/样本/选项契约（`WorkflowSchema`）。
3. **`validate(inputs: WorkflowInputs) -> Result[object]`**：执行纯输入校验，返回成功载荷或结构化 `Issue` 列表（不得直接抛未受控异常）。

> **纯校验型 / 只读预览型适配器**：仅实现上述 3 个必选成员即可合法注册并通过 `AdapterConformanceSuite`，不再强迫实现 `plan_workspace`、`build_command` 或 `extract_artifacts` 的失败桩。

### 3.2 按能力声明分组的可选协议

平台严格遵循 **Capability-Driven Dispatch**：**未在 `WorkflowCapabilities.supports` 中声明的能力，平台永不调用，也不要求适配器实现空桩或失败桩**（同步取代旧版 `adapter-conformance.md` 中“未声明 base-protocol 能力必须返回结构化失败”的约束）。

| 能力组 | 能力 Token（示例） | 协议成员 | 职责与替代对象 |
| --- | --- | --- | --- |
| **执行组（Execution）** | `execution`（细分为 `workspace_plan`、`command` 等） | `availability()`（基线名 `execution_availability`）、`capture_build_identity()`、`plan_workspace(inputs, workspace)`、`build_command(plan, workspace)` | 返回运行就绪度（`available` / `not_configured` / `unavailable`）、第 2/4 层身份、纯数据工作区规划 `WorkspacePlan`、受控命令 `CommandSpec`（含声明允许执行器，替代 `defaults.py:158-166` 硬编码；兼容垫片保留旧名 `execution_availability`） |
| **结果与轨道组（Results）** | `artifact_extract`、`qc_summary_extract`、`track_describe` | `extract_artifacts(inputs, workspace)`、`extract_qc(inputs, sources)`（基线名 `extract_qc_metrics` + `qc_source_output_types`）、`track_descriptors(artifacts)` | 提取逻辑产物候选与基于受审 `QcSourceDocument` 的 QC 指标（SDK 统一导出 `extract_qc`，兼容期垫片转发旧 `extract_qc_metrics` + `qc_source_output_types`）；`track_descriptors` 返回工作流中立轨道描述（替代 `adapters/browser/catalog.py` 硬编码与 `wash_u_type`） |
| **参考绑定组（Reference Binding）** | `reference_binding` | `verify_reference_profile_binding(payload)`、`bind_reference_profile(inputs, payload)` | 校验部署私有参考资源并返回无路径泄露的绑定身份与进程内绑定（对齐现行 `ReferenceProfileBindingAdapter`） |
| **Authoring 投影组（Authoring）** | `input_authoring`、`workflow_sample_plan` | `project_authoring_fields(...)`、`normalize_sample_plans(plans)`（基线名 `normalize_workflow_sample_plans`） | 向 Authoring 会话提供字段投影与样本计划规范化（对齐 `AuthoringFieldProjectingAdapter` / `WorkflowSamplePlanAdapter`；兼容垫片保留旧名 `normalize_workflow_sample_plans`，消除 `services/authoring.py:13` 与 L1546–1567 私有导入） |
| **DAG 预览组（DAG Preview）** | `dag_preview` | `preview_dag(inputs)` | 返回工作流中立 `DagPreview`；仅当显式声明时调用 |

### 3.3 上游 Schema 安全投影与危险参数封锁模式

`helixweave.sdk` 保留并抽象 `src/encode_pipeline/adapters/bulk_rnaseq/upstream.py`（L36–220、L352–398）所确立的防注入与投影模式：

- **上游参数分层分类**：插件封装上游引擎（Snakemake / Nextflow / 其他）参数时，应将参数显式划分为标准产品参数、受控高级白名单（剥离 `default`、`help_text`、`hidden` 等非契约注解后做 JSON Schema 安全投影）、平台托管参数（如 `outdir`、`input`、`genome`、`workDir` 等禁止用户覆盖）、原始 CLI 参数串黑名单与危险运行时控制参数。
- **危险运行时参数封锁**：类似 `-c`、`-resume`、`config`、`config_file`、`executor`、`launchDir`、`profile` 等可接管执行器或绕过离线隔离的参数必须默认拒绝，SDK 提供通用冲突检测与 `Issue` 构造辅助。

## 4. 插件发现与轻量安全准入

### 4.1 标准 Entry Points 发现

- Core 通过 Python 标准库 `importlib.metadata.entry_points(group="helixweave.adapters")` 发现已安装的外部与内置适配器。
- 严禁自研目录扫描器、任意文件路径 `importlib.util.spec_from_file_location` 加载或运行期修改 `sys.path`。
- entry point 目标对象必须为无参可调用工厂或适配器实例，返回满足 `helixweave.sdk` 必选协议的对象。

### 4.2 轻量部署 Allowlist 与加载前 Fail-Closed 准入

由于 `EntryPoint.load()` 会直接执行目标模块的顶层导入代码，安全准入判定**必须在调用 `EntryPoint.load()` 之前完成**：

- **阶段 A · 导入前分发包准入（Pre-Import Gate）**：
  - 部署配置（如 `HELIXWEAVE_ALLOWED_ADAPTERS`）声明受信任的**插件分发包名（distribution name，经 PEP 503 规范化比对 `ep.dist.name`）**（可选同时限制允许的 entry point 名称）；**不要求维护 wheel SHA-256 清单**。
  - 遍历 `importlib.metadata.entry_points(group="helixweave.adapters")` 时，先检查 `ep.dist` 是否存在且其规范化包名命中信任清单；**未命中或缺少分发元数据的 entry point 严禁调用 `ep.load()`**，直接拒绝并记录受控未授权原因码。
- **阶段 B · 加载后契约校验（Post-Load Gate）**：
  1. **身份与范围核对**：调用 `ep.load()` 实例化后，核对 `describe().workflow_id`（若配置同时指定允许的 `workflow_id` 集合，不匹配则拒绝注册）。
  2. **重复 `workflow_id`**：任意两个已加载适配器声明相同 `workflow_id` 时，注册表初始化立刻 fail-closed 报错，严禁覆盖或按加载顺序静默胜出。
  3. **SDK 主版本不兼容**：插件声明的 `sdk_api_version` 主版本号与当前 Core 不匹配（或缺失/非法格式）时，拒绝注册。
  4. **加载与构造异常**：`ep.load()` 或工厂构造抛出任意异常时，平台将其记录为受控加载失败（不向 API 暴露宿主机路径或原始 traceback），禁止以部分初始化状态绕过校验。

## 5. 轻量四层身份模型与旧哈希退役

### 5.1 轻量四层身份模型

为消除跨层源码自锁带来的维护阻塞，同时守住可追溯与防错运行边界，M1 采用正交的四层身份模型：

| 层级 | 记录内容 | 约束与目的 |
| --- | --- | --- |
| **第 1 层 · 契约层（Contract）** | `sdk_api_version`、Adapter authoring/workspace schema 版本、DB 持久化能力标识 | 校验 Core 与插件/数据库能力语义是否兼容，替代 Alembic 迁移脚本字节哈希锁 |
| **第 2 层 · 流程与插件层（Workflow & Plugin）** | 上游流程 release / Git commit（如 `nf-core/rnaseq 3.26.0` `e7ca4627...`）+ Adapter 分发包名与版本号 | 记录科学与适配逻辑版本归属，**不再计算 `.py` 源码树 SHA-256** |
| **第 3 层 · 单次运行输入层（Run Inputs）** | 保留 `ValidatedInputSnapshot`（`vsnap_*`，`sha256-framed-workflow-inputs-v1` 规范化输入 JSON 摘要）+ 绑定参考基因组名称/版本（`reference_profile` / `revision_id`） | 保证提交到执行的输入不可篡改；**运行热路径不对大型 FASTQ/BAM 强制全量哈希** |
| **第 4 层 · 运行环境与宿主层（Runtime & Host）** | 引擎版本（Snakemake / Nextflow）、Conda lock 标识或容器原生 image digest + 本地宿主隔离探针 | 每个 Adapter 独立探测自身运行就绪度；**单个 Adapter 的环境缺失或失败绝不污染其他 Adapter 的可用状态** |

### 5.2 四层身份存储格式、旧字节自锁退役与升级回滚契约

- **四层身份持久化格式与漂移判定**：
  - 核对基线 `src/encode_pipeline/platform/builds.py`（L42–49）与 `src/encode_pipeline/persistence/models.py`（L1188–1210、L1309–1325）：`WorkflowBuildIdentity` 与 SQLite `validated_input_snapshots`（`build_digest`、`payload_digest`）、`run_workflow_build_identities`（`scheme`、`digest`）均要求非空 64 位小写十六进制 digest。
  - M1 新增版本化四层身份格式 `scheme = "helixweave-identity-v1"`：四层语义字段（第 1 层 `sdk_api_version` / schema / DB 能力标识；第 2 层上游 release/commit + Adapter 分发包名/版本；第 3 层 `ValidatedInputSnapshot` `payload_digest` + `reference_profile` `revision_id`；第 4 层引擎版本 / Conda lock 标识或容器原生 digest）序列化为确定性规范 JSON 载荷随运行/快照记录持久化，并以该**规范 JSON 元数据本身的 SHA-256**填充既有 64 位 hex `digest` / `build_digest` 列（不计算 `.py` 源码树哈希），同时保持既有列约束与 `WorkflowBuildIdentity` 构造契约完全兼容。
  - **回读与漂移判定**：回读记录时先按 `scheme` 分派；对 `helixweave-identity-v1`，在 `preflight` / `start` 前逐层比对第 1–4 层身份与当前已加载插件/运行时绑定，任一层不匹配即判身份漂移并 fail-closed 拒绝执行。
- **M1 Stage 1–2 退役清单**：
  1. `bulk_rnaseq/execution_identity.py` 的 119 文件 `EXECUTION_IMPLEMENTATION_PATHS` 源码自锁与 `default-execution-qualification-1.1.0.json` 中的源码聚合校验；
  2. `hitrac_preprocess/qualification.py` 的 63 文件 `implementation_identity()` 跨层源码锁，以及仅服务于字节自锁的宿主工具二进制逐字节 SHA-256 锁（含 `runtime-identity-3.26.0.json` 中 `/usr/bin/unshare` 可执行文件哈希与 JDK 457 文件树哈希）；
  3. `persistence/migration_admission.py` 对 23 份 Alembic 迁移与 `alembic/env.py` 的双文件字面量清单锁（`MIGRATION_EXECUTION_INVENTORY_SHA256`）及临时目录快照拷贝验证；
  4. `allowlist` wheel 哈希策略及对大体积测序文件的热路径全量哈希强约束。
- **旧 SQLite 历史记录只读兼容**：
  - 数据库继续保留基线真实表结构：`runs`（`models.py:1112`）、`validated_input_snapshots`（L1165）、`run_workflow_build_identities`（L1310）、`run_artifacts`（L1384）、`run_result_states`（L1476）、`run_result_attempts`（L1559）与 `run_qc_metrics`（L1580）及全部历史 Alembic 迁移链。
  - 既有记录中存储的旧 `scheme`（如 `sha256-tree-v1`、`sha256-bulk-rnaseq-runtime-v1`）与旧 `digest` / `run_artifacts.revision` / `run_qc_metrics.source_artifact_id` 在升级后保持**只读兼容**，不得对历史记录重算已退役源码树哈希；历史已绑定且源文件匹配原修订的产物必须可下载，**历史未绑定代际（例如无有效生成/修订绑定的记录）仍须 fail-closed 拒绝读取**。
- **升级失败恢复与回滚条件（对齐 `docs/architecture/supported-deployment-runtime-decision.md` L298–316）**：
  1. **停写与备份**：执行数据库迁移前，必须先停止 API 与 Worker 全部写入进程并核验退出，创建经完整性校验的只读 SQLite 备份，再执行 Alembic 升级并核查目标 `head` 版本与表结构。
  2. **新 writer 启动前失败**：若迁移失败或新版本服务在任何新写入启动前失败，允许恢复已验证备份并回退重启旧兼容版本继续只读/既有运行。
  3. **新 writer 启动后不可自动覆写**：一旦新版 API/Worker 启动并进入写入状态（point of no return），严禁自动恢复旧备份（防止丢失新写入数据）；后续仅允许在目标回退版本被显式声明与当前 schema/运行时兼容时回退，否则必须保持停写并进入受控恢复流程（不将不可逆迁移伪装为无损 Alembic downgrade）。

## 6. 硬验收用例（Acceptance Criteria）与交接区

### 6.1 硬验收用例

1. **AC-1 · 仓外独立小插件 0-Core-Change 端到端实测**：
   - **前置条件**：在全新隔离 Python `venv` 中安装 HelixWeave Core wheel 与 1 个仓外独立打包的微型插件 wheel（例如仅使用 `helixweave.sdk` 与 `helixweave.testing` 的微缩 FASTQ 质控统计插件）；不修改 Core 任何 Python/TS 文件，不重新构建前端。
   - **动作**：配置允许该插件包名的轻量 allowlist；运行 `AdapterConformanceSuite`（`verify_adapter_conformance`）；随后通过 CLI/API 提交微缩 FASTQ → 完成 `validate` 生成 `vsnap_*` 快照 → Worker 消费执行 → 提取产物与 QC 指标。
   - **预期**：`AdapterConformanceSuite` 全项通过；运行成功落库并生成绑定 `source_artifact_id` 与代际状态（`run_result_states`）的 QC 记录，API 与前端页面无需改动即可浏览结果与下载产物。
2. **AC-2 · 负例 Fail-Closed 门禁**：
   - **输入与动作**：分别测试（a）已安装但分发包名未列入 allowlist 的插件（包含故意声明与已授权插件相同 `workflow_id` 的恶意/冲突包）；（b）两个已授权插件声明相同 `workflow_id`；（c）声明不兼容 `sdk_api_version` 或在 `describe()`/`schema()` 抛异常的插件；（d）修改输入或四层身份任一层发生漂移后的旧快照尝试执行。
   - **预期**：(a) 导入前即被阻止：**`EntryPoint.load()` 与插件工厂调用次数必须严格为 `0`**，且返回稳定未授权原因码；(b)(c) 在加载后注册阶段 fail-closed 拒绝并返回稳定原因码，不泄露内部路径或堆栈；(d) 执行前（`preflight`/`start`）拒绝执行并保持状态机不变。
3. **AC-3 · 旧 SQLite 数据库平滑升级、回读与失败恢复**：
   - **输入与动作**：使用基线迁移链真实建库至 `20261126_40`（`0c4d817b` 基线 head）并写入历史运行夹具（覆盖 `runs`、`validated_input_snapshots`、`run_workflow_build_identities`、`run_artifacts`、`run_result_states`、`run_result_attempts`、`run_qc_metrics`，同时包含已绑定有效产物与历史未绑定代际产物）；按停写 → 校验备份 → 升级至目标 head 的顺序执行迁移，再分别演练（i）正常启动后逐项回读与下载；（ii）模拟升级/启动前失败并从已验证备份恢复旧版重启。
   - **预期**：
     - 升级过程不依赖迁移文件字节清单锁即可完成；
     - 逐项核对旧 `scheme`/`digest`、`run_artifacts.revision`、`run_qc_metrics.source_artifact_id` 及代际状态一致；已绑定且源文件匹配原修订的产物可正常下载，历史未绑定代际仍 fail-closed 拒绝读取；
     - 新 writer 启动前失败可从备份无损恢复并用旧版回读；已声明兼容策略外的不可逆变更在启动写入后不允许无保护回退。

### 6.2 交接区（Stage 依赖与分工）

- **前置阶段（Stage 0）**：本 Spec 经 `Tibo`（架构边界、代码路径真实性与兼容性）与 `kk`（极简哈希原则与 SOP/TDP 一致性）复审，由维护者确认 `Accepted` 后放行后续阶段。
- **下游阶段衔接**：
  - **Stage 1**：退役 `execution_identity.py`、`qualification.py`、`migration_admission.py` 等字节自锁，拔除 `docs/` 与 `test/profiles/` 活依赖，为 SDK 扫清跨层自锁障碍；
  - **Stage 2**：由核心实施者落地计划包 `helixweave`、`helixweave.sdk`、`helixweave.testing`、四层身份（`helixweave-identity-v1`）、`entry_points` 导入前包名 allowlist 并拆解 Core 硬编码，随后由仓外小插件端到端实测验证 AC-1/AC-2/AC-3；
  - **Stage 3–4**：由 [M1 公开核心解耦与 v1.0 发布规范](../development/public-release-m1-spec.md) 承接薄 CLI、MIT 合规剥离、Docker Compose、双路径公开数据等价验证与 `v1.0.0` 导出放行。
