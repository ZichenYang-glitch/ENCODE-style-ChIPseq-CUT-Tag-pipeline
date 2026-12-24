# Go 控制面的存储与运行生命周期 v1

**设计状态**　`Accepted`。适用分支为 `refactor/go-core`。G0 交付契约，G1 验证故障边界，G2 从正式入口复验。[开发 SOP](../development/development-workflow.md) 维护者于 2026-12-11 批准方案 A：只允许自动清理到期的 ephemeral 历史代与符合条件的终态 work 缓存，删除 CURRENT 或整条 Run 须显式人工授权。

研究者提交一次 Run，可以对符合条件的中断执行显式续跑。每次引擎调用有独立的 Attempt。读者选择一个 Generation 后，产物、QC、轨道和索引都固定在该代。本文规定谁可以改变这三个身份，以及客户端在写入或清理中途失去连接后能读到什么。

决策依据为 IRENE-128 汇总 `01a2603d-53af-7351-8f6c-b0abb18b0c88` 和战线 A 取证 `01a26019-222f-7bf5-95cf-6f6a2fc9f3f7`。下文仓内源码行号均以 Git 提交 `560565346103b3e5702e54c7b612080955e08a85` 为准。Go v1 使用新控制库。旧 Python 库、RQ 作业和工作目录作为行为对照，原地接管运行中的旧作业不在迁移范围内。

## 1. Go 分层与本地事务边界

`cmd/helixweave` 装配服务和隐藏的 `__shim`。HTTP 和 CLI 通过同一组有鉴权的 Run 操作进入。下表是 **11 个 `internal/` 包 + 入口包**的完整直接导入允许矩阵，也是 `go list -deps -json` 阻断式检查与 `depguard` 的共同事实源。包内拥有自己的值类型，库适配器实现消费方的窄接口；未登记包或边一律 fail-closed。

| 包 | 允许直接导入的表内包 | 持有的能力 |
| --- | --- | --- |
| `internal/safefs` | 无 | 审验卷、绑定根 FD、打开和同步受控对象 |
| `internal/proctree` | 无 | 管理本地 shim、进程身份和排空证明 |
| `internal/pack` | `internal/safefs` | 编译声明、参数防火墙与通用 Pack 约束 |
| `internal/bundle` | `internal/safefs` | 生成、校验、安装整代，读取指针和代专属文件 |
| `internal/auth` | `internal/safefs` | 鉴权、ACL、Scoped Token；定义 `AuthStore` 接口，禁止直接导入数据库驱动 |
| `internal/hook` | `internal/proctree`、`internal/safefs`、`internal/pack` | 四动词 oneshot、解释器准入、限额与证据 |
| `internal/track` | `internal/bundle`、`internal/safefs` | 展示轨道封存、索引和流式窗口读取 |
| `internal/runner` | `internal/proctree`、`internal/safefs`、`internal/pack`、`internal/hook` | 定义第 5 节的驱动契约，受理一次受控引擎调用并返回证据 |
| `internal/run` | `internal/runner`、`internal/bundle`、`internal/pack`、`internal/hook` | 决定状态、准入、恢复、发布、GC 与删除顺序，定义业务事务接口 |
| `internal/sqlite` | `internal/run`、`internal/auth` | 唯一允许导入 `modernc.org/sqlite` 的包；独占 DDL、`sqlc` 查询、锁方言和索引投影 |
| `internal/httpapi` | `internal/auth`、`internal/run`、`internal/bundle`、`internal/pack`、`internal/hook`、`internal/track` | HTTP 鉴权、路由与公共投影；不得直接导入 `internal/sqlite` |
| `cmd/helixweave` | 上列全部 11 个 `internal/*` 包 | 唯一允许导入 `internal/httpapi` 的入口；装配具体存储实现、CLI、SPA 和 shim |

`run`、`auth` 不导入具体数据库驱动，消费方接口由 `sqlite` 在入口装配。`runner`、`bundle` 不能互相调度或改 Run 状态。任何 `internal/*` 都禁止反向导入 `cmd/*`；除 `cmd/helixweave` 外不得导入 `internal/httpapi`，除 `internal/sqlite` 外不得导入 SQLite 驱动。CI 同时检查反向导入、依赖环、未知包和 `core`、`common`、`models`、`util` 万能包。交付二进制使用 `CGO_ENABLED=0`，竞态检查在独立的 cgo 作业运行。

### SQLite v1 逻辑模式

以下 DDL 确定 **12 张业务表**的键、归属和争用点，可用空 SQLite 库核对。`reference_revisions` 按 `profile_id` 归组并标识当前修订。`security_audit_events` 同时存放有序生命周期事件。工作缓存占用随 `runs` 更新，发布意图和回收墓碑随 `run_generations` 更新。`run_artifacts`、`run_qc_metrics` 是按代可重建的索引。

```sql
CREATE TABLE users (
    user_id TEXT PRIMARY KEY NOT NULL, login_name TEXT NOT NULL UNIQUE,
    password_hash TEXT NOT NULL, role TEXT NOT NULL, disabled_at TEXT
);
CREATE TABLE auth_sessions (
    session_id TEXT PRIMARY KEY NOT NULL, user_id TEXT NOT NULL REFERENCES users,
    token_hash TEXT NOT NULL UNIQUE, issued_at TEXT NOT NULL,
    expires_at TEXT NOT NULL, revoked_at TEXT
);
CREATE TABLE reference_revisions (
    profile_id TEXT NOT NULL, revision_id TEXT NOT NULL,
    root_ref TEXT NOT NULL, manifest_sha256 TEXT NOT NULL,
    is_current INTEGER NOT NULL CHECK (is_current IN (0, 1)),
    PRIMARY KEY (profile_id, revision_id)
);
CREATE UNIQUE INDEX one_reference_head ON reference_revisions(profile_id)
    WHERE is_current = 1;
CREATE TABLE input_snapshots (
    snapshot_id TEXT PRIMARY KEY NOT NULL, owner_id TEXT NOT NULL REFERENCES users,
    canonical_payload TEXT NOT NULL, payload_sha256 TEXT NOT NULL,
    pack_contract_sha256 TEXT NOT NULL, reference_set_json TEXT NOT NULL,
    created_at TEXT NOT NULL, expires_at TEXT NOT NULL
);
CREATE TABLE runs (
    run_id TEXT PRIMARY KEY NOT NULL, owner_id TEXT NOT NULL REFERENCES users,
    acl_json TEXT NOT NULL, create_key TEXT NOT NULL,
    snapshot_id TEXT NOT NULL UNIQUE REFERENCES input_snapshots,
    state TEXT NOT NULL CHECK (state IN (
        'created','validating','planned','queued','running','cancelling','reconciling',
        'verifying','verification_failed','publishing','retryable','succeeded','failed','cancelled')),
    revision INTEGER NOT NULL, owner_epoch INTEGER NOT NULL,
    active_attempt_id TEXT, projected_generation TEXT,
    cancel_requested_at TEXT, cancel_reason TEXT,
    cache_state TEXT NOT NULL CHECK (cache_state IN ('ready','held','evicting','purged')),
    cache_gc_id TEXT, cache_expires_at TEXT,
    retention_policy TEXT NOT NULL DEFAULT 'standard'
        CHECK (retention_policy IN ('ephemeral','standard','pinned')),
    retention_expires_at TEXT,
    deletion_state TEXT NOT NULL DEFAULT 'active'
        CHECK (deletion_state IN ('active','deleting','deleted')),
    deleted_at TEXT, created_at TEXT NOT NULL,
    UNIQUE (owner_id, create_key),
    CHECK (retention_policy <> 'ephemeral' OR retention_expires_at IS NOT NULL),
    CHECK ((cache_state = 'held') = (active_attempt_id IS NOT NULL)),
    CHECK ((cache_state = 'evicting') = (cache_gc_id IS NOT NULL)),
    FOREIGN KEY (run_id, active_attempt_id, owner_epoch)
        REFERENCES run_attempts(run_id, attempt_id, owner_epoch),
    FOREIGN KEY (run_id, projected_generation) REFERENCES run_generations
);
CREATE TABLE run_attempts (
    attempt_id TEXT PRIMARY KEY NOT NULL, run_id TEXT NOT NULL REFERENCES runs,
    attempt_no INTEGER NOT NULL, resumed_from_attempt_id TEXT, operation_key TEXT NOT NULL,
    state TEXT NOT NULL CHECK (state IN (
        'reserved','launching','running','cancelling','reconciling','verifying',
        'verification_failed','publishing','succeeded','failed','interrupted','cancelled')),
    owner_epoch INTEGER NOT NULL,
    lease_owner TEXT, lease_until TEXT, created_at TEXT NOT NULL,
    dispatched_at TEXT, claimed_at TEXT, launch_permitted_at TEXT, finished_at TEXT,
    exit_code INTEGER, exit_signal INTEGER, failure_phase TEXT,
    cancel_requested_at TEXT, cancel_reason TEXT, cancel_ack_at TEXT,
    engine_kind TEXT NOT NULL, engine_version TEXT NOT NULL, engine_session_id TEXT,
    cache_key TEXT NOT NULL, cache_envelope_sha256 TEXT NOT NULL,
    launch_root_ref TEXT NOT NULL, work_root_ref TEXT NOT NULL,
    executor_mode TEXT NOT NULL, engine_executor TEXT NOT NULL, scheduler_kind TEXT,
    site_id TEXT NOT NULL, cluster TEXT, site_profile_sha256 TEXT NOT NULL,
    submit_host TEXT, resource_request TEXT NOT NULL, isolation_level TEXT NOT NULL,
    cleanup_scope TEXT NOT NULL, cleanup_scope_id TEXT NOT NULL, cleanup_endpoint_id TEXT NOT NULL,
    cleanup_state TEXT NOT NULL, handle_version INTEGER, handle_json TEXT,
    jobs_inventory_complete INTEGER NOT NULL CHECK (jobs_inventory_complete IN (0, 1)),
    CHECK ((finished_at IS NOT NULL) = (state IN ('succeeded','failed','interrupted','cancelled'))),
    CHECK ((handle_version IS NULL) = (handle_json IS NULL)),
    UNIQUE (run_id, attempt_no), UNIQUE (run_id, operation_key),
    UNIQUE (run_id, owner_epoch), UNIQUE (run_id, attempt_id),
    UNIQUE (run_id, attempt_id, owner_epoch),
    FOREIGN KEY (run_id, resumed_from_attempt_id) REFERENCES run_attempts(run_id, attempt_id)
);
CREATE UNIQUE INDEX one_open_attempt ON run_attempts(run_id) WHERE finished_at IS NULL;
CREATE TABLE attempt_jobs (
    ref_id TEXT PRIMARY KEY NOT NULL, attempt_id TEXT NOT NULL REFERENCES run_attempts,
    submission_key TEXT NOT NULL, role TEXT NOT NULL, parent_ref TEXT,
    task_key TEXT, task_attempt INTEGER, ownership TEXT NOT NULL,
    scheduler TEXT NOT NULL, cluster_or_server TEXT NOT NULL,
    native_id TEXT, scheduler_submit_time TEXT, native_epoch TEXT,
    raw_state TEXT, observed_at TEXT, terminal_at TEXT, exit_code INTEGER, exit_signal INTEGER,
    UNIQUE (attempt_id, submission_key), UNIQUE (attempt_id, ref_id),
    FOREIGN KEY (attempt_id, parent_ref) REFERENCES attempt_jobs(attempt_id, ref_id)
);
CREATE TABLE run_generations (
    run_id TEXT NOT NULL REFERENCES runs, generation TEXT NOT NULL, prev_g TEXT,
    attempt_id TEXT NOT NULL, owner_epoch INTEGER NOT NULL,
    manifest_sha256 TEXT NOT NULL, state TEXT NOT NULL
        CHECK (state IN ('publishing','retained','pruning','retiring','deleting','deleted')),
    retention_policy TEXT NOT NULL DEFAULT 'standard'
        CHECK (retention_policy IN ('ephemeral','standard','pinned')),
    retention_expires_at TEXT, gc_id TEXT, prune_id TEXT,
    published_at TEXT, deleted_at TEXT, PRIMARY KEY (run_id, generation),
    CHECK (retention_policy <> 'ephemeral' OR retention_expires_at IS NOT NULL),
    FOREIGN KEY (run_id, prev_g) REFERENCES run_generations,
    FOREIGN KEY (run_id, attempt_id, owner_epoch)
        REFERENCES run_attempts(run_id, attempt_id, owner_epoch)
);
CREATE UNIQUE INDEX one_publish_intent ON run_generations(run_id) WHERE state = 'publishing';
CREATE TABLE generation_pins (
    pin_id TEXT PRIMARY KEY NOT NULL, run_id TEXT NOT NULL, generation TEXT NOT NULL,
    kind TEXT NOT NULL CHECK (kind IN ('reader','session','handoff')),
    holder_ref TEXT NOT NULL, artifact_revision TEXT, acquired_at TEXT NOT NULL, expires_at TEXT,
    FOREIGN KEY (run_id, generation) REFERENCES run_generations
);
CREATE INDEX pins_by_generation ON generation_pins(run_id, generation);
CREATE TABLE run_artifacts (
    run_id TEXT NOT NULL, generation TEXT NOT NULL, artifact_id TEXT NOT NULL,
    relative_path TEXT NOT NULL, role TEXT NOT NULL, size_bytes INTEGER NOT NULL,
    sha256 TEXT NOT NULL,
    availability TEXT NOT NULL DEFAULT 'present'
        CHECK (availability IN ('present','pruned')),
    pruned_at TEXT, PRIMARY KEY (run_id, generation, artifact_id),
    FOREIGN KEY (run_id, generation) REFERENCES run_generations
);
CREATE TABLE run_qc_metrics (
    run_id TEXT NOT NULL, generation TEXT NOT NULL, metric_id TEXT NOT NULL,
    source_artifact_id TEXT NOT NULL, value_text TEXT NOT NULL, unit TEXT NOT NULL,
    PRIMARY KEY (run_id, generation, metric_id),
    FOREIGN KEY (run_id, generation, source_artifact_id) REFERENCES run_artifacts
);
CREATE TABLE security_audit_events (
    seq INTEGER PRIMARY KEY, event_key TEXT NOT NULL UNIQUE, kind TEXT NOT NULL,
    actor_id TEXT REFERENCES users, run_id TEXT REFERENCES runs, attempt_id TEXT,
    revision INTEGER, generation TEXT, artifact_id TEXT, operation_id TEXT,
    operation_key TEXT, request_sha256 TEXT, lifecycle_payload TEXT,
    occurred_at TEXT NOT NULL, detail_code TEXT NOT NULL,
    CHECK (kind <> 'lifecycle_intent' OR
        (run_id IS NOT NULL AND operation_id IS NOT NULL AND operation_key IS NOT NULL
         AND request_sha256 IS NOT NULL AND lifecycle_payload IS NOT NULL)),
    FOREIGN KEY (run_id, attempt_id) REFERENCES run_attempts(run_id, attempt_id)
);
CREATE UNIQUE INDEX one_lifecycle_key ON security_audit_events(run_id, operation_key)
    WHERE kind = 'lifecycle_intent';
CREATE UNIQUE INDEX one_lifecycle_intent ON security_audit_events(run_id, operation_id)
    WHERE kind = 'lifecycle_intent';
```

所有 `*_at`、`*_until` 及 `scheduler_submit_time` 按同一编解码器写入 27 字符 UTC RFC3339，形如 `2026-12-10T13:56:01.000000Z`。Go 使用布局 `2006-01-02T15:04:05.000000Z`，写前转 UTC 并截到微秒，读取校验长度、日历和往返字节。用 `seq`、`revision`、`owner_epoch` 定序和隔离写者。摘要为小写 SHA-256 十六进制。整数保存计数、字节和秒数。QC 观测值存规范化十进制字符串，缺测及其原因保留在 `qc.json`，无需为缺测生成数值行。

单控制宿主独占持久库。先做第 4 节准入，仅在空库初始化并设置 `user_version=1`。已有库需匹配 v1 模式，旧 Python 库拒绝接管。核实 `PRAGMA journal_mode=WAL` 的回值为 `wal`。每个连接在事务外设置并读回 `foreign_keys=ON`、`synchronous=FULL`、有界 `busy_timeout`（30 秒）。写入集中到一条固定连接，显式 `BEGIN IMMEDIATE`，短事务内重查授权、状态和身份，CAS 命中恰好一行才连同事件提交。失败回滚。有界重试携带原操作键。读连接只读投影。pin 的登记和释放使用写连接，提交后才开始文件操作。禁止将 SQL 写事务跨越进程启动、哈希、网络、文件同步或响应流。[SQLite WAL](https://sqlite.org/wal.html) · [事务](https://www.sqlite.org/lang_transaction.html) · [同步与外键](https://sqlite.org/pragma.html)

业务调用使用 `ClaimAttempt`、`ReserveResume`、`RequestCancel`、`BeginPublish`、`ProjectGeneration`、`PinGeneration`、`BeginEviction` 这类带预期版本的操作。`sqlc` 生成绑定参数的查询。写操作核对会话有效性、`users.disabled_at` 及 `runs.owner_id/acl_json` 的相应权限，并验证非负计数、JSON 结构和同 Run 父子身份。控制面在比较成功后将 `revision` 加一，事件记录提交后的版本。禁止依赖隐式类型转换、`INSERT OR REPLACE`、SQLite 私有日期/JSON 函数或将 `sql.Tx` 传出包。v1.0 使用一个 SQLite 实现。未来 PostgreSQL 可在同一接口内用行锁和唯一约束实现相同竞争结果。

## 2. 三个平面的所有权与状态转移

| 平面 | 主权记录 | 恢复时能决定什么 |
| --- | --- | --- |
| 执行缓存 | 同 Run 的可变 `work/`、引擎任务库、Attempt 私有回执与 trace | 哪些任务有复用证据。目录存在本身不能触发启动、授权或成功 |
| 控制状态 | 本地 WAL 的 Run、Attempt、租约、取消意图、发布意图、ACL、pin | 谁可以执行、停止、发布、读或清理。DB 的当前代字段是读索引投影 |
| 科学结果 | `bundle_root/runs/<run_id>/generations/<g>/` 和普通文件 `CURRENT` | 一次切换选定一套封存字节。引擎与钩子均无此根目录的写权限 |

`R` 为 Run，`A` 为一次引擎调用，`G` 为一个封存代。修改既有 Run 的用户操作携带预期 `revision`，每个执行回调携带 `(run_id, attempt_id, owner_epoch)`。预期状态、活动 A、epoch 与 revision 在同一事务比较。初次预约以及显式续跑各分配一个单调递增的 epoch。重投、心跳和恢复沿用原身份。同一请求键同输入返回原结果，键复用但输入不同返回冲突。状态版本过时返回 `409` 和获准可见的当前状态。终态回调重放只读取赢家。

| 入口与前置 | 赢得事务时的 R / A | 重试、失联与迟到事件 |
| --- | --- | --- |
| 提交本人可用的校验快照 | 原子消费快照并创建 R `created`，进入 `validating`。预检成功连同 Pack、输入和参考修订转 `planned` | 同键只得一个 Run。校验拒绝或只有无副作用预检的中断可记 `failed`，保存阶段与原因 |
| 入队、领取、授予启动许可 | `planned → queued`，预约 A `reserved` 并占用缓存。领取只登记一次 `claimed_at`、租约和绑定。启动前在写者锁内由控制面持久化 `operation_key`、清场范围与许可，A `reserved → launching` | 未领取可按原键重投。已领取的 `queued` 有主。同一投递可用持久 claim 或匹配的投递证明补记确认，科学启动增量为零 |
| 外部启动、心跳、失联 | 身份匹配的回执令 R/A 进入 `running`。已发许可而回执缺失、心跳过期或端点不明时转 `reconciling`，继续占用缓存 | 查同一许可及原端点。仍活则继续观察。已封闭启动并排空、缺退出收据且无取消意图，A 到 `interrupted`，可续的 R 到 `retryable`，否则 R 到 `failed`。证据不足保持 `reconciling` |
| 引擎退出 | 记录真实 `exit_code` 或 `exit_signal`。非零或意外停止经排空落 A `failed`。已排空且可续的 R 到 `retryable`，永久失败到 `failed`。零退出且写者全退进入 R/A `verifying` | 没有用户取消意图的停止不能记 `cancelled`。只有冻结证据、锚点、提取和 QC 均通过才可进入发布 |
| 冻结写入中断或清单不完整 | 持 `work.lock` 核对本 A 的排空、版本和所有权。冻结目录须整体验读，未列成员（包括崩溃残留）原位保留并阻止发布。失败转 `verification_failed`，记录 `failure_phase=freeze` 和 `freeze_quarantined` | 后续轮询不再复制。完整原件与证明一致时允许同一 A 重验。未列文件不能按前缀放行或自动删除，可显式取消 |
| 提取或 QC 出错 | 区分 `failure_phase=extract/qc` 和引擎退出。保有冻结证据时 R/A `verification_failed`，显式重验仅回 `verifying`。永久拒绝落 R/A `failed`，用户放弃按取消裁决 | 重验使用同一 A，启动新引擎次数为零。无冻结证据或证据漂移，停止签发 |
| 取消先于启动许可 | `created/validating/planned/retryable` 或仅预约/领取的 `queued` 记录首个取消原因并关闭 R `cancelled`。若有 A，同事务撤销许可、置 A `cancelled` 并释放占用 | 迟到的授权/领取 CAS 失败。`retryable` 上取消先赢，不能再建 A。续跑先赢，原版本取消返回 `409` |
| 取消已可能启动的 A | 先提交首个取消意图和事件，再用原范围 stop。R/A 进入 `cancelling`，证据不全转 `reconciling` 并保留意图。已验证排空才确认 `cancel_ack_at`、转 `cancelled` | 撤销新提交并核对真实退出。同一意图重复不改原因。即使自然退出也独立记录事实。任一迟到 ACK 不重开终态。已证实排空的 `verifying/verification_failed` 可直接确认取消 |
| 取消与发布竞争 | `BeginPublish` 比较当前 A、epoch、revision、预期旧 G 和空取消意图。取消先赢则禁止切指针。发布先赢则 R/A `publishing` | 鉴权后的取消先查已提交发布意图（优先于通用版本冲突），立即返回 `409 PUBLISH_IN_PROGRESS` 和当前状态。发布完成后返回已成立的终态 |
| 投影完整新 G | 一笔事务登记全套衍生索引、切 `projected_generation`、G `retained`、R/A `succeeded`、关闭 A、释放缓存并写唯一发布事件 | 读事务只见一套完整投影。`succeeded/failed/cancelled` 为 R 吸收态。显式引擎续跑只从 `retryable` 开始 |

关闭 A、设置 `finished_at`、清空 `active_attempt_id` 与释放 `held` 在同一事务。租约到期只授予对账机会。已 claim 但 `launch_permitted_at` 为空时，恢复器可在写者锁内对原 A、租约所有者和版本做 CAS 接管，保留单调 claim 标记，旧所有者不能取得许可。许可一旦发出即按可能已启动处理。原 Python 的独占领取、先记取消再清场、最终失败 CAS 可能输给并发取消，以及旧代一直可读到投影提交的行为都有回归锚点。[领取与事件 L2016](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/persistence/repositories.py#L2016) · [原子结果提交 L1156](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/persistence/repositories.py#L1156) · [恢复时复查清场 L454](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/run_recovery.py#L454) · [取消争用 L1242](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/services/test_run_recovery.py#L1242) · [旧代读事务 L213](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/services/test_atomic_result_bundle.py#L213)

### 执行事实与恢复证据

**ADR-10（IRENE-464）。** 在[标准包内部步骤契约](workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)下，同一内部进程可有多条同标签记录。执行清单按实际任务区分，内部步骤没有样本和文件归属。父次成功的内部计算这次可以不执行或重新计算。实际命中缓存时，沿同一运行、版本、输入封套和会话核实来源。交付任务继续使用冻结的产物匹配与复用条件。重启按原契约重放，缺证据不升级为完整，保留现有执行、发布与恢复状态。

**ADR-08 已批准，以下增量待验收。** 仍用本节的 Run、Attempt 与 Generation。驱动报告该次尝试实际观察到的事实，服务层沿用既有状态和权限。一次检查失败只影响依赖那份证据的判断。

| 观察 | 对外结论 | 允许的动作 |
| --- | --- | --- |
| 尚未确认排空或执行归属 | 继续对账，退出码不能代替排空 | 保留占用，不能发布或恢复 |
| 已排空，退出 0 | 进入 `verifying`。完成整代发布和投影后才是 `succeeded` | 必需来源、产物或 QC 证据不足时按原阶段进入 `verification_failed`，不能用上次结果补缺 |
| 已排空，非零退出，任务记录可独立核实，仅缺下一次恢复所需的缓存数据库 | 保留失败事实和已核实的任务历史，不能宣称缓存可复用 | 不发布、不提供恢复目标，不能因后来补回缓存而自行恢复资格 |
| 产物来源相互冲突或本次用过的缓存无法追溯 | 保留排障信息。冲突不能当作普通信息缺失 | 拒绝本次交付及有冲突的复用，不切换 CURRENT |

**验收。** 对同一组已排空的合成记录，在首次收尾前移除仅供后续恢复的数据库。退出状态不变，原任务在重启后仍可按权限查看，原 Run 不可续跑。把缺项改为任务身份或父链不符时，不得展示完整记录。原先已发布的代在正常缓存清理后依然可读。沿用原取消优先级、幂等收尾和同代读取约束。不得补造历史证据。

### 发布协议与恢复判定

每个 `generations/<g>/` 共同封存 `bundle.json`、`artifacts.json`、`samples.json`、`qc.json`、`result-contract.json`、`lock.json` 和 `manifest.json`。`result-contract.json` 是 G0-S3 §3 的公开验证词典。`bundle.pack.lock_sha256` 指向 Pack 准入锁，其中记录词典 RFC 8785 原字节的 SHA-256。封存者核对摘要后将词典原样复制到代根。`bundle.documents["result-contract.json"]` 和 manifest 的同路径成员均记录该文件的原字节数与 SHA-256。复制出的完整代在断网且 Pack 缓存为空时也能校验结果。

`manifest.tracks[]` 按 G0-S3 §6 记录展示轨道。`ready` 项在 `tracks/<artifact_id>/` 同代封存 BGZF 数据、TBI 索引和 provenance，manifest 逐件绑定路径、字节数和摘要。超出 `track_precompute` 预算记 `deferred`，超出单件硬上限记 `source_too_large`。通过科学校验的 BED/BEDPE 若任一区间的半开终点超过 `2^29`，整条展示轨道记 `unindexable`，`reason_code` 为 `TBI_COORDINATE_RANGE`，原始科学文件照常封存、校验和下载。这三类条目保留公共标识、`status` 和 `reason_code`，省略 data、index 和 provenance 文件引用。显式 Prepare 可将 `deferred` 项生成到易失的 `track_cache_root`。对已封存的 `unindexable` 项，重复 Prepare 直接返回同一状态和原因，缓存与封存代均无写入。

设 `B=bundle_root/runs/<run_id>`。`g` 是服务分配的永不复用的单个安全路径分量。`CURRENT` 的字节为 ASCII 代标识加一个 LF，首发前文件缺席。旧代保持只读。默认在线请求固定 DB 已投影的代，显式选代则固定已获准的保留代。磁盘消费者一次读取 `CURRENT`，随后所有文件使用同一 `g`。指针已切、投影未完成的间隙，在线读者可继续读完整旧代，首发时报告正在发布。

1. `verifying` 中冻结本 A 的封存清单、各文件字节数与摘要，包括核过 Pack 准入锁的词典、执行快照及已生成的轨道成员。将各轨道的最终状态写入冻结的 manifest 字节。`manifest.json` 列出其余封存文件，在第 3 步最后写入，自己的摘要由发布意图绑定。授予发布许可前保证冻结证据与清单已持久化，保留至恢复结束。执行器在同一调用中从冻结直接进入发布时，只对冻结集合完整验读一次。独立调用发布入口时重新验读待发布集合。两条路径都在安装时核对清单摘要并逐件验算复制内容，不保存可复用的跳检标记。
2. 唯一控制宿主上的发布者、恢复器和旧代 GC 共用 `db_root/locks/<run_id>/publish.lock` 的内核排他锁（`flock`）。锁文件位于受控持久目录，永不随缓存/代回收或换 inode。服务用可加锁的常规 FD 持锁并设置 `O_CLOEXEC`。持锁后重读 DB 和 `CURRENT`，再执行 `BeginPublish(prev_g,g,A,epoch,manifest_sha256)`。锁持续到磁盘切换和 SQL 投影结束。任何 SQL 租约过期都不能越过还持锁的旧进程。所有文件写者遵守同一把锁。
3. 在目标卷私密 `B/.staging/<g>/` 新建独立文件，跨卷用复制。按已验证的意图和 manifest 逐件复制，在独占临时文件写入过程中同时核实字节数与 SHA-256。完整读到 EOF、核对通过并成功写入和同步才可改名。新写成员无需复制前预读或写后重读原件。恢复时复用 staging 或目标代必须重新完整验读。封存后工作目录的修改不得改变代内字节。禁止指向可写源的软链/硬链。同步每个文件、manifest 和自底向上的各级目录（含新建的上层目录）。同步目录须另开可 `fsync` 的目录 FD。
4. 在同一挂载无覆盖 rename 为 `B/generations/<g>/`，同步源、目标父目录。已存在目的地时只可验证完整相同代。将新指针写入同目录的独占临时普通文件并 `fsync`，核对前代，再原子 rename 替换 `B/CURRENT` 并 `fsync(B)`。这是磁盘提交点。`EXDEV`、`ENOSPC`、同步错误和摘要冲突都须留下可诊断状态。[rename 语义](https://man7.org/linux/man-pages/man2/rename.2.html) · [目录项持久化](https://man7.org/linux/man-pages/man2/fsync.2.html)
5. `ProjectGeneration` 按相同意图及 manifest 摘要幂等提交。事件键由 `(run_id,g,published)` 确定。同键异摘要为冲突。成功 Run 的同代重建索引不产生新 Attempt。若将来授权以冻结证据重新封代，仍比较旧 G，走同一物理锁、意图和投影协议，不能重开已成功的引擎。

| 持锁后的事实 | 恢复动作 |
| --- | --- |
| 意图存在，`CURRENT=prev_g`（首发可为空），staging 缺失或不全 | 保留旧可见代，按冻结的字节清单补齐并同步。源无法验证则隔离并报告，禁止重跑引擎补证据 |
| `generations/<g>` 完整，`CURRENT=prev_g` | 重验身份/摘要和所有必要目录的持久化后切指针、投影 |
| `CURRENT=g`，DB 仍指向 `prev_g` | 重验完整 G，同步指针及父目录，再补一次 SQL 投影 |
| `CURRENT=g` 且 DB 已投影同一摘要 | 返回已完成，重复恢复的发布事件和引擎启动增量均为零 |
| 删除或瘦身意图已提交 | 在 `publish.lock` 下优先按第 3 节恢复该操作。当前代有经核实的 deleting/deleted 墓碑时，已移除的 `CURRENT` 是预期结果。保留指向墓碑的 DB 投影用于默认视图返回 `410`，Run 仍可访问时，历史保留代仍可显式读取 |
| 无相符意图的孤立 staging/代、摘要冲突、无删除依据的非首发指针缺失或意图之外的指针值 | 停止自动切换与 GC，隔离异常对象，保留最后可验证的视图并告警。禁止选择“最新目录”推断赢家 |

已提交的发布意图发生完整性冲突时，在 `publish.lock` 下复核意图、Attempt 与 epoch，保留 `publishing` 及缓存占用，将 `failure_phase` 记为 `publish_integrity`，只写一次 `publication_quarantined` 审计。首次报告 `PUBLICATION_QUARANTINED`、Run 和目标代。自动轮询跳过该意图，重启时服务报告隔离并继续提供已验证视图，`doctor --recover-profile` 返回失败。保留现场供人工核查，恢复源字节不会自动解除隔离。

清单最后写入。已写清单的暂存目录须整代验读。未写清单的暂存目录可整体移到同代唯一的 `.staging/.incomplete-<g>`，再从冻结源恢复一次。该位置已占用时隔离，禁止覆盖、盲删或另起随机目录。

`admin reindex` 在已准入的发布根校验 manifest 后仅重建结果读索引。账户、ACL、队列、取消意图和未释放的 pin 由控制面备份恢复。缺失时关闭相应访问、执行及回收。索引外键要求匹配的可信 R/A 记录。整库丢失时可离线核验封存字节，恢复控制记录后才可重建在线投影。旧 `run_result_attempts` 记录索引尝试。v1 的 `run_attempts` 记录引擎调用，两者不能按 Run ID 直接转换。[原 assignment L1228](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/persistence/models.py#L1228) · [旧结果尝试 L1576](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/persistence/models.py#L1576)

已瘦身代的 `admin reindex` 以原 manifest 和控制库中已提交的逐产物瘦身事件为依据。灾后从可信备份恢复控制记录。重建索引时核验 manifest 原字节和留存文件摘要，再将有匹配 `(run_id,generation,manifest_sha256,artifact_id)` 墓碑的索引行重建为 `pruned`。其他缺件作为完整性错误阻断重建。已删除的代仅恢复墓碑。在线结果中的 `ARTIFACT_PRUNED` 需要控制面证据。离线仅有原 manifest 的副本列出缺件并以非零状态退出。

## 3. 同 Run 续跑与两种 GC

### 稳定的执行缓存与一次性执行身份

`W=work_root/runs/<run_id>`。`W/cache/{config,launch,work,out,home,nxf-home,tmp}/` 的规范绝对路径贯穿同一 Run。`W/attempts/<a>/` 按 Attempt 独占创建，存放诊断配置、日志、trace、report、timeline、DAG、退出回执及冻结证据。私有目录默认 `0700`，文件默认 `0600`。引擎只写获准的缓存和本 A 的诊断区。控制面单独保管回执与已冻结证据。

首次独占物化 samplesheet、科学参数、平台配置及分析身份，此后逐件验原字节、规范路径和输入修订，保留 mtime。`cache_envelope_sha256` 是版本化清单的 RFC 8785 规范 JSON 字节的 SHA-256。清单包含 Pack 合约及上游提交、引擎/JDK/插件版本、容器 digest 或获准 SIF 摘要、科学配置和被消费的环境、样本映射和顺序、FASTQ/参考/索引的不可变修订与摘要、站点路径映射。文件大小及 mtime 还与准入时的观察值核对。不可信或可改写的来源需要重新验证内容。Attempt 名、日志路径和清场标签单独记录。平台准入摘要和引擎每个任务的哈希有各自的用途。[独占新建 L377](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/materialization.py#L377) · [重建时核对 L336](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/local_execution.py#L336)

| 引擎 | 受控启动及证据 | 不满足条件时 |
| --- | --- | --- |
| Nextflow 25.04.3 | CWD 固定 `W/cache/launch`，`-work-dir W/cache/work`、outdir `W/cache/out`，`HOME`/`NXF_HOME` 固定到 `home`/`nxf-home`。显式设宿主 `TMPDIR=W/cache/tmp`。Apptainer 的 `NXF_TEMP` 放在已绑定的 `W/cache/work/tmp`。`NXF_CACHE_DIR=W/cache/nfmeta` 或已登记的 head 本地持久 `<engine-local>/nfmeta/<run_id>`，保留其中 `history` 和 `cache/<uuid>/{db,index.<name>}`。用稳定科学配置生成平台独占的 `-C` 包装配置，日志与报告路径指向本 A。以原 `-resume <session_uuid>` 配合新 `-name hw-<run短号>-a<n>` 启动，`n=attempt_no`，短号在缓存命名空间中唯一 | 缺 history、LevelDB、原 session 绑定或可信路径，拒绝续跑并给出原因。同一 `-name` 不重用。诊断配置不得修改科学参数 |
| Snakemake 8.30.0 / ENCODE 旧续跑模式 | 固定 `--directory`（`W/cache/launch`）、受管 `--configfile`、规则输出及 `.snakemake/{metadata,incomplete,locks}`，保留 analysis identity/effective config。原作业已排空才加 `--rerun-incomplete`。按引擎的 input、mtime/校验和、参数、代码和环境判据重做规则 | 身份标记漂移或输出目录来源不明则拒绝。残余锁需在证实原写者退出后按引擎协议处理。该选项会跳过 incomplete 外部 job ID 恢复，不能据此推断远端已停 |
| Snakemake 具名输出 | `--directory` 使用本次独占的 `W/cache/launch/<attempt_id>/work`，受控文件按第 4 节只读交付。按本次排空时的文件清单核验 | `resume_capability=none`，拒绝同 Run 续跑 |
| Hi-TrAC | `resume_capability=none`。每次调用独占创建工作子目录，完成后保留 `complete.json` 证据 | 拒绝同 Run 引擎续跑。显式提交全量新 Run 使用干净的 Attempt 工作区，保留旧证据 |

Nextflow 配置固定 `process.cache='standard'`，禁用 `lenient`。普通外部文件在 standard 下通常按路径、大小和毫秒 mtime 入键。session、process、脚本、输入值、被引用的变量/环境依赖和镜像也会影响相应任务。改写同字节 CSV 可重算直接消费它的分支。新运行名和报告目录不应进入科学输入。共享 work 只有在 head 与计算节点路径、权限、毫秒 mtime、可见性和缓存锁均通过站点验证时才宣告可续跑。[任务键](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nextflow/src/main/groovy/nextflow/processor/TaskProcessor.groovy#L2201-L2253) · [文件键](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nf-commons/src/main/nextflow/util/HashBuilder.java#L382-L393) · [运行名检查](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nextflow/src/main/groovy/nextflow/cli/CmdRun.groovy#L501-L515) · [LevelDB 布局](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nextflow/src/main/groovy/nextflow/cache/DefaultCacheStore.groovy#L63-L91)

封存 Nextflow 输出只消费**本次 trace** 的 `COMPLETED` / `CACHED` 记录。平台配置 [Pack §5 的完整私有 trace](workflow-pack-and-hook-v1-spec.md#s1e-逐任务执行与复用)，用原始数值和独占的本次索引逐项核对。排空时固化任务与来源证据。未成功的 Attempt 还要记录同会话 LevelDB 的 CURRENT 指针、有效清单与数据文件身份。预约前及锁内启动前重新核对库和成功子集，原库缺失、空目录或文件被替换均拒绝。新执行会更新 LevelDB，排空后单独记录新状态。结合本 A 的 session、完整 workdir、Pack 声明的输出和样本锚点，映射到具体普通文件，逐件核大小与摘要。若 `publishDir` 已有同名文件，必须与本次任务的确切源核对或直接从该源封存。未被本次 trace 解释的旧目标一律排除。缺 trace、歧义映射或缺必要锚点停在核验阶段。旧版默认 `publish.overwrite = !task.cached`，冷启动验收又只允许 `COMPLETED`，两者都不能充当续跑验收。[引擎发布条件](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nextflow/src/main/groovy/nextflow/processor/TaskProcessor.groovy#L1399-L1404) · [旧配置与 trace L896](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/bulk_rnaseq/execution.py#L896) · [冷启动断言 L33](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/bulk_rnaseq_real_execution/test_runner_composition.py#L33)

旧 bulk 入口由输入摘要派生固定运行名，旧 ENCODE 入口的 argv 没有 `--rerun-incomplete`。[Nextflow 与 nf-core 固定版本 L82](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/bulk_rnaseq/runtime_assets.py#L82) · [旧 argv 与环境 L496](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/bulk_rnaseq/execution.py#L496) · [Snakemake 命令 L324](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/adapters/encode_execution.py#L324) · [分析身份保护 L452](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/workflow/Snakefile#L452) · [incomplete 与外部作业](https://github.com/snakemake/snakemake/blob/v8.30.0/snakemake/dag.py#L492-L511) · [Hi-TrAC 保留旧证据 L28](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/test/adapters/test_hitrac_qualification.py#L28)

### 缓存占用、回收与代级读者

| 操作 | 竞争点 | 完成与恢复 |
| --- | --- | --- |
| 同 Run resume | 鉴权后要求 `R=retryable`、尚未发布、无取消意图、父 A 已排空、`cache_state=ready`、缓存未过期、能力及 envelope 匹配。一次 `ReserveResume` 插入新 A、设置 `resumed_from_attempt_id`、递增 epoch、`ready → held(A,epoch)` 并入队 | 两个不同键仅一方成功，同键返回同一个 A。撤权按 ACL 拒绝。已授权请求可区分 envelope 不匹配、`evicting`、`purged`、TTL 到期和 `cleanup_state` 未证实排空。冷跑需另行显式提交 |
| work TTL / 配额 GC | 只选择完成过一次执行且 TTL 到期或被配额策略选中的 R。`ready → evicting(gc_id)` 要求无活动 A、发布/恢复占用且旧写者已排空。shim 在科学执行期间持稳定的 `db_root/locks/<run_id>/work.lock`。回收器取得同一物理锁后重查占用。shim 在首次 spawn 前也必须持锁复查自己的许可 | 仅将 `W/cache` 和另存的本地 nfmeta 在**各自卷内**改名至该 `gc_id` 的私有隔离区，逐项删除并同步父目录，全部完成才 `evicting → purged`。崩溃由同一 `gc_id` 识别原路径/隔离路径并补完。保留 `W/attempts` 和科学代。远端排空、锁或卷身份不明时停止 |
| 打开代专属读请求 | 先鉴权并在一个短写事务内固定 `(run_id,generation)`，同时要求 Run 的 `deletion_state=active`、代为 `retained`，检查产物修订及可用性，已瘦身时返回 `410 ARTIFACT_PRUNED`，仍可读时插入 reader pin，提交后才开 FD。浏览器建立可续期 session pin 跨越相邻请求的空档。BAM、BAI 和后续 Range 共用 G。每个在途响应另持 reader pin | reader 的 `holder_ref` 绑定服务实例与进程身份，session/handoff 则绑定获准的会话/交接。每次请求重查 ACL。强 ETag 绑定该不可变文件摘要，选代 URL 和合法 Range 返回同代 `206`、准确 `Content-Range` 与字节数。pin 成功即登记释放，打开失败、审计失败、断连及正常关闭均关闭 FD、释放 reader pin。在途 reader 只有显式释放或证明持有进程已退才可清理 |
| 旧代自动 GC | 取得 `publish.lock`，核对磁盘 `CURRENT`，再于同一短写事务比较 DB 投影、在途意图的前后代、`state=retained`、零 pin、`runs.deletion_state=active` 及下文有效保留策略。仅终态 Run 上有效策略为 `ephemeral` 且所有适用期限已到的旧代可自动回收，CAS 到 `retiring(gc_id)`。新 pin 与此 CAS 互斥。投影滞后期同时保护磁盘与 DB 两个头 | 同卷隔离后回收，删除该代衍生索引，留下 `deleted` 墓碑。按同一标记恢复中途回收。新请求对获准但已回收的代返回 `410 Gone`，禁止静默跳代。`retiring` 拒绝新读者。过期 session 不能再发新请求。已接纳的慢流仍由 reader pin 保护 |

清场标签绑定 `(run_id, attempt_id, epoch, endpoint_id)`，其中 endpoint 取持久的 `cleanup_endpoint_id`。清场命令只作用于该元组对应的 cgroup、容器或作业，先核实端点，旧 A 的迟到清场不能触碰新 A。旧实现仅对绝对工作路径取摘要，复用 W 会得到相同标签。[旧标签 L13](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/platform/managed_containers.py#L13)

持久 handoff pin 保护直接读盘的受控交接。不能登记读者的直接分发代默认保留，或交付独立导出副本。单持 BAM FD 无法保护下一个 BAI 请求，也无法维持旧实现逐块检查的目录链。旧代 GC 与 work GC 各按自己的条件领取，各自只删除所属卷上已登记的对象。[下载逐块复核 L143](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/artifact_downloads.py#L143) · [Range 读取 L89](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/browser_bytes.py#L89)

### 三级可控删除与保留策略

**不可变不等于永久禁止删除。** 不可变保证活跃代存续期间不被原地改写、同一读者不跨代撕裂；经授权的用户或管理员仍可回收执行缓存、重型产物、整代或整次 Run。`runs` 与 `run_generations` 分别保存 `retention_policy` 和可选 `retention_expires_at`；两级同时存在时按 `pinned > standard > ephemeral` 取较强保护。策略变更本身需要独立权限、预期 revision 和审计，不能用普通运行编辑接口修改。

创建 Generation 时从 Run 继承当时的策略和期限。整 Run 回收需要逐代核对有效策略及 reader/session/handoff pin。策略变更与领取回收在同一写连接上互斥，领取前发生的保留锁必须被看到，已领取的操作完成后才开放下一次变更。

| `retention_policy` | 自动与手动回收语义 |
| --- | --- |
| `ephemeral` | 用于测试/试跑，必须有到期时间；仅终态且满足全部排空/pin 条件时可按站点策略自动 Purge 或 Delete |
| `standard` | 默认值；work 可按 TTL/配额清理，科学产物只允许授权用户或管理员显式 Prune/Delete |
| `pinned` | 论文或重要成果；Artifact/Generation/Run 回收一律 `409 RETENTION_PINNED`，显式解除保留锁并审计后才可执行。终态 work 缓存仍可清理 |

| 级别 | 前置、原子状态与完成结果 |
| --- | --- |
| **1 · work Purge** | 完全复用上文 `ready → evicting(gc_id) → purged`、work 物理锁、TTL/配额与排空规则。只清执行缓存和另存引擎元数据，保留 Attempt 证据与全部科学代；`retention_policy=pinned` 不阻止这一级 |
| **2 · Artifact Pruning** | 取得 `publish.lock`，在同一事务核对 Run 和目标代的有效策略、零 pin、当前 manifest 和发布意图。一次提交 `retained → pruning(prune_id)`、操作意图及展开后的确切重型产物清单。新读请求得到 `409 ARTIFACT_PRUNE_IN_PROGRESS`。按下述清单隔离并删除，提交逐件瘦身事件和 `run_artifacts.availability=pruned` 后才恢复 `retained` |
| **3 · Generation / Run Delete** | 所属 Run 须无活动 Attempt、旧写者已证实排空。持 `publish.lock`，整 Run 删除时再取 `work.lock`。在短写事务内重查排空、发布意图、有效策略和目标的零 pin，整 Run 须逐一检查全部子代。连同安全审计和确切目标清单，原子地将 `run_generations.state` 从 `retained` 改为 `deleting` 或将 `runs.deletion_state` 从 `active` 改为 `deleting`。新读目标即得 `410`。领取启动、续跑、发布或新 pin 时须重查相关删除意图。各卷在本卷隔离并回收，全部目标同步后才记 `deleted/deleted_at`，清除目标的业务读索引并保留安全墓碑 |

同一操作先校验权限，再查 `(run_id,operation_key)`。在 `security_audit_events` 中随状态 CAS 原子登记唯一 `lifecycle_intent`，绑定 actor、operation_id、预期版本、模式和规范请求的 SHA-256。同键同请求返回原进度，同键异请求返回 `409 IDEMPOTENCY_CONFLICT`。同一事务登记逐目标事件，载荷只含受控卷和对象的逻辑 ID、预期代/manifest 及文件身份。后续恢复以持久清单为准。这些审计事件独立于可重建的结果读索引。

回收器先把目标改名到按操作及目标标识确定的同卷隔离位置，同步两个父目录并记下隔离完成，再删除隔离对象和同步父目录。恢复时继续持有相同的物理锁，按逐目标状态检查原位与隔离位并复核对象身份。已证实隔离的目标可幂等完成删除，尚无隔离证明且两处都缺失时报告完整性错误。各阶段事件键绑定操作、目标和阶段，重复恢复保持一次效果。多卷 Run 删除覆盖本 Run 已登记的 work、单独的引擎元数据和科学代。

Pruning 只允许删除清单内的重型科学字节，轻量 counts、peaks、BigWig、QC、样本与谱系按请求保留。**绝不改写原 `manifest.json`、bundle 或幸存文件**：manifest 继续记录封存时真实字节和 SHA-256，在线索引的 `pruned` 是独立管理事实。被删产物及其 Range/download 返回 `410 GONE`，稳定错误码 `ARTIFACT_PRUNED`；不得改指 CURRENT、其他代或同名文件。裁剪后的离线副本不得宣称通过完整原始代 verify，必须报告缺失/已裁剪证据；轻量文件仍可逐项验原摘要。

删除当前代时不得自动提升旧代。服务先固定删除墓碑，再原子移除 CURRENT 并同步目录；默认视图和显式该代请求均返回 `410 GONE / GENERATION_DELETED`，其他幸存代只能被显式选择。Run 删除使用 `RUN_DELETED`。进行中的 Prune/Delete 分别返回 `409 ARTIFACT_PRUNE_IN_PROGRESS` 或 `410` 的 deleting 墓碑；重试同一 operation key 返回同一操作进度，不新增删除事件。

业务事务接口增加 `PruneArtifacts`、`BeginGenerationDelete`、`BeginRunDelete`、`CompleteLifecycleOperation` 和策略变更操作，均执行授权、预期版本、非负/同代集合及幂等检查。操作入口如下；CLI 与 HTTP 共用 `internal/run`，不允许 CLI 直接删目录：

| 操作 | 复用的既有 HTTP 资源与请求语义 |
| --- | --- |
| work / 整 Run 删除 | `DELETE /api/v1/runs/{run_id}`，封闭请求体 `{mode:"work"|"run",expected_revision,operation_key}` |
| 整代删除 / 按角色瘦身 | `DELETE /api/v1/runs/{run_id}/generations`，封闭请求体 `{mode:"generation"|"artifacts",generation_id,manifest_sha256,expected_revision,operation_key}`。`artifacts` 模式另要求 `artifact_roles` 或 `artifact_ids` 恰有一个非空集合，仅准入该代已声明、允许瘦身的重型产物。空选择、未知或跨代 ID、受保护成员均在领取前拒绝。`generation` 模式拒绝这两个选择字段 |

两个入口只接受 owner/admin 的相应授权和 `execute` scope，成功受理返回 `202` 与 operation ID；pinned、版本不符、活动 Attempt/pin 或身份不符分别在删除任何字节前失败。CLI 提供对应的 `run delete`、`generation delete`、`generation prune --role ... --yes` 薄封装，均要求显式确认并输出相同 JSON 状态。**S4 §4 的 36 paths / 41 operations 是 SPA/Agent 工作台契约；这里新增的是同一既有路径上的 2 个特权运维 DELETE 操作，不新增 path、不进入 SPA 生成客户端，也不暗改其 41 操作计数。** 工作台契约按 S4 表逐项计数，独立的运维契约核对上述两个方法。启用可选 Agent 路由时，两者合计注册 36 条路径、43 个操作。

## 4. 四卷准入与 Linux 路径绑定

卷角色是权限边界。同一物理盘可以提供互不重叠的受控目录。禁止通过 bind 别名或可写父目录把控制库、发布根或只读修订暴露给引擎。部署记录逻辑根、允许的子挂载和读写主体。`doctor` 与服务启动对实际打开的根执行相同检查。

| 角色 | 生产准入 | 运行约束 |
| --- | --- | --- |
| `db_root` | 单控制宿主独占的本地持久盘。ext4、XFS、Btrfs、经站点验证的本地 ZFS 为候选 | DB、`-wal`、`-shm` 同目录，目录与锁仅控制面可写。挂载和持久性不明即拒启 |
| `work_root` | 本地盘，或通过站点跨节点实测的 NFS/Lustre 可清理工作盘 | 固定绝对路径和受管 UID/ACL，工作区独占可写。共享 work 可配 head 本地持久的引擎元数据。换 head 须证实仍绑定同一缓存和写者锁，否则只能显式冷跑 |
| `bundle_root` | 可验证同挂载 rename、文件与目录 fsync、掉电重挂后持久性的卷。共享盘须用同一站点夹具验证 | 仅受信发布/回收服务有写权。执行身份和消费者无写权。staging、generations、指针临时文件分别与各自 rename 目标同挂载 |
| `reference_root` 和授权 inputs | 按部署登记每个只读修订根、输入根及其挂载身份，允许独立 bind。输入授权范围还须与快照相符 | 引擎只读访问固定 URI/修订与准入摘要。公开结果用逻辑引用，保留本地物理路径于控制侧 |

### 本地 Nextflow 的只读输入（IRENE-271）

首次调用和同 Run 续跑都从 `W/cache/launch` 按计划中的相对路径读取样本和参考。沿用[受控快照 v2 和原生计划](workflow-pack-and-hook-v1-spec.md)，计划、输入封套及公开结果格式不变。无文件绑定的 Run 沿用原目录和封存记录。

1. 预检和预约仍按快照重放。只取被消费的读端绑定及选中参考修订的完整成员，复用准入根 FD、相对名、文件身份、长度和 SHA-256。不同来源同名、文件与目录重叠、占用 `plan`、输出或引擎控制路径均拒绝。多个修订共用同一参考文件时只物化一次。
2. 预约后在 `work.lock` 内从核过身份的 FD 一次流式复制并同时核摘要。副本独立于源件，随本 Run 的工作缓存回收。禁止复制整根、链接回源或把源根、绑定清单和控制记录交给引擎。启动前在现有私有挂载命名空间将输入文件及其子树设为只读，保留引擎输出的写权限。挂载失败则不启动负载。
3. 控制卷封存副本清单的身份摘要。续跑重新核对源绑定、原计划、会话和副本，保留路径、inode 和 mtime。缺件、增件、同字节替换、来源或副本漂移均拒绝，禁止从当前草稿、其他修订或旧缓存补件。已有外部绑定但缺副本封存记录的旧尝试不能续跑。排空及发布核验继续核对启动视图。

用两组本地合成文件和进程替身验收。首次启动及中断恢复只读到所选成员，不能写回，未选的同目录文件和其他修订不可见。注入上述冲突和漂移后，后续尝试不能启动。

### Snakemake 具名输出的只读输入（IRENE-296）

受控 `output_mode: files` 沿用上述快照重放、文件选择和流式核验。预检只核对计划与路径，保留 `plan/`、`results/` 和 `.snakemake/`。明确启动、预约成功后才在 `W/cache/launch/<attempt_id>` 独占创建本次目录，在其新建的 `work/` 中按计划相对路径放入选中输入和参考成员的独立副本。控制卷将副本清单绑定到本次 Attempt。领取前重放同一预约只核对已封存副本，缺失、替换或无封存的旧目录均拒绝。

本地监督进程或容器运行时只读挂载副本的各顶层文件或子树，保留原生记录与结果目录的写权限。启动前核对完整目录和计划。排空后按私有封存的顶层相对名复核全部输入子树和计划，允许引擎在其外新建私有工作目录。只有 `results/` 下具备[本次输出完成证据](workflow-pack-and-hook-v1-spec.md)的文件可交付。不增加续跑能力。用文本标记与引擎替身核对预检零启动、改草稿不换件、未选成员不可见、只读且不混入同名旧件。冲突、缺件、身份漂移或缺完成证据时不得发布。

### WAL 卷识别

1. 在服务的挂载命名空间对根 FD 做 `fstatfs`。调用 `statx(fd,"",AT_EMPTY_PATH,STATX_MNT_ID,…)`，确认返回的 mask 含所请求位，再按该 mount ID 查 `/proc/self/mountinfo`。读取挂载根、挂载点、选项及分隔符后的 fstype/source，核对实际写权限、单控制主机和持久后端。容器内单独挂入的本地盘按其自身 FD 判定。[mountinfo](https://man7.org/linux/man-pages/man5/proc_pid_mountinfo.5.html) · [statx 掩码](https://man7.org/linux/man-pages/man2/statx.2.html)
2. 交叉核对 fstype 和 magic。ext 系列共享 `0xef53`。XFS `0x58465342`、Btrfs `0x9123683e`、ZFS `0x2fc12fc1` 为候选。拒绝 NFS `0x6969`、Lustre `0x0bd00bd0`、GPFS `0x47504653`、CIFS/SMB2 `0xff534d42/0xfe534d42`、CephFS `0x00c36400`、FUSE `0x65735546` 和未知类型。生产拒绝 overlayfs `0x794c7630` 和 tmpfs `0x01021994`，仅在显式标明临时 CI 的模式放行这两类并在 doctor 输出。
3. 打开 SQLite 前检查已存在的库及 WAL/SHM 叶均为同挂载普通文件，拒绝链接与单文件 bind。新文件仅可在控制面独占目录内创建并复核。在已准入的同目录独立探针库检查 WAL 回值、跨进程写锁和重开恢复。[SQLite 共享内存条件](https://sqlite.org/wal.html)

### 按根 FD 绑定

从可信部署目录逐级拒绝符号链接，给每个声明挂载根持有 `O_PATH|O_DIRECTORY|O_CLOEXEC` FD，记录 mount ID、设备及 inode。对请求只接受授权根别名和分量化的相对路径。绝对路径、空分量、`.`、`..`、NUL 均在打开前拒绝。对嵌套挂载按声明选最具体根，从它自己的 FD 开始。

挂载拓扑由可信管理员控制，变更时重新准入。卷内允许嵌套时逐段检查所经过挂载都已声明，每次从已验的分量 FD 继续，拒绝未登记挂载。仅在要求**无子挂载**的卷根追加 `RESOLVE_NO_XDEV`。同设备 bind 也会触发 `EXDEV`，不能对全站无条件启用。[openat2 路径与挂载语义](https://man7.org/linux/man-pages/man2/openat2.2.html)

```text
leaf = openat2(rootfd, rel, {
    flags:   O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK,
    mode:    0,
    resolve: RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS | RESOLVE_NO_MAGICLINKS
             [ | RESOLVE_NO_XDEV on a mount-free subtree ]
})
```

`fstat(leaf)` 确认普通文件、预期身份/大小，再按修订验证摘要。返回绑定的 FD 和关闭责任，从此 FD 读。审验过的路径字符串不能替代 FD。可变输入按绑定修订复查父项与叶，强不可变代加 pin 后才允许按固定范围流读。需要按文件名重开的外部引擎只能看到已绑定的只读修订或受管不可变副本。所有错误路径释放已取得的 FD。[输入 FD 交接 L192](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/input_file_access.py#L192) · [下载 FD 链 L650](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/src/encode_pipeline/services/artifact_downloads.py#L650)

Linux 5.6 之前缺 `openat2` 时，仅在目录祖先由可信主体控制且遍历期间稳定的树上逐分量 `openat(parentfd,…)`。中间项要求 `O_DIRECTORY|O_NOFOLLOW|O_CLOEXEC`，叶使用上列普通文件 flags，保留父 FD 并逐项核对身份和 mount ID。`STATX_MNT_ID` 自 Linux 5.8 提供，旧内核使用可信 `/proc/self/fdinfo/<fd>` 的 `mnt_id` 对同一份 mountinfo。`st_dev` 相等不能证明未跨 bind。无法证明边界或挂载身份时拒绝该卷/访问。`ELOOP`、`EXDEV`、权限拒绝不能触发较弱重试。**该回退是 G3 发布前真机验证项，不是 G1 PoC 的硬阻断；G1/G2 先在现代 Linux（≥5.6）验证原生 `openat2` 路径，旧内核未实测前不得宣告支持。**[fdinfo 的挂载标识](https://man7.org/linux/man-pages/man5/proc_pid_fdinfo.5.html)

**本地兼容性检查。** 仅当系统报告早于 5.6 且原生调用返回 `ENOSYS` 时使用上述逐级访问。父目录只接受 root 或有效用户控制的稳定目录。公共临时目录只允许带 sticky 位的受信路径分量，不能直接作卷。挂载边界以打开卷的 FD 为准。拒绝链接、跨挂载、不可证明身份和不可信父目录。旧系统上的 `doctor` 分别报告原生能力和实际目录检查结果。独立内核的虚拟机用于开发回归，不替代发布前真机验收。

## 5. 清场证据与 Slurm / PBS 兼容契约

### 隔离等级与执行驱动

`helixweave doctor` 报告实际可用的 `isolation_level`、`cleanup_scope` 及降级原因。每 A 在授予启动许可前锁定相同字段和端点，封存在该代 `lock.json`。控制面重启时须重新验证端点，不能用本次探测结果替换原 A 的绑定。

| `isolation_level` | 执行与取消 | 排空证据 |
| --- | --- | --- |
| `cgroup_v2` | 有可用委托时优先用每 A 专属子树。受控引擎及后代从首次执行起即在该子树中，外部观察者在树外。先禁止新增启动，再对原实例限时优雅终止并按需强制停止 | 原子树的 `cgroup.events` 报 `populated=0`，同一范围内的受管容器和外部作业也完成对账。[内核对 populated 的定义](https://docs.kernel.org/admin-guide/cgroup-v2.html#un-populated-notification) |
| `subreaper_pgid` | 本地执行未获 cgroup 委托时，仅按显式部署策略降级。若要求 `require_cgroup_v2` 则拒启。独立 `__shim` 先设 `PR_SET_CHILD_SUBREAPER`，为引擎建立专属 SID/PGID，子进程设置 `PR_SET_PDEATHSIG` 后复查父身份。shim 独占 wait，向已核实的原进程组发 TERM、超时后 KILL 并收割被收养的后代 | shim 的最终回执、已知进程及容器/作业清单完整且全部排空。单一 PGID 消失、PID 查无结果、父死亡信号或 shim 自身被杀均不足以证明所有后代已退。缺证据保持 `reconciling`。[子收割器语义](https://man7.org/linux/man-pages/man2/PR_SET_CHILD_SUBREAPER.2const.html) |

`internal/runner` 定义下列五个方法的语义。`LaunchIntent` 持有已持久化的操作键、执行绑定与清场元组，`Handle` 为有版本的私有回执。`Observation` 包含原始状态和退出事实，`Reconciliation` 包含作业引用、`inventoryComplete` 及带身份与观察时间的 `drainProof`。

```go
type Driver interface {
    Capabilities() Capabilities
    Launch(ctx context.Context, intent LaunchIntent) (Handle, error)
    Observe(ctx context.Context, handle Handle) (Observation, error)
    Cancel(ctx context.Context, handle Handle, scope CleanupScope) error
    Reconcile(ctx context.Context, intent LaunchIntent, handle *Handle) (Reconciliation, error)
}
```

`Capabilities` 声明本站可执行模式、能观测及证明的范围。`Launch` 区分明确未提交与“可能已提交、回执未知”。使用原键查证，后者进入 `reconciling`，禁止盲目再次 Launch。`Observe` 保留正在运行、终态和未知三种事实。`Cancel` 可重试，只对匹配所有权的范围发停止请求。`Reconcile` 接受空 handle，用提交键、标签、端点和历史记录还原清单。可确认仍属本 A 的活作业恢复观察。要证明排空，须先封闭新增提交，再取得完整清单和全部终态证据。调查无定论则持续隔离缓存。

### 同一模式定义覆盖三种执行拓扑

| `executor_mode` | `engine_executor` / `scheduler_kind` | `cleanup_scope`、handle 和作业行 |
| --- | --- | --- |
| `local`（v1.0 唯一启用） | `local` / `null` | `local_controller`。handle 绑定主机 boot ID、PID、start ticks、shim 身份及可用的 cgroup 身份，`attempt_jobs` 为零行 |
| `scheduler-single-allocation`（预留） | `local` / `slurm` 或 `pbs` | `local_allocation`。记录分配的引用、是否自有、其下的自有 step。继承分配只清理自有步骤 |
| `scheduler-native`（预留） | `slurm` 或 `pbs` / 对应调度商 | `external_scheduler`。记录控制作业、每个 task 提交/重试及其数组/step 关系。控制端退出后远端仍可能写 work |

每次执行及每项外部提交使用第 1 节 DDL 中不同的键。

- `operation_key` 标识这次调用，`engine_session_id` 标识引擎 session，`cache_key` 标识同 Run 缓存。`site_id`、`cluster`、`site_profile_sha256`、`submit_host` 固定投递地点与配置。`resource_request` 是有版本的 JSON 对象，含 `version, queue, partition, cpus, nodes, memory_bytes, walltime_seconds`。队列和分区使用站点逻辑别名，未指定的可选量为 null。`handle_version/handle_json` 及端点信息保存在私有控制库。`cleanup_state` 依次可取 `not_started`（未发许可）、`unconfirmed`（活动或待对账）、`draining`、`drained`（范围完整且排空）。`jobs_inventory_complete` 初值为假。
- 一个 A 对应零至多个 `attempt_jobs`。每次提交先持久化唯一 `(attempt_id,submission_key)` 意图，再接受回执补 `native_id`。`parent_ref` 只能引用同 A 的分配或控制作业。`role` 区分 allocation/controller/task/step，`ownership` 区分 owned/inherited。`task_key/task_attempt` 区分任务与重试。平台自有的 allocation、控制作业和 task 提交均受提交键约束。站点无法把引擎原生提交与该键关联时，`jobs_inventory_complete` 保持假。原生 ID 原样存字符串，如 `123_7.batch` 或 `123[7].server`。用 `scheduler + cluster_or_server + native_id + scheduler_submit_time + native_epoch` 辨别提交实例和 requeue。不得截为整数或全局唯一化 `native_id`。回执前原生 ID、提交时间可空。`terminal_at/exit_code/exit_signal` 只在取得对应证据时填写。
- Slurm 对照活动队列与含重复 JobID 的历史账本（`sacct --duplicates`），核对 cluster、Submit 和实例。PBS 核对 server、数组元素、历史和退出状态。调度器接单但回执未落库、记账延迟、清单不完整或仍可能有新提交时一律 `reconciling`。空队列、停止命令返回成功、本地 cgroup 空、缺少末行的引擎 trace，均不能单独证明远端排空。[Slurm 作业记账](https://slurm.schedmd.com/sacct.html#OPT_duplicates) · [OpenPBS 作业标识](https://github.com/openpbs/openpbs/blob/master/doc/man1/qstat.1B#L1016-L1031) · [Nextflow 的 trace 写入时序](https://github.com/nextflow-io/nextflow/blob/v25.04.3/modules/nextflow/src/main/groovy/nextflow/trace/TraceFileObserver.groovy#L241-L281)
- `lock.json` 为封存时的不可变执行快照。逻辑集合 `external_job_refs` 来自 `attempt_jobs`，线格式为 `execution.external_jobs[]`。每项只投影 `role, ownership, scheduler, site_id, cluster_or_server, native_id, scheduler_submit_time, native_epoch, raw_state, terminal_at`。保留可核实的提交实例，隐藏凭据、私有绝对路径、原始 handle 和宿主环境。外部大输入/参考以不可变逻辑引用、修订及摘要记录。未知计数为 `null`，确认为零才写 `0`。
- 三种模式共用下列 v1 字段。支持本地的 reader 可识别两种保留拓扑并展示只读证据。运行时根据 `Capabilities` 明确拒绝未启用模式。遇未知模式/handle 版本时保留原值、停止执行和清场，禁止按 local 猜测。以后启用 Slurm/PBS 只新增驱动及站点能力，已有本地行和已封存 lock 可继续读取。

以下为 `lock.json` 中与本规范有关的最小本地续跑实例。Pack 的科学输入和产物清单另随同一代封存。

```json
{
  "schema_version": 1,
  "run_id": "r1",
  "attempt_id": "a2",
  "generation": "g1",
  "execution": {
    "executor_mode": "local",
    "engine_executor": "local",
    "scheduler_kind": null,
    "site_id": "lab",
    "site_profile_sha256": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "engine_kind": "nextflow",
    "engine_version": "25.04.3",
    "engine_session_id": "40367ed9-c018-4cc7-ad5b-7be704cc29db",
    "isolation_level": "cgroup_v2",
    "cleanup_scope": "local_controller",
    "cleanup_state": "drained",
    "jobs_inventory_complete": true,
    "external_jobs": [],
    "cache": {
      "mode": "standard",
      "envelope_sha256": "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
      "resumed_from_attempt_id": "a1",
      "cached_task_count": 2,
      "recomputed_task_count": 1
    }
  }
}
```

## 6. G1/G2 黑盒故障注入验收

G1 在现代 Linux（≥5.6）的一次性控制库和可重挂测试卷上做以下实验。G2 用正式 CLI/HTTP、实际鉴权和部署入口复验相同可观察结果。旧内核文件边界重放（F2）仍在 G3 验证，老旧 HPC 的清场重放（F3）延至 v1.0 之后。故障屏障由测试驱动提供，不开放生产 API。记录引擎启动次数、退出回执、`(R,A,epoch,revision)`、发布事件数、`CURRENT`、固定代的逐文件摘要、活 pin/FD 和调度端观察。每例从同一初始快照独立启动，两次重启恢复均读取同一结果。

### 发布的五个中断点

准备首发（无旧指针）和有 g0 的两套存储夹具。后者从已授权的受保护前代记录和可读投影开始，直接测试同一发布器的 `prev_g=g0` 路径。冻结 g1 的两份不同字节产物及各自 QC 引用，记录 g0/g1 清单和 SHA。每行分别运行进程崩溃与掉电两组。在屏障对**该测试发布者 PID** 执行 `kill -9 "$publisher_pid"` 并重启控制面。另从同样初态对专用 VM/块设备做无优雅关机的掉电注入，再挂载并恢复，不能用进程死亡替代掉电。并行客户端反复开新读事务/下载会话。

| 屏障 | 精确停点 | 重启后的第一条动作与通过条件 |
| --- | --- | --- |
| P1 | `BeginPublish` 已提交，尚未创建 staging 文件 | DB 有唯一意图，磁盘仍旧。按冻结源补齐。删除冻结源的负例须停在可诊断的发布恢复状态 |
| P2 | staging 的数据、manifest 和各目录已 fsync，尚未 rename 代目录 | 验清单再安装 g1。另在中途写入制造 `ENOSPC`/短文件，旧代可读，残缺 g1 从未作为当前代出现 |
| P3 | 代目录已 rename，指针仍旧。在同步源/目标父目录的前后各命中一次 | 掉电后允许看到尚未耐久的目录操作回退。核对完整目标或由冻结源重建。不得覆盖内容不同的同名代 |
| P4 | `CURRENT` rename 之后、父目录 fsync 之前。另在 fsync 后、进入 SQL 前重复 | 前者掉电可能见旧/新指针，按实存值分支。后者必见 g1，DB 可仍指 g0，重验后仅补投影 |
| P5 | SQL 投影写入部分索引但未提交。另在 COMMIT 后、答复前重复 | 未提交时独立连接仍读完整旧投影。已提交时收到原结果。重复恢复仅有一个 `published` 事件 |

每次重新打开的视图只能是完整 g0 或完整 g1（首发前可为无结果），QC 外键只指同代产物。保有冻结源的正例最后均为 `CURRENT=g1`、DB 投影 g1、R/A 成功。两次恢复的引擎启动增量为 0。使旧发布者停在 P3 后尝试恢复。第二个写者须等旧锁释放，重读意图和物理指针后才可 rename。篡改目标摘要或给意图之外的指针值时自动发布与旧代 GC 均停止。

在 P2 恢复出的 g1 副本上，断网并清空测试用 Pack 缓存，`helixweave bundle verify <copy> --json` 须成功。仅等长替换副本词典中的单位，再验须非零退出并指出 `result-contract.json` 摘要不符。给 C6 的 g1 配置充足预算，在足够长的同一 contig 上分别封存两份单行 BED。`[536870911,536870912)` 的 `ready` 索引须能查回原行。`[536870912,536870913)` 的原件须可校验和下载，重建投影后仍报告 `unindexable/TBI_COORDINATE_RANGE`，连续 Prepare 两次均无展示文件或缓存写入。

### 操作竞争、引擎对照与站点准入

| 编号 | 准备与动作 | 可独立判定的结果 |
| --- | --- | --- |
| C1 领取/启动 | 用同一操作键重投，两个 worker 同时 claim。分别在许可前、shim 已启动但 handle 未提交时中止控制进程，再送迟到 ACK | 最多一次启动和一个活动 A。已领取不重投引擎。没有可靠回执时保持占用并对账。证实排空且无退出码才可记 interrupted |
| C2 取消/resume | 对同一 `retryable` 版本同时发两个不同键的 resume 和一个 cancel。再分别用屏障固定取消先赢、续跑先赢。对新 A 重发当前授权取消 | 取消先赢则新 A 为零。续跑先赢则只增一个 A/epoch，旧版本取消 `409`。首个取消原因保持，stop/自然退出只得一个终态，旧 A 的清场标签不能命中新 A |
| C3 取消/发布 | 在 `BeginPublish` 两侧分别放行 cancel。冻结到正在切代时再次 cancel | 取消先赢保持旧指针。发布先赢立即 `409 PUBLISH_IN_PROGRESS`，无需等待磁盘锁。重复请求读回同一发布结果 |
| C4 双 GC | 在 TTL 到期边界两侧竞争 resume/清理，并在 TTL 尚有效时用配额 GC 令 `held`、`evicting` 分别先胜。并发启动旧代 GC。将 TTL 标记后或某一组件改名后中止 GC。再以心跳过期但旧作业仍写 work 重做 | 同一缓存只有一个赢家。`held` 保留缓存。`evicting/purged` 拒绝续跑。重启仅清原 `gc_id`，不动 attempts/科学代。旧作业未排空时无重启、无 work 删除。旧代仍需独立满足有效保留策略、零 pin 及两个头保护 |
| C5 Range/旧代 GC | 将 Run 和 g0 的策略设为 ephemeral，在期限到达前对 g0 建 session，在 reader pin 已提交但未 open、BAM 半途、相邻 Range 空档和打开 BAI 时分别切 g1，使两个保留期限均到期后触发旧代 GC。另测审计失败、断连、慢流超出 session 期限和 handoff pin | 每段 `206` 的范围、强 ETag、长度和摘要与 g0 对应字节相等。数据和索引均属 g0。控制端重启/超时不释放仍活的 reader。所有 FD、reader/session/handoff pin 归还后才可回收。新读 g0 得 `410` |
| C6 投影/权限 | 清空一次性库的衍生 artifact/QC 索引，对受信代执行两次 `helixweave admin reindex`。另用缺 ACL 的控制库尝试读取/启动 | 同代产物、轨道、十进制文本与封存字节一致，无第二个发布事件。仅凭磁盘不能恢复账户、执行许可或作业所有权 |
| C7 Prune/pin | 对含 BAM、counts、QC 的 pinned/standard 代分别请求按 role 瘦身；在 reader pin 存活、prune 改名前后中断并重放 operation key。随后复制裁剪代离线 verify | pinned 在任何字节变化前 `409`；pin 未归零不删除。standard 完成后原 manifest/幸存文件字节不变，BAM 请求为 `410 ARTIFACT_PRUNED`，重放无新审计/删除。离线副本明确报告不完整，不冒充完整通过 |
| C7 续 · 索引重建与崩溃 | 分别在意图提交、首件隔离、末件删除后重启两次。另清空衍生索引并重建两次，同时对照未经瘦身的缺件 | 只处理原清单一次。授权瘦身仍得 `410 ARTIFACT_PRUNED`，幸存文件可逐件验原摘要。无匹配墓碑的缺件报告完整性错误，离线完整性校验非零退出 |
| C8 Delete/retention | 对当前代、历史代和整 Run 分别竞争新 pin、resume、cancel 与 Delete；覆盖活动 Attempt、取消未排空、deleting 中途崩溃、ephemeral 到期和显式 unpin | 未排空/有 pin/仍 pinned 时零删除。完成后 CURRENT 不跳旧代，目标请求稳定 `410`，重启仅续原 operation。Run/Generation 墓碑与 actor 审计可核，其他代不被隐式改写 |
| C8 续 · 保留策略与指针 | 对策略为到期 ephemeral 的终态 Run，将其历史代分别设为 standard、pinned、到期 ephemeral，另对含 pinned 子代的 Run 请求整删。删除当前代并同步移除 CURRENT 后立即重启两次 | 自动 GC 只领取有效策略已到期的 ephemeral 代；pinned 子代使整 Run 删除零字节变更。有删除墓碑的缺指针持续返回 410，其他保留代可显式读取。没有删除依据的缺指针仍触发完整性告警 |
| E1 真实 Nextflow | 按下述同一夹具分别在本地盘、实际两节点同路径 NFS 运行。站点声称支持 Lustre 时在 Lustre 重复。保留两个 A 的独立 trace 和 `-dump-hashes json`，并与一次独立全量冷跑对照 | 两盘分别得到指定的 `CACHED` 集合、实际重算集合和相同确定性产物。只提交本次 trace 可解释的文件。任何站点未满足路径、锁与 mtime 约束则不宣告该站点可续跑 |
| E2 失效对照 | 引擎对照组分别同字节重写且改变 CSV mtime、换 FASTQ 绝对路径、删除一个原 task 输出。平台组改同大小同 mtime 的内容、容器/配置修订，或移除 history。在 outdir 留无主文件和陈旧同名文件 | 直接消费变化文件的任务重新计算，独立未变任务可命中。平台组对身份/元数据缺失明确拒绝。陈旧文件不得进入 manifest。同名目标须核实源字节 |
| E3 Snakemake/Hi-TrAC | 在实际 ENCODE 小夹具中断一个已标 incomplete 的规则，保留另一个完整且依赖未变的规则。排空后原目录 `--rerun-incomplete`。另改身份标记，分别请求 ENCODE 和 Hi-TrAC 续跑 | 需重做规则实际重做，完整规则保留。ENCODE 身份不符拒绝。Hi-TrAC 报无续跑能力，旧 Attempt 原字节不变 |
| F1 卷和 WAL | 依次以本地 ext4/XFS、实际网络挂载、同设备 bind、overlay、tmpfs 为 DB 候选，记录 FD mount ID、fstype、magic 和 doctor 原因。两个进程写同一 claim，重开库查同步/外键、坏 FK 及固定宽度时间排序 | 仅已准入持久盘可运行生产 WAL。CI 临时例外有显式记录。跨进程只领取一次，外键拒绝跨代 QC，按 UTC 文本排序与时间序相符 |
| F2 文件边界 | G1/G2 在有原生 `openat2` 的现代 Linux 尝试合法独立 inputs/reference bind、未登记子挂载、符号链接、普通文件与 FIFO；G3 在旧内核 FD 回退环境重放。复核收到的 FD 及失败前后 FD 数 | 合法 bind 从自己的根 FD 可读。禁止跨挂载的卷返回 `EXDEV` 或等价的策略拒绝。未知边界、链接和非普通叶全部拒绝，无阻塞、无 FD 泄漏。旧内核结果未实测前标 `unverified`，不阻塞 G1 |
| F3 两级清场 | G1/G2 在有委托的 cgroup v2 运行带子/孙进程夹具。依次取消、终止控制端、终止 shim，模拟 PID 复用及旧端点回调。无 root 老旧 HPC 上的重放延至 v1.0 之后 | doctor/lock 等级与实际一致，强模式验 `populated=0`，弱模式须有可归属的回执与完整清单。无法证明排空时仍 `reconciling`。强制要求 v2 的站点拒绝降级 |
| S1 fake scheduler | 用同一 v1 库测试 allocation/native 两套 fake driver。依次注入已接单丢回执、head 死子任务活、空活动队列但记账延迟、同 ID 新提交/数组/step、requeue、取消时又有任务到达、继承分配 | 原键零重复提交。按原生字符串、站点、提交时间和实例匹配，不能取消复用 ID 或别人的 allocation。封闭新增提交且清单完整、所有自有作业明确终态后才 ACK，否则 `reconciling` |
| S2 兼容读取 | 用 v1 读取既有 local 行/lock，对三种模式往返序列化，比较 `external_jobs` 中的字符串 ID、提交时间、null/0，再由 v1.0 请求启动两个预留模式和未知模式 | 无 DDL 迁移，既有 lock 字节不改。预留模式可读，未启用/未知模式零提交。真实 Slurm/PBS 启用前须在各自站点重做 S1 并取得排空证明 |

**E1/E2 运行方法。** 用固定的 Nextflow 25.04.3、同一离线镜像/项目和微型确定性文件建立三任务夹具。`FROM_TABLE` 直接消费 CSV 文件，`FROM_READ` 独立消费固定读段文件，`JOIN` 消费前两者输出。A1 在两个前置任务已完成且证据已写入后阻停尚未完成的 JOIN。对同一 session 取得清场证明后，以平台生成的 A2 独立路径运行下列等价 argv（A1 省去 `-resume`）。用站点准入的绝对路径设置变量，CWD 固定在 `W/cache/launch`。这一 argv 仅供受控 harness 复验。

```bash
nextflow -log "$ATTEMPT/nextflow.log" -C "$ATTEMPT/runtime.config" run "$PIPELINE" \
  -offline -name "$RUN_NAME" -params-file "$W/cache/config/params.json" \
  -work-dir "$W/cache/work" -with-trace "$ATTEMPT/trace.tsv" \
  -dump-hashes json -resume "$SESSION_ID"
```

按任务名和样本键比较未截短的哈希及 trace。基准 A2 的 `CACHED` 恰为 `{FROM_TABLE, FROM_READ}`，`COMPLETED` 恰为 `{JOIN}`。冷跑三项均为 `COMPLETED`。E2 每次从同一中断快照独立变化一个因素，记录哪个具名任务首次失效。用许可的固定版本 nf-core/rnaseq 小样本再比较本地/NFS 实际任务集合与冷跑科学锚点，保留引擎版本、挂载身份、每份 trace 和两代输出摘要。旧仓提供冷跑入口和对照数据要求。[真实执行 harness](../development/real-execution-harness.md)

复审时逐例记录站点、契约提交、实际命中屏障和观察结果。掉电、NFS、无 root 隔离和调度端清场分别需要对应环境的实测记录。
