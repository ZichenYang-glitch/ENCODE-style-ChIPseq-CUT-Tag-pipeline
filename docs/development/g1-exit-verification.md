# G1 出口验收账本

IRENE-144，2026-12-11。相对 `refactor/go-core` 基线 `2d502046`，本地实测代码提交为 `a0643ad5`。96 个样本从草稿走到封存，在 Docker 中独立复验得到 `4656` fragments。G1 的审查依据为本账本、该 PR 的八项必需作业与汇总作业 `go-core-gate`。独立签收记录保存在工单。[运行与存储契约](../architecture/go-core-storage-lifecycle-v1-spec.md) · [CI 定义](../../.github/workflows/go-ci.yml)

## 故障与并发证据 · verified

`TestFaultMatrix/C1` 至 `C6` 全部通过，普通和 `-race` 运行均为零 skip、零 fail。每组使用独立四卷及真实 SQLite。发布与对账在生产接口处注入中断，故障代码仅编入带 `faultinject` 标签的测试。另行运行的 Docker 站点用例有独立入口。[故障矩阵](../../test/fault/fixture_test.go) · [门禁选择器](../../scripts/ci/check_slices.py)

| 组 | 决策与可观察结果 |
| --- | --- |
| C1 | 两个 worker 争领同一 Attempt，只有一个成功。取消先于许可时没有启动。真实本地启动后丢弃 handle 回复，重开控制库后取得原执行输出，启动许可仍只有一份。缺少容器排空凭据时保持占用。 |
| C2 | 两个不同操作键的 resume 与 cancel 竞争同一 retryable 修订。分别固定两种胜序并测试同时放行，核对 Attempt 数、epoch、旧许可失效和首次取消原因。 |
| C3 | 首发和已有 g0 各测十个中断点。覆盖 intent、部分写入、文件 fsync 前、代目录 rename 前后、CURRENT 切换前后、SQL 投影前、COMMIT 前后。子进程在实际发布中收到 SIGKILL，每次以交付 CLI 恢复两遍。检查当时的磁盘头及独立 SQL 视图、原 manifest 摘要、同代 QC 外键，以及唯一 published 事件。发布已开始时取消立即返回 `409 PUBLISH_IN_PROGRESS`。 |
| C4 | TTL 未到和活动 Attempt 各自阻止 work 回收。到期时仍须取得物理 work 锁。同一 GC 操作重试收敛，Attempt 日志保留，迟到的 materialize 失败。 |
| C5 | 在 g0 的 HTTP Range 响应写出期间发布 g1，核对 `206`、Content-Range、强 ETag 和原字节。reader、session、handoff 分别阻止旧代回收。释放后两类 GC 争用同一修订，下一轮完成剩余目标。读 g0 得 `410 GENERATION_DELETED`。自动删除 CURRENT、整条 Run 与自动角色瘦身均被拒。人工按角色清理后，manifest 原字节相同，目标返回 `410 ARTIFACT_PRUNED`，其他角色可下载。 |
| C6 | 同一修订上的两份 96 行草稿只有一个 PUT 胜出，持久化内容与该编辑一致。shadow 校验、签发快照、启动、并发列表读取、发布与 QC 读回均完成。对完整代和已瘦身代清空派生索引，各执行两遍 `admin reindex`，核对小数文本、外键、墓碑、账户、ACL、epoch 与事件。缺件且无墓碑时整批失败。无授权账户的读和启动均被拒。 |

C6 还覆盖 Patch 字段和命令准入、路径分隔符、未声明的引擎配置、伪造确认、缺 CSRF、凭据类型错配、SSE 代理的请求头隔离、跨卷和同卷符号链接、Slurm/PBS 启动拒绝。按 S4 契约，同时提供有效 Bearer 和浏览器 Cookie 时，服务只按 Bearer 的权限处理，合法建议返回待人工确认的预览。[准入用例](../../test/fault/admission_test.go)

## 单二进制和容器 · verified

Linux `6.6.87.2-microsoft-standard-WSL2`，linux/amd64，Go `1.27.5`，Docker 客户端和服务端均为 `29.1.3`。`CGO_ENABLED=0`、`-trimpath` 构建的 ELF 没有 `PT_INTERP` 或 `DT_NEEDED`。原始 `packs/sample-count` 在无网络、按摘要固定的镜像 `python@sha256:70e8e937c1da72df1688e883a2108b0feff03381187fa78eca6d9b10df411320` 中执行。该站点使用 `subreaper_pgid`，四卷为独立临时目录。[Pack](../../packs/sample-count/workflow.yaml) · [站点夹具](../../frontend/e2e-go/site.ts)

| 本次 Docker 交付样本 | 实测值 |
| --- | --- |
| Run / Attempt | `7DAJHELP3FKJAMQZFCFCEKUBOQ` / `GC7MGX5BRLQ5I4HEXAWGTQIW43` |
| Generation | `g-GC7MGX5BRLQ5I4HEXAWGTQIW43` |
| `bundle.json` SHA-256 | `70ac4129213e60e1a86eae2b5ef4787413791e421da3a319bf6ca637c2c1e993` |
| `manifest.json` SHA-256 | `89a25b5fd8270f06a3be4d8d3ee3256fb9d8322130741ac3336d80e614ac8b67` |
| `data/counts.tsv` | 15 字节，SHA-256 `b02c0fd2a56e4ef0713edb315b2db57a7b21734a9eebe3b1a92f4ba1037419eb` |
| QC | `fragments=4656`，单位 `count`，来源产物 `counts` |

浏览器原始下载、`bundle handoff --raw-canonical` 与盘上 `bundle.json` 逐字节一致。将八个封存文件复制到新目录后，仅向另一个 `--network=none` 容器只读挂载二进制及副本，以数据所属 UID 运行 `bundle verify /generation --json`，得到 `ok=true` 和空 issues。对另一副本等长替换词典单位，验证器非零退出并报告 `digest mismatch result-contract.json`。工单附有可独立解压验证的 Docker generation。

另在真实容器处于 `running` 时，按 PID FD、启动时刻、父进程及可执行文件识别并强杀测试自身的 supervisor。重开控制库后，在容器终止前后各对账一次。两次均保持原 Attempt 和 `held` 缓存，取消未获 ACK，GC 候选为空。这个窗口中，容器退出仍不足以自动解除占用。[站点故障用例](../../test/fault/docker_test.go)

## 浏览器与构建 · verified

Chromium `149.0.7827.55`，Playwright `1.61.1`。五个标签 `@packs`、`@author`、`@evidence`、`@handoff`、`@agent-dock` 全部一次通过，运行时 CSP 违规和页面异常为零。浏览器从独立临时工作目录启动真实 Go 服务，默认使用内嵌 SPA。控制 API、数据库、执行器、发布及下载均为实际实现。PR 夹具使用 Go 原生校验和计划渲染，加上 dash 计数及提取/QC Hook。AG-UI 侧车仅生成固定的两行编辑建议。Docker 站点另外用原始 Pack 通过相同五页。[浏览器用例](../../frontend/e2e-go/workbench.spec.ts)

Evidence 页在两个真实 Attempt 之间区分 `4656` 与 `4657`，跨 Run 请求另一 Attempt 的日志得到 `404`。AgentDock 展示两行前后值，Reject 的写入次数为零，Apply 仅发一次 CAS PUT，两行同时生效。普通 Go 测试、Go race、前端 102 项 Vitest、静态 lint 与 Orval/sqlc 再生成通过。仅含受控 `dist/.keep` 的干净检出和拷入构建产物后的检出均通过 `go generate ./...` 和静态构建。

## 交付预算 · verified

| 指标 | 实测 |
| --- | ---: |
| 手写 Go 生产物理行 | **14,596 / 15,000**，比基线增加 272，余 404 |
| Go 测试 / 已登记生成物理行 | 6,189 / 1,079 |
| 包依赖 | 12 个节点、35 条允许边，本次生产直接导入使用 34 条，违规 0 |
| 首包 gzip | 143,544 B / 650,000 B |
| 全量 gzip | 577,645 B，目标低于 1,500,000 B，硬顶 3,000,000 B |
| 许可证 | CycloneDX 与二进制构建信息逐项匹配，应用 MIT，18 个 Go 依赖为 8 BSD-3-Clause、7 MIT、3 Apache-2.0。72 个非开发 npm 锁文件条目全部属于 MIT、Apache-2.0、ISC、BSD-3-Clause。未知及清单外许可均为 0。 |

同一代码提交生成两份无时间戳和序列号的 CycloneDX JSON，逐字节相同。LOC 统计含注释及空行。[LOC 规则](../../scripts/ci/check_go_loc.py) · [依赖矩阵](../../ci/package-dag.yaml) · [体积规则](../../scripts/ci/check_size.py) · [许可证核验](../../scripts/ci/check_licenses.py)

| 包 | 手写行 | 包 | 手写行 |
| --- | ---: | --- | ---: |
| `cmd/helixweave` | 1,096 | `internal/proctree` | 347 |
| `internal/auth` | 268 | `internal/run` | 1,518 |
| `internal/bundle` | 1,316 | `internal/runner` | 1,273 |
| `internal/hook` | 734 | `internal/safefs` | 428 |
| `internal/httpapi` | 2,613 | `internal/sqlite` | 1,938 |
| `internal/pack` | 2,049 | `internal/track` | 1,016 |

## 复验入口

在仓库根目录执行。`HELIXWEAVE_TEST_DOCKER_IMAGE` 仅用于具备该摘要镜像的 Docker 站点。

```bash
base=2d502046865e7d86abc0283130cb5fb17277832b
python3 scripts/ci/check_go_loc.py --base "$base"
python3 scripts/ci/check_package_dag.py
python3 scripts/ci/check_slices.py pack-and-fault --base "$base"

(cd frontend && npm ci --ignore-scripts && npm run build)
cp -R frontend/dist/* cmd/helixweave/dist/
verify_dir=$(mktemp -d)
export HELIXWEAVE_BINARY="$verify_dir/helixweave"
export PLAYWRIGHT_JSON_OUTPUT_NAME="$verify_dir/browser.json"
CGO_ENABLED=0 go build -trimpath -o "$HELIXWEAVE_BINARY" ./cmd/helixweave
(cd frontend && npm exec --offline -- playwright install chromium)
(cd frontend && npm exec --offline -- playwright test -c playwright.go.config.ts --project chromium --reporter=json)
python3 scripts/ci/check_slices.py browser-results "$PLAYWRIGHT_JSON_OUTPUT_NAME"

export HELIXWEAVE_TEST_DOCKER_IMAGE=python@sha256:70e8e937c1da72df1688e883a2108b0feff03381187fa78eca6d9b10df411320
go test -count=1 -tags=faultinject -run '^TestSiteDockerSupervisorLoss$' ./test/fault
(cd frontend && npm exec --offline -- playwright test -c playwright.go.config.ts --project chromium --reporter=json)
python3 scripts/ci/check_slices.py browser-results "$PLAYWRIGHT_JSON_OUTPUT_NAME"
```

离线运维入口为 `helixweave admin reindex --config <deployment.json> --run <run-id> --generation <generation-id> --json`。先停控制服务，让 CLI 获得控制库独占锁。它从可信 Run、Attempt、代记录和发布事件确定身份，核对控制侧 seal、原 manifest、保留文件与逐产物墓碑，再在单个事务中重建该代 artifact/QC 索引。[复验用例](../../test/fault/reindex_test.go)

## 未核验范围

| 状态 | 范围及原因 |
| --- | --- |
| `unverified` | 本地现代 Apptainer/Singularity 实际执行。宿主机没有这两个运行时。 |
| `unverified` | 整机掉电、文件系统掉电回滚，以及各类生产挂载的耐久性。本次中断为进程级 SIGKILL。 |
| `unverified` | 三条科学管线与上游的等价性及其实际负载性能，属于 G2。Slurm/PBS 本阶段只验启动拒绝。 |
