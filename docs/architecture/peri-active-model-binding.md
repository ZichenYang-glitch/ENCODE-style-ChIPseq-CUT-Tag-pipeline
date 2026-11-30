# Peri 活动模型绑定（IRENE-44）

本文保留 2026-11-19 在固定 Peri ACP 和合成端点上观察到的绑定行为。当前主干的外发
入口由 #263 合入（`832786fc90000479be18b8b29dc51c7f049144c6`），由部署 owner
为一份连接中的草稿配置并授权。
[#263](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/pull/263) ·
[owner 配置与额度指南](../../integrations/peri-bound/README.md)

## 已交付的 owner 绑定

原生 ACP 进程继续负责离线接入资格检查。完成配置后，建议由 owner 进程调用独立的
Peri 模型 worker，使用指定设置文件的活动档位。owner 为它设置三个绝对路径
`HELIXWEAVE_PERI_MODEL_WORKER`、`HELIXWEAVE_PERI_MODEL_SETTINGS` 和
`HELIXWEAVE_PERI_MODEL_LEDGER`，并用 `model_grant` 查看绑定指纹、授权或撤权。
三项缺省时沿用离线资格模式，部分配置会报错。P2 的旧离线工厂
`open_vendor_model_transport` 仍返回 `vendor_unselected`。

每份授权绑定活动档位与设置指纹、草稿会话实例、连接代数及 owner epoch。第一版对
已授权的单个整数字段接受一个整数偏好，worker 用固定指令和这两个值发送一次请求。
设置变更或重连后要重新核对绑定并授权。费率与输入上界由 operator 按具体绑定证明，
owner 的 SQLite 台账在发送前原子预留一次请求、输入 token 上界、输出 token 上限和
最坏成本。发送前字段、绑定或额度校验失败时，拒绝这一轮并且无供应商请求。发送后的超时或
失败会保留已用预留。送达与首次采用再核对授权、绑定和时限。后续一轮因预算拒绝时，
先前仍有效的建议可以采用。

具体协议、凭据边界、费率单位、撤权和回滚步骤由部署指南维护。其 Chromium 和 wire
验证可在 loopback 测试供应商上执行。
[owner 指南与复验命令](../../integrations/peri-bound/README.md#verify-without-a-paid-request)

## 2026-11-19 固定 ACP 的观察

用产品 pin `5cc82caf6e04578f19ff5790fbc4eb8c9e115793ff6950a699c9e2ad28c50f47`
（Peri `c7d154c9985cbe08ba25e964cb7468d15014e6d0` 及已资格验证的补丁）经现有
Bubblewrap、私有 Unix socket 和 systemd scope 启动。输入只来自临时合成 Peri
设置。没有访问用户的配置目录。

- 协商 `peri.sessionWorkspaceV1` 后，`session/metadata` 的模型相关字段为
  `modelAlias`、`modelName`、`providerName` 和 `effort`。读到的是显示值。
  `session/new.configOptions` 和 `config_option_update` 也只投影显示选项。
  `peri/host_policy` 回报工具、预测和压缩策略，未提供模型绑定代次。
- 使用受限启动器的 `--settings-stdin` 时，Peri 对有效模型别名的持久化切换
  返回 `-32603`（Failed to persist config）。探针用新的 Peri 进程激活新设置，
  A/B 可以保持相同显示值。使用不存在的活动别名时，进程在 ACP 初始化前退出，
  同一配置里的其他已配置档位没有收到请求。
- `session/prompt` 没有 expected binding 参数。该实现为执行捕获 provider
  快照，显示值的前后两次读取无法把请求和快照绑定。ACP 的 `session/config_update`
  也不能作为确认回执。它是写通知，无法提供一次交换的预期代次条件。

参考固定源码的
[模型选项](https://github.com/KonghaYao/peri/blob/c7d154c9985cbe08ba25e964cb7468d15014e6d0/peri-acp/src/session/state_builders.rs)、
[会话元数据](https://github.com/KonghaYao/peri/blob/c7d154c9985cbe08ba25e964cb7468d15014e6d0/peri-acp/src/host/requests/session_restore.rs)、
[注入设置权限](https://github.com/KonghaYao/peri/blob/c7d154c9985cbe08ba25e964cb7468d15014e6d0/peri-config/src/settings.rs)和
[执行快照](https://github.com/KonghaYao/peri/blob/c7d154c9985cbe08ba25e964cb7468d15014e6d0/peri-acp/src/host/prompt.rs)。

## 普通 ACP 对话直发的设计依据

早期 #247 提出下列约束，用于评估能否通过普通 ACP 对话安全发送业务字段。已合入的
owner worker 走独立的一次调用。普通 ACP 的显示投影仍不足以给一次发送绑定身份。
[原设计 #247](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/1b055fd33183c79d101055cb2afcf39d1e6d8e6d/docs/architecture/peri-p2-vendor-outbound.md)

1. 受信任 Peri 部署提供只读的可用状态与不透明绑定代次。有效供应商、模型、
   端点、凭据或影响授权的配置变化时，代次推进，同名换绑及 A→B→A 也适用。
   展示、授权和回执仅需要该代次，无需读取 Peri 设置。
2. 发送接受预期代次。Peri 在建立外发前用该代次核对并冻结同一个 provider，
   通过有界的单次交换返回所用代次或稳定失败码。HelixWeave 将许可冻结在该代次
   上，并在响应和采用时重查授权期与绑定。启动子进程的 PID 或平台会话号仅标识
   生命周期。这两个操作在该固定 ACP 上均未观察到。
3. 实际外发须证明业务体仅有 `call_id` 与获准投影，并能证明与扣减既有费用上限。
   常规 ACP prompt 会套用聊天上下文及工具描述。本地验收用合成会话，当前没有
   证明常规 ACP prompt 可作为生产外发通道。

## 固定 Peri 的本地兼容回归

复用 `POST /api/v1/agent/authoring-sessions/{sid}/turns` 和
`GET /api/v1/agent/authoring-sessions/{sid}/turns/{turn_id}`。测试在临时
SQLite 上为兼容 API 注入固定 Peri 启动装配。初始化通过资格 stub，业务字段投影为
合成的 `syn.threads`，响应经 P2 deliver/adopt 后进入 authoring 的建议校验。
[离线授权期契约](peri-p2-model-transport.md) · [本地兼容回归](../../test/api/test_peri_binding_local.py)

- A/B 各在独立的私有 socket 上。通过临时 Peri 设置选中不同端点，保留同一
  供应商 ID、模型名和档位。相同 HTTP 建议请求读取不同的响应值。
- 缺活动绑定时模拟端点收到零请求。换绑后用新的 Peri 进程和新的平台授权期。
  在模拟端点阻塞时换绑、关闭连接或超过时限后，POST 和 GET 都报告 `failed`，
  没有建议、可采用状态或回执。连接被成员关闭时原因为 `CLOSED_BY_OWNER`，
  其余测试装配的断连失败显示为 `CONNECTION_LOST`。
- 测试的允许集固定在本地授权期，费用检查只用合成额度，发送以后不退预留。
  不合格的字段或额度在业务外发前被拒绝。回执仅含合成调用标识、字段名和结果状态。
- 检查 HTTP、平台 SQLite 和日志中无合成凭据及私有端点标记。测试进程持有
  合成的绑定、额度及回执。普通 ACP prompt 仍携带原生聊天协议及合成资格上下文；
  业务投影断言只针对该次消息。

## 本机复现

先按[运行时资格记录](../development/peri-runtime-qualification/README.md)准备锁定的
`ci-fast` 环境、用户 systemd 会话和固定 Peri 二进制。用本检出运行：

```bash
HELIXWEAVE_PERI_BINARY="$PINNED_PERI" \
  ./.local/envs/ci-fast/bin/python -I -S scripts/checkout_bootstrap.py \
  --repository-root . pytest -m platform_real_execution \
  test/api/test_peri_binding_local.py test/services/test_peri_authoring_bridge.py
```

两套模拟端点对同一个偏好 `4` 分别回读 `config.threads=7` 和 `11`。换绑后
使用新的原生进程和平台连接。用例通过真实 HTTP 提交、读取建议和撤销连接。
当在途响应失效时，建议为空，已消费的合成预留保留。额度不足时，业务端点收包数不变。

owner 额度、授权和采用的复验入口如下。前者使用模拟调用，后者检查 operator 的
本机授权台账和 CLI。部署指南中的浏览器和 wire 用例另覆盖真实 worker 的 loopback 发送。

```bash
python3 -I -S scripts/checkout_bootstrap.py --repository-root . pytest \
  test/services/test_bound_peri_model.py test/services/test_model_grant.py
```
