# 离线复验一代结果

用独立留存的交接记录确认副本属于约定的那一代。以下步骤适用于支持[离线回执](../architecture/workflow-pack-and-hook-v1-spec.md#3-bundlehandoff-v1-与-intakedraft)的 CLI。若旧版只返回代号或不接受带摘要的 `inspect`，保留原始输出，换用支持四项回执的版本复验。

需按样本信息归档时，由运行所有者另存[带说明的交接文件](../../packaging/linux/GUIDE.md#带说明的交接)，随同指定版本交给 [HelixFolio](../../plugins/helixfolio/README.md)。说明是用户填写的检索信息，不在科学结果的摘要内。默认交接、规范字节及下列离线核验方式保持不变。

## 先留凭据，再收副本

从已授权的[交接页或 API](../architecture/frontend-and-agent-plugin-v1-spec.md#37-generation-pin-与-canonical-字节)选定目标代，独立于副本保存 `run_id`、`attempt_id`、`generation_id`、`manifest_sha256`。恢复后取发布这一代的 Attempt。切代后重新取四项，不沿用旧命令。

`manifest_sha256` 是原始 `manifest.json` 字节的 SHA-256，共 64 位小写十六进制字符。不要从待验副本计算预期值，也不要用 `bundle_json_sha256`。

| 收到的内容 | 如何处理 |
| --- | --- |
| 完整一代 | 原样保留代根的 `manifest.json` 和清单内全部文件、相对路径。复制到独立空目录。 |
| [已瘦身的一代](../architecture/go-core-storage-lifecycle-v1-spec.md#三级可控删除与保留策略) | 原清单不变，在线可凭控制记录和墓碑确认 `pruned`。缺件副本无法通过整代复验，不能仅凭缺件推断已授权瘦身。 |
| 选集 ZIP 或单个 `bundle.json` | 只作选件或交接说明。ZIP 中的 `download-manifest.json` 只列导出项。需另取完整一代。 |

## 在接收机核对回执

断网，使用空 HOME，无需站点服务或 Pack 缓存。进入副本中含 `manifest.json` 的目录（命令中的 `.`）。若交接页提供了该代的核验命令，可直接复制使用。摘要无效、已知缺件或已回收时，不要沿用旧命令。

手动核验时，运行下段并按提示粘贴独立留存的摘要。

```sh
printf '%s\n' '请输入独立留存的 manifest_sha256' >&2 &&
IFS= read -r digest &&
helixweave bundle verify . --manifest-sha256 "$digest" --json
```

如需查看封存的样本、产物、QC 和交接详情，在同一代根目录执行下段。

```sh
printf '%s\n' '请输入独立留存的 manifest_sha256' >&2 &&
IFS= read -r digest &&
helixweave bundle inspect . --manifest-sha256 "$digest" --json
```

每次都在代外保存退出码和 JSON。仅当退出码为 0、`ok` 为 `true` 且顶层四项与独立记录逐项相符，才记为该代复验通过。省略摘要只能检查内部一致性。

例如用 A 的摘要验 A 的完整副本应通过。换成自身完整的 B，即使同属一个 Run，也必须失败。空摘要、缺件同样应非零退出，无成功回执或详情。任一项不符就暂停签收，保留差异，向交付方重新核对凭据与副本。不要改填 B 的摘要、跨代补件或改验 `CURRENT`。

## 分开记录签收证据

完整副本可以包含 `blocked` 的可选交接。使用前另查同代当前 QC、目标交接的 `ready` / `blocked`、原因码和成员留存状态。旧副本通过不会更新当前 QC 或恢复已移除的成员。

生产与官方 `test` 各自锁定配置和资源，不能借用生产锁签收官方测试。每种配置按 Docker、Apptainer 分行，未测组合保留“未验证”并写明缺口。

| 证据 | 分别记录什么 |
| --- | --- |
| 工程验证 | [Bulk 合成夹具](../../packs/bulk-rnaseq/README.md)和计数测试只记录软件行为。仓内 Bulk 保持 `ready=false`。 |
| 真实执行与恢复 | 站点与软件版本、获批输入和参考摘要、有效参数、实际进程与镜像对应关系。对照独立冷跑和另一 Run 的中断、排空与恢复记录，核对新 trace 中的复用来源、样本与文件归属、完整结果和 QC。 |
| 接收方独立复验 | 接收方、时间、CLI 版本、原凭据、重新核验的回执及差异。不能照抄发送方结论。 |
| 科学等价 | 按[验收要求](../architecture/workflow-pack-and-hook-v1-spec.md#g2-发布验收表)记录与[冻结基线](workflow-platform-agent-roadmap.md) `56056534` 对照的预设指标、容差、实测差异和结论。 |
