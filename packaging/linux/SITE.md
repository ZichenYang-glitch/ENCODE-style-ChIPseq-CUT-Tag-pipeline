# 打开自己的本地站点

在 Linux x86-64 解压目录内，用普通用户和系统 Python 3 操作。先运行 `sha256sum --quiet -c SHA256SUMS`。站点配置只取自可信管理员。计数演示仍用 `./start-demo`，请保留它的 `demo-state/`，不要把演示目录用作站点卷。

## 已有站点

确认同一站点没有其他服务在运行。把下面的文件名换成自己的部署文件。使用相对路径的旧配置请在原工作目录调用本包的 `start-site`。

```sh
./start-site ../my-site/site.json
```

保持终端开启。启动成功后打开终端显示的本机网址，用站点账号登录。勾选 **Ready only**，在目标流程选择 **New Run** 或 **Resume Draft**。按 Ctrl+C 停止，下次执行同一条命令。换站点时先停服，指定另一个配置文件。

## 首次准备

没有完整配置时，在安装包外选一个尚不存在的目录。下面的命令以 Bulk 为例生成两份可编辑的 JSON，并创建私有的控制、工作和结果目录。它不会安装引擎、创建账号或启动服务。

```sh
./start-site --prepare ../my-site
```

**已有获准的运行配置时**，在 `site.json` 里把 `SiteProfile` 改成该文件的绝对路径，即可跳过编辑 `bulk-nextflow.json`。其余字段按下表补齐。主机目录和程序用规范绝对路径，不要填符号链接或 shell 变量。计划文件和清单内的相对路径保持原样。

| 位置 | 要提供的内容 |
| --- | --- |
| `site.json` → `PackDir`、`PackLockSHA256` | 已获准的执行 Pack 目录和独立核准的 `pack.lock.json` 的 SHA-256。Bulk 需要含 nf-core/rnaseq 3.26.0 完整检出的站点副本。随包的只读目录缺少执行入口，合成回执和示例锁不能用作执行许可。 |
| `ScanRoots.intake`、`Volumes.reference_root` | 已授权的本批输入目录和已有参考根。控制、工作、结果、参考四个根不能互相嵌套。扫描目录须避开三个私有卷。使用本地 ext4、XFS 或 Btrfs。每次 Bulk 运行给所选输入和参考另留一份暂存空间。 |
| `Reference`、`ReferenceRevisions` | 把整个 `Reference` 换成管理员给出的参考声明对象，在 `ReferenceRevisions` 数组里填入获准的 `version`。Bulk 的 `rnaseq-reference-v1` 声明包括 `closure_sha256` 和 `members` 数组。每个成员有根内相对路径、字节数和摘要。两个槽位是 `fasta` 和 `gtf`，后者还需 `metadata.annotation_style`。只有文件时，先向管理员索取匹配的清单。 |
| `bulk-nextflow.json` | 填写离线启动器 `Program`、该 Pack 的 `upstream/main.nf` 绝对路径 `Entry`、端点 ID `Endpoint` 和环境摘要 `Profile`。使用站点批准的隔离配置 `Config`、`docker` 或 `apptainer` 运行时、完整的逐进程 `TaskImages` 和本地镜像。每项用实际进程名取代 `<process>`。 |

模板沿用 `packs/bulk-rnaseq/site/` 的执行设置和 Nextflow 25.10.2 示例。使用其中的 `nextflow-offline` 时，站点需在启动器旁提供 `jdk/bin/java`、`nextflow-25.10.2-one.jar` 和解压的 `plugins/nf-schema-2.5.1/`。模板开启 `IncludeNextflowConfig`，须有已审核的 Git 检出和与入口同目录的 `nextflow.config`。核对 `TableValidator.SHA256` 与本次获准的 `helixweave` 程序一致。换程序需重新核准，保留旧环境用于恢复。

其他流程可用站点提供的执行条目替换顶层的 Bulk 设置，或放入 `ExecutionPacks`。每个条目单独配置锁、运行环境、参考修订和适用的 Hook、计划文件与参数。仅供浏览的包放入 `ReadOnlyPacks`，历史执行版本保留 `RecoveryOnly`。同一流程只允许一个活动版本。修改执行设置后重启。

**仅空站点首次启动**，将 `alice` 换成首位管理员的用户名，按提示输入密码。初始化成功后，即使随后启动报错，也请去掉 `--bootstrap` 重试。按上面的“已有站点”步骤登录。

```sh
./start-site --bootstrap alice ../my-site/site.json
```

## 从 Bulk 输入到下载

1. 打开 **Scan files & confirm pairs**，选受控输入目录，点 **Scan & Propose Pairs**。逐项核对配对后点 **Apply Confirmed Pairs**。保留系统填写的文件标识。
2. 补齐样本表里的文库、lane 和链特异性等字段。点选 `reference_id` 单元格，用 **Choose reference** 选择站点登记的参考修订，在 **Workflow settings** 核对参数。等到 **Draft saved**。
3. 在 **Review** 点 **Check inputs** 校验并保存快照。若有错误，使用 **Focus** 定位，修正保存后重新检查。只想核对输入时，看到 **Prepare run** 就可以停下。
4. **Prepare run** 创建运行记录并检查站点。看到 **Ready to start** 后仍未提交计算。核对所选工作流、参数和参考，确认使用该站点资源后才点 **Start run**。
5. 在运行页看状态。预检未完成且记录仍可用时点 **Check readiness**。如果记录已失败且计算从未启动，回草稿重新准备。中断后只在界面允许时用 **Resume same Run**，沿用原站点、版本和缓存。不可恢复时查看 **Resume unavailable** 的原因。
6. 成功后打开 **Results**，确认选中的结果代，查看 **Quality checks**，再下载所需文件。工作流报告与已经核对的测量项分开显示。核对归属和交接状态，保留这一代的清单摘要。

本候选仅做本地合成验证。真实科学运行、恢复和异机接收仍需在获准环境核对。每个保留缓存的 Bulk 运行需为选中的输入和去重后的参考留一份空间。同一运行恢复复用副本，另开运行需再留一份。另计日志、任务暂存和输出。

## 无法继续时

- 终端列出字段名时，按上表补齐相应文件中的占位符后重试。端口被占用时，同步更新 `Listen` 与 `Origin`，例如 `127.0.0.1:8070` 和 `http://127.0.0.1:8070`。
- 缺少 Pack 文件或参考有误时，可用下列命令预览。把四项参数换成站点实际值，查看 `missing`、`hint` 和 `checked_reference`。预览不会改写配置或授予执行权限。

  ```sh
  ./helixweave pack import '<PackDir>' --config ../my-site/site.json \
    --lock-sha256 '<PackLockSHA256>' --check-reference '<version>' --json
  ```

- **Needs setup** 时打开 **Inspect Readiness** 核对运行时、参考和进程隔离。**Read only** 只提供浏览。缺少获准的执行包或环境时，请向站点管理员索取，保留原锁和只读设置。
