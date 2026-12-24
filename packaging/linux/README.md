# HelixWeave 本地候选 · @ID@

面向 Linux x86-64，尚未正式发布 v1.0。解压试用不改变当前站点。先用下方校验命令核对版本。正式运行需要该站点的执行包、运行环境和参考。

## 首次使用

| 目标 | 从哪里开始 |
| --- | --- |
| 试用工作台 | 用普通账号[启动本机计数演示](#试用独立计数演示)，导入随包的 `example.tsv`，[下载结果 17](#得到-17)。`./start-demo --help` 只看帮助。无需建站或准备 Bulk 执行包。 |
| 已有实验室账号 | 在浏览器打开管理员提供的站点网址，用 Web 账号登录，按[中文使用手册](GUIDE.md#2--在实验室站点准备一次运行)选流程。无需解压或启动本地服务。 |
| 接入自己的脚本 | [用本地 Python 或 Snakefile 生成包并安装](SITE.md#从本地脚本接入)。已有执行包可直接[增装](SITE.md#给已有站点增加一个执行流程)。 |
| 为 Nextflow 包准备源码 | 从已有声明和[本地 Git 工作树](SITE.md#从本地-git-工作树制备-nextflow-源码)制备独立副本，支持打包对象。 |
| 负责搭建站点 | 指定的 Linux 维护人先核对安装包，再按[站点配置](SITE.md)准备资源。已有配置请看[接入自己的站点](#接入自己的站点)。 |

**本机试用或建站前**，先对照交付记录核对压缩包摘要。用普通账号解压到空目录，进入包目录执行 `sha256sum --quiet -c SHA256SUMS && ./helixweave version --json`。确认校验成功且 `revision` 前八位为 `@ID@`。保留旧安装和状态目录。

若装过旧 Python 版，可在 Bash 中用 `type -a helixweave` 查看同名命令。直接用 `./helixweave` 即可，无需卸载旧包。`./start-demo` 和 `./start-site` 都使用同目录的程序。从旧容器演示切换时请用新目录试用，原数据卷留在原处，启动器不会迁移旧库。

### 维护人首次准备站点

需要系统 Python 3。制备 Bulk 执行包还需要 Git 和可信的本地离线源码。请在包外选择新目录。

**准备普通 Bulk 或官方 test 执行包。** 在包根目录按需选择其一执行，再按[首站指南](SITE.md#用本站已确认的设置准备独立测试站点)预览。普通 Bulk 复用 `rnaseq-reference-v1` 与现有输入目录，预览时加 `--include-nextflow-config`。五表版需[核对宿主程序摘要](SITE.md#核对配置并保存)，已准备本机 SIF 的管理员可按[离线首装](SITE.md#镜像准备)操作。官方 test 另用八槽参考与 `--nextflow-profile test`，见[测试执行说明](../../packs/bulk-rnaseq/site/test/TEST.md#制备测试执行包)。

```sh
# 普通 Bulk 执行版（默认，1.0.0-alpha.4.execution.4.images.1）
./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack
./helixweave pack compile ../bulk-pack --json

# 官方 test 执行版（1.0.0-alpha.4.test.1.execution.2.images.1）
./packs/bulk-rnaseq/site/prepare-pack --test-execution ../rnaseq ../test-pack
./helixweave pack compile ../test-pack --json
```

两个新版执行包共用[镜像准备](SITE.md#镜像准备)。预览只查本机，允许联网时按提示确认后只下载缺少的固定版本。离线请加 `--offline`。

**只生成配置草稿**　执行 `./helixweave init ../my-site --json`。请选包外尚不存在的目录。已有目录不会被覆盖，写入中断后请保留原目录，排除故障后另选新目录。若要手选后端、输入目录和参考根，请在首次调用时按[站点指南](SITE.md#首次准备-bulk-站点)传入选项。

生成后，核对 `site.json` 的 `SiteProfile` 指向同目录的 `bulk-nextflow.json`。按 `missing` 和 `pending` 核对缺项。

准备好执行包和站点模板后，由[指定的 Linux 管理账号](SITE.md#一次指定实验室管理账号)运行 `./helixweave init DIR --pack PACK --config SITE`。核对来源、版本和设置，在 `[y/N]` 输入 `y` 确认一次。直接回车取消。只读预览加 `--json`。只有包时可用 `init DIR --pack PACK` [查看候选版本](SITE.md#用本站已确认的设置准备独立测试站点)，命令非零退出，不写文件。

检查保存的新目录中的 `site.json` 和 `profile.json`。服务尚未启动。再按提示运行 `doctor` 检查卷和进程隔离。已有站点请用 `pack install`，并在维护窗口加载新配置。

## 导入提案与手工配对

在 **Workflows** 选流程。从 **Inputs → Import TSV** 导入台账时可以人工映射列名。**Reuse samples** 仅检索本人在当前流程的已保存草稿和本人同流程、同契约、同包锁的未删除运行。未创建运行就被覆盖的旧草稿无法找回。请[核对来源后追加](GUIDE.md#查找并复用已保存的样本)，再经 **Review** 准备并手动启动。从 **Runs** 打开 **Results**，按样本核对 QC、报告和文件。

**换一批配对文件。** 导入提案后，先分清整表替换与添加，再核对移除和保留的原行。新文件与样本的对应关系需向 Agent 核实，见[手册中的换批提案](GUIDE.md#复用设置并提交)。

**重开草稿。** 在 **Workflow settings** 编辑时，表单可能显示上游的默认值。改动其他字段不会把已清除的选项写回草稿。要确认将要提交的内容，请打开 **YAML** 查看。手动填写的默认值、数字 `0` 和开关 `false` 都会保留。

如果 **Prepare run** 后没收到创建回执，请留在原页。以下操作适用于此后没有手改草稿的情况。配对入口取决于流程和授权，计数演示不提供文件配对。

- **导入被拒绝**　若 **Import proposal** 返回 422，关闭弹窗后仍能看到原稿未变的提示。在 **Review** 点 **Retry preparation** 可重试原创建请求，无需重新保存旧稿。
- **写入结果不明**　若导入或 **Apply Confirmed Pairs** 后收不到明确回执，先点 **Check Runs first** 查已有记录，再回原页点 **Check draft revision**。草稿修订和版本都未变时，才可按原请求手动重试。若已找到目标运行，直接打开它。
- **草稿已变**　遇到冲突时，先用 **Export local copy** 保留需要的编辑，再点 **Load server draft** 核对新稿。成功采纳后旧重试失效。页面不会自动重发创建请求或启动运行。刷新或离开后请先查 **Runs**。

## 历史任务与下载重试

在 **Runs** 或运行详情中，**Verifying results** 表示正在核验结果，**Verification failed** 表示核验失败、本次结果未发布。**Run failed** 表示运行失败。已核实的任务记录在缺少续跑缓存库时仍可查看。只有服务端给出有效恢复目标，才会显示 **Resume same Run**。查看历史尝试不会改变续跑目标。

在新目录中[启动计数演示](#试用独立计数演示)。演示没有预置历史记录，计数示例只生成一份结果文件。以下操作取决于当前账号可查的任务和结果。

- 在 **Run details → Tasks** 选 **Attempt**，点开任务后再保存网址。刷新、重开或从 **Results** 后退时，会回到该次尝试。若任务还没读到，点 **Load more evidence** 继续查找。只有查到对应记录才显示详情。切换尝试会清掉所选任务，查看历史不会改变 **Resume same Run** 的恢复目标。
- 在 **Results** 打包时遇到重连，请留在原页。核对账号和文件期间，下载入口暂时收起。重连不会自动下载。换号或切换结果代会清空勾选和重试记录。
- **单文件 ZIP**　在计数演示中点 **Download ZIP with manifest**。若连接中断，重连核对通过后 **File details** 会自动展开一次。先查看保存状态，需要时再手动重试。单独点 **Download counts.tsv** 只下载原文件。
- **读取中断、取消或保存失败**　同一账号、同一代且原件仍全部可读时，核对 **Original ZIP** 旁的路径，点 **Retry same ZIP** 重新打包原清单。若已改选，新的勾选仍保留，点 **Download selected ZIP** 才会按新勾选下载。原清单缺件时不能重试整包。
- **正在写盘**　看到 **Finalizing ZIP…** 时保持标签页打开，等保存结果。此时不能再次打包。看到 **ZIP saved to disk.** 就已保存，无需重试。小包若显示 **ZIP sent to browser.**，请在浏览器下载记录中确认保存结果。

**分目录回退**　按 Ctrl+C 停止演示。回到上一版的原目录执行 `./start-demo`，用原密码登录。不同版本的 `demo-state/` 请分开保留。站点升级与回退见[换版说明](GUIDE.md#7--从站点检查到首次登录)。

## 接入自己的站点

Web 管理员点右上角齿轮进入 **System**，可[管理普通成员](GUIDE.md#管理普通成员)。管理员毕业、离职或失联时，请指定 Linux 维护人[办理交接](SITE.md#交接-web-管理员)。

**本地候选不授予部署或数据运行权限。** 只有实验室另行授权的站点才能使用对应流程和数据。重新联网或换账号后，请刷新旧标签页，核对身份后再查看 **Runs**。以下站点入口供核对配置。

- 已有配置时，确认配置与本版程序匹配。启用表格校验器的流程还要请管理员核对 `TableValidator.SHA256`。原服务已停止时用 `./start-site ../my-site/site.json` 启动。如在原工作目录使用相对路径，请从原目录调用本包入口。
- 在已有 Docker 站点[增装或换版](SITE.md#给已有站点增加一个执行流程)时，用 `./helixweave pack install PACK --config SITE --json` 只读预览 Standard Nextflow 执行包。只有上游目录时，用 `./helixweave pack scaffold SOURCE --out NEWDIR` 生成作者草稿。已有手工条目也可用 [`pack switch-execution`](SITE.md#为已有流程换版)。外部客户端可用 `get_run_evidence` [续读同一次尝试的任务](SITE.md#通过-mcp-续读任务)。
- `./helixweave init --help` 列出输入目录、参考根、后端和 `--bulk` 预填选项。检测到程序不代表服务可用。历史 Bulk 生产核对稿（`--production-review`）、官方 `test` 输入和源码核对稿均锁定 `review_only: true`，只能核对，禁止用于建号或启动。
- 已有站点授权的执行包时，按[站点指南](SITE.md#首次准备-bulk-站点)配置站点。默认项和每个追加执行项各有独立的 `PackLockSHA256`，使用 `pack install` 可自动填写。仅在空站点[首次建号](SITE.md#预览配置与首次登录)时使用 `./start-site --bootstrap alice ../my-site/site.json`，将 `alice` 换为管理员用户名。
- 登录后在 **Workflows** 选 **Ready → New Run** 或 **Resume Draft**。在 **Review** 点 **Prepare run**，等到 **Ready to start** 再点 **Start run**。状态、恢复、QC 与下载见[站点指南](SITE.md)。哪些工作流可用取决于本站配置。包内不含真实执行环境或站点数据。

### 管理员从本地文件准备站点

| 目标 | 在本包根目录使用的入口 | 本版核对范围 |
| --- | --- | --- |
| 准备普通 Bulk 执行包 | `./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack` | 从固定提交制备 `1.0.0-alpha.4.execution.4.images.1`（S2i、55 键、24 坐标、15 个交付进程、逐样本 19 条和整批 6 条规则，复用 `rnaseq-reference-v1`）；接 `init --pack … --include-nextflow-config` 预览。提供[五张 Salmon 矩阵](GUIDE.md#salmon-矩阵)及单样本 `rseqc.tin.median_score`。 |
| 核对历史 Bulk 生产稿 | `./packs/bulk-rnaseq/site/prepare-pack --production-review ../rnaseq ../bulk-review` | 保留历史 `.production.3`（`review_only: true`）与 56 进程 `production-images.json` 对照，禁止启动。 |
| 准备 Bulk 官方 test 执行包 | `./packs/bulk-rnaseq/site/prepare-pack --test-execution ../rnaseq ../test-pack` | 见 [TEST.md](../../packs/bulk-rnaseq/site/test/TEST.md)，制备 `.test.1.execution.2.images.1`（68 键、27 坐标、八槽参考、`NextflowProfile=test`）；下一步待真实镜像与实跑验收。 |
| 核对 Bulk 官方 test 输入/源码 | `./start-site --prepare ../test-site --bulk-test`（可加 `--test-source ../rnaseq`） | 单独生成只读测试核对稿，待核项目见 `test-checks.json`，禁止启动。 |
| 生成参考清单 | [按文件生成参考声明](SITE.md#用本地文件生成参考声明)中的 `./helixweave pack reference` | 每个槽位一个普通文件。复合索引仍需原清单。 |
| 准备 Hi-TrAC 本机站点 | [准备与预览](../../packs/hitrac-preprocess/site/SITE.md) | alpha.5 另取配对更正入口。隔离站点核过 7 件下载、重启复读和 QC 展示。**禁止定量使用**，限单输入根和单参考版本，不支持同次续跑。 |
| 准备 ENCODE 副本 | [制备与限制](../../packs/encode-chipseq/site/SITE.md) | 另行核准执行副本。隔离站点人源 ChIP-seq 和公开 CUT&Tag 小样已验下载与重启复读，不支持同次续跑。 |

**普通 Bulk + Docker 有两份不同的实测记录。** 实验室 Web 首跑完成 52 项，退出码 0，清单 22 件均存在、非空且大小相符。这次首跑只核对计算和发布。

另一次隔离小样使用已核准的 `1.0.0-alpha.4.execution.2.images.1`，引擎中断后在同一运行复用 9 项缓存、完成 34 项并发布。独立冷跑完成 43 项、零缓存。两次各核对 22 个清单成员，16 件产物下载及重启复读通过，完整副本在同机离线验读通过。逐表核对已确认原表中的样本列，但这两次交付没有封存矩阵，不能交给下游。数据差异见[站点指南](SITE.md#从-bulk-输入到下载)。上述记录不覆盖下方 31 件合成回放、新制备的 `.execution.4`、官方 test、Apptainer、异机接收或科学等价。

## 试用独立计数演示

此前演示实测环境为 Ubuntu 24.04 WSL2、内核 6.6、ext4。需要可写的本地 ext4、XFS 或 Btrfs 文件系统、系统 Python 3、用户命名空间、Landlock 和 rootless runc 或 crun。WSL2 请在 Linux 家目录内解压，避开 Windows 挂载盘。使用普通用户，无需 Go、Node、Docker 或联网。

若计数示例报告 `HOOK_EXECUTION_FAILED`，先确认 rootless OCI、用户命名空间和只读挂载可用。独立 Linux 6.8 测试环境用 crun 1.14.1 通过四包合成检查。5.4 的临时卷能离线验读完整副本，未通过计数示例。运行工作台优先使用现代 Linux。

完成[安装包核对](#首次使用)后，在包目录执行 `./start-demo`。只看帮助用 `./start-demo -h` 或 `./start-demo --help`，不会建号、写文件或启动服务。

- **首次启动**　为 `demo` 设置密码（8 到 1024 字节），终端输入不回显。保持窗口开启，在同一台电脑打开终端显示的网址，用 `demo` 和刚设置的密码登录。接着按[得到 17](#得到-17)操作。
- **停止和重开**　按 Ctrl+C 停止。在原目录再次执行 `./start-demo`，用原密码登录，从 **Runs** 查看结果。请保留 `demo-state/`，其中含登录信息和结果，请勿分享、跨版本复制或与自有站点共用。

## 在演示中选择工作流

在 **Workflows** 打开 **Ready only** 只显示 **Sample fragment count**。点 **New Run** 开始试用，已有草稿时点 **Resume Draft**。

要查看其他流程，关闭 **Ready only**。在标有 **Read only** 的那一行点 **Inspect Pack**，进入详情后展开 **Parameters and sample columns**。这里列出样本字段、参考提供的输入和可配置项。用 **Parameter search** 按名称或分组查上游参数，例如在 Bulk 搜索 `--aligner`，会看到 **Fixed by this Pack**。要运行示例，点 **Choose another workflow** 返回目录并打开 **Ready only**。只读流程无法创建草稿、启动、恢复或发布结果。

| 工作流 | 已检查的范围和限制 |
| --- | --- |
| Bulk RNA-seq | `1.0.0-alpha.4` 保留 31 件合成回执。站点驱动为每次运行暂存一份选中的只读输入和参考。离线启动器修复了 Java 21 下的任务缓存读写。旧运行缺失的缓存无法补齐。逐行基因映射和两张缩放表的缩放值未独立核验。 |
| Hi-TrAC · Pairing corrected · Not for quantitative use | `1.0.0-alpha.5` 更正配对，另已用 K562 和 GM12878 两个文库共 225,000 对读段逐条核对 PET、汇总和 5 份下载。不代表整库。旧结果原样保留，仅供追溯或对照。可查原表 15 项、核对文件归属和下载。**禁止将 BEDPE、计数和衍生指标用于定量或下游分析。** 原件不含提示，转交请附此限制。S3 科学等价未通过。 |
| ENCODE-style ChIP-seq / CUT&Tag | 演示包 `1.0.0-alpha.2` 只读。执行副本 `1.0.0-alpha.5` 在 **Results** 按样本提供 CPM BigWig、峰文件、质控选列表和细胞器表，CUT&Tag 另有片段长度表。核对样本和实交峰数，零峰可交空文件。两重复 ChIP-seq 启用 IDR 后，在实验下查看两份峰和重复性判级表。隔离站 K562 小样 13 件下载与重启复读通过，IDR 判级为 `fail`。原汇总、内部清单和日志保持私有。未交付 MultiQC、三重复共识或 SEACR。 |

在本目录执行 `./helixweave pack conformance packs/bulk-rnaseq --json`，应看到 6 项合成检查通过。当前回执为 `hwtest-e642685ac26e4ccf`。旧版 28 件回执只供追溯，不能与新锁混用。

随包 Hi-TrAC 和 ENCODE 是只读演示。以下命令离线回放合成结果，预期分别通过 3 项和 4 项。只核对输入可另加 `--inputs-only`。实际运行需单独制备和验收。

```sh
./helixweave pack conformance packs/hitrac-preprocess --json
./helixweave pack conformance packs/encode-chipseq --json
```

## 得到 17

1. 选择 **Sample fragment count → New Run → Import TSV**。粘贴同目录 `example.tsv` 的全部内容（含表头），点击 **Append records**。等到 **Draft saved**。表中 A 为 8，B 为 9。这个示例的计数单位固定，无需设置其他参数。
2. 在 **Review** 点 **Prepare run**。检查通过后会保存输入快照、创建一条记录并检查站点。等到 **Ready to start** 再点 **Start run**，这一步才会开始计算。
3. 看到 **Results published** 后点击 **Results → Download counts.tsv**。预期表头为 `fragments`，第二行是 `17`。展开 **File details** 可点 **Download ZIP with manifest**。ZIP 是所选文件的副本，完整结果另存于演示站点内。也可从 **Runs** 重开该结果。点 **1 downloadable file** 定位文件。展开 **Whole-run download only** 可见本代未列下游交接。**Run-level** 表示整批计数，**QC details** 保留原始归属记录。

只想预览时展开 **Check without saving a copy**，点 **Check only**，不会创建记录。仅缺创建回执且草稿未改时，可在原页点 **Retry preparation** 重试原请求。如果[导入提案或手工配对](#导入提案与手工配对)的写入结果也不明，请先查运行和草稿修订。刷新或离开后先用 **Check Runs** 查找已有记录。

示例引擎没有任务断点续跑能力。需要全新演示时请在另一个空目录重新解压，保留旧目录。

若启动失败，先用 `./helixweave doctor --json` 查看系统支持情况。安装目录的完整路径请避开逗号和冒号。

站点有带质控指标的结果时，可从 **Quality checks** 分别查找 **Sample files**（样本文件）和 **Metric source**（指标出处）。参见[从质控指标找文件](SITE.md#从质控指标找文件)。计数示例没有逐样本的质控结果。

## 保留设置，换一批输入

先按上面的计数示例保存 A、B 两行，停在 **Draft saved** 即可。想手动换表时，用 **Import TSV → Replace all** 预览整批替换。想让外部客户端列出差异时，按以下步骤操作。

1. 让客户端通过 stdio 启动本包的 `./helixweave mcp --mode draft`，工作目录设为解压目录。通过客户端的受保护配置传入 `HELIXWEAVE_URL`（本站地址，不含 `/login`）和同一用户的 `HELIXWEAVE_TOKEN`。由管理员用 `auth token` 显式授予 `--scopes read,draft`，省略该选项只有只读权限。无需执行权限。演示时可先停服，在本机私密终端用 `./helixweave auth token --config demo-state/site.json --username demo --scopes read,draft --json` 取得 `token` 字段，再用 `./start-demo` 重启。不要把令牌贴进对话或截图。
2. 有提示菜单时，选 `reuse_settings_replace_inputs`，填 `workflow_id=sample-count`。只有工具时，加载本包的 `skills/helixweave-author/`，或把 `skills/helixweave-author/SKILL.md` 的正文交给客户端。两种入口共用同一份任务说明。
3. 可以向客户端提出这样的请求。“请保留 sample-count 草稿的设置，把全部输入换成 C（fragments 为 9）和 D（fragments 为 10）。列出差异，返回可导入的提案，先不要保存或运行。”
4. 回到同一草稿，选 **Import proposal**，粘贴返回的 `proposal` JSON，点 **Preview changes**。应看到移除 A、B，新增 C、D。需要修改时点 **Back to edit**，在保留的原文上修改，再次预览会重新计算差异。**Reject all** 保留原稿，**Apply all to draft** 才保存。草稿已变时请按新修订重新提案。准备和启动仍需分别确认。

查询工作流目录时，先调用 `list_packs` 并传入 `{}`。若返回的 `next_cursor` 为字符串，下次将它原样放进 `cursor`，直到 `next_cursor` 为 `null`。换账号或目录更新后请从头读取。每页的 `environment` 都描述默认工作流。终端执行 `pack list` 仍一次列出完整目录。

包内带有任务说明和 MCP 服务。模型与客户端由用户自行选择和配置。演示时只用合成资料。

## 本地范围

本演示允许以 `subreaper_pgid` 在本机管理进程，限单用户合成试用。不要导入实际数据、对外开放服务或将演示站点改作生产配置。停服后移动目录会使已保存的绝对路径失效。

`packs/bulk-rnaseq/site/` 含站点示例和离线启动器，能提示缺少的 Java、Nextflow JAR 和插件清单。试用无需运行它。站点须自行提供已核准的环境，示例路径、摘要占位符和合成结果锁不能直接执行上游流程。各 Pack 的开发说明在同版源码的 `packs/<流程 ID>/README.md`。Docker 与离线 Apptainer 的完整验收、恢复和异机交接均需独立记录。旧 Linux 通用兼容性未验证。v1.0 暂不支持老旧 HPC。

## 离线核对

在 **Results → Verify this version offline** 另行记下清单摘要。停服后把 `demo-state/bundle_root/runs/<运行 ID>/generations/<代 ID>/` 整目录复制到空位置，再从本目录执行以下命令。替换两个尖括号占位符。

```sh
GEN='<完整副本目录>'
PIN='<独立记录的清单摘要>'
./helixweave bundle verify "$GEN" --manifest-sha256 "$PIN" --json &&
  ./helixweave bundle inspect "$GEN" --manifest-sha256 "$PIN" --json
```

首条命令校验清单和文件，显示结果代。第二条同时返回 `bundle.run_id`、`bundle.attempt_id` 和 `bundle.generation_id`，可查看 QC、产物及交接状态。核对两次退出码 0、`ok=true` 并确认三项标识与包外记录一致。收到错代、缺件或损坏时向发送方重新索取完整副本，不改写清单。ZIP 或单独的 bundle.json 不能代替完整副本。该结论不涉及科学等价或正式发布。
