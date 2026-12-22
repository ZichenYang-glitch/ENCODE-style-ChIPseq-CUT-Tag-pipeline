# 打开自己的本地站点

在 Linux x86-64 解压目录内，用普通用户和系统 Python 3 操作。先运行 `sha256sum --quiet -c SHA256SUMS`。站点配置只取自可信管理员。计数演示仍用 `./start-demo`，请保留它的 `demo-state/`，不要把演示目录用作站点卷。

## 用本站已确认的设置准备独立测试站点

**首装默认由本机管理账号确认。** 体验或日常操作见[中文使用手册](GUIDE.md)。本地脚本可直接[从单文件接入](#从本地脚本接入)。以下先介绍已适配的 Standard Nextflow 执行包，包括普通 Bulk 和官方 test。已有模板时直接[运行安装命令](#核对配置并保存)。指定的 Linux 管理账号可沿用维护人已有的普通账号。

**准备普通 Bulk 执行版（默认）。** 在包根用 `./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack > ../bulk-summary.json` 从可信离线 Git 制备 `bulk-rnaseq 1.0.0-alpha.4.execution.4.images.1`。直接复用现有 `rnaseq-reference-v1`（FASTA、GTF、`annotation_style`）、输入目录和兼容站点环境，预览时加 `--include-nextflow-config` 启用同一检出中的 `upstream/nextflow.config`，无需借用 `NextflowProfile=test` 或八槽参考。本版按 S2i 声明 15 个交付进程、每样本 19 条和整批 6 条规则，包含 TIN 原表（`RSEQC_TIN` 的 `{sample}.summary.txt`）及 55 个进程键、24 个镜像坐标；单样本 QC 提供 `rseqc.tin.median_score`，另核对五张 Salmon 矩阵。保持 `qc_status=unknown`、`ready=false`。历史生产核对稿 `.production.3` 改由 `--production-review` 保留只读。

**准备官方 test 执行版。** 在包根用 `./packs/bulk-rnaseq/site/prepare-pack --test-execution ../rnaseq ../test-pack` 从可信离线 Git 制备。核对[执行声明](../../packs/bulk-rnaseq/site/test/TEST.md#制备测试执行包)、八槽参考和镜像映射，预览时加 `--nextflow-profile test`。新执行版按声明的角色收取文件。内部步骤保留任务记录，无需补填样本标签。QC 未判定，正式环境仍须核准和预检。输入、源码与历史生产核对稿保持只读。

**镜像的选择。** 新版 Standard Nextflow Pack 的 `engine.internal_images` 列出允许内部计算使用的 `TaskImages` 键。站点需要配置这些键和全部交付进程，同一个键只填一次。已提供同名绑定的步骤必须使用指定镜像。其他内部步骤可使用清单内的固定镜像引用。镜像有变化时重新核准相关配置。旧版 `engine.processes` 和 `image_only` 的含义不变。

**可选，单独查看候选。** 离线也可操作。只需指定待核对的包，无需先生成站点模板。`../test site` 是将来保存草稿的位置，此时不会创建。本步省略 `--config`。旧脚本若附带模板，现在会读取并检查模板，有占位符时请先补齐或去掉此参数。

```sh
./helixweave init '../test site' --pack ../test-pack --json
```

缺少核准时命令以非零状态退出，显示 `missing: ["approval"]`。请将 `candidate` 中的上游名称和修订、入口、包 ID、版本及锁摘要与包外的可信发布记录逐项比对。执行入口缺失、源码变动或安装锁与表单不匹配时，请先恢复完整版本。若标有 `review_only: true`，请停止，另选执行版。输入核对稿可只含声明，不保证安装了执行入口。

这一步不写文件，也不核准来源。请勿临时复制待装包的锁充当核准。

### 一次指定实验室管理账号

本机确认执行包或任免 Web 管理员时需要这项登记。仅持包外核准记录的旧站可照常使用，首次任免前再补登记。由系统管理员在受控主机的 root 终端执行一次。将 `lab-manager` 换成维护人指定的非 root 账号；可沿用维护人已有的普通账号，无需另开账号或停用本机 Agent。固定文件只存一个非零数字 UID，须由 root 所有，组和其他人不可写，不能是链接。

```sh
uid=$(id -u lab-manager) && test "$uid" -gt 0 &&
  printf '%s\n' "$uid" | install -o 0 -g 0 -m 0644 /dev/stdin /etc/helixweave-admin.uid
```

用该账号完成后续确认。维护人可在这个账号内委托自己信任的本地工具做配置准备、预检、日志排查和日常运维，只向受信任的工具开放相应操作；普通成员仍各用自己的 Web 账号，不共用密码。若工具不受信任，或需在技术上隔离审批与执行，应使用独立权限边界。管理员任免与首次授权由维护人明确决定，Agent 不代签。普通成员和其他账号的用户不能切换到该身份或改写系统登记、安装目录和站点配置。工具只核对进程的实际与有效 UID，这是操作约定，同一 UID 无法证明真人在场。更换管理员或回收 UID 前应更新或撤销登记。首次站点建号仍在启动阶段单独进行。

### 核对配置并保存

**安装到新目录。** 已登记的管理账号在交互终端运行以下命令之一。用 `--config` 指定可信的本站配置。若从空白草稿开始，先按[首次准备说明](#首次准备-bulk-站点)补齐模板中的参考声明等占位项（或复用已填好的旧 Bulk 草稿）。确认模板默认项的环境和计划文件布局可供使用。普通 Bulk 使用 `--include-nextflow-config` 并指定 `rnaseq-reference-v1` 的参考修订；官方 `test` 改用 `--nextflow-profile test` 与八槽参考修订。

```sh
# 普通 Bulk（复用 rnaseq-reference-v1 与已有输入/环境）
./helixweave init '../bulk site' --pack ../bulk-pack --config ../local/site.json \
  --reference ref2 --include-nextflow-config

# 官方 test（独立八槽参考与 test 配置）
./helixweave init '../test site' --pack ../test-pack --config ../local/site.json \
  --reference ref2 --nextflow-profile test
```

对照可信来源核对版本、入口、目标路径和本次设置。在 `[y/N]` 输入 `y` 并回车即可保存，直接回车取消。安装器会在保存前复核配置及资源。只想预览时加 `--json`。非交互或未登记的账号默认也只预览。

先核对预览中的版本、入口、环境、输入根、参考修订和镜像缺口。`--include-nextflow-config` 和 `--nextflow-profile` 只适用于有受控 Git 源和 `nextflow.config` 的包；普通 Bulk 只需前者，不要把 `test` profile 混入普通 Bulk。不需要随包配置或参考时，省略对应参数。同一核准锁已明确选过唯一修订时会预填，`--reference` 优先。换锁或有多个修订时，按 `reference_candidates` 选择一个获准修订。无匹配声明时，可将 `--reference ref2` 换成 `--reference-file ../reference.json --reference-dir ../refs`，直接读取核准的 [参考声明](#用本地文件生成参考声明)。

**核对五张矩阵的校验程序。** 普通 Bulk `.execution.4.images.1` 在 Docker 和 Apptainer 下都要用同版的宿主验证表格。先对照实验室核准的交付记录核实安装包和 `sha256sum ./helixweave`。本版 `init --bulk` 模板会填入当前程序摘要，先核对已有值。沿用旧模板且缺少该项时，在该流程的环境配置文件或 `--profile` 补充文件顶层加入以下字段。将占位符替换为已核准的 64 位小写十六进制程序摘要，勿填压缩包、镜像或包锁的摘要。若已有镜像映射，把字段加到同一个对象里。制备器不会替管理员核准该程序。

```json
{
  "TableValidator": {
    "ID": "helixweave-tables",
    "Version": "1",
    "SHA256": "<已核准的 helixweave 程序摘要>"
  }
}
```

核对后重新预览。更换可执行文件时重新核实绑定，保留旧版和原结果。旧版 `.execution.2.images.1` 继续使用原有配置。

### 镜像准备

新版普通 Bulk 和官方 test（版本末尾为 `.images.1`）已随包锁定各自的上游映射。使用 Docker 时，首装和增装会查询本机缓存，自动填写 `TaskImages`。只看数量和待补镜像即可，追加 `--json` 查看每个镜像关联的完整键、固定引用和环境。本机预览不查远端、不拉镜像、不写站点。两个安装入口的 `--json` 都不能用于保存。

- 缓存已齐时，首装和增装均可在同一终端确认。允许联网时才加 `--online`。工具会先用 Docker 查询缺失标签的清单。核对终端列出的仓库、平台和摘要后一次确认。安装器只按固定引用补缺。取消或拉取失败时原站保留。
- 离线时预览加 `--offline`。缺项时按提示导入能按仓库摘要查询的镜像，必要时显式提供固定引用。仅有本地标签或只有镜像 ID 的导入件不足以证明来源。不要清理历史版本依赖的镜像，恢复仍使用原摘要。镜像备齐后还要检查服务和运行条件。

**普通 Bulk 用 Apptainer 首装。** 先用 `init ../local --runtime apptainer --bulk ../bulk-summary.json ../reference.json` 准备模板，填好输入和参考目录、离线启动器与环境。核对服务可执行的 `ApptainerPath` 和上文的 `TableValidator`。

把 `../bulk-summary.json` 中 `task_coordinates` 的不同坐标作为 `../coordinates.json` 的顶层键。每个坐标的值形如 `{"Image":"/srv/images/tool.sif","SHA256":"<该文件的 SHA-256>"}`。只用本站核准的本地 SIF，各坐标使用不同的规范绝对路径。已备好执行包时，在包根目录按下例从坐标表生成候选映射。请先将 `lock` 设为已核实的普通 Bulk 包锁摘要。生成文件须使用新文件名。

```sh
./packs/bulk-rnaseq/site/prepare-pack ../bulk-pack --lock-sha256 "$lock" \
  --coordinates ../coordinates.json --candidate-profile ../bulk-images.json
```

生成文件只补充 `IncludeNextflowConfig` 和 `TaskImages`。如要先做 `--check-images` 映射核对，须提供含上述字段的完整 Nextflow 环境配置与独立坐标表，不能把候选映射当成完整配置。预览时用 `--profile` 合并补充文件。以下以参考修订 `ref2` 为例。

```sh
./helixweave init ../bulk-sif --pack ../bulk-pack --config ../local/site.json \
  --profile ../bulk-images.json --reference ref2 --include-nextflow-config --offline
```

工具会把本版 24 个坐标映射到 55 个进程键，管理员只需按提示补齐缺少的坐标并重新生成补充文件。此路径不使用 `--image` 或 `--online`。默认交互安装在确认后读取 SIF 核实摘要，取消时跳过读取。显式预览也会检查文件。此步骤不启动容器。保存后再检查站点并启动服务。此流程只用于新站草稿。

**Docker 旧包或手工覆盖。** 若 `missing` 同时列出 `TaskImages.COUNT` 和 `TaskImages.JOIN`，请镜像管理员在同一份补充文件中按进程名填齐两项。下面以 `../changes.json` 为例。请将 `Image` 换成核准的完整 Docker 引用，`SHA256` 只填该引用中 `@sha256:` 后的 64 位小写十六进制摘要。

```json
{
  "TaskImages": {
    "COUNT": {"Image": "registry.example/count@sha256:…", "SHA256": "…"},
    "JOIN": {"Image": "registry.example/join@sha256:…", "SHA256": "…"}
  }
}
```

在预览命令末尾加 `--profile ../changes.json` 再运行一次。已有补充文件时更新同一份即可，只填缺项和要改的设置。局部修改 `Config` 时按字段合并，未指定的有效 `CgroupParent`、`AllowSubreaper`、`Grace` 会保留，显式给出的零值（如 `""`、`false`、`0`）按新值生效；仅当模板仍为占位符 `<delegated-cgroup>` 且补充的 `Config` 省略 `CgroupParent` 时才清空该占位值。缺环境字段时也可在文件顶层加上对应字段，例如 `"Endpoint": "test-node"`。只补或覆盖一个镜像时可用 `--image 'COUNT=registry.example/count@sha256:…'`，填写核准的完整引用。该参数优先于补充文件和模板，可对不同进程重复指定。

**可选，分开预览和写入。** 需要保留两步操作时，显式加 `--local-admin`。已有包外独立留存的核准原锁时，可改用 `--approval ../approved/pack.lock.json`。两者互斥。先看只读预览，按提示补齐缺项，再在同一工作目录执行 `next` 中的完整命令。命令中已带上 `--write` 和 `--preview-sha256`。核对记录不匹配时不会自动切换确认方式。

**仅在显式使用 `--local-admin` 的两步流程中**，指定账号先将预览中的 `candidate` 与独立可信发布记录逐项比对。确认终端提示的摘要与刚才核对过的 `next` 一致，再输入 `approve 包ID@版本`，例如合成包的 `approve sample-count@1.0.0`。直接回车取消。不能用管道或给写入命令加 `--json`。工具在答复后重新检查包和配置。若显示 `PREVIEW_CHANGED` 或核验失败，不会新建目录。请重新预览。

保存草稿后，新目录包含 `site.json`、`profile.json` 和独立的控制、工作及结果卷。本机确认将 `PackVersion` 和 `PackLockSHA256` 写入包外的 `site.json`，无需另存一份锁。保留安装目录中的原锁和源码。后续核对同一执行版时，可从已确认的站点配置取 `PackLockSHA256`。换版或锁定内容变化须重新核准。新字段请使用同版程序读取，旧配置可继续省略版本。

- 只复用模板默认项的环境、兼容计划和旧包的同名进程镜像候选。仅复用 `ScanRoots.intake` 和明确选中的参考，不复制原站点账号、其他流程或历史结果。可用 `--input-dir`、`--reference-dir`、`--runtime docker` 明确指定本次设置。旧输入或参考目录已不存在时，用对应选项指定新位置，草稿目录须另选。请避开 `demo-state/`。
- **写出成功仅表示生成草稿，`ready=false`、`service_checked=false`。** 按 `next` 单独运行 `doctor` 检查卷和隔离。镜像实物、服务与实际运行条件留给启动和预检。请保留原站点及已有草稿，写入中断后另选新目录。

对已获准且任务归属完整的合成包，检查成功后可在同一目录用 `./start-site --bootstrap alice '../test site/site.json'` [首次登录](#预览配置与首次登录)。登录后确认草稿，在 **Review** 点 **Prepare run**。预检到 **Ready to start**（`planned`）即停止，不点 **Start run**。已有账号重启时省略 `--bootstrap alice`。从包外操作时使用本包程序的路径，保留预览时的工作目录和相对路径。

### 可选：在当前会话使用一次性 systemd 委派

普通账号已有可用 cgroup v2 委派、当前父组可写时，直接按 `next` 检查即可，无需本节。若站点配置未另填固定的 `CgroupParent`，且严格 `doctor` 因默认父组不可写而失败，同时本机有可用的 systemd 用户会话，可将 `next` 中的严格 `doctor` 命令放在一次性用户作用域中执行。它不改动站点配置或授权；作用域退出后临时 cgroup 路径即回收，不能写入 `Config.CgroupParent` 或下次复用。

实际检查时，将四个卷参数换成 `next` 给出的规范绝对路径；不要在卷参数中保留 `..` 等路径段，否则会报 `invalid argument`。若按同级目录做本机检查（假设站点目录为同级的 `../my-site`、参考目录为 `../refs`），可在解压后的套件目录先解析实际位置：

```sh
base=$(cd .. && pwd -P) &&
systemd-run --user --scope --quiet --collect -p Delegate=yes -- \
  ./helixweave doctor --json --require-cgroup-v2 \
  --db-root "$base/my-site/db_root" \
  --work-root "$base/my-site/work_root" \
  --bundle-root "$base/my-site/bundle_root" \
  --reference-root "$base/refs"
```

确认 `ok=true` 且 `isolation_level` 为 `cgroup_v2`。站点核准后，在同一种一次性作用域中按原方式启动（首次建号同样加 `--bootstrap alice`）：

```sh
base=$(cd .. && pwd -P) &&
systemd-run --user --scope --quiet --collect -p Delegate=yes -- \
  ./start-site "$base/my-site/site.json"
```

若 systemd 用户会话不可用或委派仍未通过，保留原配置并请主机管理员提供可用的 cgroup v2 委派；不要改用放宽隔离的设置。

## 已有站点

管理员登记版本后，同组成员通过已有 Web 或 CLI 按账号权限使用，无需为每人重做 `init`。管理员保留站点配置和对应安装目录。换版或内容变化时重新核对，旧确认不能沿用。

确认同一站点没有其他服务在运行。把下面的文件名换成自己的部署文件。使用相对路径的旧配置请在原工作目录调用本包的 `start-site`。

```sh
./start-site ../my-site/site.json
```

保持终端开启。启动成功后打开终端显示的本机网址，用站点账号登录。勾选 **Ready only**，在目标流程选择 **New Run** 或 **Resume Draft**。按 Ctrl+C 停止，下次执行同一条命令。换站点时先停服，指定另一个配置文件。

### 交接 Web 管理员

**先任命，接手人登录确认后再撤任。** 原管理员失联时也按这三步做，无需其登录或密码。已有站点不要再用 `--bootstrap`。双管理员中一人失联时，若另一位已登录并确认能接手，可直接做第 3 步。管理员任免由维护人明确决定，Agent 不代签。任命时由接手人在交互终端输入两次新密码；撤任没有同样的终端询问，仅核对维护人身份、控制库写权和下列交接条件，不能把所有操作都当作有二次确认。

1. **任命乙。** 由[实验室指定的 Linux 维护人](#一次指定实验室管理账号)在原工作目录核对站点和用户名。约好维护窗口，排空工作，等服务正常退出后执行。已有启用的普通成员 `bob` 时使用下列命令。没有接手账号时在末尾加 `--create`，选用未占用的用户名。由乙在终端私下输入两次新密码。原成员密码和旧会话、令牌失效。

   ```sh
   ./helixweave auth appoint-admin --config ../my-site/site.json --username bob
   ```

2. **乙确认。** 按平时方式用原配置重启站点。乙用自己的账号和新密码登录，确认能在 **System** 看到成员管理。未确认时保留甲。任命前的登录或使用 CLI 令牌都不算本次登录。

3. **撤任甲。** 维护人再次安排维护窗口，服务正常退出后执行下列命令。必须留有另一名启用且在任内成功登录过的管理员。撤任使甲的旧会话和令牌失效，账号变为普通成员，原启停状态、任务归属和访问规则保留。按原方式重启。若甲离职，乙再到 **System** 停用甲的普通成员账号。

   ```sh
   ./helixweave auth dismiss-admin --config ../my-site/site.json --username alice
   ```

**遇到占用或权限提示时停止。** 另约维护窗口，或请系统管理员核实指定身份对本站私有控制目录、锁文件及数据库的合法写权。命令不会停服、抢锁或修改文件权限。切勿删除锁文件或放宽目录权限。持有包核准记录、服务账号或终端访问权本身均不能任免。

### 从本地脚本接入

有单个 `.py`、`Snakefile` 或 `.smk` 文件时，可生成一个使用本机运行环境的 Standard Pack。下面的例子按样本行数写出一份结果。在解压目录旁的新工作目录中保存为 `report.py`。以下示例假设 `helixweave` 已在 PATH 中，也可以用解压目录中的程序路径。

```python
from pathlib import Path

rows = Path("plan/samples.tsv").read_text().splitlines()
Path("results").mkdir(exist_ok=True)
Path("results/result.txt").write_text(str(len(rows) - 1))
```

**准备一次本机环境。** 把下面的配置保存为 `local.json`，按实际解释器的绝对路径和版本修改。多个使用相同环境的包可以共用这一份文件。使用 Snakemake 时将 `Engine` 改成 `snakemake`，填入 Snakemake 程序路径和版本。保留本站要求的进程隔离设置。

```json
{"Engine":"custom","Runtime":"local","Program":"/usr/bin/python3","Version":"3.12"}
```

**生成包并装到已有站点。** 请给 `--out` 指定新目录，目录名作为流程 ID。安装时用原站点的工作目录，按实际位置替换路径。核对来源、解释器和目标后输入 `y` 确认一次。

```sh
helixweave pack scaffold report.py --out my-report
helixweave pack install my-report --profile local.json --config ../my-site/site.json
```

**若还没有站点**，把第二条命令换成 `helixweave init ../new-site --pack my-report --profile local.json`。无需 Bulk 模板。已有适配好的包可跳过生成步骤。同一流程复用原配置时可以省略 `--profile`。新站点保存后按提示检查配置。已有站点可连续增装，按[增装与回退](#给已有站点增加一个执行流程)切换。首次登录见[使用手册](GUIDE.md#7--从站点检查到首次登录)。

**脚本需遵循的约定。** 生成器只复制所选文件，生成声明、锁和表单，期间不运行脚本。默认输入是 `plan/samples.tsv`（仅 `sample` 一列，行值为 `s000001` 等执行标识）和 `plan/params.json`（空对象）。默认交付整次运行的 `results/result.txt`。若产物路径不同，例如脚本写 `results/summary.txt`，在 `workflow.yaml` 中把 `glob` 改为 `summary.txt`，再运行 `helixweave pack compile my-report --write`。依赖额外参数、模块或多文件仓库时需自行准备入口和依赖。平台不推测上游内部步骤。

**把普通文件标为主要结果。** 生成脚手架后、首次安装前，在 `my-report/workflow.yaml` 的 `- role: result` 下一行加 `artifact_role: primary_result`，与 `glob` 对齐。运行 `./helixweave pack compile my-report --write --json`，核对新锁和结果词典，再执行安装命令。脚手架里的 Python 和 Snakefile 都可这样用。

所有输出均为公开的 `reader: bytes` 且只增加用途分类时，新包生成词典 `1.11`，无需登记表格校验器。离线验读请使用支持 `1.11` 的程序。保留旧包及原锁。原有 `1.6` 包仍须核对校验器，迁移需另行换版并核准。结构化读表、上游清单映射、交接规则与轨道仍按各自的条件接入。

### 从本地 Git 工作树制备 Nextflow 源码

已有声明的 Pack 作者可以把本地检出的源码导入新副本。先在可信、独占的草稿目录 `../my-pack` 备好词典、表定义等文件。在 `workflow.yaml` 中设置 `upstream.git_root: source`、`upstream.revision`（可信发布记录中的完整提交号）和 `engine.entrypoint: main.nf`。入口相对源码目录。将下方 `../checkout` 换成工作树根，`source` 换成声明的一级目录名。目标目录必须尚不存在且在原检出之外。

```sh
./prepare-git-source ../checkout ../my-pack/source
```

制备时保持原检出不变。需要 Linux、系统 Python 3.9 以上和 `/usr/bin/git`（支持所用对象格式）。支持独立检出、`git clone --no-local` 或 `git gc` 后的 SHA-1 / SHA-256 对象。HEAD 可直接固定或引用本地分支（含最多 4 MiB 的 `packed-refs`）。仅从本地对象制备，不下载缺失对象。裸仓库、链接工作树、子模块、依赖外部对象库或检出过滤器才能还原的内容不适用。

工具保留工作树实际字节和可执行位，调用 `pack compile` 核对提交和整棵树。提交不符、改动、未跟踪文件（包括被忽略的文件）、链接或空目录均会失败。源码上限为 32 层、4096 项、单件 32 MiB、合计 64 MiB，提交对象最多 1 MiB。失败时核对声明和检出，若中断留下副本，请另选新草稿。原检出和已有锁不变。

成功后核对输出的 `commit` 和 `entry_sha256`。新目录中的隐藏 `.git` 只保留复验所需的 HEAD 和提交对象，随源码完整保留。部署后无需 Git。已有同版锁可直接核对，新草稿用 `./helixweave pack compile ../my-pack --write` 生成锁和表单，再按原流程独立准入。已部署的包和旧锁无需迁移。

### 给已有站点增加一个执行流程

**已有可用的执行包。** 下例使用 Standard Nextflow 和 Docker。 用原站点的工作目录打开本机终端。以下示例假设站点 A 的配置在 `../my-site/site.json`，准备增加的已适配执行包在 `../count-b`。把两个路径换成本机实际位置。首装仍用上面的 `init`。

```sh
./helixweave pack install ../count-b --config ../my-site/site.json
```

在含有 `site.json` 的目录中可省略 `--config`，例如 `helixweave pack install ./B`。请用本机指定的 Linux 管理账号在交互终端执行。对照独立可信发布记录核对来源、修订、入口、包 ID、版本和锁，再核对配置变化、参考修订及镜像。在 `[y/N]` 输入 `y` 并回车即确认一次。直接回车或输入 `n` 取消，不下载镜像、不写配置。只想看预览时加 `--json`。

缺镜像时，默认先列出待补项。可离线导入，或在允许联网时给同一命令加 `--online`。这会在确认前查询未固定标签的仓库清单。核对解析结果和平台后确认，只按固定摘要拉取缺项。

| 看到的内容 | 需要做的事 |
| --- | --- |
| 可复用的镜像 | 带映射的包按[镜像准备](#镜像准备)检查缓存，旧包核对固定引用。启动时仍会核验。 |
| 缺环境或镜像 | 追加 `--profile changes.json` 补充配置，单项也可用 `--image 'KEY=仓库地址@sha256:摘要'`。无唯一兼容环境时提供完整的 Nextflow + Docker 配置。普通 Bulk 按需加 `--include-nextflow-config`，具名配置用 `--nextflow-profile NAME`。 |
| 待补参考 | 即使只有一个兼容候选，也须用 `--reference REV` 明确授权。可以先增装和保存草稿，补齐前不能创建运行快照。活动流程换版前须补齐必需参考。 |
| `grant_reference` | 已登记兼容修订后，用原包目录和已包含该流程的配置预览 `./helixweave pack install PACK --config SITE --reference REV --json`。核对原授权为空、版本与锁未变、目标修订正确。去掉 `--json` 交互确认。不能替换已有授权或同时更换目录、程序和环境。 |
| `add_execution` / `promote_execution` | 增装，或把只读登记和执行项一起切换。若包声明 `review_only: true`，须另取执行版。 |
| `switch_execution` | 优先沿用该流程自己的活动环境。换版默认清除具名配置并关闭随包配置，预览会提示差异。确认新版需要上游默认配置时加 `--include-nextflow-config`，需要具名配置时加 `--nextflow-profile NAME`，再核对新旧版本和两份参考范围。旧配置保留在 `RecoveryOnly` 供原任务恢复。不得把新版文件写进旧目录。 |
| `unchanged` | 所选配置已登记同一版本与设置。镜像齐全时免确认。缺镜像时可用 `--online` 确认补回原摘要。两种情况都不写配置。此前保存的增装仍需按计划重启。 |
| `VERSION_CONFLICT` | 检查同版本异锁、同锁异设置或仅供恢复的历史登记。不要覆盖原包或改写历史锁。 |

**保存在哪里。** 请核对预览中的配置路径 `site` 和新环境文件 `profile_target`（若有）。需要回退时，先在站点卷、输入目录和 Pack 之外备份当前配置，保留全部已登记的包和环境文件。

- 新版 `init` 生成的 `site.json` 标有 `"ManagedSite": true`。增装或换版将新环境单独写入同级的 `profile-<锁摘要>.json`，再原子更新固定配置。补选参考沿用原环境。后续安装仍指定同一文件。
- 旧版或手工配置默认另存到同级 `site-<锁摘要前缀>/site.json`。要沿用固定入口，在本次安装命令加 `--manage-site`，核实写入路径并确认一次。只想纳入现有配置，可指定已登记的原包，核对动作 `manage_site`。单独纳入不改变运行设置。
- `--out ../site-with-b` 只导出到新目录，保留当前入口，导出副本不自动纳入管理。不要和 `--manage-site` 同用。沿用另存方式时，下一次增装和重启都要指向包含最新登记的副本。

**何时生效。** 例如在原流程 A 上增装 B 和 C，分别确认一次。使用受管理的入口时，B 和 C 会一起保存到原路径。运行中的服务仍只加载 A。排空任务并停止原服务后，在原工作目录执行一次原启动命令，例如 `./start-site ../my-site/site.json`。不用再次建号。

连接该站点后执行 `./helixweave pack list --json`，检查三个流程的 `workflow_id`。再查 `reference_ready`、`ready`、`readiness_reasons` 和实际预检。补选参考时版本号不变，用 `./helixweave ref list PACK_ID` 核对实际可用修订。未连接时只能确认磁盘保存结果。

**发生冲突或中断。** `PREVIEW_CHANGED` 表示原预览失效，请重新运行安装命令核对差异。不要在提交期间手工编辑配置。若写入中断，先核对固定配置及其引用的文件。遇到 `PROFILE_EXISTS` 时，保留在用环境，只移出确认未引用的残留文件，再重新预览。启动失败时按报错核对流程、锁和环境。回退前确认旧配置仍包含所有任务需要的执行登记和恢复资料。切换配置不会回滚数据库或结果。

**启动提示“无法建立只读计划挂载”。** 通用 `doctor` 不检查这项能力。启动站点时，本地 custom、具名文件模式的本地 Snakemake 和 Nextflow 共用一次检查。请管理员核对临时目录、非特权用户命名空间、挂载命名空间和 `mount_setattr` 支持，修复后重启再看就绪状态。其他无需这种挂载的流程可单独检查。

**可选的两步流程。** 非交互终端或非指定账号默认只预览。显式指定 `--local-admin` 可沿用原流程，由指定账号执行完整的 `next` 命令并在终端输入 `approve 包ID@版本`。已有独立留存的核准原锁时可改用 `--approval LOCK` 预览，再执行 `next`。不能用包内的锁，不能混用两种方式。

**只读协助。** 命令末尾加 `--json` 可供本机工具读取动作、缺项和 `next`。只把必要的差异交给获准的助手，预览包含本站路径和环境信息。`pack install --json` 禁止写入，Web 和 Agent 不能替管理员确认。检查到 `written=true` 也只表示保存成功。就绪情况看实际加载与预检。

**仅有上游目录。** 运行 `./helixweave pack scaffold ../source --out ../author-draft`，在源码目录之外新建草稿。按顺序识别 `nextflow_schema.json`、`params.schema.json`、`params.json` 等参数声明，原样保留字段与默认值。未识别时手动填写模板。作者须确认入口、输入、可编辑参数、必要参考、主结果和归属。可以先交付主结果，保留词典与空指标集合。已有必需 QC 仍须兑现。补齐后先按提示编译预览，再验证并准备执行包。草稿不能直接启动。

**样本表提示。** 在上面的 `pack scaffold` 命令末尾加 `--json`。当可见的 `input.schema` 明确指向本地表定义时，查看 `samplesheet_hint.source`（相对源码根目录）、`columns`（按名称排序）和 `path_columns`（明确标为文件路径的列）。提示不写入草稿。请准备好源表定义和引用，按实际表头核对列序和映射。遇到隐藏或有歧义的列，或没有返回 `samplesheet_hint`，依照上游说明手动填写。

**其他驱动或已有手工执行条目。** 以下保留原来的高级用法。

准备好 `../second.json`。文件内容是一个 `ExecutionPacks` 条目，填该流程自己的 `PackDir`、`PackLockSHA256` 和 `SiteProfile`，路径用绝对路径。按需提供 `Hooks`、`PlanFiles`、`EngineParams`、`Outputs`。若需要参考，用 `ReferenceRevisions` 明列本站已登记且获准的修订。省略时不挂载。不要传入另一份站点配置。

从管理员独立核准记录取得 Pack 版本 `approved_version` 与锁摘要 `approved_lock`。不要从制备摘要自动取值。先预览

```sh
./helixweave pack add-execution ../second.json --config ../my-site/site.json \
  --version "$approved_version" --lock-sha256 "$approved_lock" --json
```

核对 `action=add_execution`、流程 ID、版本、锁和 `reference_revisions`。若原默认项未列出参考，`default_reference_revisions` 会列明它原来可见的修订。此时 `written=false`。确认后在原命令末尾加 `--out ../my-site/next.json`，只新建草稿。目标须在所有 Pack、站点卷和输入根之外。核对差异和原配置未变后，停服，用 `./start-site ../my-site/next.json` 重启已有站点，沿用原账号。启动和预检仍会核验环境。

离线预览会核对镜像映射和摘要格式。请在启动前按提示补齐本站的 `Profile`、`Endpoint`、`Version`、`Runtime` 和程序绝对路径 `Program`。Nextflow 按 Pack 声明的镜像键填写 `TaskImages`。其他引擎使用单个容器时，Docker 的 `Image` 须含固定摘要，Apptainer 需要本地 SIF 绝对路径 `Image` 及对应的 `ImageSHA`。

相同条目返回 `unchanged`，不写文件。活动版本冲突、锁未获准或参考不匹配时先修正。仅浏览用 `pack import`。使用此高级命令时，同 ID 的只读登记须另行审核移除，历史锁保留 `RecoveryOnly`。

### 为已有流程换版

优先用上节的 `pack install` 预览兼容执行包的换版。若已有手工执行条目，用 `switch-execution`。在单独目录准备新版和对应的运行配置，保留旧版目录及配置。按上节的条目格式写好 `../next-count.json`，只填新版自己的设置。新版省略 `ReferenceRevisions` 或写成 `null` 时不授权任何参考，即使它是默认流程。

以下以 `sample-count` 为例。把 `--workflow` 后的值换成目标 ID，从独立核准记录取得新版的 `approved_version` 和 `approved_lock`。先预览。

```sh
./helixweave pack switch-execution ../next-count.json --workflow sample-count \
  --config ../my-site/site.json --version "$approved_version" --lock-sha256 "$approved_lock" --json
```

核对 `action=switch_execution`、`apply=restart`、`written=false`。新版的 `version`、`lock_sha256` 和 `reference_revisions` 在顶层，旧版的在 `previous`。确认后加 `--out ../my-site/site-next.json` 另存草稿。旧版按原有参考范围保留为 `RecoveryOnly`。原配置和运行中的服务保持不变。

审核草稿后，停服并用 `./start-site ../my-site/site-next.json` 启动，沿用原账号。核对工作台显示的新版本及其他流程。新任务选用新版，旧任务仍按原锁定位。换版不会给工作流增加断点恢复能力。

## 首次准备 Bulk 站点

**先看制备结果。** 本版默认 `prepare-pack` 生成普通 Bulk 执行包 `1.0.0-alpha.4.execution.4.images.1`（`ready=false`、无 `review_only`），可直接用 `helixweave init --pack` 预览并复用已有 `rnaseq-reference-v1` 参考与输入目录；若只需对照历史生产核对稿 `.production.3`（`review_only: true`、`production-images.json`），显式加 `--production-review`，该核对稿仍只能只读导入、禁止建号或启动。制备报告中的候选锁仅供比对，不能代替站点授权。请保留已有站点及其获准的执行包。

官方 `test` 另用 `./start-site --prepare ../test-site --bulk-test` 生成输入草稿。已有可信离线 Git 仓库时，用 `./start-site --prepare ../test-source --bulk-test --test-source ../rnaseq` 在另一新目录核对源码。查看新目录的 `test-checks.json`、[测试输入与源码说明](../../packs/bulk-rnaseq/site/test/TEST.md) 和[任务候选说明](../../packs/bulk-rnaseq/site/test/TASKS.md)。两种副本均预填 `NextflowProfile=test`，尚未通过站点预检。禁止套用生产锁、建号或启动。

准备生产配置时，在安装包外选择一个尚不存在的新目录。父目录须已存在，路径含空格时请加引号，避开逗号、冒号及 `demo-state/`。草稿包含 `site.json`、`bulk-nextflow.json` 和私有的控制、工作、结果目录。重复执行不会覆盖已有目录或配置。生成草稿不会下载资源、签发锁、创建账号或启动服务。

**用 `helixweave init` 生成配置草稿。** 在解压目录运行，也可从其他工作目录调用本包内的 `helixweave`。相对路径从当前工作目录算起。请保留同版的 `start-site` 和 `packs/`。

```sh
./helixweave init '../my site'
```

如果已明确容器后端、输入目录或参考根，可以直接用下面这条命令完成首次配置。两条命令任选一条。输入目录和参考根须已存在，请使用实际目录并在其外创建站点。

```sh
./helixweave init '../my site' \
  --runtime docker \
  --input-dir '../reads' \
  --reference-dir '../references'
```

- `--runtime` 接受 `docker` 或 `apptainer`，显式指定始终优先。省略时合看 `PATH` 和服务默认路径。只有一种后端且程序路径符合服务规则时预填。两种都存在时保留 `<docker-or-apptainer>` 供选择。`PATH` 中的相对路径只用于发现程序，不会写入服务配置。缺依赖仍能生成草稿。
- `--json` 输出同一份报告。`detected` 列出 `PATH` 中可见的程序，`service_executable` 单列按草稿检查程序文件的结果。Docker 使用固定程序路径。选择 Apptainer 时，如服务默认路径未找到程序，请核对预填的 `ApptainerPath` 来自可信安装，所在目录不能由组或其他用户写入，工作卷须允许执行。
- **草稿生成后仍为 `ready=false`。** 初始化不连接 Docker 服务、不扫描输入或推断参考修订，普通 `nextflow` 不会填入离线启动器 `Program`。按报告中的 `doctor` 命令检查已填卷和进程隔离。按下表补齐 `missing` 列出的字段，核对 `pending` 中的待确认项，再按[预览配置与首次登录](#预览配置与首次登录)核对启动条件。
- **写入中断时保留原目录。** 若提示某份 JSON 未写完，请先检查磁盘空间和写入权限，排除问题后另选新目录重试。原路径重试不会覆盖已有文件。使用已有配置前，请核对两份文件是否完整。

**用两份 JSON 预填。** 已有本站的 Pack 摘要和参考声明时，为输出选择新文件，在[制备副本](#从已有安装准备-bulk-副本)的 `prepare-pack` 命令末尾加 `> ../pack.json`，在[生成参考声明](#用本地文件生成参考声明)的 `pack reference … --json` 命令末尾加 `> ../reference.json`。两条命令都成功后运行

```sh
./helixweave init ../my-site --bulk ../pack.json ../reference.json
```

核对 `site.json` 中的 `PackDir`、完整 `Reference`、候选 `ReferenceRevisions` 和 `bulk-nextflow.json` 中的 `Entry`。将 `Volumes.reference_root` 指向生成清单时的参考根。按表补齐输入权限和环境，核对版本及 `TableValidator.SHA256`。走[首装确认](#用本站已确认的设置准备独立测试站点)时由程序写出 `PackLockSHA256`。手工填写执行配置须使用本站对该版本的核准记录。`candidate_lock_sha256` 仅供比对。

仍可使用 `./start-site --prepare ../my-site` 生成空白模板，或加上同样的 `--bulk` 参数。该入口不探测后端。

**已有获准的运行配置时**，先核对其中的 `Entry` 与该 Pack 的入口一致。在 `site.json` 里把 `SiteProfile` 改成该文件的绝对路径，即可跳过编辑 `bulk-nextflow.json`。其余字段按下表补齐。主机目录和程序用规范绝对路径，不要填符号链接或 shell 变量。计划文件和清单内的相对路径保持原样。

| 位置 | 要提供的内容 |
| --- | --- |
| `site.json` → `PackDir`、`PackLockSHA256` | 已获准的执行 Pack 目录和站点确认的 `pack.lock.json` 的 SHA-256。Bulk 需要含 nf-core/rnaseq 3.26.0 完整检出的站点副本。随包的只读目录缺少执行入口，合成回执和示例锁不能用作执行许可。 |
| `ScanRoots.intake`、`Volumes.reference_root` | 已授权的本批输入目录和已有参考根。控制、工作、结果、参考四个根不能互相嵌套。扫描目录须避开三个私有卷。使用本地 ext4、XFS 或 Btrfs。每次 Bulk 运行给所选输入和参考另留一份暂存空间。 |
| `Reference`、`ReferenceRevisions` | 核对或填写完整的参考声明和获准的 `version` 数组。如只有文件，管理员可用下文的 `pack reference` 生成声明。 |
| `bulk-nextflow.json` | 核对或填写该 Pack 的入口绝对路径 `Entry`。填写离线启动器 `Program`、端点 ID `Endpoint` 和环境摘要 `Profile`。使用站点批准的隔离配置 `Config`、`docker` 或 `apptainer` 运行时、完整的 `TaskImages` 和本地镜像。每项用实际进程名取代 `<process>`。 |

**Nextflow 使用 Apptainer 时**，`TaskImages` 中每个 `Image` 必须是规范绝对路径。目录名和文件名只能用英文字母、数字、下划线、点和短横线，以小写 `.sif` 结尾。空格也会导致镜像锁校验失败。

模板沿用 `packs/bulk-rnaseq/site/` 的执行设置和 Nextflow 25.10.2 示例。使用其中的 `nextflow-offline` 时，站点需在启动器旁提供 `jdk/bin/java`、`nextflow-25.10.2-one.jar` 和解压的 `plugins/nf-schema-2.5.1/`。模板开启 `IncludeNextflowConfig`，须有已审核的 Git 检出和与入口同目录的 `nextflow.config`。核对 `TableValidator.SHA256` 与本次获准的 `helixweave` 程序一致。换程序需重新核准，保留旧环境用于恢复。

### 从已有安装准备 Bulk 副本

在安装包根目录，用系统 Python 3 和 Git 从可信的本地 nf-core/rnaseq 仓库制备普通 Bulk 执行包。把第一个参数换成仓库路径（工作树根或裸仓库根）。第二个参数应是安装包和原仓库之外的新目录，父目录须已存在并由本站控制。

```sh
./packs/bulk-rnaseq/site/prepare-pack ../rnaseq ../bulk-pack > ../bulk-summary.json
```

工具只取随包声明指定的提交，忽略当前工作区改动。默认生成普通 Bulk 执行包 `1.0.0-alpha.4.execution.4.images.1`（按 S2i 声明 55 个进程键、24 个镜像坐标与 15 个交付进程、逐样本 19 条与整批 6 条规则，含 TIN 原表和五张矩阵，单样本 TIN 指标为 `rseqc.tin.median_score`，保持 `ready=false`）。已有经核对的逐坐标镜像表或旧站点配置与坐标映射时，可在制备时加 `--coordinates` / `--reuse-profile` 与 `--candidate-profile ../bulk-images.json` 按坐标生成待核对的候选 `--profile`（仅补缺失坐标，冲突或短名猜配拒绝，不自动核准）。用 `./packs/bulk-rnaseq/site/prepare-pack --help` 查看所需提交、`--check-images` 只读核对用法、`--production-review`（保留历史 `.production.3` 只读核对稿）和 `--test-execution`。核对只检查映射，不查镜像实物。制备完成后按[首站步骤](#用本站已确认的设置准备独立测试站点)加 `--include-nextflow-config`（或使用生成的 `--profile`）预览并由指定管理员确认。

### 用本地文件生成参考声明

下例只读取随包的合成文件并输出 JSON，可直接试用。不会修改站点。

```sh
./helixweave pack reference packs/bulk-rnaseq \
  --reference-root packs/bulk-rnaseq/fixtures \
  --name fixture --version ref2 --assembly synthetic \
  --file fasta=synthetic.fa --file gtf=synthetic.gtf \
  --metadata annotation_style=gencode --json
```

建站时换成已核准的 Pack 和参考根，按实际来源填写名称、修订、组装版本和注释类型（`gencode` 或 `ensembl`）。`--file` 使用参考根内的相对路径。仅当退出码为 0 时核对完整输出，包括成员、大小、摘要及 `closure_sha256`。`--bulk` 可预填一份清单。手动填写时将完整对象放入 `site.json` 的 `Reference`，多份时改用 `References` 数组，并在对应 Pack 的 `ReferenceRevisions` 登记获准的版本。令 `Volumes.reference_root` 指向同一根目录。不要把示例文件或示例版本登记到真实站点。

该命令每个槽位接收一个普通文件。前缀或目录绑定继续使用含 `slots` 和全部成员的复合清单。

### 预览配置与首次登录

按下方“无法继续时”的 `pack import` 命令核对副本、锁和指定参考。检查通过后再用站点批准的配置建号。

单独建站时可用站点提供的执行条目替换顶层的 Bulk 设置。共站时按[增加执行流程](#给已有站点增加一个执行流程)生成新草稿。同一流程只允许一个活动版本。

**仅空站点首次启动**，将 `alice` 换成首位管理员的用户名，按提示输入密码。默认项和每个 `ExecutionPacks` 条目（包括仅用于恢复的版本）都要填写各自获准的 `PackLockSHA256`。缺失、留空、为 `null` 或保留占位符时，入口会在建号前指出对应字段。服务在写入首个账号前核验全部执行项的锁和绑定，普通启动执行相同检查。若已完成账号初始化，包括在旧版看到建号成功后服务启动报错，请保留控制目录，核对配置后去掉 `--bootstrap` 重试。

建号和普通启动都需要在每个执行目录找到 `pack.lock.json`。请按提示检查对应的 `PackDir`。遇到 `review_only` 时，该副本只供核对，可用 `pack import` 只读登记。请换用本站已授权的执行版本，核对相应的 `SiteProfile`、`PlanFiles`、镜像及参考授权。旧核对副本即使没有该字段也请保留原用途。名称、版本后缀、核对报告和候选锁均不能证明站点核准。

```sh
./start-site --bootstrap alice ../my-site/site.json
```

## 其他本地站点工具

- **Hi-TrAC**　按 [本机站点指南](../../packs/hitrac-preprocess/site/SITE.md) 使用 `python3 -B packs/hitrac-preprocess/site/prepare.py` 配合 alpha.5 换版套件的修正入口另建站点，或加 `--site-roots` 为既有站点制备执行条目。仅新建空站核准配置后首次用 `./start-site --bootstrap alice ../my-hitrac/site.json`。在 **Prepare run** 后由管理员用 `python3 -B ../my-hitrac/preview.py "$run_id"` 核对本次封存计划。仅在核准的环境手动启动。核对 `usage_warning` 中的 **Not for quantitative use**。仅供检查执行、归属、下载和展示。请勿用 BEDPE、计数或衍生指标做定量和下游分析，转交时附上此限制。新锁须独立核准，不支持同次续跑。
- **ENCODE**　按[站点接入](../../packs/encode-chipseq/site/SITE.md)另备 `1.0.0-alpha.5` 执行副本、审核新锁和 Snakemake 配置。演示锁不能替用。旧 `alpha.3` 只交付细胞器表与计数，换版保留旧副本和历史。检查 Picard、Java、bedtools、MACS3 和 bamCoverage 等依赖。使用 IDR 时还需独立的 IDR 运行环境。此入口没有同次续跑。

本版 Snakemake 文件型任务在明确启动后按封存计划为本次尝试建立只读副本。预检不复制文件。工作缓存需另留所选输入和参考成员的空间。隔离站点已用本机 Snakemake 8.30.0 核对无对照人源小样及逐样本下载，容器未验。请勿手动补件或挂载整个输入根。Hi-TrAC 和 ENCODE 均未通过正式结果发布验收。

## 从 Bulk 输入到下载

**重开草稿。** 表单会展示部分上游默认值。请在 **Workflow settings → YAML** 核对实际保存的参数。未填写或已清除的选项仍为缺省，主动填写的默认值会保留。

1. 打开 **Scan files & confirm pairs**，选受控输入目录，点 **Scan & Propose Pairs**。逐项核对配对后点 **Apply Confirmed Pairs**。保留系统填写的文件标识。
2. 补齐样本表里的文库、lane 和链特异性等字段。点选 `reference_id` 单元格，用 **Choose reference** 选择站点登记的参考修订，在 **Workflow settings** 核对参数。等到 **Draft saved**。
3. 在 **Review** 核对修改摘要，点 **Prepare run**。检查通过后会保存输入快照、创建运行记录并检查站点。遇到错误可用 **Focus** 定位，修正保存后重新准备。若有待确认的警告，选 **Edit inputs** 修改或 **Continue preparation** 继续。
4. 看到 **Ready to start** 时仍未提交计算。核对所选工作流、参数和参考，确认使用该站点资源后才点 **Start run**。
5. 在运行页看状态。预检未完成且记录仍可用时点 **Check readiness**。如果记录已失败且计算从未启动，回草稿重新准备。中断后只在界面允许时用 **Resume same Run**，沿用原站点、版本和缓存。不可恢复时查看 **Resume unavailable** 的原因。
6. 成功后打开 **Results**，确认选中的结果代，查看 **Quality checks**，再下载所需文件。工作流报告与已经核对的测量项分开显示。核对归属和交接状态，保留这一代的清单摘要。

**中断后核对。** 先查原尝试是否排空，保留原锁、环境、工作目录和缓存。旧版 `64f47f1e` 遇到 Nextflow 的 `ABORTED` 行退出列为 `-` 且缺失 `.exitcode` 时可能报 `TRACE_UNAVAILABLE`。本候选仅在引擎失败且已排空的 Docker 记录能按工作目录和镜像唯一确认非零退出码时使用该值。已有退出文件必须一致。不要手动补文件或改写记录。只有服务端确认可恢复时，才从原运行续跑。

**新交付。** `.execution.4.images.1` 需核对 `TableValidator` 及新锁。按[矩阵使用说明](GUIDE.md#salmon-矩阵)查看独立交接项。原站继续使用其已核准的版本，旧记录不回填。

**隔离实测。** 普通 Bulk 的 `.execution.2.images.1` 在 Docker 上中断后复用 9 项，另完成 34 项。与冷跑相比，16 份下载中 11 份字节相同，两份 FastQC ZIP 解压后相同，STAR 汇总仅时间和速度不同。BAM 与索引字节有别，22,140 条比对记录计入重复次数后相同，顺序不同。引擎内部 Salmon 表有 174/4,599 行估计值不同，最大绝对差 1.561，该表未交付。逐表核对已确认两个运行各自 8 张原表的样本列。两份交付均未封存这些矩阵，保留原交接状态。只验同机离线副本，未确认科学等价或其他配置。

每个保留缓存的 Bulk 运行需为选中的输入和去重后的参考留一份空间。同一运行恢复复用副本，另开运行需再留一份。另计日志、任务暂存和输出。

### 核对取消对象

点 **Cancel** 后核对修订号和活动尝试，只有点 **Confirm cancellation** 才请求取消。若弹窗提示运行已变化，选择 **Review run** 重新查看状态。修订冲突时请重新核对，`PUBLISH_IN_PROGRESS` 表示已开始发布。遇到断线或无法确认的回执，先查最新状态。只有服务端显示 `cancelled` 才表示取消完成。

### 通过 MCP 续读任务

在只读模式调用 `get_run_evidence`，首次传 `run_id`。后续保持同一 `run_id`，用首屏 `getRunTaskEvidence.attempt_id` 固定尝试，把上一页 `getRunTaskEvidence.next_cursor` 原样传给 `cursor`。例如，首屏返回尝试 `first` 和游标 `"100"` 时，下一次传 `{"run_id":"r","attempt_id":"first","cursor":"100"}`。不要使用运行详情里的游标。任务游标为 `null` 时停止翻页，仍需检查任务证据的 `complete` 和 `issues`。

### 从质控指标找文件

进入 **Results**，选定 **Generation**，展开 **Quality checks**。在指标行选择要查看的内容。

- **Sample files** 只列出明确归给这个样本的文件。例如，样本 S1 不会带出样本 S10、实验 S1 或整次运行共用的汇总表。
- **Metric source** 定位这项指标记录的来源文件。它可以是一张包含多个样本的共享表。已有样本报告会直接显示，可用的轨道可点 **Open pinned track** 查看。没有预览时可下载可用的原件。

**Source not recorded** 表示指标没有记录来源，仍可按已知样本找文件。**Source unavailable** 表示当前无法确认或访问记录的来源。文件列表还有下一页时，定位会继续加载。加载失败可点 **Retry file list**。

用 **Back to QC** 返回原指标行，用 **Clear QC filter** 恢复先前的搜索和筛选。定位和清除筛选都会保留下载勾选。**Download selected ZIP** 包含已勾选但当前隐藏的文件，下载前可展开 **Review selected ZIP contents** 核对。**Download all BigWig** 覆盖所选批次的全部 BigWig。切换批次会清空勾选。

## 无法继续时

- **打包时重连**　留在 **Results**，等账号和文件核对完成。读取中断后，点 **Retry same ZIP** 重新打包仍完整可读的原清单。若显示 **Finalizing ZIP…**，请等写盘结果。保存成功后无需重试。详见[历史任务与下载重试](README.md#历史任务与下载重试)。
- 只想核对输入或仅有草稿权限时，在 **Review** 展开 **Check without saving a copy**，点 **Check only**。预览不保存快照，也不创建运行。
- 仅缺创建回执时，保持草稿不变，在原页点 **Retry preparation**。如果随后导入提案明确被拒绝（422）且没有手改，仍可按原快照和创建键重试，无需再保存旧稿。
- 若同页导入提案或确认配对后也没收到明确回执，先点 **Check Runs first**，再回原页点 **Check draft revision**。没有手改且修订和版本都未变，才会恢复 **Retry preparation**。遇到新修订或 409 时，先用 **Export local copy** 保留编辑，再点 **Load server draft**。采纳成功后旧请求失效。
- 刷新或离开后，先用 **Check Runs** 查找已有记录。找到目标运行时直接打开。确认需要另开一条时，再从 **Resume Draft** 进入 **Review** 点 **Prepare run**。
- 终端列出字段名时，按上表补齐相应文件中的占位符后重试。端口被占用时，同步更新 `Listen` 与 `Origin`，例如 `127.0.0.1:8070` 和 `http://127.0.0.1:8070`。
- 提示同一字段有多种拼写时，在 `site.json` 的顶层或提示的 `ExecutionPacks[i]` 中核对重复项。确认获准的值，按模板拼写只保留一项。`ScanRoots` 内的目录名称按原名区分。
- 缺少 Pack 文件或参考有误时，可用下列命令预览。把四项参数换成站点实际值，查看 `missing`、`hint` 和 `checked_reference`。预览不会改写配置或授予执行权限。

  ```sh
  ./helixweave pack import '<PackDir>' --config ../my-site/site.json \
    --lock-sha256 '<PackLockSHA256>' --check-reference '<version>' --json
  ```

- **Needs setup** 时打开 **Inspect Readiness** 核对运行时、参考和进程隔离。**Read only** 只提供浏览。缺少获准的执行包或环境时，请向站点管理员索取，保留原锁和只读设置。
