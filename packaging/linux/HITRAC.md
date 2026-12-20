# Hi-TrAC 配对更正套件 · 1.0.0-alpha.5

仅供 Linux 实验室管理员。使用与本套件 `SOURCES` 首行同一提交的 HelixWeave。原 `c222dc9f` 宿主继续用原配套件。两批均为 alpha.5，但旧宿主不能读取新版回放声明。另需核准的离线环境、输入和参考。入口来自 cLoops2 0.0.5 加 IRENE-529，详见套件内 `SOURCES` 和 `cLoops2/LICENSE`。只取指定脚本，不能从 PATH 调用旧安装。宿主的 `start-demo` 仍只加载宿主自带版本。

1. 从可信发布记录独立核对压缩包 SHA-256，在新目录解压，进入套件根目录。设 `host` 为同版候选安装目录的绝对路径，执行下列只读检查。
2. 按 `packs/hitrac-preprocess/site/SITE.md` 准备。使用 **套件内** 的制备脚本及 `entry`，从独立批准记录取得 `pack_sha` 和 `runtime_sha`。既有站点务必加 `--site-roots`，只交 `execution.json` 给 `pack add-execution`，勿启动本地绑定文件。单独建站才使用独立卷。
3. 预览核对入口、锁、运行环境及参考。只读 Pack 不可直接执行。Pack README 中跨目录的开发文档见同版源码。

```sh
sha256sum -c SHA256SUMS &&
"$host/helixweave" version --json &&
head -n 1 SOURCES &&
"$host/helixweave" pack conformance packs/hitrac-preprocess --json
entry="$PWD/cLoops2/scripts/tracPre2.py"
helixweave="$host/helixweave"
sha256sum "$entry" packs/hitrac-preprocess/pack.lock.json "$helixweave"
```

**已复验三组切片和两个公开文库前缀，未验整库。** 新旧 BEDPE、计数和衍生指标均不得用于定量或下游，转交附限制。原版可能重复计入 R2，保留原件、旧锁和证据仅供追溯或对照。授权后从原始输入新建运行，单列新旧对应，不混用、不覆盖、不自动重跑。
