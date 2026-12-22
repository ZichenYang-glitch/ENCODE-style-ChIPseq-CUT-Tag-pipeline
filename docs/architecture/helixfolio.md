# HelixFolio 0.1 设计与验收

## 范围和执行顺序

1. HelixWeave 提供[可选样本说明](sample-source.md#样本显示名与可选说明)。无说明、无插件的站点沿用现有路径。
2. 独立命令行插件 HelixFolio 通过文件交接。Archive 负责完整副本，Catalog 负责检索和批量导出。无后台服务，无共享数据库。首版放在 `plugins/helixfolio` 便于同版测试，可单独分发。只需 Python 标准库和现有的离线核验命令。
3. 在隔离目录联测从草稿、运行交接到新盘重建、筛选和导出的完整过程。演示输入均为合成数据。此功能不改变已有流程的科学验收结论。

## Archive

`helixfolio --root DIR archive GENERATION [--handoff FILE]` 从已完成、静止且有权限读取的结果副本复制完整代到独立目录，保留所有路径和原字节。先在目标盘暂存并通过 `helixweave bundle inspect ... --json` 核对，再原子发布到 `runs/<run_id>/<generation_id>/`。同编号同版本同内容可重试，内容冲突拒绝覆盖。不同版本并存。拒绝不完整结果、链接、特殊文件和源目标嵌套。永不搬走原文件。

交接文件可选。提供时核对运行、尝试、代、manifest 摘要及原样本编号，说明单独保存，绝不写入科学代。没有说明仍可索引流程和样本编号。标注是用户声明，非科学证据，按实验室受控数据保管。不要保存患者标识或凭据。

## Catalog

`search` 支持按编号、显示名、批次、细胞类型、实验类型、条件和流程组合检索。`export` 使用相同条件，按完整代去重复制到新目录，明确一代可能含其他样本。先看匹配清单，禁止改写已有目标。导出前再核验。`reindex` 从完整归档重建独立 SQLite 索引，失败不替换上次有效目录。冷盘文件与交接说明是恢复依据。只读查询无需 HelixWeave 站点。

采用现有 Bundle 校验器、Python 的 argparse、sqlite3、文件复制及临时目录、前端已有的 Papa Parse 与虚拟表格。首版提供本地完整结果归档和批量复制。外部任意文件、原始输入归档、远程下载与常驻 Web 目录后续独立规划。

验收覆盖旧代无说明、同样本多条记录、零前缀编号、同名异号、重复归档、不同代、错配交接、损坏拒收、查询交集、批量导出、移盘重建与不改原件。

## 在源码树复验

准备包含工作台的同版 `helixweave` 可执行文件，放入 PATH。前端依赖及 Chromium 沿用项目测试环境。下列测试只使用合成记录和临时站点。独立插件通过环境变量显式加入联测，核心测试不要求安装插件。

```bash
python3 -B -m unittest discover -s plugins/helixfolio
cd frontend
export HELIXWEAVE_BINARY="$(command -v helixweave)"
export HELIXFOLIO_BINARY="$PWD/../plugins/helixfolio/helixfolio"
unset HELIXWEAVE_TEST_DOCKER_IMAGE
npm exec -- playwright test --config playwright.go.config.ts helixfolio.spec.ts
```

同名的两条记录逆序粘贴。工作台保存后重新打开，完成示例运行。所有者按指定版本交接，重复归档不增加副本。按细胞类型和实验类型同时筛选，验证只命中一行、复制完整版本，移走导出目录中的索引后可以重建并按两个原始编号找回。
