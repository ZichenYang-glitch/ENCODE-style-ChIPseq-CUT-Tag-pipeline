# HelixFolio 0.1

HelixFolio 将已完成的 HelixWeave 结果代复制到独立磁盘。每个版本保留完整文件树和原字节。可以按样本编号、细胞类型、实验类型等筛选，再把命中的完整代批量复制到新目录。

**导出范围是整代。** 即使只命中一行，导出物也包含这一代的其他样本、结果和全部归档说明。请先查看匹配清单和样本总行数，确认接收方有权读取全部内容。

## 试用合成样例

在 Linux 上使用 Python 3.10 及以上版本，需含标准库 `sqlite3`。可直接分发本目录中的可执行文件 `helixfolio`。归档、重建和导出需要将支持 `bundle inspect` 的 HelixWeave Go 版命令放在 `PATH` 中。查询仅需 Python 和归档目录。四个操作均无需启动站点。

在工作台导入随包 `example.tsv` 后，可将 [sample-details.tsv](sample-details.tsv) 的内容粘贴至 **Inputs → Sample details → Paste TSV**。两张表均按 A、B 关联。

在仓库根目录运行以下命令。示例使用随仓库提供的合成结果，先查看样本 A，再导出包含 A、B 的整代。

```bash
export PATH="$PWD/plugins/helixfolio:$PATH"
demo=$(mktemp -d)
helixfolio --root "$demo/cold" archive cmd/helixweave/testdata/g1
helixfolio --root "$demo/cold" search --sample-id A
helixfolio --root "$demo/cold" export "$demo/copy" --sample-id A
helixfolio --root "$demo/copy" reindex
helixfolio --root "$demo/copy" search --json
```

命令输出 JSON，`--json` 压缩为一行。失败返回非零状态，说明写入标准错误。

## 带样本说明归档

为 `--root` 选择实验室独占、权限受控的本地目录，支持目录锁与同盘原子重命名。源目录应为有权读取、静止且完整的单个结果代副本，包含 `manifest.json`、`bundle.json` 和所有清单成员。不要将原始输入、运行工作目录、在线服务的受控目录或整个归档当作单代输入。源和目标不得互相嵌套，路径及成员不得含符号链接、硬链接或特殊文件。操作期间不要在插件外并发改写这些目录。

已配置站点的运行所有者可显式取得[样本说明](../../docs/architecture/sample-source.md#样本显示名与可选说明)。先设定运行编号 `RUN_ID`、结果代编号 `GENERATION_ID`、该代副本路径 `GENERATION`、新交接文件路径 `HANDOFF` 和归档路径 `ARCHIVE`。将交接文件放在结果代和归档目录之外。

```bash
umask 077
helixweave bundle handoff "$RUN_ID" --generation "$GENERATION_ID" \
  --with-sample-annotations --json > "$HANDOFF" &&
helixfolio --root "$ARCHIVE" archive "$GENERATION" --handoff "$HANDOFF"
```

只归档结果时可以省去 `--handoff`。此时按副本自身的 manifest 核验，仍可按流程和样本编号检索。提供交接文件时还核对运行、尝试、代、manifest 摘要及输入顺序中的每个样本编号。重复样本编号按原输入位置分别保留。说明来自用户声明，无法通过科学清单证明其真实性。不要填入患者身份或凭据。

同一运行的不同代可以共存。同一代由相同内容和说明重试时返回 `unchanged`。内容或说明不同则拒绝覆盖。插件只复制，不删除源文件，也不自动补写既有归档的说明。

## 先查询，再导出

设定尚不存在的导出目录 `DEST`，使用相同筛选条件核对并导出。

```bash
helixfolio --root "$ARCHIVE" search --cell-type "T cell" --experiment-type RNA-seq
helixfolio --root "$ARCHIVE" export "$DEST" --cell-type "T cell" --experiment-type RNA-seq
```

- 条件在同一行上取交集。按文本精确匹配，区分大小写，保留前导零。无条件时匹配全部。还支持 `--sample-id`、`--row-id`、`--display-name`、`--source-id`、`--batch-id`、`--condition`、`--workflow`（Pack ID）、`--workflow-version`、`--run-id`、`--attempt-id` 和 `--generation-id`。
- `matches` 列出命中行，`sample_index` 从 1 开始。没有样本行的历史版本仍可按运行检索，`sample_id` 和 `sample_index` 均为空。`generations` 是去重后的代数，`samples_in_generations` 包含这些代的全部样本行。同一代命中多次只复制一次。无命中、已有目标或任一代核验失败时不发布导出目录。
- 查询依据索引，并核对命中行与归档记录。查询不检查未命中行和全部结果字节。导出在目标盘暂存并重新核验每一代，通过后整体发布。新目录可独立查询。

## 移盘和恢复

完整保留以下两处内容，按实验室数据权限保管整个目录、交接文件和查询输出。

- `runs/<run_id>/<generation_id>/` 保存科学结果代。
- `receipts/<run_id>/<generation_id>.json` 保存对应的身份、摘要、流程、样本编号及说明。记录摘要可发现意外损坏。需要独立核对来源时，另外妥善保管原交接文件。

`catalog.sqlite` 是可重建的本地索引。移盘前在原盘运行一次无条件 `search`，在盘外保存结果，记录总版本数和样本行数。移盘后运行 `helixfolio --root "$ARCHIVE" reindex`。它重新核验每一代和记录，成功后原子替换索引。结果与记录不成对或核验失败时保留原索引。如果某一代的结果和对应记录同时丢失，仅靠新盘无法发现这一代曾经存在，请将重建后的无条件查询清单与移盘前的清单比对。若索引文件头损坏到无法识别归属，先将该文件另行保管，再重建。归档中断时可用相同输入和交接文件重试。若有缺失或损坏的归档成员，应先从可信备份恢复。

[设计与验收范围](../../docs/architecture/helixfolio.md)覆盖本地完整结果代。插件不管理任意外部文件、原始输入或远程下载。开发者可在上述环境中运行 `python3 -m unittest discover -s plugins/helixfolio -v`，测试仅使用合成数据。
