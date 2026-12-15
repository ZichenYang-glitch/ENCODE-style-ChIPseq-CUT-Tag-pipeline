# 用 CLI 跑通首个零 Hook 的 standard Pack

把 [sample-count](../../packs/sample-count/README.md) 的合成数 A = 8、B = 9 相加。
新包 `first-count` 沿用原引擎，去掉全部 Hook，由宿主读表核对总数 **17**。
只在临时目录做一致性检查，不启动服务、不发布结果，也不验证真实管线的科学等价性。

在仓库根目录、同一个 shell 中依次执行两段命令。需要仓库指定的 Go 和
`local-fixture` 环境（Linux amd64、用户命名空间、Landlock、rootless crun 或 runc、
`/usr/bin/python3`）。Python 用于原有引擎和整理测试用例，无需额外包。

## 准备文件

| 文件 | 谁提供、填什么 |
| --- | --- |
| `workflow.yaml` | 作者改 `id` 和 `qualification_tier`，移除末尾的 `hooks`。沿用 `custom` 入口、输入列、输出角色 `counts` 和 QC 来源。`upstream.revision` 必须匹配本例引擎脚本的 SHA-256。 |
| `upstream/count.py`、`upstream/params.json`、`upstream/sample.json` | 上游提供引擎、参数和行约束。每行填 `sample`、`fragments`，`config` 和 `options` 都是 `{}`。 |
| `dictionary.json` | 沿用词典，从 `counts` 的 `fragments` 列取运行级总数，单位 `count`。 |
| `fixtures/conformance.json`、`fixtures/counts.tsv` | 作者给出输入、输出文件与来源、预期原始字节、`extract` 和 `qc` 期望。只取 `two-samples`，去掉 `plan_files` 及 `validate`、`plan` 的 Hook 期望。 |
| `pack.lock.json`、`workbench.schema.json` | 由编译器直接写出。返回的 `result_contract` 留在包外的 `compiled.json` 供核对。 |

## 编译并核对 17

在本地可写的工作副本中，`pack compile <目录> --write` 会创建或替换锁和表单。
省略 `--write` 时只打印 JSON，适合预览。`pack conformance` 逐字节比对两个文件。

```sh
work=$(mktemp -d) && (
set -eu
echo "$work"
src="$PWD/packs/sample-count"
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
cd "$work"
mkdir -p first-count/fixtures
cp -R "$src/upstream" "$src/dictionary.json" first-count/
cp "$src/fixtures/counts.tsv" first-count/fixtures/
sed -e 's/^id: sample-count$/id: first-count/' \
    -e 's/^qualification_tier: qualified$/qualification_tier: standard/' \
    -e '/^hooks:$/,$d' "$src/workflow.yaml" > first-count/workflow.yaml

./helixweave pack compile first-count --write --json > compiled.json
/usr/bin/python3 - "$src" <<'PY'
import json, sys
from pathlib import Path

cases = json.loads((Path(sys.argv[1]) / "fixtures/conformance.json").read_text())
case = next(c for c in cases if c["case_id"] == "two-samples")
del case["plan_files"], case["results"]["validate"], case["results"]["plan"]
Path("first-count/fixtures/conformance.json").write_text(json.dumps([case], indent=2) + "\n")
PY
./helixweave pack conformance first-count --json
)
```

第一行是临时目录。接着应看到 `"ok":true`，`locked-compile` 和 `two-samples` 都为
`pass`，退出码 0。报告只列检查状态。用 `cat "$work"/first-count/fixtures/*`
查看通过比对的预期文件。

- `counts.tsv` 应为 `fragments\n17\n`，与引擎的标准输出逐字节一致。
- `conformance.json` 中 `results.extract` 指向 `results/counts.tsv`。
  `results.qc.metrics[0]` 的值为字符串 `"17"`，`scope` 为 `run`，
  `source_artifact_id` 与 `engine.artifact_id` 都是 `counts`。

不要加 `--inputs-only`，它不验结果。

## 只把 QC 期望改为 99

```sh
(
set -eu
cd "$work"
mkdir wrong
cp first-count/fixtures/counts.tsv wrong/
sed 's/"value": "17"/"value": "99"/' first-count/fixtures/conformance.json > wrong/conformance.json
./helixweave pack conformance first-count --fixtures wrong --json
)
```

这次应退出 1，`"ok":false`。`locked-compile` 仍为 `pass`，只有 `two-samples` 报
`qc result differs from golden`。若先报 `pack.lock.json differs` 或
`workbench.schema.json differs`，此时尚未核对总数。确认源文件后在临时目录重跑
`./helixweave pack compile first-count --write`，再做一致性检查。

## 在 Results 展示样本 QC

已有合规的逐样本汇总表和计数证据时，只需**添加一份展示声明并重建工作台**，无需重跑流程。
上面的 `first-count` 只有运行总数。这里改用 [Hi-TrAC 合成样例](../../packs/hitrac-preprocess/README.md)。
本节对应源码 `e4d3785b`，未含 IRENE-273 的小数解析修复。试用包 `7c96273b` 尚无此展示，
Hi-TrAC 仅供只读查看，不能运行真实分析。

**先核对来源。** 所选结果代的文件清单中，`source_role` 须唯一指向一份运行级原表，
并与该表的 `artifact_id` 相同。`format_profile` 取自 `pack.lock.json` 锁定的
[`dictionary.json`](../../packs/hitrac-preprocess/dictionary.json)。当前仅支持公开、
`identity` 编码的 TSV，首列表头为空（`blank_sample_index: true`），每行首列为执行标识。

该来源至少要有一项 `record_count_role` 绑定。按产物 ID `<record_count_role>.<执行标识>`
查到的 `scope.id` 应是原样本名。每个样本都要有来自该表、单位与词典一致的 `measured` 记录。

**写声明。** 构建时，`packs/<目录名>/` 下须有该 Pack 的锁文件和词典。
将 `workbench.qc.json` 放在同一目录。只读 Pack 可改用 `frontend/pack-views/<目录名>.json`。
两处都有声明时，工作台优先用 Pack 内文件。
下例精简自 [Hi-TrAC 完整声明](../../frontend/pack-views/hitrac-preprocess.json)。

```json
{
  "source_role": "hitrac_summary",
  "format_profile": "native-summary",
  "summary": [
    {"label": "Raw pairs", "column": "total raw sequences"},
    {"label": "All PETs", "column": "total mapped PETs"}
  ],
  "groups": [{"title": "All PETs", "columns": [
    "total mapped PETs", "total mapped PETs redundancy"
  ]}]
}
```

换 Pack 时替换来源和格式，按显示顺序填写概览 `summary` 与展开分组 `groups`。
`column` 和 `columns` 填词典列名，如 `total mapped PETs`，不用拼入表头里的 `(mapq>=17)`。
工作台从词典读取单位、表头参数规则和计数绑定。
即使只展示部分列，也要满足该来源的**全部**计数绑定。上例未选 No-background PETs，
但缺少 `no_bg_pets` 记录仍会导致预览失败。

**重建并查看。** 添加、更改或移除声明后，在 `frontend` 执行 `npm run build`，将 `frontend/dist/`
的产物复制到 `cmd/helixweave/dist/`，再按[构建示例](g1-exit-verification.md#复验入口)编译并使用新的 Go 可执行文件。
声明不支持热加载，重启旧程序无效。在 **Results → Quality checks** 查看所选代的 **Sample summary**。

- **区分计数和原值。** Hi-TrAC 完整声明默认显示 5 列，展开为 3 组共 15 项。概览中只有 All PETs 和
  No-background PETs 分别取自 `qc-metrics` 中已核对的 `all_pets` 和 `no_bg_pets`。
  Raw pairs 等其余 13 项仅展示报告原值，未经独立核验。展开后所有单元格均保留原表写法，空值显示 `Missing`。
  展示不改变交接状态。
- **没有匹配的声明。** 工作台按所选代 `result-contract.json` 的 SHA-256 查找声明。
  没有声明或匹配不唯一时，仍显示原有 QC 和文件列表。
- **无法预览。** 样本归属核对失败或原表超过 16 MiB 时，仍可用 **Download original** 下载本代已授权且可用的原件。
  来源缺失、匹配不唯一或原件不可用时，报告区不显示该按钮。
