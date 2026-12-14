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
