# 用 CLI 跑通首个零 Hook 的 standard Pack

已有单文件流程时，可直接[从脚本生成 Pack](#从单个脚本生成-pack)。普通接入无需准备一致性用例或重新验证算法。
下面的计数示例供希望练习编译和 QC 检查的作者使用。

把 [sample-count](../../packs/sample-count/README.md) 的两个合成计数相加，**8 + 9 = 17**。
`first-count` 提供了[最小声明](../../examples/first-count/workflow.yaml)和
[验收用例](../../examples/first-count/fixtures/conformance.json)。原引擎求和，宿主按词典读表核对总数。
本例只在临时目录做一致性检查，不启动服务、不发布结果，也不验证真实流程的科学等价性。

## 编译并核对 17

在仓库根目录执行，保留同一个 shell 供下一段使用。需要仓库指定的 Go 和
`local-fixture` 环境（Linux amd64、用户命名空间、Landlock、rootless crun 或 runc、
`/usr/bin/python3`）。只有原引擎需要 Python。

```sh
work=$(mktemp -d) && (
set -eu
printf '%s\n' "$work"
CGO_ENABLED=0 go build -trimpath -o "$work/helixweave" ./cmd/helixweave
cp -R examples/first-count "$work/"
src=packs/sample-count
cp -R "$src/upstream" "$src/dictionary.json" "$work/first-count/"
cp "$src/fixtures/counts.tsv" "$work/first-count/fixtures/"
cd "$work"
./helixweave pack compile first-count --write --json > compiled.json
./helixweave pack conformance first-count --json
)
```

第一行是临时目录。随后应看到 `"ok":true`，`locked-compile` 和 `two-samples` 都为
`pass`，退出码 0。报告只列检查状态。可以用 `cat "$work"/first-count/fixtures/*` 查看预期值。

- `locked-compile` 逐字节核对锁和表单。`--write` 在临时副本中创建或替换
  `pack.lock.json` 和 `workbench.schema.json`。省略它可预览编译结果。
  `compiled.json` 留在包外，含 `result_contract`。
- `two-samples` 先把引擎标准输出与预先写好的 [counts.tsv](../../packs/sample-count/fixtures/counts.tsv)
  逐字节比较（`fragments\n17\n`），再核对抽取路径 `results/counts.tsv` 和 QC。
  `fragments` 的预期值是字符串 `"17"`，单位为 `count`，范围为 `run`。
  `source_artifact_id` 和 `engine.artifact_id` 都是 `counts`。

## 只把 QC 期望改为 99

沿用同一批输入和预期 TSV，另建一份用例。不要用实际输出回填期望。`--inputs-only` 不检查结果，不适用于本例。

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

这次应退出 1，`"ok":false`。`locked-compile` 仍为 `pass`，只有 `two-samples` 报 `qc result differs from golden`。
若 `locked-compile` 先报 `pack.lock.json differs` 或 `workbench.schema.json differs`，
此时尚未核对总数。确认源文件后在临时目录重跑 `./helixweave pack compile first-count --write`，再做一致性检查。

## 作者需要填什么

直接运行本例无需改文件。按[普通流程接入](../architecture/workflow-pack-and-hook-v1-spec.md#普通流程接入)改写本例时，第二项仅用于可选的一致性检查。

| 文件 | 原先从 qualified 示例起步 | 现在从 standard 示例起步 |
| --- | --- | --- |
| `workflow.yaml` | 改 `id` 和 `qualification_tier`，删除四个 Hook 声明 | 已声明 `standard`。填包身份、上游版本和入口，选择原生列、参数、输出角色和 QC 来源 |
| `fixtures/conformance.json` | 用 Python 筛出 `two-samples`，删除 `plan_files` 和 `results` 下的 `validate`、`plan` | 直接填输入、引擎输出与预期文件、`extract` 和 `qc` 期望。保留独立的来源与数值断言 |

- **原生输入和参数。** 沿用 [行约束](../../packs/sample-count/upstream/sample.json) 和
  [参数约束](../../packs/sample-count/upstream/params.json)。`expose_columns` 按原顺序列出
  `sample`、`fragments`，同名列不用再写 `column_map`。本例唯一参数 `unit` 固定为
  `fragments`，在 `locked_params` 写一次。用例显式给出 A = 8、B = 9，`config` 和 `options` 均为 `{}`。
- **引擎和结果。** `upstream.revision` 是 [count.py](../../packs/sample-count/upstream/count.py)
  的 SHA-256。`custom` 驱动沿用默认样本表路径。将 `counts.tsv` 绑定到运行级角色 `counts`，
  由 [结果词典](../../packs/sample-count/dictionary.json) 定义列、类型和单位，宿主据此读表，无需再写 QC 代码。

## 从单个脚本生成 Pack

在脚本旁执行 `helixweave pack scaffold report.py --out my-report`。
也可把入口换成 `Snakefile` 或 `report.smk`。目标目录名即 Pack ID，须以小写字母开头，
只含小写字母、数字和连字符，最多 64 个字符。父目录须已存在，目标目录即使为空也不能复用。

命令只复制指定的普通文件（最多 32 MiB，拒绝符号链接和硬链接），保留原件，不读取同目录依赖。
Python 入口复制为 `upstream/main.py`，使用 `custom` 驱动。Snakemake 入口复制为
`upstream/Snakefile`，使用 `snakemake` 驱动。生成的 `workflow.yaml` 记录入口 SHA-256，
默认版本为 `0.1.0`，许可为 `NOASSERTION`。命令同时写出 `pack.lock.json` 和
`workbench.schema.json`。**`ready=false` 表示尚未确认可运行**。生成时不执行脚本，也不安装到站点。

请按脚本实际行为核对以下约定。路径均相对运行目录。

| 路径 | 最小示例的约定 |
| --- | --- |
| `plan/samples.tsv` | 仅有 `sample` 一列，行值为 `s000001` 等执行标识 |
| `plan/params.json` | 参数对象默认为 `{}`，不开放参数 |
| `results/result.txt` | 整次运行交付一份原件，角色为 `result`，格式为 `opaque`。在 `glob` 中只写相对 `results/` 的路径 |

若列、参数或结果不同，编辑 `workflow.yaml` 和对应的 `upstream/sample.json`、`upstream/params.json`。
例如脚本写出 `results/summary.txt` 时，将 `glob` 改为 `summary.txt`。
计划文件名由站点配置提供。若脚本依赖额外命令行参数、同目录模块或只写标准输出，
请自行准备依赖和适配入口（adapter），由入口读取计划、调用原脚本并将结果写到声明的位置。
生成器不会推断这些调用方式。替换入口后须同步更新 `upstream.revision` 为新入口的 SHA-256。

改过声明或入口时运行 `helixweave pack compile my-report --write` 更新锁和投影。
核对许可、脚本约定和站点运行环境后，在站点配置目录执行 `helixweave pack install my-report --profile local.json`。示例假设包和配置在当前目录，实际使用时请替换路径。参见[可复用的环境配置及新站命令](../../packaging/linux/SITE.md#从本地脚本接入)。

## 从本地上游目录生成作者草稿

只有上游源码时，用 `helixweave pack scaffold SOURCE --out NEWDIR` 生成零 Hook 的
Standard Nextflow 文件交付模板。例如在合成计数源码目录旁执行
`helixweave pack scaffold counts-src --out counts-draft --json`。
请选源码树外、父目录已存在的新目录。已有目录即使为空也不会覆盖。
`ok=true` 表示草稿已写出，`ready=false`。命令不运行源码、不扫描结果、不生成锁，也不登记站点。

**先核对参数来源。** 命令在源码根目录依次查看 `nextflow_schema.json`、`params.schema.json`、
`params.json`，取首份带 `properties` 对象或非空 `allOf` 数组的对象声明。
原件按原文件名复制到 `upstream/`，保留分组、约束、`0` 和 `false` 等显式默认值。
输出的 `schema_source`、`schema_sha256` 和 `workflow.yaml` 注释记录原文件名与摘要。
没有识别到声明时，`schema_source` 为 `manual`，可直接编辑空模板 `upstream/params.json`。
普通参数值文件不能代替声明。候选文件 JSON 无效、键重复、超过 2 MiB 或使用符号链接时会报错。

**核对样本表提示。** 例如，参数声明中的可见字段 `input` 指向本地文件。

```json
{"type":"string","format":"file-path","schema":"assets/table.json"}
```

若表定义里有普通字符串列 `label` 和标为 `file-path` 的列 `document`，命令的 JSON 输出会包含以下提示。

```json
{"samplesheet_hint":{"source":"assets/table.json","columns":["document","label"],"path_columns":["document"]}}
```

`source` 相对源码根目录。`columns` 按名称排序，填写 `expose_columns` 时请按实际表头排序。
`path_columns` 只列出支持的 `file-path` 或 `path` 声明。名为 `file_path` 的普通字符串仍是普通列。
隐藏或有歧义的列不列出。没有可靠提示时，命令省略 `samplesheet_hint`，按原表手填即可。
提示不会写入映射，也不会代替后面的编译检查。

**再按 `missing` 补齐草稿。**

1. 在 `workflow.yaml` 填包身份、上游版本、许可证、固定修订、实际入口和运行环境。
   自行准备受信任的入口及依赖。生成器可离线读取本地引用作提示，只复制参数声明。
   请核对原生 JSON Schema 的方言（Draft 7 或 2020-12），把所需的本地引用文件放到对应相对位置。
2. 用原生行约束补齐或替换 `upstream/sample.json`，填写表格格式、列顺序和路径列。
   例如合成计数用[样本行声明](../../packs/sample-count/upstream/sample.json)、
   `format: tsv`、`expose_columns: [sample, fragments]`。按实际需要绑定参考资源。
3. 草稿默认不开放参数。若确认要让用户编辑 `limit`、`verbose` 并沿用两个上游默认值，
   将 `schema.sections` 里的空列表改为
   `[{id: count, title: Counting, expose: [limit, verbose], defaults: {limit: 0, verbose: false}}]`。
   固定值放入 `locked_params`。只有上游的 `default` 注解不会让宿主自动传值。
4. 在 `outputs.artifacts` 填写主结果、生产进程和归属。假设 `COUNT` 为每个样本各交一份表，
   可填下面这条规则。只有整次运行共用一份表时才选 `scope: run` 并改用固定路径。

```yaml
- role: counts
  process: COUNT
  glob: "{sample}.tsv"
  scope: sample
  cardinality: one
  format_profile: opaque
```

`dictionary.json` 中的 `opaque` 仅交付文件原件。请确认是否有必需 QC。
没有结构化指标时保留 `qc.sources: []` 和 `"metrics": {}`，需要时另填格式、来源和指标。
补完后按 `next` 执行 `helixweave pack compile counts-draft` 预览。
核对参数目录和结果契约后，再加 `--write`。如需检查一致性，可另用独立的合成夹具。

## 允许 Nextflow 调整内部步骤

对接 Standard Nextflow 文件交付包时，先在 `outputs.artifacts` 声明需要交给用户的文件、生产进程和归属。例如 `COUNT` 分别产生 A、B 两份文件，`JOIN` 产生汇总表。若内部计算只用 `COUNT` 的核准镜像，在现有的 `engine` 段中增加一行即可。

```yaml
internal_images: [COUNT]
```

此例的站点只需提供 `TaskImages.COUNT` 与 `TaskImages.JOIN`。新增中间步骤直接使用 `COUNT` 对应的不可变镜像引用时，不用补写进程名、用途或样本标签。若还要用另一份核准镜像，先将它的站点键加入列表并重新核准。列表只声明允许复用哪些镜像，实际选择由上游与站点配置决定。

所有 `COUNT` 和 `JOIN` 记录仍按交付规则检查。其他步骤只保留执行和缓存记录，不会出现在样本交付清单中。旧包继续使用原契约，换版时用 `internal_images` 取代 `engine.processes`，不能同时写两者。详见[内部步骤契约](../architecture/workflow-pack-and-hook-v1-spec.md#s2i-标准包的内部步骤)。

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
