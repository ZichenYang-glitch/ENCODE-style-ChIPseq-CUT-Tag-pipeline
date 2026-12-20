# Hi-TrAC 预处理的本机站点

**1.0.0-alpha.5 已更正配对。** 选择 **Hi-TrAC · Pairing corrected · Not for quantitative use**，核对同一版管理员预览中的 `usage_warning`、Pack 锁和入口摘要。已复验三组切片和两个公开人源文库前缀，未验整库。新旧版 BEDPE、计数和衍生指标均不得用于定量或下游分析，下载转交请附[使用限制](#定量未通过)。

此版沿用 cLoops2 0.0.5 的离线依赖，使用本地修订 `0.0.5-irene.529` 的 `scripts/tracPre2.py`。上游只把同名、恰有一对且 R1/R2 角色互补的记录交给转换器，跳过单条，遇到多条候选或角色冲突即停止。保留过滤后 BAM、阈值、去重和 QC 算法。暂存另需一份压缩 BAM 的空间。只读 Pack 不含引擎，独立执行副本从更正套件制备。每次从头运行。

## 运行契约

1. 管理员核准站点声明、程序与参考，按下文准备并启动。宿主继续核验 Pack、入口、扫描配对、参考闭包和计划。管理员在 **Prepare run** 后按 Run ID 预览封存的有效参数、参考和样本对应，预览本身不调用入口。
2. **Start run** 后，驱动执行固定的 `Program Entry`。启动器从只读 `plan/params.json` 和 `plan/samples.tsv` 取值，要求标准输入与表逐字节相同。仅把本次确认的配对和六个短索引映射成受控别名。原样本名不进入命令。FASTA 属于参考闭包，修正入口只接收索引前缀。
3. 仅收取本次私有输出中每个执行标识对应的两份 BEDPE 和一份共享原表，保留原字节。其他中间文件留在工作卷。调用失败、缺件或宿主核验不通过时不发布。按样本归属和本次结果代下载，不支持恢复或 loop 分析。

## 准备独立副本

先按随包指南核对宿主和换版套件。以下在**换版套件根目录**操作，`host` 指向已核验的 Linux 安装目录，不能调用旧安装里的制备脚本。定义

```sh
entry="$PWD/cLoops2/scripts/tracPre2.py"
helixweave="$host/helixweave"
```

需要支持非特权用户和挂载命名空间、只读计划挂载的 Linux、本机 `/usr/bin/python3` 和允许执行程序的私有站点目录。准备好以下站点资源。

- `entry` 指向本版核准的修正脚本。版本由 Pack 的 `workflow.yaml` 锁定，不能用另一个同名脚本代替。`pack_sha` 和 `runtime_sha` 仍分别填本站核准的 `pack.lock.json` 摘要和离线环境清单的 SHA-256；`helixweave` 填后续启动所用的同一份已获准本机 HelixWeave 可执行文件路径。`helixweave` 使用显式路径（可包含空格）；制备工具只在计算摘要时读取它，不在 `PATH` 或默认路径中查找，也不执行它。
- `python` 是该离线环境的解释器。站点负责核准其依赖及工具，包括 cLoops2、Biopython、pandas、joblib、Bowtie2、samtools、bamToBed 和 gzip。入口以 `-I -B` 调用，工具查找顺序为解释器所在目录、`/usr/bin`、`/bin`。环境摘要记录站点声明，启动器另核对解释器、入口和自身的字节，无法凭摘要代验整套依赖。
- `reads` 是本批输入根，`refs` 是参考根。二者应在站点目录外，整个运行期间只读且不可替换。每样本一对已合并 lane 的 `.fastq.gz` 或 `.fq.gz`，按 R1、R2 命名。每次运行给所选读段、六件索引各留一份暂存空间，另计中间产物、原件和结果副本。
- 已有单份参考声明 JSON 时，可直接传 `--reference "$ref_json"`。使用 `hitrac-reference-v1`，含 `name`、`version`、`assembly`、`slots`、`members`、`closure_sha256`。槽位 `fasta` 为文件，`bowtie2_index` 为前缀。成员用参考根内的相对路径，索引后缀为 `.1.bt2` 至 `.4.bt2`、`.rev.1.bt2` 和 `.rev.2.bt2`。仅接受短索引，宿主负责核验整份闭包。

没有声明文件时，可用已有 FASTA 和 Bowtie2 短索引直接制备。下例中 `fasta` 和 `index` 是相对 `refs` 的文件名和索引前缀，例如 `genome.fa` 和 `index/genome`。前缀不含 `.1.bt2`。填写实际组装名 `assembly` 和本站修订标识 `revision`。制备工具只读七个普通文件，逐件计算大小和 SHA-256，将成员、槽位及整组摘要写入新站点的 `Reference`。它不会构建索引或证明 FASTA 和索引同源，请对照已有构建记录审核。

以下使用本站委派的 `cgroup`。仅在站点明确批准进程组隔离时，可将 `--cgroup-parent "$cgroup"` 换成 `--allow-subreaper`。不要复用演示目录或已存在的目录。`--helixweave "$helixweave"` 由制备工具计算该文件的 SHA-256 并填入现有 `TableValidator.SHA256`；原有的 `--validator-sha256 "$validator_sha"` 仍可直接传入已核对的 64 位小写摘要。两种来源互斥，同一次调用只能二选一；换用手填摘要时将下例的 `--helixweave "$helixweave"` 换为 `--validator-sha256 "$validator_sha"`。文件不存在、不是普通文件、不可执行、为空或同时给出两个来源时直接报错，不创建目标目录。

```sh
s=../my-hitrac
python3 -B packs/hitrac-preprocess/site/prepare.py "$s" \
  --entry "$entry" --python "$python" --runtime-sha256 "$runtime_sha" \
  --lock-sha256 "$pack_sha" --helixweave "$helixweave" \
  --reads "$reads" --reference-root "$refs" \
  --fasta "$fasta" --bowtie2-index "$index" \
  --assembly "$assembly" --reference-version "$revision" \
  --cgroup-parent "$cgroup"
```

使用原声明时，把上例的 `--fasta`、`--bowtie2-index`、`--assembly` 和 `--reference-version` 四项一起换为 `--reference "$ref_json"`。两种方式都要保留 `--reference-root`。

已有站点请直接按下节增装，不能套用独立站点的私有卷。独立空站保留输出的站点摘要。审核 `site.json`、`profile.json` 和 `runtime.json`，将 `revision` 设为输出的 `reference`。预检应看到 `ok=true` 和对应的 `checked_reference`。首次创建管理员时将 `alice` 换成本地账号名。

```sh
"$helixweave" pack import "$s/pack" --config "$s/site.json" \
  --lock-sha256 "$pack_sha" --check-reference "$revision" --json &&
"$host/start-site" --bootstrap alice "$s/site.json"
```

下次只需 `"$host/start-site" "$s/site.json"`。计划里只有根内相对路径。使用生成的同一份配置，保持执行副本、站点绑定及运行环境不变。不能把启动器借给另一个站点或增加第二个输入根。更换资源时另备新目录。

## 在既有站点增装

仅适用于本站首次增加此流程。由管理员核对原配置并保留原件。将已核准的 `Volumes`（`db_root`、`work_root`、`bundle_root`、`reference_root`）和 `ScanRoots`（仅一个输入根）两项原样投影到私有 JSON 文件 `roots`，使用绝对路径。不要传入完整配置。确认 `reads`、`refs` 与其一致。选择新的 Hi-TrAC 专用参考修订 `revision`，勿借用 Bulk 的修订或授权。站点必须独立核对参考来源。

在**上面的制备命令**中加 `--site-roots "$roots"`，使用尚不存在的 `s`，不要先建独立空站。保留原站隔离策略。制备工具在生成 Profile 之前绑定原四卷和输入根，不建新卷、不启动或修改站点。新目录内的 `site.json` 仅供启动器和预览读取，不能拿它启动服务。核准 `execution.json`、`reference.json` 和对应 Profile。

在原站配置的独立候选副本 `registry` 中保持默认项的原 `ReferenceRevisions`。若此前为隐式授权，先显式列出原有修订。将原单项 `Reference` 无损移入 `References` 数组并删除单项键，已有数组则直接沿用。把审核过的 `reference.json` 作为一个新元素追加，仅新执行项授权该修订。保留其他字段。不得同时保留两种登记。再运行

```sh
"$helixweave" pack import "$s/pack" --config "$registry" \
  --lock-sha256 "$pack_sha" --check-reference "$revision" --json &&
"$helixweave" pack add-execution "$s/execution.json" --config "$registry" \
  --version 1.0.0-alpha.5 --lock-sha256 "$pack_sha" --json
```

确认 `checked_reference`、`add_execution` 和单项授权，第二条命令末尾加 `--out "$next"` 另写新候选。对照原配置核查默认流程、计划、原授权和所有根未变。原管理员按本站批准的停机与回退流程切换，不再初始化账号。只读登记或旧执行版本已存在时，先按宿主 SITE.md 单独评审移除或换版，保留历史绑定。

## 审核与下载

1. 在 **New Run** 扫描 `intake` 并确认配对。核对 `mapq` 和 `p`。省略时宿主填入 10 和 2，`n` 固定为 1。点 **Review → Prepare run**，停在 **Ready to start**。
2. 管理员在另一终端进入换版套件目录，设 `run_id` 为本次运行标识，执行 `python3 -B "$s/preview.py" "$run_id"`。该命令只读本机控制卷的封存计划，输出包含样本名与相对路径，请留在站点内。核对快照摘要、参考修订、原样本名 `owners` 和对应的 R1/R2 `pairs`。预览与执行共用参数转换。例如 `mapq=23, p=4` 时，`arguments` 为 `["-fqd","reads","-o","output","-ref","index/genome","-n","1","-p","4","-mapq","23"]`。各路径相对于本次私有启动目录。预览异常时先查站点绑定和计划封存，勿手改计划。
3. 确认后点 **Start run**。成功后从 **Results** 选择本代，按 `owners` 找到相应执行标识的 `_all.bedpe.gz` 和 `_unique.bedpe.gz`。按标识匹配 `tracPre_summary.txt` 第一列，行序可不同。展开 **Sample summary** 可按样本查原表的 15 项数值，**Download original** 下载同代原表。宿主只将 `all_pets` 和 `no_bg_pets` 两项计数与各自的 BEDPE 行数核对后列入 **QC measurements**。

## 定量未通过

**更正实测。** alpha.5 隔离站采用下表同一批输入、参考和参数。首组 all/noBg 为 506/228，Yield 从 0.229 变为 0.228。原表 15 项中仅第 4–15 项改变。其余两组分别为 968/449 和 1474/675，汇总不变。核过同名双端来源和顺序，保留行解压后逐字节相同。7 件下载重启前后与原件一致，界面核过 45 项和 6 行 QC。仅验本例更正，未验全库、S3 科学等价、定量或下游分析。旧 H2 安装字节校验有 13 包差异，实跑另记环境清单，不能复用旧环境批准。

**双文库复验。** 两个公开人源文库共取前 225,000 对读段，逐行复核 119,100 条 all、42,835 条 noBg 和 30 个汇总值，重启后同代五件原件一致。文库间差异与末端 9 bp 的边界仍需判读，维持禁止定量和下游分析的限制。详见同版源码的 `test/hitrac_qualification/alpha5/README.md`。

**旧结果处理。** 使用原入口的版本（含 alpha.3 和 alpha.4）仅供追溯或对照。保持旧锁、运行、结果代、下载及证据原字节不动。另列记录注明“配对受影响，BEDPE、计数及衍生指标禁止定量及下游使用”，转交附同样限制。确需重验时取得授权，从原始输入新建运行，在单独对照表中记录输入摘要、参考修订和两边的 Pack 版本、锁、Run ID 及 Generation ID。不拼接、不原地替换、不自动重跑私人数据。

### 历史原版实测

公开人类样例 [SRR15150429](https://www.ncbi.nlm.nih.gov/sra/SRX11457793) 两端均以完整 FASTQ 记录截取，逐对核过标识。用同一 GRCh38 和 `n=1, p=2, mapq=10`，直接运行原脚本与从工作台启动均得到下列结果。

| 同一文库的测试范围 | all / noBg 原始行数 | 对照本样本 BAM 的结果 |
| --- | --- | --- |
| 前 1,000 对 | 507 / 229 | 两份末行是同一条 R2/R2，缺 R1 支持，两项计数均含该行。 |
| 随后 2,000 对 | 968 / 449 | 每行均找到同名 R1 和 R2 支持。 |
| 连续前 3,000 对 | 1,474 / 675 | 每行均找到双端支持。这是同一批读段合在一起的对照，不能据此撤销第一组的失败。 |

第一组末对的 R1、R2 在过滤前 MAPQ 分别为 30、2。`tracPre2.py` 按单条记录过滤，按名称排序后末尾只剩孤立 R1。[bedtools 的 BEDPE 转换要求](https://bedtools.readthedocs.io/en/latest/content/tools/bamtobed.html)包括同名记录成对出现。实测 2.31.1 在一对完整记录后读到孤立末条时发出警告并退出 0，额外输出前一对的 R2/R2。改变切片边界会改变末尾记录，不能作为修复。其他位置的孤立记录或两端坐标相同也不足以单独判错。

复核时保留私有工作卷中的 BAM、日志及同代原件。逐行按同一样本、同名、R1/R2 角色、区间和方向核对两份 BEDPE，允许两端交换顺序。缺支持时停止定量交接，不删末行、不手调阈值或计数。此问题由 alpha.5 在上游转换前处理。

## 本机复验和限制

```sh
python3 -B packs/hitrac-preprocess/fixtures/probe_site.py "$helixweave"
```

此检查在临时目录给记录调用的替身单独编锁。它核对直接制备和样例声明得到的七件成员、槽位及整组摘要一致，并检查缺索引、越界路径、符号链接和参数冲突时不留下目标目录。它分别用手填摘要和路径含空格的 `--helixweave` 制备站点，核对两者产生相同的 `TableValidator` 记录，并确认传入文件不会被执行；来源冲突、不可执行、空文件等无效输入应报错且不留下目标目录。两条输入的样本名仅差一个尾空格。替身把随机标记写进模拟下载件，汇总逆序，按样本读回 5/3 和 7/4。第二次送达 `mapq=0, p=8`，替身故意缺交汇总，预期失败且没有结果代。原 Pack 必须拒绝替身。另用两个合成流程实测增装，核对原默认授权不变、专用修订、共享卷预览、执行、下载和 QC。

`probe_site.py` 仅核验本机计划交接与合成结果归属。该测试不运行真实脚本或容器，也不验证依赖闭包、逐对读段及 PET 来源、其余 13 列或异机交接。原表必须通过已有 TSV 校验。启动器不改写数值。
