# Hi-TrAC 预处理的本机站点

**定量未通过。** 当前只支持核对执行、文件归属、下载和展示。即使任务成功、QC 数值与文件行数相符，也请勿用本版 BEDPE 或汇总做定量比较和下游分析。下载保留原字节，转交时请一并说明[使用限制](#定量未通过)。

从 `1.0.0-alpha.4` 起，流程名称和管理员预览的 `usage_warning` 会提示限制。提示适用于整版流程，宿主不会自动逐条判断 PET。本版将名称中的限制改为英文，替代 alpha.3 的中文提示。名称变更产生新锁，请按新版本独立核准。使用同一工具组合的旧版站点和历史下载也有此风险，保留旧锁和原件。

此适配只连接已核准的 cLoops2 **0.0.5** `scripts/tracPre2.py` 和本站离线环境。安装包的目录仍供只读浏览。准备命令在新目录中创建一份独立执行副本，保留 Pack 锁和原入口摘要，不复制样例、不启服。仅支持单输入根、单参考修订和本机 `custom` 驱动。每次运行从头开始。

## 运行契约

1. 管理员核准站点声明、程序与参考，按下文准备并启动。宿主继续核验 Pack、入口、扫描配对、参考闭包和计划。管理员在 **Prepare run** 后按 Run ID 预览封存的有效参数、参考和样本对应，预览本身不调用入口。
2. **Start run** 后，驱动执行固定的 `Program Entry`。启动器从只读 `plan/params.json` 和 `plan/samples.tsv` 取值，要求标准输入与表逐字节相同。仅把本次确认的配对和六个短索引映射成受控别名。原样本名不进入命令。FASTA 属于参考闭包，原入口只接收索引前缀。
3. 仅收取本次私有输出中每个执行标识对应的两份 BEDPE 和一份共享原表，保留原字节。其他中间文件留在工作卷。调用失败、缺件或宿主核验不通过时不发布。按样本归属和本次结果代下载，不支持恢复或 loop 分析。

## 准备独立副本

在安装包根目录操作。先按随包指南核验安装包。需要支持非特权用户和挂载命名空间、只读计划挂载的 Linux、本机 `/usr/bin/python3` 和允许执行程序的私有站点目录。准备好以下站点资源。

- `entry` 指向核准的原脚本。版本由 Pack 的 `workflow.yaml` 锁定，不能用另一个同名脚本代替。`pack_sha` 和 `runtime_sha` 仍分别填本站核准的 `pack.lock.json` 摘要和离线环境清单的 SHA-256；`helixweave` 填后续启动所用的同一份已获准本机 HelixWeave 可执行文件路径。`helixweave` 使用显式路径（可包含空格）；制备工具只在计算摘要时读取它，不在 `PATH` 或默认路径中查找，也不执行它。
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

保留输出的站点摘要。审核 `site.json`、`profile.json` 和 `runtime.json`，将 `revision` 设为输出的 `reference`。预检应看到 `ok=true` 和对应的 `checked_reference`。首次创建管理员时将 `alice` 换成本地账号名。

```sh
./helixweave pack import "$s/pack" --config "$s/site.json" \
  --lock-sha256 "$pack_sha" --check-reference "$revision" --json &&
./start-site --bootstrap alice "$s/site.json"
```

下次只需 `./start-site "$s/site.json"`。计划里只有根内相对路径。使用生成的同一份配置，保持执行副本、站点绑定及运行环境不变。不能把启动器借给另一个站点或增加第二个输入根。更换资源时另备新目录。

## 审核与下载

1. 在 **New Run** 扫描 `intake` 并确认配对。核对 `mapq` 和 `p`。省略时宿主填入 10 和 2，`n` 固定为 1。点 **Review → Prepare run**，停在 **Ready to start**。
2. 管理员在另一终端进入安装包目录，设 `run_id` 为本次运行标识，执行 `python3 -B ../my-hitrac/preview.py "$run_id"`。该命令只读本机控制卷的封存计划，输出包含样本名与相对路径，请留在站点内。核对快照摘要、参考修订、原样本名 `owners` 和对应的 R1/R2 `pairs`。预览与执行共用参数转换。例如 `mapq=23, p=4` 时，`arguments` 为 `["-fqd","reads","-o","output","-ref","index/genome","-n","1","-p","4","-mapq","23"]`。各路径相对于本次私有启动目录。预览异常时先查站点绑定和计划封存，勿手改计划。
3. 确认后点 **Start run**。成功后从 **Results** 选择本代，按 `owners` 找到相应执行标识的 `_all.bedpe.gz` 和 `_unique.bedpe.gz`。按标识匹配 `tracPre_summary.txt` 第一列，行序可不同。展开 **Sample summary** 可按样本查原表的 15 项数值，**Download original** 下载同代原表。宿主只将 `all_pets` 和 `no_bg_pets` 两项计数与各自的 BEDPE 行数核对后列入 **QC measurements**。

## 定量未通过

公开人类样例 [SRR15150429](https://www.ncbi.nlm.nih.gov/sra/SRX11457793) 两端均以完整 FASTQ 记录截取，逐对核过标识。用同一 GRCh38 和 `n=1, p=2, mapq=10`，直接运行原脚本与从工作台启动均得到下列结果。

| 同一文库的测试范围 | all / noBg 原始行数 | 对照本样本 BAM 的结果 |
| --- | --- | --- |
| 前 1,000 对 | 507 / 229 | 两份末行是同一条 R2/R2，缺 R1 支持，两项计数均含该行。 |
| 随后 2,000 对 | 968 / 449 | 每行均找到同名 R1 和 R2 支持。 |
| 连续前 3,000 对 | 1,474 / 675 | 每行均找到双端支持。这是同一批读段合在一起的对照，不能据此撤销第一组的失败。 |

第一组末对的 R1、R2 在过滤前 MAPQ 分别为 30、2。`tracPre2.py` 按单条记录过滤，按名称排序后末尾只剩孤立 R1。[bedtools 的 BEDPE 转换要求](https://bedtools.readthedocs.io/en/latest/content/tools/bamtobed.html)包括同名记录成对出现。实测 2.31.1 在一对完整记录后读到孤立末条时发出警告并退出 0，额外输出前一对的 R2/R2。改变切片边界会改变末尾记录，不能作为修复。其他位置的孤立记录或两端坐标相同也不足以单独判错。

复核时保留私有工作卷中的 BAM、日志及同代原件。逐行按同一样本、同名、R1/R2 角色、区间和方向核对两份 BEDPE，允许两端交换顺序。缺支持时停止定量交接，不删末行、不手调阈值或计数。需由上游确保转换前成对输入，并在缺少下一条记录时停止配对，再用核准的新版本重跑并独立验收。

## 本机复验和限制

```sh
python3 -B packs/hitrac-preprocess/fixtures/probe_site.py ./helixweave
```

此检查在临时目录给记录调用的替身单独编锁。它核对直接制备和样例声明得到的七件成员、槽位及整组摘要一致，并检查缺索引、越界路径、符号链接和参数冲突时不留下目标目录。它分别用手填摘要和路径含空格的 `--helixweave` 制备站点，核对两者产生相同的 `TableValidator` 记录，并确认传入文件不会被执行；来源冲突、不可执行、空文件等无效输入应报错且不留下目标目录。两条输入的样本名仅差一个尾空格。替身把随机标记写进模拟下载件，汇总逆序，按样本读回 5/3 和 7/4。第二次送达 `mapq=0, p=8`，替身故意缺交汇总，预期失败且没有结果代。原 Pack 必须拒绝替身。

`probe_site.py` 仅核验本机计划交接与合成结果归属。该测试不运行真实脚本或容器，也不验证依赖闭包、逐对读段及 PET 来源、其余 13 列或异机交接。原表必须通过已有 TSV 校验。启动器不改写数值。
