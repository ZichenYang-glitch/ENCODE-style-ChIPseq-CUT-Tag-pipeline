# 官方 test 任务声明（局部，待复核）

本文只描述原有 13 条候选。编译独立执行包及其实际文件规则，见 [制备测试执行包](TEST.md#制备测试执行包)。

Linux 安装包已在本目录提供 `task-candidate.json`，可在包根目录用 `sha256sum -c SHA256SUMS` 核对。文件中的 `candidate_sha256` 只覆盖规范化后的 `candidate` 对象。请另行核对完整任务归属、结果规则和站点授权。

仅在含审计文件的源码根目录执行以下生成和复验命令。无需启动器、站点、上游检出或生产锁。

```sh
python3 -I packs/bulk-rnaseq/site/test/task_candidate.py
GOPROXY=off python3 -I packs/bulk-rnaseq/site/test/check_tasks.py
GOPROXY=off python3 -I packs/bulk-rnaseq/site/test/check_tasks.py --gap
```

第一条只向标准输出写 JSON。后两条使用本地 Go 工具链和依赖，临时把专用测试叠加到 `internal/runner`。末条只对照旧辅助声明与显式标签声明。现有[输入草稿](TEST.md)、合成录制与站点资格均不变。

本次核对 **13 条 test 路径**。其中 8 条仅 test 可能进入，5 条与生产共用。另有一条仅供生产比较。对自动推断链向的样本，两种配置都可能调用子采样和 Salmon。此处的 `SALMON_INDEX` 只在没有可用索引时考虑，test 已指定 `salmon_index` 且选择伪比对，不将该调用纳入 test。

`candidate_sha256` 是 `candidate` 按键排序、紧凑 JSON（UTF-8，ASCII 转义）的 SHA-256，覆盖 test 输入声明摘要、预览差异、固定源码依据、调用条件与允许模式。它只标识本次离线核对范围。禁止填入 `PackLockSHA256`。缺件或版本漂移时生成失败。

- `calls` 按完整调用路径列出静态候选。每条只声明一次，`profiles` 表示在指定两种配置下可能到达，`when` 是供复核的条件说明，未求值。不能据此生成已运行的任务或断言应有的样本数。
- `engine.processes` 只投影 test 候选，是可由 Pack 编译的增量。当前所有原生项均为 `image_only`，无获准的实际任务、结果或 QC。未知名称、别名替换、额外标签、失败或缓存行仍须拒绝。未覆盖其余流程，禁止直接作为完整站点清单。
- `modules[].tag_source` 记录上游标签表达式的变量。`tag=null` 表示具体值未知，不能推成 `-`。run 级非空值是固定标签，样本级 `execution_token` 代表从冻结样本表唯一查回样本的执行名。每条路径按归属至多一条逻辑任务，多 lane 共用同一个执行名。重试和实际 trace 拼写均待实证。
- `result_family` 只引用既有结果词典的待核对类别。空值表示没有可归入该契约的声明。中间文件、可选文件、输出目录或名称相似的表都不能自动成为交接证据。

## 合成对照

编译器要求产物规则。回放只在临时目录给原六个合成进程加 `SYNTHETIC:` 前缀，再加入候选清单。逐个加入完成、失败、缓存行都须拒绝。另一个临时对照只把两条合成定量规则绑定到 BAM 路径的完整名称，检验匹配器能否区分三个同名模块。两份编译锁须不同，均不落入站点。

输入三行 A、A、B，按 B、A 逆序匹配。要求 `s000001` 的两份标记文件只归 A。伪比对、链向推断和裸名分别单独代入时必须失败。在同一父记录上只换进程、标签、样本、完整哈希、镜像、尝试号或文件，均须拒绝缓存复用。该对照只核对局部归属，不发布结果。

## 证据和最小反例

以仓内 [3.26.0 审计](../../../../src/encode_pipeline/contracts/nfcore_rnaseq/container-process-audit-3.26.0.json)、[结果契约](../../../../src/encode_pipeline/contracts/nfcore_rnaseq/results-contract-3.26.0.json) 和 [源码清单](../../../../src/encode_pipeline/contracts/nfcore_rnaseq/source-manifest-3.26.0.json) 为准。IRENE-270 的 `review/summary.json`（`selected.test`）独立预览报 9 项远程参数缺件，提交 0 个任务。五项预览值沿用 `inputs.yaml`，其他默认值只经静态核对。生产比较限本版 `star_salmon` 配置，跳过 BBSplit、伪比对和 rRNA 去除，参考仅 fasta、gtf。审计中的生产模块名与实际调用路径分开记录。

[固定提交](https://github.com/nf-core/rnaseq/tree/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4) 的 23 个相关源码文件和两个随包 schema 均已按清单逐件核对 SHA-256。生成器离线读取审计、结果契约、清单和随包文件，无需联网。以下行号均指该提交。

| 调用 | 判别依据 |
| --- | --- |
| 额外参考 | `conf/test.config:21–29`、`subworkflows/local/prepare_genome/main.nf:143–157` 传入固定 id。模块第二行取 `meta.id`。文件名前缀不能代替标签。 |
| BBSplit | 同一准备流程第 241–270 行在没有现成索引时传入空 meta。第一个参数内的空映射没有 id，`conf/modules/prepare_genome.config:168–175` 中的前缀也不提供 id。另一处由 `workflows/rnaseq/main.nf:201–215` 和 `subworkflows/nf-core/fastq_qc_trim_filter_setstrandedness/main.nf:297–317,356–363` 按过滤后样本调用。 |
| 三处 Salmon | `workflows/rnaseq/main.nf:148–169,195–216,439–458,754–776` 和 `subworkflows/nf-core/fastq_subsample_fq_salmon/main.nf:24–38` 区分自动链向推断、BAM 定量和 test 额外的伪比对。后两条发布位置分别由 `conf/modules/quantify_bam_salmon.config:6–25`、`quantify_pseudo_alignment.config:6–34` 指向 aligner 和 pseudo_aligner。只有 BAM 路径可对照现有 star_salmon 定量角色。 |
| 映射与矩阵 | `subworkflows/nf-core/quant_tximport_summarizedexperiment/main.nf:31–55` 中映射取首份结果，meta 为空。合并时导入标签是 `all_samples`，跳过合并时改成逐样本。此处只列合并分支，见 `nextflow.config:98`。不能套合成的 `-`。 |

[S2f/S2g](../../../../docs/architecture/workflow-pack-and-hook-v1-spec.md#s2f-完整进程清单与本次任务) 的旧 `auxiliary` 仅接受一条无交接文件、标签为 `-` 的 run 级记录。固定标签 `genome_transcriptome` 和过滤阶段的样本执行名 `s000001` 都会被这条规则拒绝。不得改名、抹掉标签或伪造 output。

S2f 的 `auxiliary_tag` 在隔离的阳性对照中保留上述两个原标签，逐样本记录按冻结执行名归属。候选仍为 `image_only`。标签未知的调用和含产物的 `all_samples` 仍需另核。

恢复时先按完整进程名和原标签配对。按 `internal/runner/trace.go` 的 `bindProducers` 核对上一尝试成功记录的样本、完整工作哈希、任务尝试号、镜像摘要和文件，保留最初生产者。`internal/bundle/trace.go` 的 `ReuseKey` 还绑定运行、会话、缓存封套、父链、追踪及可用的源码身份。本次仅用合成记录核对局部条件。站点生效配置、实物镜像、完整任务集合、恢复与科研结果均未验证。
