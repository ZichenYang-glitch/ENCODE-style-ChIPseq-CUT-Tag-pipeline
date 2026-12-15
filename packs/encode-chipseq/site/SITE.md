# ENCODE 站点接入

此入口只交付每个活动样本的 `mito_fraction` v2 原表和 `pre_duplicate_mapped_reads`。演示目录继续只读。站点副本使用独立的入口和锁，需管理员另行核准。没有原生流程时不能执行。

**当前限制**　`a3b6ea7d` 的 Snakemake 驱动只暂存计划文件。缺少本次读端和索引时会在启动原生任务前失败，日志提示 `missing staged ENCODE index` 或 `missing staged ENCODE read`。宿主补齐受控暂存并完成站点验收前，请仅准备和复核副本。不要在任务中挂整个输入根或手动拷入同名文件。

## 准备一个副本

在 Linux 安装包根目录，用有 PyYAML 的 Python 3.10+ 运行。将下方变量设为获准的 0.4.1 原生检出根目录、原生配置 YAML、参考修订 ID 和一个尚不存在的站点 Pack 目录。目标放在安装包和各数据卷之外。

```sh
python3 packs/encode-chipseq/site/prepare.py --helixweave ./helixweave \
  --native "$checkout" --config "$config" --reference "$revision" "$destination"
```

- 准备工具要求 `workflow/Snakefile` 和 `scripts/make_manifest.py` 两个本地入口。它会生成独立的执行副本和 `pack.lock.json`，比对表单及公开结果契约，再打印待审的部署片段。它不会安装软件、启动任务、修改站点或覆盖目标目录。
- 参考沿用 `encode-preview-v1` 的 `index` 前缀槽和同一套六个成员。修订 ID 必须与样本的 `reference_id`、原生 `genome_resources` 中的键一致。只提取该键下的配置，包括 `effective_genome_size`。资源相对路径以检出根为基准。`analysis` 和 `copies` 仍要求对应黑名单，缺失时不自动切换分支。
- 对照独立审批记录复核输出的锁摘要和副本中的 `workflow/native.json`。锁通过入口绑定这份文件，运行时核对交付规则与两个原生入口的 SHA-256。依赖的规则、Python 模块、分析工具和站点资源仍须由站点核准并保持只读。换版或迁移时重建副本并重新审核。
- 宿主支持暂存后，部署片段可用于站点的 `ExecutionPacks`。将 `SiteProfile` 换成获准配置的绝对路径。使用 `Engine=snakemake`，`Entry` 为新副本下 `workflow/Snakefile` 的绝对路径，`Program` 指向站点 Snakemake。保留站点的版本、隔离和环境锁。该解释器须能执行 `-m snakemake`，运行环境须能找到原生依赖。使用默认计划文件名，同一流程只保留一个活动版本。

## 运行边界

站点入口消费本次尝试中的 `plan/params.json`、`plan/samples.tsv` 和按计划相对路径暂存的只读输入。仅允许一个参考修订。保持确认行序、执行标识和对照引用，把审核过的索引前缀补入每行，只从站点配置取对应的 `genome_resources`。不读取其他批次或扫描原目录。缺少输入、入口变更或工作目录已用过时停止。

在本次尝试下为原生 Snakemake 新建独立目录。只请求本批原表，再调用同一检出的原生清单工具。常规清单规则依赖其他分析分支，因此这里的私有清单只用于核对本项。未请求的结果不能据此解释为运行失败或零值。通过原有清单、表格和宿主完成记录检查后才可下载。不支持恢复，SEACR 仍关闭。

在 **Results** 选择本次结果代，按样本核对下载的 `mito_fraction`。质控值取自去重复前 MAPQ 阶段的 `total_mapped_reads`，计量单位是比对记录。比例可能为 `NA`。这里只检查局部交付，不判定分析质量。合成验证未覆盖真实数据、容器或跨机接收。
