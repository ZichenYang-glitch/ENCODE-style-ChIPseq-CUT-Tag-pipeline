# HelixWeave documentation

The Python release on `refactor/public-core` is frozen at `560565346103b3e5702e54c7b612080955e08a85`. Historical decisions, release reports and raw SCI-7 evidence can be read at their original paths in the [frozen source tree](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/560565346103b3e5702e54c7b612080955e08a85).

## Go architecture and development

- [HelixWeave Architecture Overview](architecture/platform-overview.md)
- [Go 控制面的存储与运行生命周期 v1](architecture/go-core-storage-lifecycle-v1-spec.md)
- [Workflow Pack、科学交接与 Hook v1](architecture/workflow-pack-and-hook-v1-spec.md)
- [用 CLI 跑通首个零 Hook 的 standard Pack](development/first-standard-pack.md)
- [在 Results 展示样本 QC](development/first-standard-pack.md#在-results-展示样本-qc)
- [前端工程与开放多 Agent 插件 v1 规范](architecture/frontend-and-agent-plugin-v1-spec.md)
- [HelixWeave Product Roadmap](development/workflow-platform-agent-roadmap.md)
- [HelixWeave 前端视觉方向与核心交互蓝图](development/frontend-visual-direction.md)
- [HelixWeave 开发标准操作规程（SOP）](development/development-workflow.md)
- [工作流与资源配置草案 · 多 Pack、参考库、环境与 Agent](architecture/workflow-library-and-configuration-spec.md)
- [Adding an assay or output](developer/add-output-or-assay-checklist.md)
- [No-Hardcoding Policy](developer/no-hardcoding.md)

## Native workflows and scientific contracts

- [ENCODE Scientific Quick Start](quickstart.md)
- [Environment Guide](environments.md)
- [Local ENCODE Runner Container Guide](container-usage.md)
- [Sample Sheet Reference](sample-sheet.md)
- [Configuration Reference](configuration.md)
- [Assay Policy](assay-policy.md)
- [Reference Resources](reference-resources.md)
- [Output Contract](output-contract.md)
- [QC Interpretation Guide](qc-interpretation.md)
- [IDR Contract (v0.2)](idr-contract.md)
- [Reproducibility Policy: Replicate-Validated Peak Outputs](reproducibility-policy.md)
- [同项目混合生物重复数（2 vs 3 生物重复）可重复性路由设计规格](development/mixed-replicate-reproducibility-contract.md)
- [Hi-TrAC H1：固定预处理契约与 tiny 基线设计](development/hitrac-preprocess-contract.md)
- [Bulk RNA-seq Offline Execution Boundary](architecture/bulk-rnaseq-adapter-decision.md)
- [Omics Intake integration and retirement of the Python preview](architecture/omics-intake-bundle-consumption.md)
- [上游耦合与升级核对台账](development/upstream-coupling-ledger.md)
- [Scientific qualification](development/real-execution-harness.md)
