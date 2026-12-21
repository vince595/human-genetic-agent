# Human Genetic Agent

**HGA 1.0.0** · [English](../README.md) · [下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent（HGA）是面向人类统计遗传学的本地科研工具，覆盖队列关联、分子 QTL 定位、GWAS 结果解析、单细胞与空间分析。命令行和 AI 助手调用同一套登记工作流，分析成功后生成中英文报告和可复核的运行清单。

## 工作流程

**登记研究 → 检查输入和参考文件 → 执行分析 → 查看并复核结果。**

研究配置声明数据、基因组版本和所选分析。`refs` 优先查询本地资源，也可按需下载并缓存经校验的公开参考文件。`plan` 列出前置步骤与缺失依赖。`run` 将结果、图表、日志和报告写入独立目录；`verify` 对照运行清单检查文件是否发生变化。

## 分析功能

| 阶段 | 主要方法与输出 | 登记任务 |
| --- | --- | --- |
| **Pre-GWAS：数据准备** | 将 PLINK 基因型转换为效应等位基因剂量；用 GCTA 构建基因组关系矩阵（GRM）；用离线 VEP（可选 LOFTEE）做注释，或从已有注释生成变异掩码。 | `plink`、`grm`、`vep`、`functional_masks` |
| **GWAS：队列关联** | 用两步 REGENIE 检验单变异或变异集合。罕见变异集合可使用基于稀疏 GRM 的 SAIGE-GENE+、HGA 负荷检验或 RVTESTS 的负荷与核检验。 | `regenie`、`saige_gene`、`burden`、`rvtests` |
| **分子 QTL** | 在调整协变量后定位名义 cis-QTL，与 tensorQTL 交叉核对；统一 QTL 与 GWAS 的效应等位基因方向，转换下游输入格式。 | `cis_qtl`、`tensorqtl`、`align`、`convert` |
| **Post-GWAS：汇总统计量** | 对已有 GWAS 汇总统计量做质控，生成 Manhattan 图和 Q–Q 图、导出 COJO 格式，可选用 GWASLab 提取先导变异。 | `gwas`、`gwaslab` |
| **遗传结构** | **GCTA-GREML** 从个体水平 GRM 和表型估计 SNP 遗传力；**LDSC** 基于 GWAS 汇总统计量估计 SNP 遗传力或性状间遗传相关。 | `greml`、`ldsc` |
| **Post-GWAS：信号解析** | 使用匹配的 LD，通过 **GCTA-COJO** 筛选条件关联信号，或用 **GCTB-SBayesR** 估计 SNP 后验效应。 | `cojo`、`sbayesr` |
| **GWAS–QTL 联合解析** | 运行 SMR/HEIDI 和 R coloc.abf；对比同一区域的 GWAS 与 QTL 信号，输出 PNG、PDF 和 SVG 图。 | `smr`、`coloc` |
| **单细胞与空间** | 用 Scanpy 做质控与供体水平 pseudobulk，用 scDRS 计算细胞的性状相关评分，并重绘已有 gsMap 空间结果。 | `single_cell`、`scdrs`、`spatial_plot` |
| **科研证据查询与整理** | 本地 GMT 富集、已有 Nirvana 注释汇总、人类参考窗口内短序列比对、同一基因组版本的 ClinVar SNV 匹配和可选的公开 rsID 查询。 | `gene_set_enrichment`、`annotation_qc`、`human_align`、`clinvar_annotate`、`clawbio` |

28 项登记任务可以按需组合。已有 GWAS 汇总统计量可直接进入 Post-GWAS，cis-QTL 也可独立运行。除了登记任务，HGA 可直接调用 GCTA 和 OSCA 的原生命令，也提供官方 GWAS 版 gsMap 的独立启动入口。各工具的环境要求见[安装指南](INSTALL.zh-CN.md)。

## 快速开始

从发布页下载 `HGA-1.0.0-source.zip`，核对 SHA-256 后解压。在 `HGA/` 目录用 Python 3.12 执行（Windows 可用 `py -3.12` 代替 `python`）：

~~~sh
python start.py
python start.py list
python start.py plan demo-gcta
~~~

第一条命令运行 GWAS/QTL 模拟示例，不需要 R、Docker 或模型密钥。查看 `results/runs/<run-id>/report.zh-CN.html`。GCTA 示例是独立的执行计划，安装所需后端后才能运行。

分析自己的数据时，将研究 JSON 放入 `<workspace>/studies/`；用 `hga schema` 查看可用字段。安装 CLI 后执行：

~~~sh
hga --root ./workspace refs --study STUDY
hga --root ./workspace plan STUDY
hga --root ./workspace run STUDY
hga --root ./workspace verify RUN_ID
~~~

将 `STUDY` 和 `RUN_ID` 换成实际的研究和运行编号。源码包启动器使用 `results/` 作为工作区。核心功能支持 Linux、macOS 和 Windows；外部软件有各自的安装要求。

**助手接入：** 在宿主中安装 [Agent Skill](../skills/human-genetic-agent/SKILL.md)，用 `python start.py mcp` 启动本地服务，提供 `list_studies`、`prepare_references`、`plan_study` 和 `run_study`。也可在本机使用 HTTP 接口。离线 `ask` 根据中英文关键词推荐分析步骤，不自动执行。

## 文档

| 主题 | 指南 |
| --- | --- |
| 安装 | [平台、安装与 MCP](INSTALL.zh-CN.md) |
| 输入 | [参考资源查找、下载与缓存](REFERENCE-MANAGER.md) |
| 分析与结果 | [队列分析](PIPELINES.zh-CN.md) · [LDSC 与 scDRS](SCORES.zh-CN.md) · [图表与科研工具](PLOTS-AND-RESEARCH.zh-CN.md) · [人类参考工具](HUMAN-REFERENCE.zh-CN.md) |
| 验证 | [发布检查](VALIDATION.zh-CN.md) · [开发期基准](BENCHMARK.zh-CN.md) |

**仅供科研。** 个体数据和可能识别参与者的结果应留在受控工作区。软件验证不等同于生物学或临床验证。
