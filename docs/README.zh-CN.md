# Human Genetic Agent

**HGA 1.0.0** · [English](../README.md) · [安装与配置](INSTALL.zh-CN.md) · [软件功能索引](UPSTREAM.md) · [验证范围](VALIDATION.zh-CN.md)

[![核心测试](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![原生工具测试](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent（HGA）在本地运行人类统计遗传学分析。研究者可以从个体基因型、分子表型或已有的 GWAS 汇总统计量出发，在研究配置中指定数据和方法。命令行、HTTP API 和 MCP 共用同一份分析计划，每次运行独立保存结果、中英文报告和复核记录。

## 按研究问题选择方法

| 已有数据 | 研究问题 | 可用方法 |
| --- | --- | --- |
| 个体基因型与表型 | 哪些常见变异或罕见变异集合与性状相关？ | [REGENIE、SAIGE-GENE+](PIPELINES.zh-CN.md)、[GCTA fastGWA](FASTGWA.md)、[RVTESTS 与负荷检验](BURDEN.md) |
| 多个队列的 GWAS 汇总统计量 | 各队列效应能否合并？队列间异质性有多大？ | [固定效应与随机效应、METAL、PLINK 1.9](META.md)、[GWAMA](GWAMA.md)、[METASOFT](METASOFT.md)、[MR-MEGA 跨祖源 Meta 回归](UPSTREAM.md) |
| 个体数据或汇总统计量 | 遗传力和遗传相关有多大？控制已知位点后还存在哪些信号？ | GCTA GREML、[LDSC](SCORES.zh-CN.md)、[GCTA COJO](COJO.md)、[GCTB 贝叶斯模型](BAYES.md) |
| 目标队列基因型与外部权重或发现队列 GWAS | 如何估计变异权重，并在独立人群中计算个体多基因评分？ | [PLINK 2、GCTB SBayesR 与 SBayesRC、PRS-CS](PRS.md) |
| 基因型与分子表型 | 哪些顺式变异影响分子性状？它们与 GWAS 信号是否共定位？ | cis-QTL、tensorQTL 数值复核、[SMR/HEIDI 与 coloc](PLOTS-AND-RESEARCH.zh-CN.md) |
| GWAS 与表达预测模型 | 单组织或跨组织的遗传预测表达是否与性状相关？ | [FUSION、S-PrediXcan、S-MultiXcan](TWAS.md) |
| GWAS 与基因注释 | 哪些基因、通路或定量基因属性与性状相关？ | [MAGMA 基因检验、竞争性基因集检验与基因属性回归](MAGMA.md) |
| 单细胞或空间转录组 | 哪些细胞群或空间区域富集了性状相关信号？ | Scanpy、[MAGMA 到 scDRS](SCORES.zh-CN.md)、[gsMap 与空间作图](PLOTS-AND-RESEARCH.zh-CN.md) |

## 运行示例

本次更新保留版本号 `1.0.0`。请使用当前主分支源码，历史发布包保留原始内容。推荐 Python 3.12。

~~~sh
git clone https://github.com/vince595/human-genetic-agent.git
cd human-genetic-agent
python -m venv .venv
source .venv/bin/activate  # Windows PowerShell 使用 .venv\Scripts\Activate.ps1
python -m pip install .
hga --root workspace demo
hga --root workspace run demo-meta
~~~

第一个示例演示 GWAS 与 cis-QTL 的等位基因对齐。第二个示例比较两个模拟队列的固定效应和随机效应合并结果，自动检查方向并绘制曼哈顿图和 Q–Q 图。两个示例均使用合成数据，无需外部遗传分析软件。打开 `workspace/runs/<run-id>/report.zh-CN.html` 查看结果。也可以用 `python start.py` 自动建立环境并在 `results/` 下运行第一个示例。

## 分析自己的数据

每项研究使用一个 `workspace/studies/<研究编号>.json` 文件。例如，[COJO 条件分析示例](COJO.md)登记了 GWAS 汇总统计量、匹配的 LD 参考面板和待控制的变异列表，研究编号为 `conditional`。

~~~sh
hga --root workspace refs --study conditional
hga --root workspace plan conditional
hga --root workspace run conditional
hga --root workspace verify RUN_ID
~~~

[参考文件管理](REFERENCE-MANAGER.md)先检查已声明路径、本地索引和缓存。给 `refs` 加上 `--download` 可下载目录内允许获取的公共资源。研究专用 LD 面板、表达预测权重和受控数据由本地提供。`plan` 列出分析依赖和缺失项，运行时进一步核查数据与结果。用实际运行编号替换 `RUN_ID`，即可核对文件哈希。

## 软件功能与调用方式

常用分析提供专门的参数、输入检查和结果解析。其他功能可以按本机安装版本的原生命令调用。例如，GCTA 可构建关系矩阵、拟合混合模型并开展条件分析，GCTB 可估计遗传结构、训练评分权重并进行全基因组精细定位。详见[软件功能索引与原生命令示例](UPSTREAM.md)。

~~~sh
hga list
hga schema
hga tools gctb
hga native gcta -- --bfile cohort --make-grm --out cohort_grm
~~~

<details>
<summary>按分析阶段查看全部任务名</summary>

| 阶段 | 登记任务 |
| --- | --- |
| 基因型准备与变异注释 | `plink`、`grm`、`vep`、`functional_masks` |
| 队列关联分析 | `regenie`、`fastgwa`、`saige_gene`、`rvtests`、`burden` |
| 汇总统计质控与 Meta 分析 | `gwas`、`gwaslab`、`meta_ivw`、`meta_random`、`metal`、`plink_meta`、`gwama`、`metasoft` |
| 遗传结构与关联信号 | `greml`、`ldsc`、`cojo`、`bayes`、`sbayes`、`sbayesr`、`sbayesrc` |
| 多基因评分 | `prs_score`、`prs_sbayesr`、`prs_sbayesrc`、`prs_cs` |
| 分子 QTL 与共定位 | `cis_qtl`、`tensorqtl`、`align`、`convert`、`smr`、`coloc` |
| 转录组关联分析 | `fusion`、`spredixcan`、`smultixcan` |
| 基因与通路检验 | `magma`、`magma_sets`、`magma_property`、`gene_set_enrichment` |
| 单细胞与空间分析 | `single_cell`、`scdrs`、`spatial_plot` |
| [人类参考数据与证据查询](HUMAN-REFERENCE.zh-CN.md) | `annotation_qc`、`human_align`、`clinvar_annotate`、`clawbio` |
| 本地登记的原生工具流程 | `upstream` |

</details>

## 接入 Agent 与结果复核

将[分析指引](../skills/human-genetic-agent/SKILL.md)接入宿主，按[安装指南](INSTALL.zh-CN.md)启动 MCP 或 HTTP API。MCP 提供 `list_studies`、`prepare_references`、`plan_study` 和 `run_study`。助手按研究编号选择已登记的任务。原生程序参数由本地配置管理。`hga ask` 可用中英文生成计划，不会执行分析。

解释结果前请查看[验证范围](VALIDATION.zh-CN.md)和[公共数据基准测试](BENCHMARK.zh-CN.md)。建议同时记录软件版本和 Git 提交号。基因型、个体评分、运行日志及清单应保存在受控工作区。**仅限科研使用。**
