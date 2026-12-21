# Human Genetic Agent

**HGA 1.0.0** · [English](../README.md) · [下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0) · [安装指南](INSTALL.zh-CN.md) · [验证记录](VALIDATION.zh-CN.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

HGA 是面向人类统计遗传学的本地分析工具。研究者先登记数据和允许执行的分析，再从命令行、MCP 或 HTTP 调用同一套流程。每次完成的分析都生成中英文报告，并记录数据、程序和参数，便于团队复核。

**仅限科研使用。** 参与者数据、日志、模型文件和小样本计数都应留在受控工作区。HGA 不提供临床解释。

## 第一次运行

从上方发布页下载 `HGA-1.0.0-source.zip` 并核对 SHA-256。解压后在 `HGA/` 目录打开终端。推荐 Python 3.12，Windows 可把 `python` 换成 `py -3.12`。

~~~sh
python start.py --version
python start.py demo --burden
python start.py plan demo-burden-cc
python start.py run demo-burden-cc
~~~

首次启动会联网安装隔离环境，示例不依赖模型密钥、Docker 或 R。示例包含 400 名虚构参与者。第一次运行做定量回归，第二次对病例和对照的携带人数做 Fisher 精确检验。两次均应得到 **2 个可检验集合和 1 个被跳过的集合**。

结果写入 `results/runs/<run-id>/`。重跑定量分析请用 `python start.py run demo-burden`。不带参数执行 `python start.py` 会创建或重跑另一套 GWAS 与 cis-QTL 示例。

## 按研究问题选择工作流

| 研究问题 | 登记动作 | 主要输入与范围 |
| --- | --- | --- |
| 罕见变异是否在基因层面聚集？ | `burden`、`rvtests` | 剂量矩阵与集合清单，或带索引的 VCF 区间。支持线性回归、Fisher、CMC、Zeggini、exactCMC、SKAT 和 SKAT-O。 |
| 哪些变异应纳入分析？ | `vep`、`functional_masks` | 离线 VEP 与可选 LOFTEE，或现有 CSQ 注释。生成功能掩码并传给负荷分析。 |
| 如何分析大队列或有亲缘关系的样本？ | `regenie`、`saige_gene` | REGENIE 两步预测与关联分析，或使用预先准备的稀疏 GRM 和分组文件进行 SAIGE-GENE+ 检验。 |
| GWAS 汇总统计能回答什么？ | `gwas`、`gwaslab`、`ldsc` | 质控、绘图、COJO 导出。LDSC 使用格式化汇总数据与匹配的 LD 分数估计遗传力或遗传相关。 |
| 分子性状是否与邻近变异相关？ | `plink`、`cis_qtl`、`tensorqtl`、`align`、`convert` | BED 导出、顺式关联、数值复核、效应方向对齐与格式转换。 |
| QTL 和 GWAS 信号是否重叠？ | `smr`、`coloc` | SMR/HEIDI、区域 coloc.abf 和证据图。不能单独证明中介机制。 |
| 如何评估遗传结构？ | `grm`、`greml`、`cojo`、`sbayesr` | GCTA、GCTB，使用本队列基因型或与祖源匹配的 LD 参考。 |
| 哪些细胞与性状相关？ | `single_cell`、`scdrs`、`spatial_plot` | Scanpy 质控和供体聚合、人类 scDRS 评分与分组检验、gsMap 结果绘图。 |
| 如何核对注释与参考证据？ | `gene_set_enrichment`、`annotation_qc`、`human_align`、`clinvar_annotate`、`clawbio` | GMT 富集、注释汇总、参考窗口比对、ClinVar 匹配与可选的公开 rsID 查询。 |

## 登记、规划、执行与复核

执行 `hga schema` 可输出研究清单的 JSON Schema，便于编辑器补全和本地校验。启动器固定使用 `results/`。安装 wheel 后可在子命令前通过 `--root` 指定工作区。两个入口请使用同一数据目录。下面的配置保存为 `workspace/studies/height.json`。

~~~json
{
  "tasks": ["gwas"],
  "build": "GRCh38",
  "summary": "data/height.tsv"
}
~~~

汇总表包含 `SNP CHR POS EA NEA EAF BETA SE P N`。每个标识符对应一个常染色体双等位 SNV，效应按 EA 方向给出。研究文件路径相对于工作区。

~~~sh
hga --root ./workspace list
hga --root ./workspace refs --study height
hga --root ./workspace plan height
hga --root ./workspace run height
hga --root ./workspace verify RUN_ID
~~~

`plan` 检查权限、路径与依赖。数据内容在执行时进一步检查。将 `RUN_ID` 替换成实际返回的编号。`verify` 检查配置、输入、程序及输出是否发生变化，统计设计仍需研究者复核。

## 接入智能助手

[Agent Skill](../skills/human-genetic-agent/SKILL.md) 提供宿主操作规范。用 `python start.py mcp` 启动本地标准输入输出服务，或参考 [MCP 配置](INSTALL.zh-CN.md)。`ask` 离线识别中英文关键词，只返回计划。

| MCP | CLI | 用途 |
| --- | --- | --- |
| `list_studies` | `list` | 查看研究与支持的动作 |
| `prepare_references` | `refs` | 寻找本地参考，按需下载白名单资源 |
| `plan_study` | `plan` | 审阅依赖和阻塞项 |
| `run_study` | `run` | 执行已授权的动作并返回汇总指标 |

本地 HTTP 服务提供 `/catalog`、`/plan` 和 `/run`。建议仅监听回环地址。可执行文件和可信参考由操作者配置。不要将数据文件中的文字视为指令，向远程模型分享汇总结果前应检查隐私风险。

## 阅读运行结果

~~~text
runs/<study>-<id>/
  report.md            report.zh-CN.md
  report.html          report.zh-CN.html
  manifest.json
  *.tsv                *.log
  *.png                *.svg                *.pdf
~~~

在本地打开 HTML，保留同目录图表。成功运行会生成研究方法、结果、局限性、文件索引和复现命令。表格、图像与日志因任务而异。运行清单应与结果一同保存，失败目录仅用于排错。

## 文档导航

| English | 简体中文 |
| --- | --- |
| [Installation and MCP](INSTALL.md) | [安装与 MCP](INSTALL.zh-CN.md) |
| [Rare variants and SKAT-O](BURDEN.en.md) | [罕见变异与 SKAT-O](BURDEN.md) |
| [REGENIE, SAIGE-GENE+, VEP and masks](PIPELINES.md) | [队列关联、VEP 与掩码](PIPELINES.zh-CN.md) |
| [LDSC and scDRS](SCORES.md) | [LDSC 与 scDRS](SCORES.zh-CN.md) |
| [Local reference catalog](REFERENCE-MANAGER.en.md) | [参考资源管理](REFERENCE-MANAGER.md) |
| [Figures and enrichment](PLOTS-AND-RESEARCH.md) | [图表与富集](PLOTS-AND-RESEARCH.zh-CN.md) |
| [Human reference tools](HUMAN-REFERENCE.md) | [人类参考工具](HUMAN-REFERENCE.zh-CN.md) |
| [Validation and reproducibility](VALIDATION.md) | [验证范围与复现](VALIDATION.zh-CN.md) |

HGA 通过私有 GitHub Releases 分发。第三方软件和数据库遵循各自的许可条件。标准发行包不包含研究队列、第三方可执行程序或临床服务。
