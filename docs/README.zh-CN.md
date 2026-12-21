# Human Genetic Agent

**HGA 1.0.0** · [English](../README.md) · [下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0) · [安装指南](INSTALL.zh-CN.md) · [验证记录](VALIDATION.zh-CN.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent（HGA）是面向人类统计遗传学的本地分析工具。从基因型、分子表型或 GWAS 汇总统计量出发，可以定位 cis-QTL、估计 SNP 遗传力、解析关联信号、比较 GWAS 与 QTL 的区域证据，也可以研究性状与细胞及组织空间位置的关系。命令行和 AI 助手使用同一份研究配置和分析代码。

## 一项研究怎样运行

1. **选分析，登记数据。** 在 `studies/` 下用 JSON 文件声明要做的分析、输入文件和基因组版本。涉及 LD 时还需声明参考祖源。HGA 会解析前置步骤，例如选择 `coloc` 会纳入 GWAS 质控、名义 cis-QTL 分析、等位基因对齐和格式转换。
2. **先检查，再计算。** `refs` 优先查找已声明路径及本地参考；明确启用下载后，可获取、校验并缓存符合条件的公开资源，不会用教学数据替代正式 LD 参考。`plan` 列出步骤、缺失文件和不可用的软件，实际数据内容会在运行时进一步检查。
3. **运行、出图和复核。** `run` 将每次分析写入独立目录，生成中英文 Markdown/HTML 报告和相应的结果表、图及日志。`verify` 对照运行清单检查配置、输入、程序和输出有无变化，不判断生物学结论是否成立。

## 按研究问题选择功能

下表涵盖 **28 项可登记的分析任务**。反引号中的名称可直接用于研究配置的 `tasks` 列表；按研究问题选用，不必依次执行。

| 研究问题 | 任务与软件 | 能得到什么 |
| --- | --- | --- |
| 怎样准备基因型和 GWAS 数据？ | `gwas`、`gwaslab`、`plink` | 检查 GWAS 汇总统计量，绘制 Manhattan 图与 Q–Q 图，导出 COJO 格式；可用 GWASLab Agent 提取先导变异。将 PLINK BED/BIM/FAM 转换为效应等位基因剂量。 |
| 哪些近端变异与分子表型相关？ | `cis_qtl`、`tensorqtl`、`align`、`convert` | 调整协变量后进行名义 cis-QTL 检验，用 tensorQTL 交叉核对估计值。统一 GWAS/QTL 效应等位基因，记录排除项，生成 SMR、coloc 和 tensorQTL 所需的输入。 |
| 怎样估计个体间关系和 SNP 遗传力？ | `grm`、`greml` · **GCTA** | 从队列基因型构建基因组关系矩阵（GRM）；结合定量表型与可选协变量做 GREML，估计 SNP 遗传力及标准误。 |
| 怎样区分条件关联信号或估计多 SNP 效应？ | `cojo` · **GCTA**；`sbayesr` · **GCTB** | COJO 结合 GWAS 汇总统计量与匹配的 LD，通过逐步条件与联合分析筛选信号；SBayesR 使用 GWAS 汇总统计量与兼容的 GCTB LD 矩阵估计 SNP 后验效应。 |
| 只有全基因组 GWAS 汇总统计量，能估计什么？ | `ldsc` · **LDSC** | 使用整理后的全基因组汇总统计量、匹配的 LD 分数和回归权重，估计单性状观测尺度的 SNP 遗传力或两性状间的遗传相关。 |
| 同一区域的分子和性状信号是否一致？ | `smr`、`coloc` · **SMR/HEIDI、R coloc** | 从对齐后的 QTL 表生成 BESD，进行 SMR 关联和 HEIDI 异质性检验，或按分子特征用 `coloc.abf` 计算 H0–H4 后验概率。区域对比图把 GWAS 与 QTL 放到同一坐标轴上；两种方法都不能单独证明中介作用。 |
| 怎样开展队列关联分析？ | `regenie`、`saige_gene` | 用两步 REGENIE 检验单变异或已定义的集合，或提供稀疏 GRM 和变异分组运行 SAIGE-GENE+。 |
| 怎样注释变异并检验罕见变异集合？ | `vep`、`functional_masks`、`burden`、`rvtests` | 运行离线 VEP（可选 LOFTEE），也可用已有 CSQ 注释建掩码。支持线性负荷回归、携带者 Fisher 检验，以及 RVTESTS 的 CMC、Zeggini、exactCMC、SKAT 和 SKAT-O。 |
| 性状与哪些细胞或组织位置有关？ | `single_cell`、`scdrs`、`spatial_plot` · **Scanpy、scDRS、gsMap** | 对单细胞计数做质控，可按供体或“供体 × 细胞类型”聚合；使用给定的性状基因集计算评分并做分组分析；将已有 gsMap 空间 LDSC 结果映射到组织坐标。 |
| 怎样整理基因集和变异证据？ | `gene_set_enrichment`、`annotation_qc`、`human_align`、`clinvar_annotate`、`clawbio` | 基于指定背景做本地 GMT 富集；汇总已注释的 Nirvana JSON；在指定人类参考窗口中比对短片段；将双等位 SNV 与同版本 ClinVar 精确匹配；可按需查询公开 rsID。 |

**登记任务与原软件命令有区别。** 本地操作者可用 `hga native gcta -- …`、`hga native osca -- …` 传入 GCTA 和 **OSCA** 的原生参数，例如用 OSCA 将表达矩阵转成 BOD。HGA 登记了 GCTA 的 GRM、GREML、COJO 和 GCTB 的 SBayesR；其他上游方法不等于已经封装的 HGA 工作流。`hga gsmap` 在受支持的 Linux 环境中运行官方 GWAS 版 gsMap 1.x；`spatial_plot` 只需已有结果和坐标。

## 从可运行的例子开始

下载 `HGA-1.0.0-source.zip` 并核对 SHA-256。解压后在 `HGA/` 目录下用 Python 3.12 运行；Windows 可用 `py -3.12` 代替 `python`。

~~~sh
python start.py
python start.py list
python start.py plan demo-gcta
~~~

第一条命令运行 **GWAS + cis-QTL 模拟研究**（240 名虚拟供体、1,000 个变异），包含等位基因对齐和格式转换，不需要模型密钥、R 或 Docker。打开 `results/runs/<run-id>/report.zh-CN.html` 看中文报告。`demo-gcta` 则展示“GRM → GREML”和“GWAS 质控 → COJO”的要求；配置好 GCTA 后，可用 `python start.py run demo-gcta` 执行。

要分析自己的数据，请把研究配置放在 `<workspace>/studies/`，使用相对于工作区的输入路径。用 `hga schema` 查看配置规范。比如 `height.json` 可写为 `{"tasks":["gwas"],"build":"GRCh38","summary":"data/height.tsv"}`。汇总统计表需包含 `SNP CHR POS EA NEA EAF BETA SE P N`，效应值对应声明的 EA。

~~~sh
hga --root ./workspace refs --study height
hga --root ./workspace plan height
hga --root ./workspace run height
hga --root ./workspace verify RUN_ID
~~~

将 `RUN_ID` 替换为运行返回的编号。`start.py` 使用源码包中的 `results/`；安装后的 CLI 使用指定的工作区。核心功能支持 Linux、Windows 和 macOS；外部遗传学软件优先用原生 Linux x86-64。wheel、WSL2 和 Docker 用法见[安装指南](INSTALL.zh-CN.md)。Scanpy 与 tensorQTL 请分开安装。

## 参考文件、出图与助手接入

- **参考文件：** `python start.py refs --question "SMR and coloc"` 可预查需求。对已登记研究，在 `refs --study STUDY` 后加 `--download --budget-mib 512` 可下载符合条件的缺失资源。已校验的文件可复用；受限数据、正式 LD 参考和未收录的专用资源需自行提供。见[参考资源指南](REFERENCE-MANAGER.md)。
- **图表：** Manhattan、Q–Q、cis-QTL、SMR/coloc 区域对比图和 gsMap 空间图可导出 PNG、PDF 和 SVG。`plot-region` 与 `plot-spatial` 可用已有结果重绘，不必重算。见[图表与科研工具](PLOTS-AND-RESEARCH.zh-CN.md)。
- **助手接入：** 一个 [Agent Skill](../skills/human-genetic-agent/SKILL.md) 说明怎样用 MCP 调用 `list_studies`、`prepare_references`、`plan_study`、`run_study` 四个工具。用 `python start.py mcp` 启动。本地 HTTP 支持 `/catalog`、`/plan` 和 `/run`。`ask` 按中英文关键词建议步骤，不自动执行。
- **公开查询：** 另有 [NCBI Gene/PubMed 查询](PLOTS-AND-RESEARCH.zh-CN.md)和 [CPIC 指南索引](HUMAN-REFERENCE.zh-CN.md)，不提供个人临床或用药建议。

## 文档与验证

[安装与 MCP](INSTALL.zh-CN.md) · [队列分析与功能掩码](PIPELINES.zh-CN.md) · [罕见变异检验](BURDEN.md) · [LDSC 与 scDRS](SCORES.zh-CN.md) · [发布验证](VALIDATION.zh-CN.md) · [开发期基准](BENCHMARK.zh-CN.md)

发布验证区分跨平台核心检查和可选原生软件测试。GEUVADIS 核对跨软件数值一致性，单供体 PBMC3k 验证计数和质控；这些检查不能代替疾病队列复现、SBayesR 收敛评估或真实组织的 gsMap 全流程验证。

**仅供科研。** 个体数据和可能识别参与者的结果应保存在受控工作区。标准发行包不附带第三方遗传学可执行程序或研究数据集；请遵守上游许可和数据访问条款。
