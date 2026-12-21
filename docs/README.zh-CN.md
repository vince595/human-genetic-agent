# Human Genetic Agent

**HGA 1.0.0** · [English](../README.md) · [下载安装包](https://github.com/vince595/human-genetic-agent/releases/tag/v1.0.0) · [安装指南](INSTALL.zh-CN.md) · [验证记录](VALIDATION.zh-CN.md)

[![Core checks](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) [![Native pipelines](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml/badge.svg)](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

Human Genetic Agent（HGA）是面向人类统计遗传学的本地分析工具。从基因型、分子表型或 GWAS 汇总统计量出发，可以定位 cis-QTL、估计 SNP 遗传力、解析关联信号、比较 GWAS 与 QTL 的区域证据，也可以研究性状与细胞及组织空间位置的关系。命令行和 AI 助手使用同一份研究配置和分析代码。

## 一项研究怎样运行

1. **选分析，登记数据。** 在 `studies/` 下用 JSON 文件声明要做的分析、输入文件和基因组版本。涉及 LD 时还需声明参考祖源。HGA 会解析前置步骤，例如选择 `coloc` 会纳入 GWAS 质控、名义 cis-QTL 分析、等位基因对齐和格式转换。
2. **先检查，再计算。** `refs` 优先查找已声明路径及本地参考；明确启用下载后，可获取、校验并缓存符合条件的公开资源，不会用教学数据替代正式 LD 参考。`plan` 列出步骤、缺失文件和不可用的软件，实际数据内容会在运行时进一步检查。
3. **运行、出图和复核。** `run` 将每次分析写入独立目录，生成中英文 Markdown/HTML 报告和相应的结果表、图及日志。`verify` 对照运行清单检查配置、输入、程序和输出有无变化，不判断生物学结论是否成立。

## 按研究问题选择功能

从手头的数据出发：**个体数据**走分析前准备和队列关联；**已有 GWAS 汇总统计量**可直接进入关联后分析；**分子表型**走并行的 QTL 分支，需要时再和 GWAS 汇合。还可以做细胞和组织空间分析。下列反引号中的名称涵盖 **28 项登记任务**，可按需填入研究配置的 `tasks`，不必全部运行。

### 1. Pre-GWAS：准备基因型、亲缘矩阵和变异集合

- **基因型转换与亲缘关系：** PLINK（`plink`）将 BED/BIM/FAM 转成效应等位基因剂量。GCTA（`grm`）从队列基因型构建基因组关系矩阵，供 GREML 等分析使用。SAIGE-GENE+ 则需要单独提供稀疏 GRM。
- **变异注释与建掩码：** 离线 VEP（`vep`，可选 LOFTEE）进行变异注释；`functional_masks` 可从 VEP 的 CSQ 注释或已有的注释 VCF 构建高置信功能缺失、错义等集合。

### 2. GWAS 与队列关联：检验单变异或变异集合

- **单变异关联：** REGENIE（`regenie`）先拟合全基因组预测模型，再做队列关联检验，也可按提供的集合定义与掩码做聚合检验。
- **罕见变异聚合：** SAIGE-GENE+（`saige_gene`）使用提供的稀疏 GRM 做集合检验；HGA 的 `burden` 支持线性负荷回归和携带者 Fisher 检验；RVTESTS（`rvtests`）基于带索引的 VCF，支持 CMC、Zeggini、exactCMC、SKAT 和 SKAT-O。

### 3. 分子 QTL：定位分子信号，与 GWAS 对齐

- **顺式 QTL 定位：** `cis_qtl` 在调整协变量后做名义 cis-QTL 检验；`tensorqtl` 用于交叉核对估计值。
- **GWAS–QTL 对齐与转换：** `align` 匹配变异并统一效应等位基因方向；`convert` 生成 SMR、coloc 和 tensorQTL 所需的输入。需要比较分子调控与性状关联时，在这里衔接两条分支。

### 4. Post-GWAS：质控、信号解析与遗传结构

- **汇总统计量质控与绘图：** `gwas` 检查已有的 GWAS 汇总统计量，绘制 Manhattan 图和 Q–Q 图，并导出 COJO 格式；GWASLab Agent（`gwaslab`）提供基础检查和先导变异表。
- **条件信号与联合效应：** **GCTA-COJO**（`cojo`）用 GWAS 汇总统计量和匹配的 LD 参考筛选条件独立信号。**GCTB-SBayesR**（`sbayesr`）用 GWAS 汇总统计量和兼容的 GCTB LD 矩阵估计 SNP 后验效应。前者筛信号，后者估计多 SNP 模型下的效应。
- **SNP 遗传力与遗传相关：** **GCTA-GREML**（`greml`）从个体水平 GRM 和定量表型估计 SNP 遗传力及标准误，不要求 GWAS 汇总统计量。**LDSC**（`ldsc`）用格式化的全基因组汇总统计量、匹配的 LD 分数和回归权重估计观测尺度 SNP 遗传力或两性状间的遗传相关。
- **GWAS–QTL 区域证据：** `smr` 从对齐后的 QTL 表生成 BESD 并运行 SMR/HEIDI；`coloc` 运行 R 的 `coloc.abf`，输出 H0–H4 后验概率。区域对比图将两类关联信号画在同一位置轴上；两种方法都不能单独证明中介作用。

### 5. 下游分析：单细胞、空间组学与科研证据

- **单细胞和空间组织：** Scanpy（`single_cell`）做计数质控，可按供体或“供体 × 细胞类型”聚合；scDRS（`scdrs`）按给定的性状基因集评分，并可做分组分析；`spatial_plot` 将已有 gsMap 空间 LDSC 结果映射到组织坐标。
- **基因和变异证据：** `gene_set_enrichment` 用指定背景做本地 GMT 富集；`annotation_qc` 汇总已有的 Nirvana 注释；`human_align` 在声明的人类参考窗口内比对短片段；`clinvar_annotate` 精确匹配同基因组版本的 ClinVar 双等位 SNV；`clawbio` 可按需查询公开 rsID。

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
